"""Integrity checks for downloaded files (s01_download). Standard library only.

GAGA bundles come from ERDA, which publishes sizes but no checksums, so a bundle is verified by
its size, a full gzip read (CRC) and a safe member listing. RefSeq files are verified against
NCBI's md5checksums.txt, and the annotation release is read from the GFF header.

Each bundle is read in one streaming pass: the outer gzip CRC, the member checks, the unpacking,
the SHA-256 of every member and the gzip check of every .gz member all happen as the bytes go by.
"""

import gzip
import hashlib
import os
import tarfile
import zlib
from collections.abc import Iterator
from pathlib import Path, PurePosixPath

from antpipe.checksums import CHUNK, hash_file


class VerifyError(Exception):
    """A downloaded file failed an integrity check."""


def md5(path: Path) -> str:
    return hash_file(path, "md5")["md5"]


def parse_md5_list(text: str) -> dict[str, str]:
    """NCBI md5checksums.txt (`<md5>  ./<path>`) as path -> MD5, without the leading `./`."""
    entries = {}
    for line in text.splitlines():
        if line.strip():
            digest, path = line.split(maxsplit=1)
            entries[path.strip().removeprefix("./")] = digest
    return entries


def annotation_source(gff_gz: Path) -> str:
    """The `#!annotation-source` value from a gzipped GFF's header, or "" if absent."""
    with gzip.open(gff_gz, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if not line.startswith("#"):
                break
            if line.startswith("#!annotation-source "):
                return line.removeprefix("#!annotation-source ").strip()
    return ""


class GzipStream:
    """Check a gzip stream fed in blocks: every member's CRC and length, and that it ends."""

    def __init__(self, name: str):
        self.name = name
        self._inflate = zlib.decompressobj(16 + zlib.MAX_WBITS)
        self._empty = True

    def feed(self, data: bytes) -> None:
        self._empty = self._empty and not data
        try:
            while data:
                self._inflate.decompress(data, CHUNK)
                data = self._inflate.unconsumed_tail
                if self._inflate.eof:  # member finished; the rest may be another member
                    data = self._inflate.unused_data + data
                    if not data.strip(b"\0"):
                        return
                    self._inflate = zlib.decompressobj(16 + zlib.MAX_WBITS)
        except zlib.error as error:
            raise VerifyError(f"gzip check failed for {self.name}: {error}") from error

    def finish(self) -> None:
        if not self._inflate.eof and not self._empty:  # an empty file reads as empty, as gzip does
            raise VerifyError(f"gzip check failed for {self.name}: truncated stream")


def check_gzip(path: Path) -> None:
    """Read a gzip file to the end, so its CRC and length are checked."""
    stream = GzipStream(Path(path).name)
    with Path(path).open("rb") as handle:
        while block := handle.read(CHUNK):
            stream.feed(block)
    stream.finish()


def _unsafe(member: tarfile.TarInfo) -> bool:
    path = PurePosixPath(member.name)
    return path.is_absolute() or ".." in path.parts or not (member.isfile() or member.isdir())


def _members(tar_path: Path) -> Iterator[tuple[tarfile.TarInfo, tarfile.TarFile]]:
    """Yield each member of a .tar.gz in one streaming pass, then check the gzip trailer.

    Raises VerifyError for an unsafe member (before it is yielded) or an unreadable archive.
    """
    try:
        with gzip.open(tar_path, "rb") as gz:
            with tarfile.open(fileobj=gz, mode="r|") as tar:
                for member in tar:
                    if _unsafe(member):
                        raise VerifyError(f"unsafe archive members: {member.name}")
                    yield member, tar
            while gz.read(CHUNK):  # tar stops at its end marker; read on to the gzip CRC
                pass
    except (tarfile.TarError, OSError, EOFError, zlib.error) as error:
        raise VerifyError(f"unreadable archive: {error}") from error


def _check_size(tar_path: Path, expected_size: int) -> None:
    size = Path(tar_path).stat().st_size
    if size != expected_size:
        raise VerifyError(f"size {size} differs from the listed {expected_size} bytes")


def check_bundle(tar_path: Path, expected_size: int) -> None:
    """Check a .tar.gz bundle's size, compression integrity and member paths."""
    _check_size(tar_path, expected_size)
    for _ in _members(tar_path):
        pass


def unpack_bundle(
    tar_path: Path, dest: Path, expected_size: int | None = None, check_members: bool = False
) -> dict[Path, str]:
    """Check and extract a bundle into dest in one pass; return each extracted file's SHA-256.

    With `check_members`, every `.gz` member is gzip-checked while it is written. Member paths
    are kept.
    """
    if expected_size is not None:
        _check_size(tar_path, expected_size)
    dest, hashes = Path(dest), {}
    for member, tar in _members(tar_path):
        target = dest / member.name
        if member.isdir():
            target.mkdir(parents=True, exist_ok=True)
            continue
        target.parent.mkdir(parents=True, exist_ok=True)
        digest = hashlib.sha256()
        stream = GzipStream(member.name) if check_members and member.name.endswith(".gz") else None
        source = tar.extractfile(member)
        with target.open("wb") as out:
            while block := source.read(CHUNK):
                out.write(block)
                digest.update(block)
                if stream:
                    stream.feed(block)
        if stream:
            stream.finish()
        os.utime(target, (member.mtime, member.mtime))
        hashes[target] = digest.hexdigest()
    return hashes


def check_unpacked(
    tar_path: Path,
    dest: Path,
    ignore: frozenset[str] | set[str] = frozenset(),
    hashes: dict[str, str] | None = None,
    expected_size: int | None = None,
) -> None:
    """Check that dest holds exactly the bundle's files, each byte-identical to its member.

    Names in `ignore` (paths relative to dest, such as the bundle itself) are not compared.
    `hashes` (path relative to dest -> SHA-256) reuses digests already computed for dest's files.
    The bundle itself is read once, which also checks its gzip CRC and member paths.
    """
    if expected_size is not None:
        _check_size(tar_path, expected_size)
    dest = Path(dest)
    on_disk = {p.relative_to(dest).as_posix() for p in dest.rglob("*") if p.is_file()} - set(ignore)
    in_bundle = set()
    for member, tar in _members(tar_path):
        if not member.isfile():
            continue
        name = PurePosixPath(member.name).as_posix()
        in_bundle.add(name)
        target = dest / name
        if not target.is_file():
            raise VerifyError(f"unpacked file missing: {name}")
        digest = hashlib.sha256()
        source = tar.extractfile(member)
        while block := source.read(CHUNK):
            digest.update(block)
        on_disk_digest = hashes[name] if hashes and name in hashes else hash_file(target)["sha256"]
        if digest.hexdigest() != on_disk_digest:
            raise VerifyError(f"unpacked file differs from the bundle: {name}")
    extra = sorted(on_disk - in_bundle)
    if extra:
        raise VerifyError(f"files not in the bundle: {', '.join(extra[:5])}")
