"""Integrity checks for downloaded files (s01_download). Standard library only.

GAGA bundles come from ERDA, which publishes sizes but no checksums, so a bundle is verified by
its size, a full gzip read (CRC) and a safe member listing. RefSeq files are verified against
NCBI's md5checksums.txt, and the annotation release is read from the GFF header.
"""

import gzip
import hashlib
import tarfile
import zlib
from pathlib import Path, PurePosixPath

CHUNK = 1 << 20


class VerifyError(Exception):
    """A downloaded file failed an integrity check."""


def md5(path: Path) -> str:
    digest = hashlib.md5()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(CHUNK), b""):
            digest.update(block)
    return digest.hexdigest()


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


def check_gzip(path: Path) -> None:
    """Read a gzip file to the end, so its CRC and length are checked."""
    try:
        with gzip.open(path, "rb") as handle:
            while handle.read(CHUNK):
                pass
    except (OSError, EOFError, zlib.error) as error:
        raise VerifyError(f"gzip check failed for {Path(path).name}: {error}") from error


def _unsafe(member: tarfile.TarInfo) -> bool:
    path = PurePosixPath(member.name)
    return path.is_absolute() or ".." in path.parts or not (member.isfile() or member.isdir())


def check_bundle(tar_path: Path, expected_size: int | None) -> None:
    """Check a .tar.gz bundle's size (unless None), compression integrity and member paths."""
    size = Path(tar_path).stat().st_size
    if expected_size is not None and size != expected_size:
        raise VerifyError(f"size {size} differs from the listed {expected_size} bytes")
    try:
        check_gzip(tar_path)
        with tarfile.open(tar_path, "r:gz") as tar:
            members = tar.getmembers()
    except (VerifyError, tarfile.TarError) as error:
        raise VerifyError(f"unreadable archive: {error}") from error
    bad = [m.name for m in members if _unsafe(m)]
    if bad:
        raise VerifyError(f"unsafe archive members: {', '.join(bad[:5])}")


def unpack_bundle(tar_path: Path, dest: Path) -> list[Path]:
    """Extract a checked bundle into dest, keeping member paths; return the extracted files."""
    with tarfile.open(tar_path, "r:gz") as tar:
        members = tar.getmembers()
        tar.extractall(dest, filter="data")
    return [Path(dest) / m.name for m in members if m.isfile()]


def check_unpacked(
    tar_path: Path, dest: Path, ignore: frozenset[str] | set[str] = frozenset()
) -> None:
    """Check that dest holds exactly the bundle's files, each byte-identical to its member.

    Names in `ignore` (paths relative to dest, such as the bundle itself) are not compared.
    """
    dest = Path(dest)
    on_disk = {p.relative_to(dest).as_posix() for p in dest.rglob("*") if p.is_file()} - set(ignore)
    in_bundle = set()
    try:
        with tarfile.open(tar_path, "r|gz") as tar:
            for member in tar:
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
                if digest.hexdigest() != _sha256(target):
                    raise VerifyError(f"unpacked file differs from the bundle: {name}")
    except (tarfile.TarError, OSError, EOFError) as error:
        raise VerifyError(f"unreadable archive: {error}") from error
    extra = sorted(on_disk - in_bundle)
    if extra:
        raise VerifyError(f"files not in the bundle: {', '.join(extra[:5])}")


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(CHUNK), b""):
            digest.update(block)
    return digest.hexdigest()
