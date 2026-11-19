"""Unit tests for scripts/s01_download/verify.py (integrity checks for downloaded files)."""

import gzip
import hashlib
import importlib.util
import io
import tarfile

import pytest

from tests.conftest import ROOT

_SPEC = importlib.util.spec_from_file_location(
    "s01_verify", ROOT / "scripts" / "s01_download" / "verify.py"
)
verify = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(verify)


def _gz(path, text):
    path.write_bytes(gzip.compress(text.encode()))
    return path


def _tar(path, members):
    """Write a .tar.gz; members is a list of (name, bytes) or tarfile.TarInfo."""
    with tarfile.open(path, "w:gz") as tar:
        for member in members:
            if isinstance(member, tarfile.TarInfo):
                tar.addfile(member)
            else:
                name, data = member
                info = tarfile.TarInfo(name)
                info.size = len(data)
                tar.addfile(info, io.BytesIO(data))
    return path


def test_parse_md5_list_strips_dot_slash():
    text = "aa11  ./GCF_1_x_protein.faa.gz\nbb22  ./annotation_hashes.txt\n\n"
    assert verify.parse_md5_list(text) == {
        "GCF_1_x_protein.faa.gz": "aa11",
        "annotation_hashes.txt": "bb22",
    }


def test_md5_matches_hashlib(tmp_path):
    path = tmp_path / "f"
    path.write_bytes(b"ant" * 1000)
    assert verify.md5(path) == hashlib.md5(b"ant" * 1000).hexdigest()


def test_annotation_source_reads_header(tmp_path):
    gff = _gz(
        tmp_path / "a.gff.gz",
        "##gff-version 3\n#!annotation-source NCBI RefSeq GCF_1-RS_2026_05\n"
        "chr1\tRefSeq\tgene\t1\t10\t.\t+\t.\tID=g1\n",
    )
    assert verify.annotation_source(gff) == "NCBI RefSeq GCF_1-RS_2026_05"


def test_annotation_source_absent_is_empty(tmp_path):
    gff = _gz(tmp_path / "a.gff.gz", "##gff-version 3\nchr1\tx\tgene\t1\t10\t.\t+\t.\tID=g1\n")
    assert verify.annotation_source(gff) == ""


def test_check_bundle_accepts_valid_archive(tmp_path):
    tar = _tar(tmp_path / "b.tar.gz", [("a.txt", b"x")])
    verify.check_bundle(tar, tar.stat().st_size)


def test_check_bundle_rejects_wrong_size(tmp_path):
    tar = _tar(tmp_path / "b.tar.gz", [("a.txt", b"x")])
    with pytest.raises(verify.VerifyError, match="size"):
        verify.check_bundle(tar, tar.stat().st_size + 1)


def test_check_bundle_rejects_parent_paths(tmp_path):
    tar = _tar(tmp_path / "b.tar.gz", [("../evil.txt", b"x")])
    with pytest.raises(verify.VerifyError, match="unsafe"):
        verify.check_bundle(tar, tar.stat().st_size)


def test_check_bundle_rejects_absolute_paths(tmp_path):
    tar = _tar(tmp_path / "b.tar.gz", [("/etc/evil.txt", b"x")])
    with pytest.raises(verify.VerifyError, match="unsafe"):
        verify.check_bundle(tar, tar.stat().st_size)


def test_check_bundle_rejects_symlinks(tmp_path):
    link = tarfile.TarInfo("link")
    link.type = tarfile.SYMTYPE
    link.linkname = "/etc/passwd"
    tar = _tar(tmp_path / "b.tar.gz", [link])
    with pytest.raises(verify.VerifyError, match="unsafe"):
        verify.check_bundle(tar, tar.stat().st_size)


def test_check_bundle_rejects_truncated_archive(tmp_path):
    tar = _tar(tmp_path / "b.tar.gz", [("a.bin", bytes(range(256)) * 400)])
    data = tar.read_bytes()
    tar.write_bytes(data[: len(data) // 2])
    with pytest.raises(verify.VerifyError, match="unreadable"):
        verify.check_bundle(tar, tar.stat().st_size)


def test_unpack_bundle_keeps_member_paths(tmp_path):
    tar = _tar(tmp_path / "b.tar.gz", [("GAGA-0001/a.pep.fasta.gz", b"x"), ("b.txt", b"y")])
    dest = tmp_path / "out"
    dest.mkdir()
    files = verify.unpack_bundle(tar, dest)
    assert sorted(p.relative_to(dest).as_posix() for p in files) == [
        "GAGA-0001/a.pep.fasta.gz",
        "b.txt",
    ]


def test_check_gzip_accepts_valid_file(tmp_path):
    verify.check_gzip(_gz(tmp_path / "a.gz", "ACGT\n" * 100))


def test_check_gzip_rejects_corruption(tmp_path):
    path = _gz(tmp_path / "a.gz", "ACGT\n" * 1000)
    data = bytearray(path.read_bytes())
    data[-6] ^= 0xFF  # inside the CRC32 trailer
    path.write_bytes(bytes(data))
    with pytest.raises(verify.VerifyError, match="gzip"):
        verify.check_gzip(path)


def test_check_gzip_rejects_truncation(tmp_path):
    path = _gz(tmp_path / "a.gz", "ACGT\n" * 1000)
    path.write_bytes(path.read_bytes()[:-10])
    with pytest.raises(verify.VerifyError, match="gzip"):
        verify.check_gzip(path)


def _unpacked(tmp_path):
    tar = _tar(tmp_path / "b.tar.gz", [("d/a.gz", gzip.compress(b"a")), ("d/b.txt", b"b")])
    dest = tmp_path / "out"
    dest.mkdir()
    verify.unpack_bundle(tar, dest)
    return tar, dest


def test_check_unpacked_accepts_a_fresh_unpack(tmp_path):
    tar, dest = _unpacked(tmp_path)
    verify.check_unpacked(tar, dest, ignore={tar.name})


def test_check_unpacked_rejects_substituted_member(tmp_path):
    tar, dest = _unpacked(tmp_path)
    (dest / "d/a.gz").write_bytes(gzip.compress(b"other"))  # still a valid gzip
    with pytest.raises(verify.VerifyError, match="differs"):
        verify.check_unpacked(tar, dest)


def test_check_unpacked_rejects_extra_file(tmp_path):
    tar, dest = _unpacked(tmp_path)
    (dest / "d/extra.txt").write_text("x")
    with pytest.raises(verify.VerifyError, match="not in the bundle"):
        verify.check_unpacked(tar, dest)


def test_check_unpacked_rejects_missing_member(tmp_path):
    tar, dest = _unpacked(tmp_path)
    (dest / "d/b.txt").unlink()
    with pytest.raises(verify.VerifyError, match="missing"):
        verify.check_unpacked(tar, dest)


def test_check_gzip_accepts_multi_member_file(tmp_path):
    path = tmp_path / "a.gz"
    path.write_bytes(gzip.compress(b"ACGT\n") + gzip.compress(b"TTTT\n"))
    verify.check_gzip(path)


def test_check_gzip_accepts_empty_file(tmp_path):
    path = tmp_path / "a.gz"
    path.write_bytes(b"")
    verify.check_gzip(path)


def test_check_bundle_rejects_bad_crc_after_tar_end(tmp_path):
    """The tar end marker comes before the gzip trailer; the trailer must still be checked."""
    tar = _tar(tmp_path / "b.tar.gz", [("a.bin", bytes(range(256)) * 400)])
    data = bytearray(tar.read_bytes())
    data[-6] ^= 0xFF  # inside the CRC32 trailer
    tar.write_bytes(bytes(data))
    with pytest.raises(verify.VerifyError, match="unreadable"):
        verify.check_bundle(tar, tar.stat().st_size)


def test_unpack_bundle_returns_member_sha256(tmp_path):
    payload = gzip.compress(b">s\nACGT\n")
    tar = _tar(tmp_path / "b.tar.gz", [("d/a.fa.gz", payload), ("d/b.txt", b"y")])
    dest = tmp_path / "out"
    hashes = verify.unpack_bundle(tar, dest, tar.stat().st_size, check_members=True)
    assert hashes == {
        dest / "d/a.fa.gz": hashlib.sha256(payload).hexdigest(),
        dest / "d/b.txt": hashlib.sha256(b"y").hexdigest(),
    }
    assert (dest / "d/a.fa.gz").read_bytes() == payload


def test_unpack_bundle_rejects_corrupt_gz_member(tmp_path):
    bad = bytearray(gzip.compress(b"ACGT\n" * 100))
    bad[-6] ^= 0xFF
    tar = _tar(tmp_path / "b.tar.gz", [("d/a.fa.gz", bytes(bad))])
    with pytest.raises(verify.VerifyError, match="gzip"):
        verify.unpack_bundle(tar, tmp_path / "out", check_members=True)


def test_unpack_bundle_writes_nothing_for_unsafe_member(tmp_path):
    tar = _tar(tmp_path / "b.tar.gz", [("../evil.txt", b"x")])
    with pytest.raises(verify.VerifyError, match="unsafe"):
        verify.unpack_bundle(tar, tmp_path / "out")
    assert not (tmp_path / "evil.txt").exists()


def test_check_unpacked_uses_given_hashes(tmp_path):
    tar, dest = _unpacked(tmp_path)
    with pytest.raises(verify.VerifyError, match="differs"):
        verify.check_unpacked(tar, dest, {tar.name}, hashes={"d/b.txt": "0" * 64})
