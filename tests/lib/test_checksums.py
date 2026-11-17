import subprocess
from pathlib import Path

from antpipe import checksums

from tests.conftest import run_module


def _tree(root: Path) -> list[Path]:
    (root / "d").mkdir()
    a = root / "a.txt"
    b = root / "d" / "b.txt"
    a.write_text("alpha\n")
    b.write_text("beta\n")
    return [a, b]


def test_manifest_roundtrip_is_sha256sum_compatible(tmp_path):
    files = _tree(tmp_path)
    manifest = tmp_path / "m.sha256"
    checksums.write_manifest(files, manifest, tmp_path)
    check = subprocess.run(["sha256sum", "-c", str(manifest)], cwd=tmp_path, capture_output=True)
    assert check.returncode == 0, check.stdout
    assert checksums.verify_manifest(manifest, tmp_path) == []


def test_verify_manifest_reports_changed_and_missing(tmp_path):
    a, b = _tree(tmp_path)
    manifest = tmp_path / "m.sha256"
    checksums.write_manifest([a, b], manifest, tmp_path)
    a.write_text("changed\n")
    b.unlink()
    assert sorted(checksums.verify_manifest(manifest, tmp_path)) == ["a.txt", "d/b.txt"]
    cli = run_module("antpipe.checksums", "verify", str(manifest), cwd=tmp_path)
    assert cli.returncode == 1
    assert "a.txt" in cli.stdout and "d/b.txt" in cli.stdout


def test_directories_expand_to_files(tmp_path):
    _tree(tmp_path)
    manifest = tmp_path / "m.sha256"
    checksums.write_manifest([tmp_path / "d"], manifest, tmp_path)
    lines = manifest.read_text().splitlines()
    assert len(lines) == 1
    assert lines[0].endswith("  d/b.txt")
    assert lines[0].split()[0] == checksums.sha256(tmp_path / "d" / "b.txt")
