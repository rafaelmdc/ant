"""Rebuilding the s00 preparation tables from committed snapshots must be byte-identical."""

import hashlib
import subprocess
import sys

from tests.conftest import ROOT

OUTPUT_DIRS = [ROOT / "data" / "inventory", ROOT / "data" / "references"]
SCRIPTS = [
    "build_gaga_inventory.py",
    "build_sample_manifest.py",
    "prepare_reference_sequences.py",
]


def _hashes() -> dict[str, str]:
    return {
        str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
        for d in OUTPUT_DIRS
        for p in sorted(d.rglob("*"))
        if p.is_file()
    }


def test_preparation_rebuild_is_byte_identical():
    before = _hashes()
    for script in SCRIPTS:
        path = ROOT / "scripts" / "s00_preparation" / script
        result = subprocess.run([sys.executable, str(path)], capture_output=True, text=True)
        assert result.returncode == 0, result.stderr
    assert _hashes() == before
