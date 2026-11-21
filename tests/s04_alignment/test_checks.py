"""Tests for scripts/s04_alignment/checks.py (checks on a finished s04 run)."""

import importlib.util
import sys

from tests.conftest import ROOT

sys.path.insert(0, str(ROOT / "scripts/s04_alignment"))
spec = importlib.util.spec_from_file_location(
    "s04_checks", ROOT / "scripts/s04_alignment/checks.py"
)
checks = importlib.util.module_from_spec(spec)
spec.loader.exec_module(checks)


def _setup(tmp_path, gappyout=">t0001\nMK\n>t0002\nMR\n"):
    (tmp_path / "s03/ag5").mkdir(parents=True)
    (tmp_path / "s03/ag5/ag5.faa").write_text(">GAGA-1__gaga__a\nMKC\n>GAGA-2__gaga__b\nMRC\n")
    d = tmp_path / "s04/ag5"
    d.mkdir(parents=True)
    (d / "names.tsv").write_text("safe\tname\nt0001\tGAGA-1__gaga__a\nt0002\tGAGA-2__gaga__b\n")
    for version, text in (("untrimmed", ">t0001\nMKC\n>t0002\nMRC\n"), ("gappyout", gappyout),
                          ("automated1", ">t0001\nM\n>t0002\nM\n")):  # fmt: skip
        (d / f"{version}.aln").write_text(text)
    return tmp_path / "s03", tmp_path / "s04"


def test_complete_alignments_pass(tmp_path):
    rows = checks.family_checks(*_setup(tmp_path), "ag5")
    assert rows and all(r["pass"] == "yes" for r in rows)


def test_a_lost_sequence_fails(tmp_path):
    rows = checks.family_checks(*_setup(tmp_path, gappyout=">t0001\nMK\n"), "ag5")
    failed = [r["check"] for r in rows if r["pass"] == "no"]
    assert failed == ["gappyout holds every gene-set sequence"]


def test_ragged_alignment_fails(tmp_path):
    rows = checks.family_checks(*_setup(tmp_path, gappyout=">t0001\nMK\n>t0002\nM\n"), "ag5")
    assert [r["check"] for r in rows if r["pass"] == "no"] == ["gappyout rows have equal length"]
