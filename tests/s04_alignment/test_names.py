"""Tests for scripts/s04_alignment/names.py (safe taxon names and their restoration)."""

import importlib.util
import sys

from tests.conftest import ROOT

sys.path.insert(0, str(ROOT / "scripts/s04_alignment"))
spec = importlib.util.spec_from_file_location("names", ROOT / "scripts/s04_alignment/names.py")
names = importlib.util.module_from_spec(spec)
spec.loader.exec_module(names)

ORIGINAL = ["GAGA-0014__gaga__Aech_g1_i1", "GCF_905475345.1__refseq__XP_2.1"]


def test_safe_names_are_sequential():
    assert names.safe_names(ORIGINAL) == {ORIGINAL[0]: "t0001", ORIGINAL[1]: "t0002"}


def test_fasta_and_newick_round_trip(tmp_path):
    src = tmp_path / "in.faa"
    src.write_text(f">{ORIGINAL[0]} desc\nMKC\n>{ORIGINAL[1]}\nMK-\n")
    safe, table = tmp_path / "safe.faa", tmp_path / "names.tsv"
    names.rename_fasta(src, safe, table)
    assert safe.read_text() == ">t0001\nMKC\n>t0002\nMK-\n"
    newick = names.restore_newick("((t0001:0.1,t0002:0.2)95/100:0.3);", table)
    assert newick == f"(({ORIGINAL[0]}:0.1,{ORIGINAL[1]}:0.2)95/100:0.3);"
    back = tmp_path / "back.faa"
    names.restore_fasta(safe, back, table)
    assert back.read_text() == f">{ORIGINAL[0]}\nMKC\n>{ORIGINAL[1]}\nMK-\n"


def test_restore_does_not_touch_longer_ids(tmp_path):
    table = tmp_path / "names.tsv"
    table.write_text("safe\tname\nt0001\ta\nt0010\tb\n")
    assert names.restore_newick("(t0001,t0010);", table) == "(a,b);"
