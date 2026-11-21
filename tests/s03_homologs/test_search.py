"""Unit tests for scripts/s03_homologs/search.py (BLAST table, sequence names, FASTA)."""

import gzip
import importlib.util
import sys

import pytest

from tests.conftest import ROOT


def _load(name, path):
    sys.path.insert(0, str(path.parent))
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


search = _load("s03_search", ROOT / "scripts/s03_homologs/search.py")


def test_best_hit_per_subject(tmp_path):
    table = tmp_path / "b.tsv"
    table.write_text(
        "p1\t1e-30\t120.5\t20\t220\t234\t15\n"
        "p1\t1e-10\t60.0\t1\t50\t234\t1\n"
        "p2\t1e-8\t50.0\t31\t100\t234\t40\n"
        "p3\t1e-8\t50.0\t1\t100\t234\t1\n"
        "p3\t1e-9\t50.0\t5\t100\t234\t2\n"
    )
    hits = search.parse_blast(table)
    assert hits["p1"] == search.Hit(1e-30, 120.5, 20, round(201 / 234, 3), 15)
    assert hits["p2"].qstart == 31
    assert hits["p3"].evalue == 1e-9  # equal bitscore: lower E-value wins
    assert list(hits) == ["p1", "p2", "p3"]


def test_empty_table_gives_no_hits(tmp_path):
    table = tmp_path / "b.tsv"
    table.write_text("")
    assert search.parse_blast(table) == {}


def test_leaf_name_round_trip():
    name = search.leaf_name("NCBI-0002", "refseq", "XP_011165202.1")
    assert name == "NCBI-0002__refseq__XP_011165202.1"
    assert search.split_leaf(name) == ("NCBI-0002", "refseq", "XP_011165202.1")


def test_leaf_name_rejects_unsafe():
    with pytest.raises(ValueError, match="a|b"):
        search.leaf_name("GAGA-0001", "gaga", "a|b")
    with pytest.raises(ValueError, match="__"):
        search.leaf_name("GAGA-0001", "gaga", "a__b")


def test_read_fasta_gzip_or_plain_keeps_order(tmp_path):
    plain = tmp_path / "p.faa"
    plain.write_text(">b desc\nMK\nV\n>a\nMQ\n")
    gzipped = tmp_path / "p.faa.gz"
    gzipped.write_bytes(gzip.compress(plain.read_bytes()))
    assert search.read_fasta(plain) == [("b", "MKV"), ("a", "MQ")]
    assert search.read_fasta(gzipped) == [("b", "MKV"), ("a", "MQ")]
