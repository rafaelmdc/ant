"""Unit tests for scripts/s03_homologs/loci.py (GAGA vs RefSeq locus classes)."""

import importlib.util
import sys

from tests.conftest import ROOT


def _load(name, path):
    sys.path.insert(0, str(path.parent))
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


loci = _load("s03_loci", ROOT / "scripts/s03_homologs/loci.py")
S = loci.Span
SEQMAP = {"scfA": "NC_1", "scfB": "NC_2"}


def classes(gaga, refseq, seqmap=SEQMAP):
    return [
        (g.gaga_genes, g.refseq_genes, g.klass) for g in loci.compare_loci(gaga, refseq, seqmap)
    ]


def test_sequence_map_uses_unique_identical_digests():
    gaga = {"scfA": (10, "m1"), "scfB": (5, "m2"), "scfC": (5, "m3"), "scfD": (5, "m3")}
    refseq = {"NC_1": (10, "m1"), "NC_2": (5, "m2"), "NC_3": (5, "m3")}
    assert loci.sequence_map(gaga, refseq) == {"scfA": "NC_1", "scfB": "NC_2"}


def test_duplicate_digest_is_not_mapped():
    assert loci.sequence_map({"a": (5, "m"), "b": (5, "m")}, {"x": (5, "m")}) == {}


def test_match():
    assert classes({"g1": S("scfA", 100, 900, "+")}, {"r1": S("NC_1", 150, 950, "+")}) == [
        (("g1",), ("r1",), "match")
    ]


def test_split_in_gaga():
    gaga = {"g1": S("scfA", 100, 400, "+"), "g2": S("scfA", 500, 900, "+")}
    assert classes(gaga, {"r1": S("NC_1", 100, 900, "+")}) == [
        (("g1", "g2"), ("r1",), "split_in_gaga")
    ]


def test_merged_in_gaga():
    refseq = {"r1": S("NC_1", 100, 400, "+"), "r2": S("NC_1", 500, 900, "+")}
    assert classes({"g1": S("scfA", 100, 900, "+")}, refseq) == [
        (("g1",), ("r1", "r2"), "merged_in_gaga")
    ]


def test_complex():
    gaga = {"g1": S("scfA", 100, 500, "+"), "g2": S("scfA", 600, 1000, "+")}
    refseq = {"r1": S("NC_1", 100, 650, "+"), "r2": S("NC_1", 900, 1200, "+")}
    assert classes(gaga, refseq) == [(("g1", "g2"), ("r1", "r2"), "complex")]


def test_gaga_only_and_refseq_only():
    assert classes({"g1": S("scfA", 100, 200, "+")}, {"r1": S("NC_2", 100, 200, "+")}) == [
        (("g1",), (), "gaga_only"),
        ((), ("r1",), "refseq_only"),
    ]


def test_not_comparable_on_unmapped_sequences():
    gaga = {"g1": S("scfZ", 100, 200, "+")}
    refseq = {"r1": S("NC_9", 100, 200, "+")}
    assert classes(gaga, refseq) == [
        (("g1",), (), "not_comparable"),
        ((), ("r1",), "not_comparable"),
    ]


def test_opposite_strand_does_not_link():
    assert classes({"g1": S("scfA", 100, 900, "+")}, {"r1": S("NC_1", 100, 900, "-")}) == [
        (("g1",), (), "gaga_only"),
        ((), ("r1",), "refseq_only"),
    ]
