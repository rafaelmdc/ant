"""Tests for the per-gene helpers of s07_species_tree (genes.py)."""

import importlib.util

import pytest

from tests.conftest import ROOT

_spec = importlib.util.spec_from_file_location("genes", ROOT / "scripts/s07_species_tree/genes.py")
genes = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(genes)


def test_sample_is_seeded_sorted_and_sized():
    g = [f"g{i}" for i in range(10)]
    picked = genes.sample(g, 3, 20261117)
    assert picked == genes.sample(list(reversed(g)), 3, 20261117)
    assert picked == sorted(picked) and len(picked) == 3


def test_sample_raises_when_too_few_genes():
    with pytest.raises(ValueError):
        genes.sample(["a"], 2, 1)


def test_short_or_sparse_alignments_are_excluded():
    assert genes.exclusion(">a\nAAAA\n>b\nAAAA\n>c\nAAAA\n>d\nAAAA\n", 50) == "4 sites < 50"
    assert genes.exclusion(">a\n" + "A" * 60 + "\n>b\n" + "A" * 60 + "\n", 50) == "2 taxa < 4"
    assert genes.exclusion("".join(f">{t}\n" + "A" * 60 + "\n" for t in "abcd"), 50) is None


def test_supermatrix_concatenates_in_order_and_rejects_a_missing_taxon():
    alns = {"g1": {"a": "AA", "b": "CC"}, "g2": {"a": "D", "b": "E"}}
    assert genes.supermatrix(alns, ["g2", "g1"]) == {"a": "DAA", "b": "ECC"}
    with pytest.raises(ValueError, match="g2.*b|b.*g2"):
        genes.supermatrix({"g1": {"a": "A", "b": "C"}, "g2": {"a": "D"}}, ["g1", "g2"])


def test_excluded_genes_reach_neither_astral_nor_the_supermatrix(tmp_path):
    entries = []
    for gene in ("g1", "g2", "g3"):
        e = tmp_path / "cache" / gene
        e.mkdir(parents=True)
        (e / "trim.faa").write_text(f">a\nMK{gene}\n")
        if gene == "g2":
            (e / "excluded.txt").write_text("4 sites < 50\n")
        else:
            (e / "gene.treefile").write_text(f"(a,b,({gene}1,{gene}2));\n")
        entries.append(f"{gene}\t{e}")
    (tmp_path / "selected.txt").write_text("g1\ng2\ng3\n")
    (tmp_path / "entries.tsv").write_text("\n".join(entries) + "\n")
    out = tmp_path / "out"
    genes.main(["collect", "--genes", str(tmp_path / "selected.txt"),
                "--cache-dirs", str(tmp_path / "entries.tsv"), "--out", str(out)])  # fmt: skip
    trees = (out / "genetrees.nwk").read_text().splitlines()
    assert trees == ["(a,b,(g11,g12));", "(a,b,(g31,g32));"]
    assert (out / "used.txt").read_text() == "g1\ng3\n"
    assert (out / "excluded.tsv").read_text() == "gene\treason\ng2\t4 sites < 50\n"
    assert sorted(p.name for p in (out / "alignments").iterdir()) == ["g1.faa", "g3.faa"]
