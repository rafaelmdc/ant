"""Tests for the reconciliation of gene trees with the species trees (s06 compare.py)."""

import importlib.util

import pytest

from tests.conftest import ROOT

_spec = importlib.util.spec_from_file_location(
    "s06_compare", ROOT / "scripts/s06_codon_signal/compare.py"
)
compare = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(compare)

SP = "((A,B),(C,D));"
G = {"A": "X", "B": "X", "C": "Y", "D": "Y"}


def test_a_tree_matching_the_species_tree_needs_no_duplication():
    rec = compare.reconcile("((A__g__1,B__g__1)99/100,(C__g__1,D__g__1)99/100);", SP, G, 95, 80)
    assert (rec["duplications"], rec["losses"]) == (0, 0)


def test_two_copies_per_species_root_where_one_duplication_explains_them():
    gene = "(((A__g__1,B__g__1)99/100,(A__g__2,B__g__2)99/100)99/100,C__g__1,D__g__1);"
    rec = compare.reconcile(gene, SP, G, 95, 80)
    assert (rec["duplications"], rec["losses"]) == (1, 0)
    assert rec["root"] == "C__g__1,D__g__1"
    [dup] = [n for n in rec["nodes"] if n["duplication"]]
    assert dup["clade"] == frozenset({"A", "B"}) and dup["supported"] and not dup["deep"]


def test_a_missing_species_counts_as_a_loss():
    rec = compare.reconcile("((A__g__1,B__g__1)99/100,C__g__1);", SP, G, 95, 80)
    assert (rec["duplications"], rec["losses"]) == (0, 1)  # D lost


def test_a_conflicting_split_is_a_deep_duplication():
    rec = compare.reconcile("((A__g__1,C__g__1)99/100,(B__g__1,D__g__1)99/100);", SP, G, 95, 80)
    dups = [n for n in rec["nodes"] if n["duplication"]]
    assert dups and all(n["deep"] for n in dups)


def test_weak_child_edges_make_a_node_unsupported():
    rec = compare.reconcile("((A__g__1,C__g__1)50/60,(B__g__1,D__g__1)99/100);", SP, G, 95, 80)
    assert not any(n["supported"] and n["duplication"] for n in rec["nodes"])


def test_equal_roots_are_broken_by_losses_then_by_name():  # same tree, leaves in another order
    a = compare.reconcile("((A__g__1,B__g__1)99/100,C__g__1,D__g__1);", SP, G, 95, 80)
    b = compare.reconcile("(D__g__1,C__g__1,(B__g__1,A__g__1)99/100);", SP, G, 95, 80)
    assert a["root"] == b["root"] and a["duplications"] == 0


def test_a_copy_outside_the_species_tree_is_named():
    with pytest.raises(ValueError, match="E__g__1"):
        compare.reconcile("((A__g__1,E__g__1),(C__g__1,D__g__1));", SP, G, 95, 80)


def test_summary_counts_supported_nodes_by_depth():
    gene = "(((A__g__1,B__g__1)99/100,(A__g__2,B__g__2)99/100)99/100,C__g__1,D__g__1);"
    row = compare.summary("ag5", "aa", "concat", compare.reconcile(gene, SP, G, 95, 80))
    assert row["tips"] == 6 and row["duplications"] == 1
    assert (row["supported_nodes"], row["supported_duplications"]) == (5, 1)
    assert (row["shallow_nodes"], row["shallow_duplications"], row["deep_nodes"]) == (4, 1, 1)
    assert row["share"] == 0.2


def r(data, tree, share):
    return {"family": "ag5", "data": data, "species_tree": tree, "share": share}


def test_decision_keeps_amino_acids_unless_a_nucleotide_tree_wins_under_both_trees():
    rows = [r("aa", "concat", .2), r("aa", "astral", .2), r("nt", "concat", .1),
            r("nt", "astral", .3), r("nt12", "concat", .25), r("nt12", "astral", .25)]  # fmt: skip
    assert compare.decision(rows)[0]["data"] == "aa"
    rows[3] = r("nt", "astral", 0.15)
    assert compare.decision(rows)[0]["data"] == "nt"
