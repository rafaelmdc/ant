"""Species-tree branches shared by the two species trees (s08 branches.py)."""

import importlib.util

import pytest

from tests.conftest import ROOT

_spec = importlib.util.spec_from_file_location(
    "s08_branches", ROOT / "scripts/s08_reconciliation/branches.py"
)
branches = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(branches)
Branches = branches.Branches

SP = "((A,B),(C,D));"
TAXA = [
    {"dataset_id": "A", "species": "Aus a", "subfamily": "Xinae", "role": "ant"},
    {"dataset_id": "B", "species": "Bus b", "subfamily": "Xinae", "role": "ant"},
    {"dataset_id": "C", "species": "Cus c", "subfamily": "Yinae", "role": "ant"},
    {"dataset_id": "D", "species": "Dus d", "subfamily": "Vespinae", "role": "outgroup"},
]


def test_a_clade_has_one_id_in_both_trees():
    b = Branches({"concat": SP, "astral": "(((A,B),C),D);"})
    ab = b.id[frozenset("AB")]
    assert ab in b.parent["concat"] and ab in b.parent["astral"]
    assert b.id[frozenset("CD")] not in b.parent["astral"]


def test_parents_follow_each_tree():
    b = Branches({"concat": SP, "astral": "(((A,B),C),D);"})
    ab, root = b.id[frozenset("AB")], b.id[frozenset("ABCD")]
    assert b.parent["concat"][ab] == root and b.parent["concat"][root] is None
    assert b.parent["astral"][ab] == b.id[frozenset("ABC")]


def test_safe_species_never_hold_separators():
    b = Branches({"concat": "(GCF_001313835.1,GAGA-0001);"})
    assert set(b.safe.values()) == {"S01", "S02"}
    assert all(c not in b.newick("concat") for c in "_.-")


def test_a_label_from_either_tool_maps_to_its_branch():
    b = Branches({"concat": SP})
    assert b.branch(b.safe["A"]) == b.id[frozenset("A")]
    ab = b.id[frozenset("AB")]
    assert b.branch(ab) == ab and f"){ab}" in b.newick("concat")
    with pytest.raises(ValueError, match="n7"):
        b.branch("n7")


def test_trees_with_different_species_are_refused():
    with pytest.raises(ValueError):
        Branches({"concat": SP, "astral": "((A,B),C);"})


def test_branch_labels_name_species_subfamilies_and_ants():
    b = Branches({"concat": "(((A,B),C),D);"})
    label = {frozenset(r["members"].split(",")): r["label"] for r in branches.rows(b, TAXA)}
    assert label[frozenset("A")] == "Aus a"
    assert label[frozenset("AB")] == "Xinae"
    assert label[frozenset("ABC")] == "Formicidae"
    assert label[frozenset("ABCD")].startswith("MRCA of ")


def test_rows_say_which_trees_hold_a_branch():
    b = Branches({"concat": SP, "astral": "(((A,B),C),D);"})
    trees = {r["branch"]: r["trees"] for r in branches.rows(b, TAXA)}
    assert trees[b.id[frozenset("AB")]] == "concat,astral"
    assert trees[b.id[frozenset("CD")]] == "concat"


def test_copies_get_safe_names_that_end_in_their_species():
    b = Branches({"concat": SP})
    safe = branches.safe_copies(["B__gaga__x_1", "A__refseq__NP_1.1"], b)
    assert safe == {"A__refseq__NP_1.1": "g001_S01", "B__gaga__x_1": "g002_S02"}


def test_a_copy_outside_the_species_tree_is_named():
    with pytest.raises(ValueError, match="E__g__1"):
        branches.safe_copies(["E__g__1"], Branches({"concat": SP}))
