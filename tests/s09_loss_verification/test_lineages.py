"""The lineage each inferred loss lost (s09 lineages.py)."""

import pytest

from tests.s09_loss_verification.test_loci9 import load

lineages = load("lineages")
SP = "((A,B),(C,D));"


def found(tree):
    return {(x.clade, x.sister) for x in lineages.losses(tree, SP)}


def c(*names):
    return frozenset(f"{n[0]}__g__{n[1:]}" for n in names)


def test_no_loss_in_a_tree_like_the_species_tree():
    assert found("((A__g__1,B__g__1),(C__g__1,D__g__1));") == set()


def test_a_species_missing_from_a_speciation_lost_the_copy_beside_its_sister():
    assert found("(A__g__1,(C__g__1,D__g__1));") == {(frozenset("B"), c("A1"))}


def test_a_whole_clade_missing_is_one_loss_on_its_branch():
    tree = "(((A__g__1,B__g__1),(A__g__2,B__g__2)),(C__g__1,D__g__1));"
    assert found(tree) == set()
    tree = "((A__g__1,B__g__1),((A__g__2,B__g__2),(C__g__2,D__g__2)));"
    assert found(tree) == {(frozenset("CD"), c("A1", "B1"))}


def test_every_skipped_branch_is_a_loss_of_the_same_lineage():
    deep = "((((A__g__1,B__g__1),C__g__1),D__g__1),E__g__1);"
    tree = "(A__g__1,E__g__1);"
    species = "((((A,B),C),D),E);"
    assert {(x.clade, x.sister) for x in lineages.losses(tree, species)} == {
        (frozenset(s), c("A1")) for s in "BCD"}  # fmt: skip
    assert lineages.losses(deep, species) == []


def test_losses_after_a_duplication_belong_to_the_copy_that_kept_the_species():
    # Copy 2 of the duplication at AB lacks B.
    tree = "(((A__g__1,B__g__1),A__g__2),(C__g__1,D__g__1));"
    assert found(tree) == {(frozenset("B"), c("A2"))}


def test_counts_must_match_the_run():
    lost = lineages.losses("(A__g__1,(C__g__1,D__g__1));", SP)
    ids = {frozenset("B"): "B002", frozenset("A"): "B001"}
    lineages.confirm(lost, {"B002": 1}, ids, "x")
    with pytest.raises(ValueError, match="B002"):
        lineages.confirm(lost, {"B002": 2}, ids, "x")


def test_lost_copies_of_step_8s_notung_tree_match_its_tables():
    from tests.conftest import ROOT

    report = ROOT / "docs/reports/s08_reconciliation"
    if not (report / "trees").is_dir():
        pytest.skip("no Step 8 report")
    assert lineages.load_analyses(ROOT)  # raises if any branch differs from events.tsv
