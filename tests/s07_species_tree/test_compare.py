"""Tests for the species-tree comparison of s07_species_tree (compare.py)."""

import importlib.util

from tests.conftest import ROOT

_spec = importlib.util.spec_from_file_location(
    "s07_compare", ROOT / "scripts/s07_species_tree/compare.py"
)
compare = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(compare)

TAXA = {"A": "Myrmicinae", "B": "Myrmicinae", "C": "Pseudomyrmecinae", "D": "Pseudomyrmecinae",
        "E": "Dolichoderinae", "O": "Vespinae"}  # fmt: skip
CONCAT = "(O:1,((A:1,B:1)90/100:1,((C:1,D:1)95/100:1,E:1)80/90:1)99/100:1);"
ASTRAL = "(O,((A,B)0.9:1,((C,E)0.6:1,D)0.7:1)1:1);"


def leaves(newick):
    return sorted(compare.leaf_names(compare.parse_newick(newick)))


def test_prune_keeps_shared_taxa_only():
    pruned = compare.prune(CONCAT, {"A", "B", "C", "O"})
    assert leaves(pruned) == ["A", "B", "C", "O"]
    assert compare.rf(pruned, "(O,(A,B),C);")[0] == 0


def test_comparison_prunes_to_shared_taxa_and_reports_their_number():
    gaga = "((A:1,B:1):1,((C:1,D:1):1,(X:1,Y:1):1):1);"  # no O or E; extra tips X, Y
    rows = {(r["a"], r["b"]): r for r in compare.comparison(
        {"concat": CONCAT, "astral": ASTRAL, "gaga": gaga})}  # fmt: skip
    assert set(rows) == {("concat", "astral"), ("concat", "gaga"), ("astral", "gaga")}
    assert rows[("concat", "gaga")]["shared_taxa"] == 4
    assert rows[("concat", "gaga")]["rf"] == 0
    assert rows[("concat", "astral")]["shared_taxa"] == 6
    assert rows[("concat", "astral")]["rf"] == 2


def test_comparison_on_identical_trees_is_zero():
    [row, *_] = compare.comparison({"concat": CONCAT, "astral": CONCAT, "gaga": CONCAT})
    assert (row["rf"], row["rf_normalised"]) == (0, 0.0)


def test_decision_one_tree_when_topologies_match_else_both():
    same = compare.comparison({"concat": CONCAT, "astral": CONCAT, "gaga": CONCAT})
    differ = compare.comparison({"concat": CONCAT, "astral": ASTRAL, "gaga": CONCAT})
    assert compare.decision(same)["trees"] == "concat"
    assert compare.decision(differ)["trees"] == "concat,astral"


def test_pseudomyrmecinae_placement_is_reported():
    rooted = compare.root_on(CONCAT, {"O"})
    assert compare.pseudomyrmecinae(rooted, TAXA) == {
        "monophyletic": True,
        "sister": "Dolichoderinae",
    }
    rooted = compare.root_on(ASTRAL, {"O"})
    assert compare.pseudomyrmecinae(rooted, TAXA)["monophyletic"] is False


def test_conflicts_list_splits_in_one_tree_only_with_their_support():
    cf = {
        "concat": {frozenset({"C", "D"}): {"support": "95/100", "gCF": "40", "sCF": "35"}},
        "astral": {frozenset({"C", "E"}): {"support": "0.6", "gCF": "30", "sCF": "33"}},
    }
    rows = compare.conflicts(CONCAT, ASTRAL, cf)
    found = {(r["tree"], r["split"]) for r in rows}
    assert found == {("concat", "C,D"), ("astral", "C,E")}
    [cd] = [r for r in rows if r["split"] == "C,D"]
    assert (cd["support"], cd["gCF"], cd["sCF"]) == ("95/100", "40", "35")


def test_cf_table_and_conflicts_carry_the_discordance_factors():
    # gDF1/gDF2 (and sDF1/sDF2) are the two alternative resolutions of a branch: about equal
    # under incomplete lineage sorting, unequal under a bias. gDFP: trees with neither.
    stat = (
        "# comment\nID\tgCF\tgDF1\tgDF2\tgDFP\tsCF\tsDF1\tsDF2\tLabel\tLength\n"
        "7\t40\t20\t15\t25\t35\t33\t32\t95/100\t0.1\n"
    )
    table = compare.cf_table(stat, "(O,((A,B)6,((C,D)7,E)8)9);")
    cd = table[frozenset({"C", "D"})]
    assert (cd["gDF1"], cd["gDF2"], cd["gDFP"], cd["sDF1"], cd["sDF2"]) == (
        "20",
        "15",
        "25",
        "33",
        "32",
    )
    rows = compare.conflicts(CONCAT, ASTRAL, {"concat": table, "astral": {}})
    [row] = [r for r in rows if r["split"] == "C,D"]
    assert list(row) == [
        "tree",
        "split",
        "support",
        "gCF",
        "gDF1",
        "gDF2",
        "gDFP",
        "sCF",
        "sDF1",
        "sDF2",
    ]
    assert (row["gDF1"], row["sDF2"]) == ("20", "32")


def test_rooting_needs_the_outgroups_on_one_side():
    assert compare.outgroup_is_one_side(CONCAT, {"O"})
    assert compare.outgroup_is_one_side(CONCAT, {"C", "D"})
    assert not compare.outgroup_is_one_side(CONCAT, {"A", "C"})
