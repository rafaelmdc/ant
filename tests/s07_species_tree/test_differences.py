"""Tests for the tree-differences check of s07_species_tree (differences.py)."""

import importlib.util

from tests.conftest import ROOT

_spec = importlib.util.spec_from_file_location(
    "s07_differences", ROOT / "scripts/s07_species_tree/differences.py"
)
differences = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(differences)

SPECIES = {"A": "Aa", "B": "Bb", "C": "Cc", "D": "Dd", "E": "Ee", "F": "Ff", "O": "Oo"}
CONCAT = "(O:1,(((A:1,B:1)90:1,C:1)80:1,((D:1,E:1)95:1,F:1)99:1)100:1);"
ASTRAL = "(O,(((A,C)0.6:1,B)0.7:1,((D,E)1:1,F)1:1)1:1);"
GAGA = "((A:1,B:1):1,(D:1,F:1):1,E:1);"  # no O, no C: compared on the shared taxa


def test_each_pair_lists_the_clades_found_in_one_tree_only():
    trees = {"concat": CONCAT, "astral": ASTRAL, "gaga": GAGA}
    rows = differences.differences(trees, SPECIES, cf={})
    found = {(r["a"], r["b"], r["only_in"], r["clade"]) for r in rows}
    assert found == {
        ("concat", "astral", "concat", "Aa, Bb"),
        ("concat", "astral", "astral", "Aa, Cc"),
        ("concat", "gaga", "concat", "Dd, Ee"),
        ("concat", "gaga", "gaga", "Dd, Ff"),
        ("astral", "gaga", "astral", "Dd, Ee"),
        ("astral", "gaga", "gaga", "Dd, Ff"),
    }
    [ab_gaga] = [r for r in rows if (r["a"], r["b"], r["only_in"]) == ("astral", "gaga", "astral")]
    assert ab_gaga["shared_taxa"] == "5"  # A B D E F


def test_rows_of_our_trees_carry_support_and_concordance():
    cf = {"concat": {frozenset({"A", "B"}): {"support": "90", "gCF": "40.5", "sCF": "35.1"}}}
    rows = differences.differences({"concat": CONCAT, "astral": ASTRAL}, SPECIES, cf=cf)
    [ab] = [r for r in rows if r["clade"] == "Aa, Bb"]
    assert (ab["support"], ab["gCF"], ab["sCF"]) == ("90", "40.5", "35.1")
    [ac] = [r for r in rows if r["clade"] == "Aa, Cc"]
    assert (ac["support"], ac["gCF"]) == ("", "")  # no concordance row given
