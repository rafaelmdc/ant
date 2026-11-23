"""Post hoc: do the analyses duplicate the same copies? (s08 identity.py)"""

import importlib.util

import pytest

from tests.conftest import ROOT

_spec = importlib.util.spec_from_file_location(
    "s08_identity", ROOT / "scripts/s08_reconciliation/identity.py"
)
identity = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(identity)

SP = "((A,B),(C,D));"
ABCD, AB = frozenset("ABCD"), frozenset("AB")


def test_a_duplication_is_placed_on_its_branch_with_its_two_sides():
    tree = "(((A__g__1,B__g__1),(A__g__2,B__g__2)),(C__g__1,D__g__1));"
    found = identity.duplications(tree, SP)
    assert set(found) == {AB}
    [sides] = found[AB]
    assert sides == frozenset({frozenset({"A__g__1", "B__g__1"}),
                               frozenset({"A__g__2", "B__g__2"})})  # fmt: skip


def test_a_tree_like_the_species_tree_has_none():
    assert identity.duplications("((A__g__1,B__g__1),(C__g__1,D__g__1));", SP) == {}


def dup(*sides):
    return frozenset(frozenset(s) for s in sides)


def test_the_same_copies_in_every_analysis_are_shared():
    one = [dup({"a1", "b1"}, {"a2", "b2"})]
    assert identity.shared([one, one, one]) == (1, 1)


def test_the_same_copies_split_another_way_share_the_clade_only():
    assert identity.shared([[dup({"a1"}, {"a2", "a3"})], [dup({"a2"}, {"a1", "a3"})]]) == (1, 0)


def test_different_copies_are_not_shared():
    assert identity.shared([[dup({"a1"}, {"a2"})], [dup({"a1"}, {"a3"})]]) == (0, 0)


def test_one_analysis_without_the_duplication_shares_nothing():
    one = [dup({"a1"}, {"a2"})]
    assert identity.shared([one, []]) == (0, 0)


def test_counts_that_differ_from_the_run_are_an_error():
    with pytest.raises(ValueError, match="B4"):
        identity.confirm({AB: [dup({"a1"}, {"a2"})]}, {"B4": 2}, {AB: "B4"}, "x")
