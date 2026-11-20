"""Unit tests for scripts/s03_homologs/tree.py (Newick, anchored family, uncertain members)."""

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


tree = _load("s03_tree", ROOT / "scripts/s03_homologs/tree.py")


def leaves(text):
    return set(tree.leaf_names(tree.parse_newick(text)))


def family(text, ins=("I1", "I2"), outs=("O1", "O2")):
    root = tree.parse_newick(text)
    return root, tree.anchored_family(root, leaves(text), set(ins), set(outs))


def test_parse_labels_and_names():
    root = tree.parse_newick("(A:0.1,(B:0.2,C:0.3)95:0.05,D);")
    assert tree.leaf_names(root) == ["A", "B", "C", "D"]
    inner = root.children[1]
    assert inner.support == 95.0 and [c.name for c in inner.children] == ["B", "C"]
    assert root.children[0].support is None


def test_parse_takes_ufboot_from_combined_label():
    root = tree.parse_newick("(A,(B,C)85.3/97,D);")
    assert root.children[1].support == 97.0


def test_family_is_smallest_anchored_side():
    _, fam = family("((O1,O2)100,(c1,c2)100,(I1,(I2,c3)99)100);")
    assert fam.members == frozenset({"I1", "I2", "c3"}) and fam.support == 100.0


def test_family_can_be_the_complement_of_a_subtree():
    # The tree is written rooted inside the family: the family is everything except one subtree.
    _, fam = family("(I1,c1,((I2,c2)90,(O1,(O2,x)80)100)70);")
    assert fam.members == frozenset({"I1", "c1", "I2", "c2"}) and fam.support == 100.0


def test_out_anchor_inside_raises():
    with pytest.raises(tree.AnchorError, match="O2"):
        family("((O1,c1)100,(I1,(I2,O2)99)100,c2);")


def test_unknown_leaf_is_an_error():
    root = tree.parse_newick("((O1,O2)100,(I1,I2)100,c_renamed);")
    with pytest.raises(ValueError, match="c_renamed"):
        tree.anchored_family(root, {"O1", "O2", "I1", "I2", "c1"}, {"I1", "I2"}, {"O1", "O2"})


def test_missing_anchor_is_an_error():
    root = tree.parse_newick("((O1,O2)100,(I1,c1)100,c2);")
    with pytest.raises(ValueError, match="I2"):
        tree.anchored_family(root, leaves("((O1,O2)100,(I1,c1)100,c2);"), {"I1", "I2"}, {"O1"})


def test_identical_anchor_and_candidate_both_placed():
    text = "((O1,O2)100,((ANCHOR__P35778:0,NCBI-0002__refseq__NP_001291520.1:0)100,I2)100,c);"
    _, fam = family(text, ins=("ANCHOR__P35778", "I2"))
    assert "NCBI-0002__refseq__NP_001291520.1" in fam.members


def test_weak_family_edge_support_reported():
    _, fam = family("((O1,O2)100,c1,(I1,(I2,c3)99)60);")
    assert fam.support == 60.0


def test_member_on_weak_branch_is_uncertain():
    # The family edge is weak (50); c1 and c3 sit in well-supported clades with an in-anchor,
    # c2 joins the family only through the weak node.
    root, fam = family("((O1,O2)100,c0,((I1,c3)99,(I2,c1)99,c2)50);")
    assert fam.members == frozenset({"I1", "I2", "c1", "c2", "c3"}) and fam.support == 50.0
    assert tree.uncertain(root, fam, {"I1", "I2"}, 95) == {"c2"}


def test_well_supported_family_has_no_uncertain_member():
    root, fam = family("((O1,O2)100,c0,((I1,c3)40,(I2,c1)99,c2)100);")
    assert tree.uncertain(root, fam, {"I1", "I2"}, 95) == set()


def test_deep_ladder_tree_of_thousands_of_leaves():
    # A caterpillar tree deeper than Python's default recursion limit.
    n = 3000
    text = "c0"
    for i in range(1, n):
        text = f"({text},c{i})100"
    text = f"(({text},I1)100,I2,(O1,O2)100);"
    root = tree.parse_newick(text)
    known = {f"c{i}" for i in range(n)} | {"I1", "I2", "O1", "O2"}
    fam = tree.anchored_family(root, known, {"I1", "I2"}, {"O1", "O2"})
    assert len(fam.members) == n + 2
    assert tree.uncertain(root, fam, {"I1", "I2"}, 95) == set()


def test_selected_leaf_missing_from_tree_is_an_error():
    root = tree.parse_newick("((O1,O2)100,(I1,I2)100,c1);")
    known = {"O1", "O2", "I1", "I2", "c1", "c2"}
    with pytest.raises(ValueError, match="c2"):
        tree.anchored_family(root, known, {"I1", "I2"}, {"O1", "O2"})


def test_duplicate_leaf_is_an_error():
    root = tree.parse_newick("((O1,O2)100,(I1,I2)100,c1,c1);")
    with pytest.raises(ValueError, match="c1"):
        tree.anchored_family(root, {"O1", "O2", "I1", "I2", "c1"}, {"I1", "I2"}, {"O1", "O2"})


# Branch lengths, splits and rerooting (shared with s05_gene_trees).
UNROOTED = "((a:1,b:2)90/99:0.5,(c:1,d:1)80/95:0.25,e:4);"


def test_lengths_and_labels_survive_a_round_trip():
    root = tree.parse_newick(UNROOTED)
    assert tree.write_newick(root) == UNROOTED
    assert root.children[0].length == 0.5 and root.children[0].label == "90/99"


def test_splits_are_independent_of_where_the_tree_is_rooted():
    a = tree.splits(tree.parse_newick(UNROOTED))
    b = tree.splits(tree.parse_newick("(a:1,(b:2,((c:1,d:1)80/95:0.25,e:4)90/99:0.5));"))
    assert set(a) == set(b) == {frozenset({"c", "d", "e"}), frozenset({"c", "d"})}
    assert a[frozenset({"c", "d"})] == "80/95"


def test_reroot_puts_the_side_on_one_side_of_the_root():
    rooted = tree.reroot(tree.parse_newick(UNROOTED), frozenset({"c", "d"}))
    sides = [frozenset(tree.leaf_names(child)) for child in rooted.children]
    assert sorted(map(sorted, sides)) == [["a", "b", "e"], ["c", "d"]]
    assert set(tree.splits(rooted)) == set(tree.splits(tree.parse_newick(UNROOTED)))
    assert sum(child.length for child in rooted.children) == 0.25  # the edge is halved


def test_midpoint_side_splits_the_longest_path():
    # Longest path e (4) ... b (2): length 4 + 0.5 + 2 = 6.5; its midpoint lies on e's edge,
    # so the midpoint root separates e from the rest.
    assert tree.midpoint_side(tree.parse_newick(UNROOTED)) == frozenset({"e"})


def test_a_label_that_is_not_a_number_has_no_support():
    # ape/phangorn write NA for a split with no bootstrap value; the label is kept as written.
    root = tree.parse_newick("((a:1,b:1)NA:1,(c:1,d:1)95:1);")
    first, second = root.children
    assert (first.support, first.label) == (None, "NA")
    assert second.support == 95.0
