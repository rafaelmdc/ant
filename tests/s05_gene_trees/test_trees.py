"""Tests for the tree side of s05_gene_trees: compare.py, rooting.py, au.py."""

import importlib.util
import sys

from tests.conftest import ROOT

STEP = ROOT / "scripts/s05_gene_trees"
sys.path.insert(0, str(STEP))


def _load(name):
    spec = importlib.util.spec_from_file_location(name, STEP / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


compare, rooting, au = _load("compare"), _load("rooting"), _load("au")

# Six leaves; splits {a,b}, {c,d} and {e,f} (as sides without "a": {c,d,e,f}, {c,d}, {e,f}).
ML = "((a:1,b:1)99.5/100:0.2,(c:1,d:1)85/97:0.2,(e:1,f:1)70/90:0.2);"
BAYES = "((a:1,b:1)1.000:0.2,(c:1,d:1)0.990:0.2,(e:1,f:1)0.800:0.2);"
NJ = "((a:1,b:1)100:0.2,(c:1,e:1)60:0.2,(d:1,f:1)55:0.2);"


def test_rf_of_identical_trees_is_zero():
    assert compare.rf(ML, BAYES) == (0, 0.0)


def test_rf_counts_splits_in_one_tree_only():
    # NJ keeps {a,b} only: 2 splits of ML missing and 2 of NJ missing; 6 splits in all.
    assert compare.rf(ML, NJ) == (4, round(4 / 6, 4))


def test_sensitive_splits_are_missing_from_another_version():
    rows = {
        r["split"]: r for r in compare.sensitive_splits(ML, {"untrimmed": ML, "automated1": NJ})
    }
    assert rows["c,d"]["sensitive"] == "yes" and rows["c,d"]["missing_from"] == "automated1"
    assert rows["c,d,e,f"]["sensitive"] == "no"


def test_robust_needs_resolution_and_all_three_methods():
    rows = {r["split"]: r for r in compare.robust_nodes(ML, BAYES, NJ, 95, 80)}
    assert rows["c,d,e,f"]["robust"] == "yes"  # 99.5/100, PP 1.0, in NJ
    assert rows["c,d"]["robust"] == "no" and rows["c,d"]["in_nj"] == "no"  # resolved, not in NJ
    assert rows["e,f"]["resolved"] == "no"  # SH-aLRT 70 < 80
    assert rows["c,d"]["alrt"] == 85.0 and rows["c,d"]["ufboot"] == 97.0
    assert rows["c,d"]["pp"] == 0.99


def test_outgroup_tips_come_from_dataset_roles():
    names = ["GCF_1__refseq__XP_1", "GAGA-0001__gaga__g1_i1"]
    roles = {"GCF_1__refseq": "outgroup", "GAGA-0001__gaga": "ant"}
    assert rooting.outgroup_tips(names, roles) == {"GCF_1__refseq__XP_1"}


def test_rooting_on_a_monophyletic_outgroup_that_agrees_with_midpoint():
    tree = "((a:1,b:1):0.1,(c:1,d:1):0.1,(o1:5,o2:5):5);"
    result = rooting.root_decision(tree, {"o1", "o2"})
    assert result["outgroup_is_one_side"] is True and result["agree"] is True
    assert result["roots"] == ["outgroup"]


def test_rooting_falls_back_to_midpoint_when_the_outgroup_is_split():
    tree = "((a:1,o1:1):0.1,(c:1,d:1):0.1,(o2:5,b:5):5);"
    result = rooting.root_decision(tree, {"o1", "o2"})
    assert result["outgroup_is_one_side"] is False and result["roots"] == ["midpoint"]
    assert "not one side" in result["reason"]


def test_rooting_without_outgroup_copies_uses_the_midpoint():
    result = rooting.root_decision("((a:1,b:1):0.1,(c:1,d:1):0.1,e:5);", set())
    assert result["roots"] == ["midpoint"] and "no outgroup" in result["reason"]


def test_rooting_carries_both_roots_when_they_disagree():
    tree = "((a:1,b:1):0.1,(o1:1,o2:1):0.1,(c:1,d:9):0.1);"  # midpoint falls on d's long edge
    result = rooting.root_decision(tree, {"o1", "o2"})
    assert result["agree"] is False and result["roots"] == ["outgroup", "midpoint"]


def test_clade_rules_and_constraint_tree():
    tips = ["A__gaga__1", "B__gaga__2", "O__refseq__3"]
    datasets = {"A__gaga": {"role": "ant", "subfamily": "Myrmicinae"},
                "B__gaga": {"role": "ant", "subfamily": "Formicinae"},
                "O__refseq": {"role": "outgroup", "subfamily": "Vespinae"}}  # fmt: skip
    assert au.clade_for("role=ant", tips, datasets) == {"A__gaga__1", "B__gaga__2"}
    assert au.clade_for("subfamily=Myrmicinae", tips, datasets) == {"A__gaga__1"}
    assert (
        au.constraint(tips, {"A__gaga__1", "B__gaga__2"})
        == "((A__gaga__1,B__gaga__2),O__refseq__3);"
    )


def test_a_clade_rule_can_name_several_values():
    tips = ["A__gaga__1", "R__refseq__2", "O__refseq__3"]
    datasets = {"A__gaga": {"role": "ant"}, "R__refseq": {"role": "refseq_comparison"},
                "O__refseq": {"role": "outgroup"}}  # fmt: skip
    assert au.clade_for("role=ant,refseq_comparison", tips, datasets) == {
        "A__gaga__1",
        "R__refseq__2",
    }


AU_REPORT = """USER TREES
----------

See au.trees for trees with branch lengths.

Tree      logL    deltaL  bp-RELL    p-KH     p-SH       c-ELW       p-AU
-------------------------------------------------------------------------
  1 -2688.113363       0       1 +      1 +      1 +         1 +        1 +
  2 -2815.616059   127.5       0 -      0 -      0 -  2.01e-32 - 9.36e-06 -

deltaL  : logL difference from the maximal logl in the set.
"""


def test_read_au_parses_the_iqtree_table(tmp_path):
    report = tmp_path / "au.iqtree"
    report.write_text(AU_REPORT)
    assert au.read_au(report) == [
        {"tree": 1, "logl": -2688.113363, "p_au": 1.0},
        {"tree": 2, "logl": -2815.616059, "p_au": 9.36e-06},
    ]


MANIFEST_ROWS = [
    {"dataset_id": "NCBI-0002", "source": "GAGA study annotation (ERDA)", "role": "ant",
     "subfamily": "Myrmicinae"},
    {"dataset_id": "NCBI-0002", "source": "NCBI RefSeq", "role": "refseq_comparison",
     "subfamily": "Myrmicinae"},
    {"dataset_id": "GCF_9", "source": "NCBI RefSeq", "role": "outgroup", "subfamily": "Vespinae"},
]  # fmt: skip


def test_a_dataset_listed_twice_gives_each_tip_its_own_annotations_role():
    # The 13 comparison ants have a GAGA and a RefSeq row under one dataset ID; their GAGA
    # copies are ant copies (run 20261120T224648Z took the RefSeq row's role for them).
    datasets = au.annotations(MANIFEST_ROWS)
    tips = ["NCBI-0002__gaga__Sinv_g1_i1", "NCBI-0002__refseq__NP_1", "GCF_9__refseq__XP_2"]
    assert au.clade_for("role=ant", tips, datasets) == {"NCBI-0002__gaga__Sinv_g1_i1"}
    roles = {k: v["role"] for k, v in datasets.items()}
    assert rooting.outgroup_tips(tips, roles) == {"GCF_9__refseq__XP_2"}
