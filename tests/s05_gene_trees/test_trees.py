"""Tests for the tree side of s05_gene_trees: compare.py, rooting.py, au.py."""

import importlib.util
import sys

import pytest

from tests.conftest import ROOT

STEP = ROOT / "scripts/s05_gene_trees"
sys.path.insert(0, str(STEP))


def _load(name):
    spec = importlib.util.spec_from_file_location(name, STEP / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


compare, rooting, au, cli = _load("compare"), _load("rooting"), _load("au"), _load("cli")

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


def test_a_tips_rule_names_copies_by_protein_id():
    tips = ["A__gaga__Sinv_g1_i1", "B__gaga__Waur_g2_i1", "C__refseq__XP_3.1"]
    assert au.clade_for("tips=Sinv_g1_i1,XP_3.1", tips, {}) == {
        "A__gaga__Sinv_g1_i1",
        "C__refseq__XP_3.1",
    }


def test_a_tips_rule_with_an_unknown_protein_is_an_error():
    with pytest.raises(ValueError, match="Waur_g9_i1"):
        au.clade_for("tips=Sinv_g1_i1,Waur_g9_i1", ["A__gaga__Sinv_g1_i1"], {})


def test_a_clade_file_becomes_a_tips_rule(tmp_path):
    (tmp_path / "config/au_clades").mkdir(parents=True)
    (tmp_path / "config/au_clades/lineage.tsv").write_text(
        "protein\tcopy\tspecies\nSinv_g1_i1\t1\tSolenopsis invicta\nXP_3.1\t\tVespula vulgaris\n"
    )
    assert au.expand("clade_file=config/au_clades/lineage.tsv", tmp_path) == (
        "tips=Sinv_g1_i1,XP_3.1"
    )
    assert au.expand("role=ant", tmp_path) == "role=ant"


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


PLACEMENT_TREE = "((o1:1,o2:1)90/80:1,(a:1,(b:1,o3:1)50/40:1)99/99:1,c:1);"


def test_outgroup_copies_that_form_a_clade_report_its_support():
    [row] = rooting.outgroup_placement(PLACEMENT_TREE, {"Nasonia": {"o1", "o2"}})
    assert row == {"species": "Nasonia", "copies": 2, "own_clade": "yes",
                   "own_support": "90/80", "nearest_size": 3, "nearest_support": "99/99",
                   "nearest_others": "c"}  # fmt: skip


def test_a_single_outgroup_copy_reports_its_nearest_relatives():
    [row] = rooting.outgroup_placement(PLACEMENT_TREE, {"Vespula": {"o3"}})
    assert row["own_clade"] == "single copy" and row["own_support"] == ""
    assert (row["nearest_size"], row["nearest_support"], row["nearest_others"]) == (2, "50/40", "b")


def test_split_outgroup_copies_are_not_their_own_clade():
    [row] = rooting.outgroup_placement(PLACEMENT_TREE, {"both": {"o1", "o3"}})
    # No side of any split holds both, so the nearest group is the whole tree, without support.
    assert (row["own_clade"], row["nearest_size"], row["nearest_support"]) == ("no", 6, "")
    assert row["nearest_others"] == "a,b,c,o2"


def _decision(one_side, copies=7):
    return {"outgroup_copies": copies, "outgroup_is_one_side": one_side, "roots": ["midpoint"]}


AU_ROWS = [{"hypothesis": "ml", "rejected": ""},
           {"hypothesis": "ant_copies_monophyletic", "rejected": "no"}]  # fmt: skip


def test_the_constrained_tree_is_rooted_when_the_ml_tree_splits_the_outgroup():
    assert rooting.use_constrained(_decision(False), AU_ROWS, "ant_copies_monophyletic")


def test_no_constrained_root_when_the_ml_tree_already_has_one():
    assert not rooting.use_constrained(_decision(True), AU_ROWS, "ant_copies_monophyletic")


def test_no_constrained_root_when_the_au_test_rejects_the_constraint():
    rejected = [{**r, "rejected": "yes"} if r["hypothesis"] != "ml" else r for r in AU_ROWS]
    assert not rooting.use_constrained(_decision(False), rejected, "ant_copies_monophyletic")


def test_no_constrained_root_without_outgroup_copies_or_the_hypothesis():
    assert not rooting.use_constrained(_decision(False, copies=0), AU_ROWS,
                                       "ant_copies_monophyletic")  # fmt: skip
    assert not rooting.use_constrained(_decision(False), AU_ROWS, "absent")


def test_well_sampled_subfamilies_have_ant_copies_from_enough_species():
    datasets = {"A__gaga": {"role": "ant", "subfamily": "Myrmicinae", "species": "a"},
                "B__gaga": {"role": "ant", "subfamily": "Myrmicinae", "species": "b"},
                "C__gaga": {"role": "ant", "subfamily": "Ponerinae", "species": "c"},
                "O__refseq": {"role": "outgroup", "subfamily": "Vespinae",
                              "species": "o"}}  # fmt: skip
    tips = ["A__gaga__1", "A__gaga__2", "B__gaga__3", "C__gaga__4", "O__refseq__5"]
    assert au.subfamily_species(tips, datasets) == {"Myrmicinae": 2, "Ponerinae": 1}
    assert au.well_sampled(tips, datasets, min_species=2) == ["Myrmicinae"]


def test_the_subfamilies_command_lists_the_tested_ones(tmp_path, capsys):
    (tmp_path / "names.tsv").write_text(
        "safe\tname\nt0001\tA__gaga__1\nt0002\tB__gaga__2\nt0003\tO__refseq__3\n")  # fmt: skip
    (tmp_path / "manifest.tsv").write_text(
        "dataset_id\tspecies\tsubfamily\trole\tsource\n"
        "A\ta\tMyrmicinae\tant\tGAGA study annotation (ERDA)\n"
        "B\tb\tMyrmicinae\tant\tGAGA study annotation (ERDA)\n"
        "O\to\tVespinae\toutgroup\tNCBI RefSeq\n")  # fmt: skip
    cli.main(["subfamilies", str(tmp_path / "names.tsv"), str(tmp_path / "manifest.tsv"), "2",
              "ag5"])  # fmt: skip
    assert capsys.readouterr().out.splitlines() == [
        "family\tsubfamily\tspecies\ttested",
        "ag5\tMyrmicinae\t2\tyes",
    ]
