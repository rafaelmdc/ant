"""Tests for scripts/s03_homologs/compare_trees.py (FastTree vs IQ-TREE family membership)."""

import csv
import importlib.util
import sys

from tests.conftest import ROOT

sys.path.insert(0, str(ROOT / "scripts/s03_homologs"))
spec = importlib.util.spec_from_file_location(
    "compare_trees", ROOT / "scripts/s03_homologs/compare_trees.py"
)
compare_trees = importlib.util.module_from_spec(spec)
spec.loader.exec_module(compare_trees)

INS, OUTS = {"I1", "I2"}, {"O1", "O2"}
# Reference (UFBoot scale): family {I1, I2, a, b, c} on a weak edge (60); a and b sit with I1
# in a clade of 98, so they are certain; c joins only through weak nodes, so it is uncertain.
REFERENCE = "((O1,O2)100,d,((I1,(a,b)99)98,(I2,c)40)60);"


def compare(test_tree):
    return compare_trees.compare(REFERENCE, test_tree, INS, OUTS, 95, 0.95)


def test_identical_membership_agrees():
    summary, differences = compare("((O1,O2)1.0,d,((I1,(a,b)0.99)0.98,(I2,c)0.99)0.97);")
    assert summary["agrees"] == "yes" and differences == []
    assert (summary["reference_members"], summary["test_members"], summary["shared"]) == (3, 3, 3)
    assert (summary["reference_support"], summary["test_support"]) == (60.0, 0.97)


def test_losing_only_an_uncertain_member_still_agrees():
    summary, differences = compare("((O1,O2)1.0,(d,c)0.5,((I1,(a,b)0.99)0.98,I2)0.97);")
    assert summary["agrees"] == "yes"
    assert differences == [
        {"leaf": "c", "in_reference": "yes", "in_test": "no", "certain_where_member": "no"}
    ]


def test_losing_a_well_supported_member_disagrees():
    summary, differences = compare("((O1,O2)1.0,(d,a)0.99,((I1,b)0.98,(I2,c)0.99)0.97);")
    assert summary["agrees"] == "no"
    assert {"leaf": "a", "in_reference": "yes", "in_test": "no",
            "certain_where_member": "yes"} in differences  # fmt: skip


def test_weak_defining_split_disagrees():
    summary, _ = compare("((O1,O2)1.0,d,((I1,(a,b)0.99)0.98,(I2,c)0.99)0.5);")
    assert summary["agrees"] == "no"


def test_cli_writes_summary_and_differences(tmp_path):
    ref, test = tmp_path / "ref.nwk", tmp_path / "test.nwk"
    ref.write_text(REFERENCE + "\n")
    test.write_text("((O1,O2)1.0,(d,c)0.5,((I1,(a,b)0.99)0.98,I2)0.97);\n")
    code = compare_trees.main([
        "--reference", str(ref), "--test", str(test), "--in-anchors", "I1,I2",
        "--out-anchors", "O1,O2", "--reference-min", "95", "--test-min", "0.95",
        "--family", "ag5", "--out-dir", str(tmp_path / "out"),
    ])  # fmt: skip
    assert code == 0
    with (tmp_path / "out/ag5_tree_agreement.tsv").open() as handle:
        [row] = list(csv.DictReader(handle, delimiter="\t"))
    assert row["family"] == "ag5" and row["agrees"] == "yes" and row["only_reference"] == "1"
    assert (tmp_path / "out/ag5_tree_differences.tsv").read_text().startswith("leaf\t")


def test_anchor_error_in_test_tree_is_a_failed_comparison():
    summary, differences = compare("((O1,d)1.0,((I1,(a,b)0.99)0.98,(I2,(c,O2)0.5)0.99)0.97);")
    assert summary["agrees"] == "no" and differences == []
    assert summary["test_anchor_error"] == "O2" and summary["test_members"] == ""


def test_smallest_test_side_holding_the_reference_family():
    # Reference family {a, b, c} + in-anchors; the test tree keeps them together only with d.
    summary, _ = compare("((O1,O2)1.0,((I1,(a,b)0.99)0.2,(I2,(c,d)0.3)0.4)0.97);")
    assert summary["test_side_with_reference"] == 6  # I1, I2, a, b, c, d
    assert summary["test_side_out_anchors"] == ""


def test_smallest_test_side_holding_every_anchor():
    summary, _ = compare("((O1,O2)1.0,((I1,(a,b)0.99)0.98,(I2,c)0.99)0.97,d);")
    assert summary["test_side_with_anchors"] == 6  # all leaves but a and b
