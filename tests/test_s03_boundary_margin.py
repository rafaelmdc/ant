"""Tests for scripts/s03_homologs/boundary_margin.py."""

import importlib.util
import sys

from tests.conftest import ROOT

sys.path.insert(0, str(ROOT / "scripts/s03_homologs"))
spec = importlib.util.spec_from_file_location(
    "boundary_margin", ROOT / "scripts/s03_homologs/boundary_margin.py"
)
bm = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bm)


def test_path_from_family_to_each_out_anchor():
    # Family {I1, I2, a} (0.9); O1 sits beside x (0.7), O2 deeper inside (0.8, then 0.6).
    tree = "((I1,I2,a)0.9,(O1,x)0.7,((O2,y)0.6,z)0.8);"
    rows = {r["out_anchor"]: r for r in bm.margins(tree, "f", {"I1", "I2"}, {"O1", "O2"})}
    assert rows["O1"]["family_side"] == 3 and rows["O1"]["defining_support"] == 0.9
    assert (rows["O1"]["joint_side"], rows["O1"]["added_leaves"]) == (5, 1)
    assert (rows["O1"]["path_edges"], rows["O1"]["path_supports"]) == (2, "0.9;0.7")
    assert (rows["O2"]["path_edges"], rows["O2"]["path_supports"]) == (3, "0.9;0.8;0.6")


def test_named_protein_outside_the_family_with_its_joint_side(tmp_path):
    names = tmp_path / "names.tsv"
    names.write_text(
        "dataset_id\tprotein\tproduct\tfamily\tstatus\n"
        "D\tx\tphospholipase A1-like\tf\texcluded:outside_clade\n"
        "D\tz\tlipase 3\tf\texcluded:outside_clade\n"
        "D\ta\tphospholipase A1\tf\tincluded\n"
    )
    tree = "((I1,I2,D__refseq__a)0.9,(O1,D__refseq__x)0.7,(O2,D__refseq__z)0.8);"
    rows = bm.named_outside(tree, "f", {"I1", "I2"}, {"O1", "O2"}, names, "phospholipase a1")
    assert rows == [{"protein": "D__refseq__x", "product": "phospholipase A1-like",
                     "status": "excluded:outside_clade", "joint_side": 5}]  # fmt: skip
