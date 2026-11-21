"""Tests for scripts/s03_homologs/compare_family_genes.py."""

import importlib.util
import sys

from tests.conftest import ROOT

sys.path.insert(0, str(ROOT / "scripts/s03_homologs"))
spec = importlib.util.spec_from_file_location(
    "compare_family_genes", ROOT / "scripts/s03_homologs/compare_family_genes.py"
)
cfg = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cfg)


def test_isoform_swap_keeps_the_same_genes():
    before = "((O1,O2)1,d_i1,(I1,(I2,g1_i2,g2_i1)1)1);"
    after = "((O1,O2)1,d_i1,(I1,(I2,g1_i4,g2_i1)1)1);"
    result = cfg.compare(before, after, {"I1", "I2"}, {"O1", "O2"})
    assert (result["members_before"], result["members_after"], result["shared"]) == (2, 2, 1)
    assert (result["only_before"], result["only_after"]) == ("g1_i2", "g1_i4")
    assert result["same_genes"] == "yes" and result["tree_leaves_swapped"] == 1


def test_a_different_gene_is_reported():
    before = "((O1,O2)1,d_i1,(I1,(I2,g1_i2)1)1);"
    after = "((O1,O2)1,g1_i2,(I1,(I2,d_i1)1)1);"
    assert cfg.compare(before, after, {"I1", "I2"}, {"O1", "O2"})["same_genes"] == "no"
