"""Tests for the report tables of s06_codon_signal (summary.py)."""

import importlib.util

from tests.conftest import ROOT

_spec = importlib.util.spec_from_file_location(
    "s06_summary", ROOT / "scripts/s06_codon_signal/summary.py"
)
summary = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(summary)

TAXA = {"A": ("ant", "Myrmicinae"), "B": ("ant", "Myrmicinae"), "C": ("ant", "Ponerinae"),
        "W": ("outgroup", "Vespinae")}  # fmt: skip


def test_saturation_is_summarised_by_codon_position_and_pair_class():
    rows = [
        {"a": "A__g__1", "b": "B__g__1", "positions": "3", "p": "0.2", "corrected": "0.3"},
        {"a": "A__g__1", "b": "C__g__1", "positions": "3", "p": "0.5", "corrected": "NA"},
        {"a": "A__g__1", "b": "C__g__2", "positions": "3", "p": "0.4", "corrected": "1.0"},
        {"a": "A__g__1", "b": "W__g__1", "positions": "12", "p": "0.3", "corrected": "0.4"},
    ]
    out = {(r["positions"], r["pairs_of"]): r for r in summary.saturation(rows, TAXA)}
    between = out[("3", "between subfamilies")]
    assert (between["pairs"], between["median_p"], between["undefined"]) == (2, 0.45, 1)
    assert out[("3", "within a subfamily")]["median_corrected"] == 0.3
    assert out[("12", "with an outgroup")]["pairs"] == 1


def test_tree_distances_compare_each_pair_and_their_resolved_splits():
    aa = "((A__g__1,B__g__1)90/99,(C__g__1,D__g__1)90/99,E__g__1);"
    nt = "((A__g__1,C__g__1)90/99,(B__g__1,D__g__1)50/50,E__g__1);"
    rows = summary.tree_distances({"aa": aa, "nt": nt}, 95, 80)
    [row] = rows
    assert (row["a"], row["b"], row["rf"]) == ("aa", "nt", 4)
    assert (row["resolved_a"], row["resolved_b"], row["resolved_in_both"]) == (2, 1, 0)
