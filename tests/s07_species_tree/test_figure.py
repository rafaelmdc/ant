"""Tests for the Fig. 1 inputs of s07_species_tree (figure_labels.py)."""

import importlib.util

from tests.conftest import ROOT

_spec = importlib.util.spec_from_file_location(
    "figure_labels", ROOT / "scripts/s07_species_tree/figure_labels.py"
)
figure_labels = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(figure_labels)

ROOTED = "((A:1,B:1)99:1,((C:1,D:1)95:1,O:1):1);"


def test_internal_nodes_carry_support_gcf_and_scf():
    cf = {frozenset({"A", "B"}): {"support": "99", "gCF": "61.5", "sCF": "40.24"}}
    out = figure_labels.label(ROOTED, cf)
    assert "(A:1,B:1)99/62/40:" in out
    assert "(C:1,D:1):" in out  # no concordance row: no label


def test_tips_have_species_subfamily_and_sting():
    taxa = [
        {"dataset_id": "A", "species": "Aa", "subfamily": "Myrmicinae", "role": "ant"},
        {"dataset_id": "O", "species": "Oo", "subfamily": "Vespinae", "role": "outgroup"},
    ]
    traits = [{"dataset_id": "A", "sting": "reduced|lost"}]
    rows = figure_labels.tips(taxa, traits)
    assert rows == [
        {"dataset_id": "A", "species": "Aa", "subfamily": "Myrmicinae", "role": "ant",
         "sting": "reduced|lost"},
        {"dataset_id": "O", "species": "Oo", "subfamily": "Vespinae", "role": "outgroup",
         "sting": "outgroup"},
    ]  # fmt: skip


def test_cladogram_drops_branch_lengths():
    # ASTRAL's lengths are coalescent units with none on the terminals, and the concordance run
    # does not re-estimate them: its panel is drawn as a cladogram.
    cf = {frozenset({"A", "B"}): {"support": "1", "gCF": "61.5", "sCF": "40.24"}}
    out = figure_labels.label(ROOTED, cf, lengths=False)
    assert ":" not in out
    assert "(A,B)1/62/40" in out
