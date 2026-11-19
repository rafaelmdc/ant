"""Unit tests for the Step 3 anchor sets built by prepare_reference_sequences.py."""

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


prep = _load("s00_prepare_refs", ROOT / "scripts/s00_preparation/prepare_reference_sequences.py")


def _inputs(family_of=None):
    family_of = family_of or {}
    families = [{"family": "ag5", "in_anchors": "P1;P2", "out_anchors": "H1"}]
    kinds = {"P1": "approved_primary", "P2": "in_anchor", "H1": "out_anchor"}
    decisions = {a: {"family": family_of.get(a, "ag5"), "decision": d} for a, d in kinds.items()}
    records = {a: {"sequence": f"M{a}"} for a in ("P1", "P2", "H1")}
    return families, decisions, records


def test_anchor_sets_orders_in_then_out():
    assert prep.anchor_sets(*_inputs()) == {
        "ag5": [("in", "P1", "MP1"), ("in", "P2", "MP2"), ("out", "H1", "MH1")]
    }


def test_family_without_anchors_is_left_out():
    families, decisions, records = _inputs()
    families.append({"family": "dpp_iv", "in_anchors": "", "out_anchors": ""})
    assert set(prep.anchor_sets(families, decisions, records)) == {"ag5"}


def test_unknown_anchor_raises():
    families, decisions, records = _inputs()
    families[0]["out_anchors"] = "H1;P9"
    with pytest.raises(ValueError, match="P9"):
        prep.anchor_sets(families, decisions, records)


def test_anchor_of_other_family_raises():
    with pytest.raises(ValueError, match="H1"):
        prep.anchor_sets(*_inputs({"H1": "pla1"}))


def test_same_accession_in_and_out_raises():
    families, decisions, records = _inputs()
    families[0]["out_anchors"] = "P1"
    with pytest.raises(ValueError, match="P1"):
        prep.anchor_sets(families, decisions, records)


def test_out_anchor_needs_an_out_anchor_decision():
    families, decisions, records = _inputs()
    families[0]["in_anchors"], families[0]["out_anchors"] = "P1", "P2;H1"
    with pytest.raises(ValueError, match="P2"):
        prep.anchor_sets(families, decisions, records)


def test_in_anchor_rejects_a_flagged_model():
    families, decisions, records = _inputs()
    decisions["P2"]["decision"] = "flagged_partial"
    with pytest.raises(ValueError, match="P2"):
        prep.anchor_sets(families, decisions, records)


def test_out_anchor_decision_cannot_be_an_in_anchor():
    families, decisions, records = _inputs()
    families[0]["in_anchors"] = "P1;P2;H1"
    families[0]["out_anchors"] = ""
    with pytest.raises(ValueError, match="H1"):
        prep.anchor_sets(families, decisions, records)


def test_duplicate_anchor_raises():
    families, decisions, records = _inputs()
    families[0]["in_anchors"] = "P1;P2;P1"
    with pytest.raises(ValueError, match="P1"):
        prep.anchor_sets(families, decisions, records)
