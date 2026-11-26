"""Tests for the event counts of s10b_ancestral_states (counts.py): PDR, Step 10b rules."""

import importlib.util

import pytest

from tests.conftest import ROOT

STEP = ROOT / "scripts/s10b_ancestral_states"
_spec = importlib.util.spec_from_file_location("counts", STEP / "counts.py")
counts = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(counts)

STING = ["functional", "reduced", "lost"]
CHEM = ["protein", "alkaloid", "formic_acid", "non_venom_defence"]


def edge(key, path):
    return {"map": "1", "key": key, "path": path}


def test_changes():
    assert counts.changes("functional") == []
    assert counts.changes("functional>reduced>lost") == [
        ("functional", "reduced"),
        ("reduced", "lost"),
    ]


def test_loss_and_reduction_definitions():
    one = counts.count_map([edge("A,B", "functional>reduced>lost")], set(), STING)
    assert (one["reductions"], one["losses"], one["stepping_stones"]) == (1, 1, 1)
    two = counts.count_map([edge("A,B", "reduced>lost")], set(), STING)
    assert (two["reductions"], two["losses"], two["stepping_stones"]) == (0, 1, 0)
    direct = counts.count_map([edge("A,B", "functional>lost")], set(), STING)
    assert (direct["reductions"], direct["losses"], direct["functional>lost"]) == (0, 1, 1)
    back = counts.count_map([edge("A,B", "reduced>functional")], set(), STING)
    assert (back["reductions"], back["losses"], back["reduced>functional"]) == (0, 0, 1)


def test_stepping_stone_needs_the_loss_after_the_reduction():
    m = counts.count_map([edge("A,B", "reduced>lost>reduced>functional>reduced")], set(), STING)
    assert (m["reductions"], m["losses"], m["stepping_stones"]) == (1, 1, 0)


def test_every_kind_of_change_has_a_count():
    m = counts.count_map([edge("A,B", "functional")], set(), STING)
    kinds = {f"{a}>{b}" for a in STING for b in STING if a != b}
    assert kinds | {"losses", "reductions", "stepping_stones", "excluded"} == set(m)
    assert set(m.values()) == {0}


def test_uncertain_terminal_excluded():
    to_uncertain = counts.count_map([edge("A", "functional>reduced")], {"A"}, STING)
    assert (to_uncertain["excluded"], to_uncertain["reductions"]) == (1, 0)
    to_known = counts.count_map([edge("A", "functional>reduced")], {"B"}, STING)
    assert (to_known["excluded"], to_known["reductions"]) == (0, 1)
    inner = counts.count_map([edge("A,B", "functional>reduced")], {"A", "B"}, STING)
    assert (inner["excluded"], inner["reductions"]) == (0, 1)


def test_counts_with_mostly_unknown_tips():
    uncertain = {f"T{i}" for i in range(32)}
    edges = [edge(f"T{i}", "functional>reduced>lost") for i in range(40)]
    m = counts.count_map(edges, uncertain, STING)
    assert m["excluded"] == 64 and m["reductions"] == 8 and m["losses"] == 8


def test_chemistry_has_no_loss_totals():
    m = counts.count_map([edge("A,B", "protein>alkaloid")], set(), CHEM)
    assert m["protein>alkaloid"] == 1 and m["excluded"] == 0
    assert "losses" not in m and "reductions" not in m


def test_counts_zero_events():
    per_map = [counts.count_map([edge("A,B", "functional")], set(), STING) for _ in range(5)]
    rows = {r["count"]: r for r in counts.summarise(per_map)}
    assert (rows["losses"]["median"], rows["losses"]["low"], rows["losses"]["high"]) == (0, 0, 0)


def test_interval_on_known_series():
    per_map = [{"losses": i} for i in range(100)]
    [row] = counts.summarise(per_map)
    assert row["count"] == "losses" and row["median"] == pytest.approx(49.5)
    assert row["low"] == pytest.approx(2.475) and row["high"] == pytest.approx(96.525)


def test_summarise_by_map(tmp_path):
    edges = [
        {"map": "1", "key": "A,B", "path": "functional>reduced"},
        {"map": "1", "key": "A", "path": "reduced"},
        {"map": "2", "key": "A,B", "path": "functional"},
        {"map": "2", "key": "A", "path": "functional>reduced"},
    ]
    per_map = counts.per_map(edges, {"A"}, STING)
    assert [m["reductions"] for m in per_map] == [1, 0]
    assert [m["excluded"] for m in per_map] == [0, 1]


def test_maps_with_any():
    per_map = [{"stepping_stones": v} for v in [0, 0, 1, 2, 0]]
    [row] = counts.summarise(per_map)
    assert row["maps_with_any"] == 2
