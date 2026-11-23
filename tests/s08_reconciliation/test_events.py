"""Combining Notung's and GeneRax's events per branch (s08 events.py)."""

import importlib.util

import pytest

from tests.conftest import ROOT

_spec = importlib.util.spec_from_file_location(
    "s08_events", ROOT / "scripts/s08_reconciliation/events.py"
)
events = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(events)

TREES = ("concat", "astral")


def ev(method, tree, root, n, optimum=0, branch="B001"):
    mode = "rearranged" if method == "notung" else "joint"
    return {"family": "ag5", "method": method, "mode": mode, "species_tree": tree, "root": root,
            "optimum": optimum, "branch": branch, "duplications": n, "losses": 0,
            "copies": 1}  # fmt: skip


def one(rows):
    return next(r for r in events.robust(rows, TREES) if r["event"] == "duplications")


def both(method, root, n, **kw):
    return [ev(method, t, root, n, **kw) for t in TREES]


def test_robust_is_the_lowest_count_over_everything():
    r = one(both("notung", "midpoint", 2) + both("generax", "own", 1))
    assert (r["robust"], r["max"], r["depends_on"]) == (1, 2, "method")


def test_agreement_depends_on_nothing():
    r = one(both("notung", "midpoint", 2) + both("generax", "own", 2))
    assert (r["robust"], r["max"], r["depends_on"]) == (2, 2, "")


def test_a_branch_in_one_tree_is_never_robust():
    r = one([ev("notung", "concat", "midpoint", 2), ev("generax", "concat", "own", 2)])
    assert r["robust"] == 0 and "species_tree" in r["depends_on"].split(",")


def test_a_count_that_differs_between_the_trees_is_named():
    r = one([ev("notung", "concat", "midpoint", 1), ev("notung", "astral", "midpoint", 2),
             ev("generax", "concat", "own", 1), ev("generax", "astral", "own", 2)])  # fmt: skip
    assert (r["robust"], r["max"], r["depends_on"]) == (1, 2, "species_tree")


def test_roots_that_disagree_are_named():
    r = one(both("notung", "midpoint", 1) + both("notung", "outgroup_constrained", 0)
            + both("generax", "own", 1))  # fmt: skip
    assert (r["robust"], r["depends_on"]) == (0, "root")


def test_tied_optima_use_the_lowest_count():
    rows = [r for n in (1, 2) for r in both("notung", "midpoint", n, optimum=n)]
    r = one(rows + both("generax", "own", 1))
    assert (r["robust"], r["max"], r["depends_on"]) == (1, 2, "optimum")


def test_raw_trees_do_not_count():
    rows = both("notung", "midpoint", 1) + both("generax", "own", 1)
    assert one(rows + [dict(ev("notung", "concat", "midpoint", 9), mode="raw")])["max"] == 1


def test_branches_without_events_are_left_out():
    assert events.robust(both("notung", "midpoint", 0) + both("generax", "own", 0), TREES) == []


def test_a_missing_run_is_an_error():
    with pytest.raises(ValueError, match="generax"):
        events.robust(both("notung", "midpoint", 1), TREES, ("notung", "generax"))


def test_an_internal_loss_queues_every_species_below_it():
    loss = {"family": "ag5", "event": "losses", "branch": "B005", "robust": 1, "max": 1,
            "depends_on": ""}  # fmt: skip
    rows = events.to_verify([loss], {"B005": frozenset("AB")}, {"A": "Aus a", "B": "Bus b"},
                            {("ag5", "A")})  # fmt: skip
    assert [(r["dataset_id"], r["in_step3_queue"]) for r in rows] == [("A", "yes"), ("B", "no")]


def test_duplications_are_not_queued():
    dup = {"family": "ag5", "event": "duplications", "branch": "B005", "robust": 1, "max": 1,
           "depends_on": ""}  # fmt: skip
    assert events.to_verify([dup], {"B005": frozenset("A")}, {"A": "Aus a"}, set()) == []


def test_copy_numbers_give_the_range_over_every_analysis():
    rows = [dict(ev("notung", "concat", "midpoint", 0), copies=1),
            dict(ev("generax", "concat", "own", 0), copies=3),
            dict(ev("notung", "concat", "midpoint", 0), copies=9, mode="raw")]  # fmt: skip
    assert events.copy_numbers(rows) == [
        {"family": "ag5", "branch": "B001", "lowest": 1, "highest": 3}
    ]


def test_totals_sum_branches_and_count_optima():
    rows = [ev("notung", "concat", "midpoint", 1, branch="B001"),
            ev("notung", "concat", "midpoint", 2, branch="B002"),
            ev("notung", "concat", "midpoint", 1, branch="B001", optimum=1),
            ev("notung", "concat", "midpoint", 2, branch="B002", optimum=1)]  # fmt: skip
    [t] = events.totals(rows)
    assert (t["duplications"], t["losses"], t["optima"]) == ("3", "0", 2)


def test_totals_that_differ_between_optima_show_the_range():
    rows = [ev("notung", "concat", "midpoint", n, optimum=n) for n in (1, 2)]
    assert events.totals(rows)[0]["duplications"] == "1-2"


HEAD = "species_label, speciations, duplications, losses, transfers, presence, origination\n"


def _tables():
    b = events.branches.Branches({"concat": "((A,B),(C,D));"})
    by = {"".join(sorted(c)): i for c, i in b.id.items()}

    def text(rows):
        return HEAD + "".join(f"{n}, {c}, 0, {lost}, 0, 1, 0\n" for n, c, lost in rows)

    return b, by, text


def test_generax_leaves_out_branches_below_a_loss_and_they_have_no_copies():
    b, by, text = _tables()
    rows = [(by["ABCD"], 1, 0), (by["AB"], 0, 1), (by["CD"], 1, 0), (by["C"], 1, 0),
            (by["D"], 1, 0)]  # fmt: skip
    found = events._read_generax(text(rows), b, "concat")
    assert set(found) == set(b.parent["concat"])
    assert found[by["A"]] == {"duplications": 0, "losses": 0, "copies": 0}


def test_a_branch_left_out_below_a_branch_with_copies_is_an_error():
    b, by, text = _tables()
    rows = [(by["ABCD"], 1, 0), (by["AB"], 1, 0), (by["CD"], 1, 0), (by["C"], 1, 0),
            (by["D"], 1, 0), (by["A"], 1, 0)]  # fmt: skip
    with pytest.raises(ValueError, match=by["B"]):
        events._read_generax(text(rows), b, "concat")
