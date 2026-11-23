"""The report's summary tables (s08 summary.py)."""

import importlib.util

from tests.conftest import ROOT

_spec = importlib.util.spec_from_file_location(
    "s08_summary", ROOT / "scripts/s08_reconciliation/summary.py"
)
summary = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(summary)

BRANCHES = [{"branch": "B1", "n_taxa": "1", "members": "A"},
            {"branch": "B2", "n_taxa": "1", "members": "B"},
            {"branch": "B3", "n_taxa": "2", "members": "A,B"}]  # fmt: skip


def r(event, branch, robust, highest, why=""):
    return {"family": "ag5", "event": event, "branch": branch, "robust": str(robust),
            "max": str(highest), "depends_on": why}  # fmt: skip


def test_events_are_split_into_terminal_and_internal():
    rows = summary.events([r("duplications", "B1", 3, 3), r("duplications", "B3", 1, 2, "root"),
                           r("duplications", "B2", 0, 1, "method,root")], BRANCHES)  # fmt: skip
    assert rows == [{"family": "ag5", "event": "duplications", "robust": 4, "terminal": 3,
                     "internal": 1, "branches": 3, "all_agree": 1, "sum_highest": 6, "method": 1,
                     "root": 2, "species_tree": 0, "optimum": 0}]  # fmt: skip


def test_the_queue_is_split_by_whether_the_species_has_copies():
    queue = [{"family": "ag5", "branch": "B3", "dataset_id": "A", "robust_losses": "1",
              "in_step3_queue": "yes"},
             {"family": "ag5", "branch": "B3", "dataset_id": "B", "robust_losses": "0",
              "in_step3_queue": "no"}]  # fmt: skip
    copies = [{"family": "ag5", "branch": "B1", "lowest": "0", "highest": "0"},
              {"family": "ag5", "branch": "B2", "lowest": "2", "highest": "2"}]  # fmt: skip
    assert summary.queue(queue, copies, BRANCHES) == [
        {"family": "ag5", "branches": 1, "rows": 2, "species": 2, "robust_rows": 1,
         "in_step3_queue": 1, "no_copies": 1, "with_copies": 1}]  # fmt: skip


def test_rearrangement_gives_the_share_of_events_removed():
    base = {"family": "ag5", "method": "notung", "species_tree": "concat", "root": "midpoint"}
    rows = summary.rearrangement([{**base, "mode": "raw", "duplications": "80", "losses": "175"},
                                  {**base, "mode": "rearranged", "duplications": "56",
                                   "losses": "50"}])  # fmt: skip
    assert (rows[0]["duplications_removed_pct"], rows[0]["losses_removed_pct"]) == (30.0, 71.4)
