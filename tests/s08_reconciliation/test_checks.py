"""The checks on a finished s08 run (s08 checks.py)."""

import csv
import importlib.util
import json

import pytest

from tests.conftest import ROOT

_spec = importlib.util.spec_from_file_location(
    "s08_checks", ROOT / "scripts/s08_reconciliation/checks.py"
)
checks = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(checks)

SP = "((A,B),C);"
COPIES = ["A__g__1", "A__g__2", "B__g__1"]  # C has none
GENE = "((A__g__1:1,A__g__2:1)99/99:1,B__g__1:1);\n"


def write(path, fields, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        out = csv.writer(handle, delimiter="\t", lineterminator="\n")
        out.writerow(fields)
        out.writerows(rows)


@pytest.fixture
def run(tmp_path):
    out = tmp_path / "results/s08_reconciliation"
    s06, s07 = tmp_path / "results/s06_codon_signal", tmp_path / "results/s07_species_tree"
    (s06 / "ag5").mkdir(parents=True)
    (s06 / "ag5/ml_nt.treefile").write_text(GENE)
    (s07 / "rooted").mkdir(parents=True)
    for t in ("concat", "astral"):
        (s07 / f"rooted/{t}.tre").write_text(SP)
    # B001..B003 = A, B, C; B004 = AB; B005 = ABC
    write(out / "branches.tsv", ["branch", "label", "trees", "n_taxa", "members"],
          [["B001", "A", "concat,astral", 1, "A"], ["B002", "B", "concat,astral", 1, "B"],
           ["B003", "C", "concat,astral", 1, "C"], ["B004", "x", "concat,astral", 2, "A,B"],
           ["B005", "y", "concat,astral", 3, "A,B,C"]])  # fmt: skip
    events = []
    for method, mode, root in (("notung", "rearranged", "midpoint"), ("notung", "raw", "midpoint"),
                               ("generax", "joint", "own")):  # fmt: skip
        for t in ("concat", "astral"):
            for b, d, loss, c in (("B001", 1, 0, 2), ("B002", 0, 0, 1), ("B003", 0, 1, 0),
                                  ("B004", 0, 0, 1), ("B005", 0, 0, 1)):  # fmt: skip
                events.append(["ag5", method, mode, t, root, 0, b, d, loss, c])
    write(out / "events.tsv", ["family", "method", "mode", "species_tree", "root", "optimum",
                               "branch", "duplications", "losses", "copies"], events)  # fmt: skip
    write(out / "robust.tsv", ["family", "event", "branch", "robust", "max", "depends_on"],
          [["ag5", "losses", "B003", 1, 1, ""],
           ["ag5", "duplications", "B001", 1, 1, ""]])  # fmt: skip
    write(out / "losses_to_verify.tsv",
          ["family", "branch", "dataset_id", "species", "robust_losses", "max_losses",
           "depends_on", "in_step3_queue"],
          [["ag5", "B003", "C", "C", 1, 1, "", "no"]])  # fmt: skip
    write(out / "ag5/roots.tsv", ["family", "root", "tree", "reason", "p_au"],
          [["ag5", "midpoint", "ml", "r", ""]])  # fmt: skip
    for name in ("notung_rearranged_concat_midpoint", "generax_concat"):
        (out / f"ag5/{name}.nwk").write_text(GENE)
    (out / "ag5/rooted_midpoint.nwk").write_text(GENE)
    prov = tmp_path / "run"
    prov.mkdir()
    (prov / "provenance.json").write_text(json.dumps({"status": "success", "git_dirty": False}))
    return tmp_path


def results(root):
    return {r["check"]: r["pass"] for r in checks.run_checks(root, root / "run")}


def test_a_consistent_run_passes(run):
    found = results(run)
    assert found and "no" not in found.values()


def test_a_tip_whose_copies_differ_from_its_genes_fails(run):
    path = run / "results/s08_reconciliation/events.tsv"
    row = "generax\tjoint\tconcat\town\t0\tB003\t"
    path.write_text(path.read_text().replace(row + "0\t1\t0", row + "0\t0\t1"))
    assert "no" in results(run).values()


def test_a_missing_branch_fails(run):
    path = run / "results/s08_reconciliation/events.tsv"
    lines = [x for x in path.read_text().splitlines() if "generax\tjoint\tastral" not in x
             or "B004" not in x]  # fmt: skip
    path.write_text("\n".join(lines) + "\n")
    assert "no" in results(run).values()


def test_a_loss_that_is_not_queued_fails(run):
    path = run / "results/s08_reconciliation/losses_to_verify.tsv"
    path.write_text(path.read_text().splitlines()[0] + "\n")
    assert "no" in results(run).values()


def test_a_tree_without_all_copies_fails(run):
    (run / "results/s08_reconciliation/ag5/generax_concat.nwk").write_text(
        "(A__g__1:1,B__g__1:1);\n"
    )
    assert "no" in results(run).values()


def test_a_safe_name_in_a_result_fails(run):
    (run / "results/s08_reconciliation/ag5/generax_concat.nwk").write_text("(g001_S01,g002_S01);")
    assert "no" in results(run).values()
