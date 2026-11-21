"""Tests for scripts/s03_homologs/tree_runtime.py."""

import importlib.util

from tests.conftest import ROOT

spec = importlib.util.spec_from_file_location(
    "tree_runtime", ROOT / "scripts/s03_homologs/tree_runtime.py"
)
tree_runtime = importlib.util.module_from_spec(spec)
spec.loader.exec_module(tree_runtime)

LOG = """Alignment has 4 sequences with 10 columns, 8 distinct patterns
BETTER TREE FOUND at iteration 12: -105.5
Iteration 100 / LogL: -110.0 / Time: 0h:1m:0s
NOTE: UFBoot does not converge, continue at least 100 more iterations
BETTER TREE FOUND at iteration 250: -101.25
BETTER TREE FOUND at iteration 420: -100.0
TREE SEARCH COMPLETED AFTER 520 ITERATIONS / Time: 2h:0m:0s
BEST SCORE FOUND : -100.0
Total wall-clock time used: 7200.0 sec (2h:0m:0s)
"""


def test_log_summary_reads_iterations_time_and_late_gain(tmp_path):
    path = tmp_path / "x.log"
    path.write_text(LOG)
    row = tree_runtime.log_summary(path, at=300)
    assert row == {
        "sequences": 4, "columns": 10, "iterations": 520, "wall_hours": 2.0,
        "ufboot_not_converged": 1, "best_loglik_at": -101.25, "best_loglik_final": -100.0,
        "gain_after": 1.25,
    }  # fmt: skip


def test_column_summary_counts_what_a_gap_threshold_keeps(tmp_path):
    path = tmp_path / "x.aln"
    # 10 sequences: column 1 full, column 2 one residue (10%), column 3 empty
    seqs = ["AC-"] + ["A--"] * 9
    path.write_text("".join(f">s{i}\n{s}\n" for i, s in enumerate(seqs)))
    row = tree_runtime.column_summary(path, 0.1)
    assert row["columns"] == 3 and row["kept_columns"] == 2
    assert row["kept_residues"] == 1.0 and row["empty_sequences"] == 0
    assert tree_runtime.column_summary(path, 0.2)["kept_residues"] == round(10 / 11, 3)
