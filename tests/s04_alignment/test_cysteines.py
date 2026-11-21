"""Tests for scripts/s04_alignment/cysteines.py (conserved cysteine columns) and summary.py."""

import importlib.util
import sys

from tests.conftest import ROOT

sys.path.insert(0, str(ROOT / "scripts/s04_alignment"))


def _load(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / f"scripts/s04_alignment/{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


cysteines = _load("cysteines")
summary = _load("summary")

# Column 1: C in every residue (one gap) -> conserved. Column 2: C,C,S,C -> 75% -> not at 0.9.
# Column 3: C,C,C,A -> 75%; d lacks it.
ALN = {"a": "CCC", "b": "CCC", "c": "-SC", "d": "CCA"}


def test_conserved_columns_count_residues_not_sequences():
    assert cysteines.conserved_columns(ALN, 0.9) == [1]
    assert cysteines.conserved_columns(ALN, 0.75) == [1, 2, 3]


def test_sequence_rows_list_the_missing_columns():
    rows = {r["name"]: r for r in cysteines.sequence_rows(ALN, [1, 3])}
    assert rows["a"] == {"name": "a", "conserved_columns": 2, "cysteines": 2, "missing": ""}
    assert rows["c"]["missing"] == "1" and rows["d"]["missing"] == "3"


def test_summary_counts_empty_sequences_and_gaps():
    row = summary.describe({"a": "MK-", "b": "---"})
    assert row == {"sequences": 2, "columns": 3, "empty_sequences": 1, "gap_fraction": 0.6667}


def test_a_column_most_sequences_skip_is_not_conserved():
    # Column 2 has residues in only one of four sequences: all C, but not a conserved cysteine.
    aln = {"a": "CC", "b": "C-", "c": "C-", "d": "C-"}
    assert cysteines.conserved_columns(aln, 0.9, min_occupancy=0.5) == [1]
