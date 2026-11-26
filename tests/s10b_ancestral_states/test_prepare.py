"""Tests for the inputs of s10b_ancestral_states (prepare.py): rescaled tips and the run table."""

import csv
import importlib.util
import subprocess
import sys

import pytest

from tests.conftest import ROOT

STEP = ROOT / "scripts/s10b_ancestral_states"
_spec = importlib.util.spec_from_file_location("prepare", STEP / "prepare.py")
prepare = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(prepare)

STING = ["functional", "reduced", "lost"]
S10 = ROOT / "results/s10_trait_evolution"


def row(dataset_id, *values):
    return {"dataset_id": dataset_id, **{s: str(v) for s, v in zip(STING, values, strict=True)}}


def test_rescale_two_state_and_unknown():
    rows = [row("A", 0, 0.5, 0.5), row("B", 0.3333, 0.3333, 0.3333), row("C", 1, 0, 0)]
    out = prepare.rescale(rows, STING)
    assert [[r[s] for s in STING] for r in out] == [
        ["0", "1", "1"],
        ["1", "1", "1"],
        ["1", "0", "0"],
    ]
    assert [r["dataset_id"] for r in out] == ["A", "B", "C"]


def test_rescale_rejects_empty_row():
    with pytest.raises(ValueError, match="A"):
        prepare.rescale([row("A", 0, 0, 0)], STING)


def test_uncertain_tips():
    rows = [row("A", 0, 0.5, 0.5), row("B", 0.3333, 0.3333, 0.3333), row("C", 1, 0, 0)]
    assert prepare.uncertain_tips(rows, STING) == {"A", "B"}


def test_runs_table():
    runs = {r["run"]: r for r in prepare.RUNS}
    assert list(runs) == ["sting_main", "sting_root", "sting_species", "sting_astral",
                          "chem_main", "chem_species", "chem_astral"]  # fmt: skip
    assert [r for r, v in runs.items() if v["root"] == "functional"] == ["sting_root"]
    assert {v["character"] for v in runs.values()} == {"sting", "chemistry"}
    assert runs["sting_species"]["tips"] == "species" and runs["sting_astral"]["tree"] == "astral"
    assert all(set(v) == {"run", "character", "tree", "tips", "root"} for v in runs.values())


@pytest.mark.skipif(not (S10 / "sting_matrix.tsv").exists(), reason="needs make s10")
def test_cli_on_real_matrices(tmp_path):
    out = tmp_path / "prepared"
    result = subprocess.run(
        [sys.executable, str(STEP / "prepare.py"), "--s10", str(S10),
         "--taxa", str(ROOT / "config/taxa_selection.tsv"), "--out", str(out)],
        capture_output=True, text=True,
    )  # fmt: skip
    assert result.returncode == 0, result.stderr

    def lines(name):
        return (out / name).read_text().split()

    assert len(lines("uncertain_sting_full.txt")) == 10
    assert len(lines("uncertain_sting_species.txt")) == 33
    assert len(lines("uncertain_chemistry_full.txt")) == 31
    assert len(lines("uncertain_chemistry_species.txt")) == 39
    assert len(lines("outgroups.txt")) == 4
    with (out / "tips_sting_full.tsv").open() as handle:
        tips = list(csv.DictReader(handle, delimiter="\t"))
    assert len(tips) == 56 and {max(float(r[s]) for s in STING) for r in tips} == {1.0}
    with (out / "runs.tsv").open() as handle:
        assert len(list(csv.DictReader(handle, delimiter="\t"))) == 7
