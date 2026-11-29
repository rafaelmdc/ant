"""The checks on a finished s10b run (s10b checks.py), on a fake three-ant run."""

import csv
import importlib.util
import json

import pytest

from tests.conftest import ROOT

_spec = importlib.util.spec_from_file_location(
    "s10b_checks", ROOT / "scripts/s10b_ancestral_states/checks.py"
)
checks = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(checks)

STING = ["functional", "reduced", "lost"]
RUN_FIELDS = ["run", "character", "tree", "tips", "root"]
RUNS = [
    ["sting_main", "sting", "concat", "full", "open"],
    ["sting_root", "sting", "concat", "full", "functional"],
    ["sting_astral", "sting", "astral", "full", "open"],
]


def write(path, fields, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        out = csv.writer(handle, delimiter="\t", lineterminator="\n")
        out.writerow(fields)
        out.writerows(rows)


@pytest.fixture
def run(tmp_path):
    out = tmp_path / "results/s10b_ancestral_states"
    (tmp_path / "config").mkdir()
    (tmp_path / "config/params.toml").write_text("[s10b_ancestral_states]\nstochastic_maps = 2\n")
    write(out / "inputs/runs.tsv", RUN_FIELDS, RUNS)
    write(out / "inputs/tips_sting_full.tsv", ["dataset_id", *STING],
          [["A", 1, 0, 0], ["B", 0, 0, 1], ["C", 1, 0, 0]])  # fmt: skip
    clades = {"concat": ["A,B", "A,B,C"], "astral": ["B,C", "A,B,C"]}
    for name, _, tree, _, root in RUNS:
        d = out / name
        inner = clades[tree]
        write(d / "node_keys.tsv", ["label", "key"],
              [["A", "A"], ["B", "B"], ["C", "C"], ["n4", inner[1]], ["n5", inner[0]]])  # fmt: skip
        write(d / "marginal.tsv", ["key", *STING], [[k, 0.9, 0.05, 0.05] for k in inner])
        rootshare = [1, 0, 0] if root == "functional" else [0.5, 0.5, 0]
        write(
            d / "map_share.tsv", ["key", *STING], [[inner[0], 0.5, 0, 0.5], [inner[1], *rootshare]]
        )
        write(d / "fits.tsv", ["model", "k", "lnL", "AIC", "selected", "warning"],
              [["ER", 1, -3, 8, "no", ""], ["ordered", 1, -2, 6, "yes", ""]])  # fmt: skip
        edges = [[m, k, "functional>reduced>lost" if k == "B" else "functional"]
                 for m in (1, 2) for k in ["A", "B", "C", inner[0]]]  # fmt: skip
        write(d / "edges.tsv", ["map", "key", "path"], edges)
    agreement = ["check", "kind", "item", "main", "in_check", "agrees", "note"]
    node = ["node", "A,B", "strongly supported functional (0.9)", ""]
    rows = [["sting_root", *node, "yes", ""], ["sting_astral", *node, "not in this tree", ""]]
    write(out / "agreement.tsv", agreement, rows)
    record = tmp_path / "logs/s10b_ancestral_states/20261126T000000Z"
    record.mkdir(parents=True)
    (record / "provenance.json").write_text(json.dumps({"status": "success"}))
    return tmp_path, record


def rows_of(result):
    return {r["check"]: r for r in result}


def test_checks_pass_on_good_run(run):
    root, record = run
    result = checks.run_checks(root, record)
    assert [r["check"] for r in result if r["pass"] == "no"] == []
    by = rows_of(result)
    assert by["sting_main: tips"]["observed"] == "3"
    assert by["ASTRAL against concatenated: Robinson–Foulds"]["observed"] == "2"
    assert by["ASTRAL against concatenated: Robinson–Foulds"]["pass"] == "info"


def test_checks_fail_on_two_selected_models(run):
    root, record = run
    fits = root / "results/s10b_ancestral_states/sting_main/fits.tsv"
    fits.write_text(fits.read_text().replace("\tno\t", "\tyes\t"))
    assert (
        rows_of(checks.run_checks(root, record))["sting_main: one selected model"]["pass"] == "no"
    )


def test_checks_fail_on_direct_jump_under_ordered(run):
    root, record = run
    edges = root / "results/s10b_ancestral_states/sting_main/edges.tsv"
    edges.write_text(edges.read_text().replace("functional>reduced>lost", "functional>lost"))
    by = rows_of(checks.run_checks(root, record))
    assert by["sting_main: no direct functional–lost change (ordered)"]["pass"] == "no"


def test_checks_fail_on_wrong_map_count_and_free_root(run):
    root, record = run
    (root / "config/params.toml").write_text("[s10b_ancestral_states]\nstochastic_maps = 3\n")
    share = root / "results/s10b_ancestral_states/sting_root/map_share.tsv"
    share.write_text(share.read_text().replace("A,B,C\t1\t0\t0", "A,B,C\t0.9\t0.1\t0"))
    by = rows_of(checks.run_checks(root, record))
    assert by["sting_main: maps"]["pass"] == "no"
    assert by["sting_root: root fixed functional"]["pass"] == "no"


def test_main_exits_1_on_failure(run, tmp_path):
    root, record = run
    (record / "provenance.json").write_text(json.dumps({"status": "failed"}))
    out = tmp_path / "checks.tsv"
    assert checks.main(["--root", str(root), "--run", str(record), "--out", str(out)]) == 1
    assert out.read_text().startswith("check\texpected\tobserved\tpass\n")
