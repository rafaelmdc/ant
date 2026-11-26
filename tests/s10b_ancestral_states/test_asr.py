"""Tests for the R side of s10b_ancestral_states (asr.R) on a toy tree; needs the ant-r env."""

import csv
import shutil
import subprocess
from pathlib import Path

import pytest

from tests.conftest import ROOT, has_env

pytestmark = pytest.mark.skipif(not has_env("ant-r"), reason="needs the ant-r environment")

STEP = ROOT / "scripts/s10b_ancestral_states"
FIX = Path(__file__).parent / "fixtures"
STING = ["functional", "reduced", "lost"]
ANTS = [f"A{i}" for i in range(1, 9)]
FIELDS = ["run", "character", "tree", "tips", "root"]


def tsv(path: Path) -> list[dict]:
    lines = [line for line in path.read_text().splitlines() if not line.startswith("#")]
    return list(csv.DictReader(lines, delimiter="\t"))


def run_asr(tmp_path: Path, runs: list[tuple], *extra: str, nsim: int = 20) -> Path:
    prepared = tmp_path / "prepared"
    prepared.mkdir()
    shutil.copy(FIX / "toy_tips.tsv", prepared / "tips_sting_full.tsv")
    (prepared / "outgroups.txt").write_text("O1\nO2\n")
    with (prepared / "runs.tsv").open("w") as handle:
        handle.write("\t".join(FIELDS) + "\n")
        handle.writelines("\t".join(r) + "\n" for r in runs)
    out = tmp_path / "out"
    args = [
        "--runs", prepared / "runs.tsv", "--prepared", prepared, "--concat", FIX / "toy.tre",
        "--astral", FIX / "toy.tre", "--nsim", nsim, "--seed", 7, "--tie", 2, "--out", out, *extra,
    ]  # fmt: skip
    command = 'source scripts/lib/common.sh && in_env ant-r Rscript "$@"'
    result = subprocess.run(
        ["bash", "-c", command, "asr", str(STEP / "asr.R"), *map(str, args)],
        cwd=ROOT, capture_output=True, text=True,
    )  # fmt: skip
    assert result.returncode == 0, result.stdout + result.stderr
    return out


MAIN = ("sting_main", "sting", "concat", "full", "open")
ROOTED = ("sting_root", "sting", "concat", "full", "functional")


@pytest.fixture(scope="module")
def main_run(tmp_path_factory):
    return run_asr(tmp_path_factory.mktemp("asr"), [MAIN, ROOTED]) / "sting_main"


def test_outputs_exist_and_tips_pruned(main_run):
    for name in ["fits.tsv", "marginal.tsv", "map_share.tsv", "edges.tsv", "parsimony.tsv",
                 "tree.nwk", "node_keys.tsv"]:  # fmt: skip
        assert (main_run / name).is_file(), name
    keys = tsv(main_run / "node_keys.tsv")
    tips = {r["key"] for r in keys if "," not in r["key"]}
    assert tips == set(ANTS)
    assert len(keys) == 15  # 8 tips + 7 inner nodes
    assert max(keys, key=lambda r: len(r["key"]))["key"] == ",".join(sorted(ANTS))


def test_marginals_sum_to_one(main_run):
    for name in ["marginal.tsv", "map_share.tsv"]:
        rows = tsv(main_run / name)
        assert len(rows) == 7
        for r in rows:
            assert abs(sum(float(r[s]) for s in STING) - 1) < 1e-6


def test_edges_cover_every_map_and_edge(main_run):
    edges = tsv(main_run / "edges.tsv")
    assert len(edges) == 20 * 14
    assert {r["map"] for r in edges} == {str(i) for i in range(1, 21)}
    assert all(set(r["path"].split(">")) <= set(STING) for r in edges)


def test_select_ignores_nothing_and_flags_bad_fit(main_run):
    fits = tsv(main_run / "fits.tsv")
    assert [r["model"] for r in fits] == ["ER", "ARD", "ordered"]
    assert [int(r["k"]) for r in fits] == [1, 6, 1]
    assert "warning" in fits[0]
    assert sum(r["selected"] == "yes" for r in fits) == 1
    low = min(float(r["AIC"]) for r in fits)
    close = [r for r in fits if float(r["AIC"]) - low <= 2]
    fewest = min(int(r["k"]) for r in close)
    expected = min((r for r in close if int(r["k"]) == fewest), key=lambda r: float(r["AIC"]))
    assert [r["model"] for r in fits if r["selected"] == "yes"] == [expected["model"]]


def test_ordered_model_has_no_direct_jump(tmp_path):
    out = run_asr(tmp_path, [MAIN], "--force", "ordered") / "sting_main"
    fits = tsv(out / "fits.tsv")
    assert [r["model"] for r in fits if r["selected"] == "yes"] == ["ordered"]
    for r in tsv(out / "edges.tsv"):
        steps = r["path"].split(">")
        pairs = set(zip(steps, steps[1:], strict=False))
        assert ("functional", "lost") not in pairs and ("lost", "functional") not in pairs


def test_root_fixed_functional(main_run):
    rooted = main_run.parent / "sting_root"
    root_key = ",".join(sorted(ANTS))
    [root] = [r for r in tsv(rooted / "map_share.tsv") if r["key"] == root_key]
    assert float(root["functional"]) == 1
    [marginal] = [r for r in tsv(rooted / "marginal.tsv") if r["key"] == root_key]
    assert float(marginal["functional"]) == pytest.approx(1)


def test_parsimony_steps(main_run):
    text = (main_run / "parsimony.tsv").read_text().splitlines()
    # Lost in A1, A2 (and possibly A3) inside an otherwise functional tree: one
    # functional -> lost path costs 2 under the ordered cost; A4 reduced adds nothing
    # if the A1-A4 ancestor is reduced (functional -> reduced 1, reduced -> lost 1).
    assert text[0] == "# steps=2"
    rows = tsv(main_run / "parsimony.tsv")
    assert len(rows) == 7
    assert all(set(r["states"].split("|")) <= set(STING) for r in rows)


def test_fits_record_the_rates(main_run):
    fits = {r["model"]: r for r in tsv(main_run / "fits.tsv")}
    er = dict(pair.split("=") for pair in fits["ER"]["rates"].split(";"))
    assert len(er) == 6 and len({er[k] for k in er}) == 1  # one shared rate on all six changes
    ordered = dict(pair.split("=") for pair in fits["ordered"]["rates"].split(";"))
    assert set(ordered) == {"functional>reduced", "reduced>functional", "reduced>lost",
                            "lost>reduced"}  # fmt: skip
    assert all(float(v) >= 0 for v in er.values())
