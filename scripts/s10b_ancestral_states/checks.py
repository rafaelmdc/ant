#!/usr/bin/env python3
"""Checks on a finished s10b_ancestral_states run, from its outputs (design system §1).

    checks.py --root . --run logs/s10b_ancestral_states/<run_id> \\
        --out docs/reports/s10b_ancestral_states/checks/run_checks.tsv

One row per check: check, expected, observed, pass ("info" rows only report). Exits 1 if any check
fails. Per run: every ant is a tip and every inner node has states; the marginal probabilities of
each node sum to 1; there are as many maps as `stochastic_maps`; exactly one model is selected;
under the ordered model no map jumps between functional and lost; with the root fixed, every map
starts functional. The ASTRAL tree has the same ants as the concatenated tree. Standard library
only.
"""

import argparse
import csv
import json
import sys
import tomllib
from pathlib import Path

FIELDS = ["check", "expected", "observed", "pass"]
STEP = "s10b_ancestral_states"


def _row(check: str, expected, observed, ok: bool | None) -> dict:
    verdict = "info" if ok is None else ("yes" if ok else "no")
    return {"check": check, "expected": str(expected), "observed": str(observed), "pass": verdict}


def _tsv(path: Path) -> list[dict]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _run_rows(d: Path, run: dict, ants: set[str], maps: int) -> list[dict]:
    name = run["run"]
    keys = [r["key"] for r in _tsv(d / "node_keys.tsv")]
    tips = {k for k in keys if "," not in k}
    inner = [k for k in keys if "," in k]
    rows = [
        _row(f"{name}: tips", len(ants), len(tips), tips == ants),
        _row(f"{name}: inner nodes", len(ants) - 1, len(inner), len(inner) == len(ants) - 1),
    ]
    marginal = _tsv(d / "marginal.tsv")
    states = [c for c in marginal[0] if c != "key"]
    worst = max(abs(sum(float(r[s]) for s in states) - 1) for r in marginal)
    rows.append(_row(f"{name}: marginals sum to 1", "< 1e-6", f"{worst:.1e}", worst < 1e-6))
    same = {r["key"] for r in marginal} == set(inner)
    rows.append(_row(f"{name}: marginals for every inner node", len(inner), len(marginal), same))
    edges = _tsv(d / "edges.tsv")
    n_maps = len({r["map"] for r in edges})
    rows.append(_row(f"{name}: maps", maps, n_maps, n_maps == maps))
    fits = _tsv(d / "fits.tsv")
    selected = [r["model"] for r in fits if r["selected"] == "yes"]
    rows.append(_row(f"{name}: one selected model", 1, ",".join(selected), len(selected) == 1))
    warned = [f"{r['model']}: {r['warning']}" for r in fits if r["warning"]]
    rows.append(_row(f"{name}: fit warnings", "reported", "; ".join(warned) or "none", None))
    if selected == ["ordered"]:
        direct = sum(
            1 for r in edges if "functional>lost" in r["path"] or "lost>functional" in r["path"]
        )
        rows.append(
            _row(f"{name}: no direct functional–lost change (ordered)", 0, direct, direct == 0)
        )
    if run["root"] == "functional":
        root_key = ",".join(sorted(ants))
        [root] = [r for r in _tsv(d / "map_share.tsv") if r["key"] == root_key]
        share = float(root["functional"])
        rows.append(_row(f"{name}: root fixed functional", 1, f"{share:g}", share == 1))
    return rows


def run_checks(root: Path, run: Path) -> list[dict]:
    out = root / "results" / STEP
    params = tomllib.loads((root / "config/params.toml").read_text())[STEP]
    record = json.loads((run / "provenance.json").read_text())
    rows = [_row("run status", "success", record.get("status"), record.get("status") == "success")]
    runs = _tsv(out / "inputs/runs.tsv")
    clades = {}
    for r in runs:
        tips = _tsv(out / f"inputs/tips_{r['character']}_{r['tips']}.tsv")
        ants = {t["dataset_id"] for t in tips}
        d = out / r["run"]
        rows += _run_rows(d, r, ants, int(params["stochastic_maps"]))
        clades.setdefault(r["tree"], {k["key"] for k in _tsv(d / "node_keys.tsv")})
    if {"concat", "astral"} <= set(clades):
        concat, astral = clades["concat"], clades["astral"]
        tips_c = {k for k in concat if "," not in k}
        tips_a = {k for k in astral if "," not in k}
        rows.append(_row("ASTRAL against concatenated: same ants", len(tips_c), len(tips_a),
                         tips_a == tips_c))  # fmt: skip
        rf = len(concat ^ astral)
        rows.append(_row("ASTRAL against concatenated: Robinson–Foulds", "Step 7: 8", rf, None))
    agreement = _tsv(out / "agreement.tsv")
    checks_done = sorted({r["check"] for r in agreement})
    expected = sorted(r["run"] for r in runs if not r["run"].endswith("_main"))
    rows.append(_row("agreement: every check compared", ",".join(expected), ",".join(checks_done),
                     checks_done == expected))  # fmt: skip
    return rows


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    for flag in ("root", "run", "out"):
        parser.add_argument(f"--{flag}", type=Path, required=True)
    a = parser.parse_args(argv)
    rows = run_checks(a.root, a.run)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    with a.out.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    failed = [r for r in rows if r["pass"] == "no"]
    for r in rows:
        print("\t".join(str(r[f]) for f in FIELDS))
    print(f"{len(rows) - len(failed)} of {len(rows)} rows pass or report; {len(failed)} failed")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
