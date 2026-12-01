#!/usr/bin/env python3
"""Node tiers, Step 8 branch labels and the agreement table of s10b_ancestral_states.

    nodes.py --runs runs.tsv --asr OUT --branches results/s08_reconciliation/branches.tsv
        [--strong 0.95 --likely 0.70]

For each run, reads OUT/<run>/marginal.tsv and map_share.tsv and writes OUT/<run>/nodes.tsv: each
inner node's top state, its exact marginal probability and tier (strongly supported, most likely,
equivocal), every state's probability and share of maps, and its Step 8 branch where the same ants
descend.
Writes OUT/fits.tsv and OUT/counts.tsv (every run stacked) and OUT/agreement.tsv: each check
against its main run, by the rules of the PDR (Step 10b rules). Standard library only.
"""

import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from prepare import STATES  # noqa: E402

# agreement.tsv: the check run, then each row of agreement() with its check text as `in_check`.
AGREEMENT = ["check", "kind", "item", "main", "in_check", "agrees", "note"]


def tier(p: float, strong: float = 0.95, likely: float = 0.70) -> str:
    """strongly supported at p >= strong, most likely at likely <= p < strong, else equivocal."""
    if p >= strong:
        return "strongly supported"
    return "most likely" if p >= likely else "equivocal"


def _members(key: str) -> str:
    return ",".join(sorted(key.split(",")))


def node_table(
    marginal: list[dict],
    share: list[dict],
    branches: list[dict],
    states: list[str],
    strong: float = 0.95,
    likely: float = 0.70,
) -> list[dict]:
    """One row per inner node: top state, p and tier from the marginals, with each share of maps."""
    by_members = {_members(b["members"]): b for b in branches}
    shares = {_members(r["key"]): r for r in share}
    rows = []
    for r in marginal:
        key = _members(r["key"])
        p = {s: float(r[s]) for s in states}
        top = max(states, key=lambda s: p[s])
        branch = by_members.get(key, {})
        row = {
            "key": key,
            "branch": branch.get("branch", ""),
            "label": branch.get("label", ""),
            "top_state": top,
            "probability": f"{p[top]:g}",
            "tier": tier(p[top], strong, likely),
        }
        row |= {f"probability_{s}": f"{p[s]:g}" for s in states}
        row |= {f"share_{s}": f"{float(shares[key][s]):g}" for s in states}
        rows.append(row)
    return rows


def _node_text(n: dict) -> str:
    return f"{n['tier']} {n['top_state']} ({n['probability']})"


def _count_text(c: dict) -> str:
    return f"{c['median']} ({c['low']}–{c['high']})"


def agreement(
    main_nodes: list[dict],
    check_nodes: list[dict],
    main_counts: list[dict],
    check_counts: list[dict],
) -> list[dict]:
    """Each main-run node and count against one check (PDR, Step 10b rules)."""
    rows = []
    checked = {n["key"]: n for n in check_nodes}
    for n in main_nodes:
        other = checked.get(n["key"])
        row = {"kind": "node", "item": n["key"], "main": _node_text(n), "check": "", "note": ""}
        if n["tier"] == "equivocal":
            row["agrees"] = "not tested"
        elif other is None:
            row["agrees"] = "not in this tree"
        else:
            same = other["top_state"] == n["top_state"] and other["tier"] != "equivocal"
            row["agrees"] = "yes" if same else "no"
            if other["tier"] != n["tier"]:
                row["note"] = f"{n['tier']}→{other['tier']}"
        if other is not None:
            row["check"] = _node_text(other)
        rows.append(row)
    counted = {c["count"]: c for c in check_counts}
    for c in main_counts:
        other = counted[c["count"]]
        inside = float(other["low"]) <= float(c["median"]) <= float(other["high"])
        # Excluded changes depend on which tips are uncertain, which differs between runs.
        verdict = "not tested" if c["count"] == "excluded" else ("yes" if inside else "no")
        rows.append(
            {
                "kind": "count",
                "item": c["count"],
                "main": _count_text(c),
                "check": _count_text(other),
                "agrees": verdict,
                "note": "",
            }
        )
    return rows


def main_run(check: str) -> str:
    """The main run a check is compared with: sting_* -> sting_main, chem_* -> chem_main."""
    return check.split("_")[0] + "_main"


def _read(path: Path) -> list[dict]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _write(path: Path, rows: list[dict], fields: list[str] | None = None) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fields or list(rows[0]), delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--runs", type=Path, required=True)
    parser.add_argument("--asr", type=Path, required=True, help="the folder asr.R wrote")
    parser.add_argument("--branches", type=Path, required=True)
    parser.add_argument("--strong", type=float, default=0.95)
    parser.add_argument("--likely", type=float, default=0.70)
    args = parser.parse_args(argv)
    runs = _read(args.runs)
    branches = _read(args.branches)
    tables, fits, counts = {}, [], []
    for run in runs:
        d = args.asr / run["run"]
        tables[run["run"]] = node_table(
            _read(d / "marginal.tsv"), _read(d / "map_share.tsv"), branches,
            STATES[run["character"]], args.strong, args.likely,
        )  # fmt: skip
        _write(d / "nodes.tsv", tables[run["run"]])
        fits += [{"run": run["run"]} | r for r in _read(d / "fits.tsv")]
        counts += [{"run": run["run"]} | r for r in _read(d / "counts.tsv")]
    _write(args.asr / "fits.tsv", fits)
    _write(args.asr / "counts.tsv", counts)
    rows = []
    for run in runs:
        name = run["run"]
        main = main_run(name)
        if name == main:
            continue
        main_counts = [c for c in counts if c["run"] == main]
        check_counts = [c for c in counts if c["run"] == name]
        for r in agreement(tables[main], tables[name], main_counts, check_counts):
            rows.append({"check": name, "in_check": r.pop("check")} | r)
    _write(args.asr / "agreement.tsv", rows, AGREEMENT)
    return 0


if __name__ == "__main__":
    sys.exit(main())
