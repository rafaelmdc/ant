#!/usr/bin/env python3
"""Event counts of one s10b_ancestral_states run, from its stochastic maps (PDR, Step 10b rules).

    counts.py --run-dir OUT/<run> --uncertain uncertain_<character>_<tips>.txt --states s1,s2,...

Reads OUT/<run>/edges.tsv (map, key, path) and writes OUT/<run>/counts.tsv (count, median, low,
high, and maps_with_any, the number of maps with at least one): each kind of change, and for the
sting the losses (any change into `lost`), reductions (`functional` to `reduced`) and stepping
stones (a reduction followed by a loss on the same branch). Changes on the branch to a tip
without one known state are counted only as `excluded`: the map's state at that tip is the
model's guess. Standard library only.
"""

import argparse
import csv
import statistics
import sys
from collections import defaultdict
from pathlib import Path

FIELDS = ["count", "median", "low", "high", "maps_with_any"]


def changes(path: str) -> list[tuple[str, str]]:
    """The consecutive state pairs along one edge, `a>b>c` -> [(a, b), (b, c)]."""
    steps = path.split(">")
    return list(zip(steps, steps[1:], strict=False))


def count_map(edges: list[dict], uncertain: set[str], states: list[str]) -> dict[str, int]:
    """One map's counts: every kind of change, the sting totals, and the excluded changes."""
    out = {f"{a}>{b}": 0 for a in states for b in states if a != b}
    sting = "lost" in states
    if sting:
        out |= {"losses": 0, "reductions": 0, "stepping_stones": 0}
    out["excluded"] = 0
    for e in edges:
        pairs = changes(e["path"])
        if "," not in e["key"] and e["key"] in uncertain:
            out["excluded"] += len(pairs)
            continue
        reduced_before = 0
        for a, b in pairs:
            out[f"{a}>{b}"] += 1
            if not sting:
                continue
            if b == "lost":
                out["losses"] += 1
                if reduced_before:
                    out["stepping_stones"] += 1
                    reduced_before -= 1
            elif (a, b) == ("functional", "reduced"):
                out["reductions"] += 1
                reduced_before += 1
    return out


def per_map(edges: list[dict], uncertain: set[str], states: list[str]) -> list[dict[str, int]]:
    """count_map for each map of edges.tsv, in map order."""
    by_map = defaultdict(list)
    for e in edges:
        by_map[int(e["map"])].append(e)
    return [count_map(by_map[m], uncertain, states) for m in sorted(by_map)]


def summarise(maps: list[dict[str, int]]) -> list[dict]:
    """Median, 95% interval (2.5% and 97.5% quantiles, inclusive) and maps with any, per count."""
    rows = []
    for name in maps[0]:
        values = [m[name] for m in maps]
        if len(set(values)) == 1:
            low = high = values[0]
        else:
            cuts = statistics.quantiles(values, n=40, method="inclusive")
            low, high = cuts[0], cuts[-1]
        rows.append({"count": name, "median": statistics.median(values), "low": low, "high": high,
                     "maps_with_any": sum(v > 0 for v in values)})  # fmt: skip
    return rows


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--run-dir", type=Path, required=True)
    parser.add_argument("--uncertain", type=Path, required=True)
    parser.add_argument("--states", required=True, help="the character's states, comma-separated")
    args = parser.parse_args(argv)
    with (args.run_dir / "edges.tsv").open(newline="") as handle:
        edges = list(csv.DictReader(handle, delimiter="\t"))
    uncertain = set(args.uncertain.read_text().split())
    rows = summarise(per_map(edges, uncertain, args.states.split(",")))
    with (args.run_dir / "counts.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows({k: f"{v:g}" if k != "count" else v for k, v in r.items()} for r in rows)
    return 0


if __name__ == "__main__":
    sys.exit(main())
