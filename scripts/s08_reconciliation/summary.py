#!/usr/bin/env python3
"""Summary tables for the Step 8 report, from the last run's tables (no new analysis).

    summary.py --root . --out docs/reports/s08_reconciliation/tables

Writes event_summary.tsv (robust events on terminal and internal branches, branches where all
analyses agree, and how many branches depend on what), queue_summary.tsv (the losses sent to the
genome check) and rearrangement.tsv (events removed when weak branches may move). Standard
library only.
"""

import argparse
import csv
import sys
from collections import defaultdict
from pathlib import Path

LABELS = ("method", "root", "species_tree", "optimum")


def events(robust: list[dict], branches: list[dict]) -> list[dict]:
    tips = {b["branch"] for b in branches if b["n_taxa"] == "1"}
    found = defaultdict(list)
    for r in robust:
        found[(r["family"], r["event"])].append(r)
    out = []
    for (family, event), rows in sorted(found.items()):
        total = sum(int(r["robust"]) for r in rows)
        terminal = sum(int(r["robust"]) for r in rows if r["branch"] in tips)
        labels = [r["depends_on"].split(",") for r in rows]
        out.append({"family": family, "event": event, "robust": total, "terminal": terminal,
                    "internal": total - terminal, "branches": len(rows),
                    "all_agree": sum(r["robust"] == r["max"] for r in rows),
                    "sum_highest": sum(int(r["max"]) for r in rows),
                    **{x: sum(x in y for y in labels) for x in LABELS}})  # fmt: skip
    return out


def queue(rows: list[dict], copy_numbers: list[dict], branches: list[dict]) -> list[dict]:
    """Each family's losses to verify; a species' copies are those at its terminal branch."""
    tip = {b["members"]: b["branch"] for b in branches if b["n_taxa"] == "1"}
    copies = {(c["family"], c["branch"]): int(c["highest"]) for c in copy_numbers}
    out = []
    for family in sorted({r["family"] for r in rows}):
        mine = [r for r in rows if r["family"] == family]
        held = sum(copies[(family, tip[r["dataset_id"]])] > 0 for r in mine)
        out.append({"family": family, "branches": len({r["branch"] for r in mine}),
                    "rows": len(mine), "species": len({r["dataset_id"] for r in mine}),
                    "robust_rows": sum(r["robust_losses"] != "0" for r in mine),
                    "in_step3_queue": sum(r["in_step3_queue"] == "yes" for r in mine),
                    "no_copies": len(mine) - held, "with_copies": held})  # fmt: skip
    return out


def rearrangement(totals: list[dict]) -> list[dict]:
    found = defaultdict(dict)
    for t in totals:
        if t["method"] == "notung":
            found[(t["family"], t["root"], t["species_tree"])][t["mode"]] = t
    out = []
    for (family, root, tree), by_mode in sorted(found.items()):
        row = {"family": family, "root": root, "species_tree": tree}
        for event in ("duplications", "losses"):
            raw, moved = int(by_mode["raw"][event]), int(by_mode["rearranged"][event])
            row |= {f"{event}_raw": raw, f"{event}_rearranged": moved,
                    f"{event}_removed_pct": round(100 * (raw - moved) / raw, 1)}  # fmt: skip
        out.append(row)
    return out


def _tsv(path: Path) -> list[dict]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    for flag in ("root", "out"):
        parser.add_argument(f"--{flag}", type=Path, required=True)
    a = parser.parse_args(argv)
    results = a.root / "results/s08_reconciliation"
    t = {n: _tsv(results / f"{n}.tsv")
         for n in ("robust", "branches", "losses_to_verify", "copy_numbers", "totals")}  # fmt: skip
    tables = {"event_summary": events(t["robust"], t["branches"]),
              "queue_summary": queue(t["losses_to_verify"], t["copy_numbers"], t["branches"]),
              "rearrangement": rearrangement(t["totals"])}  # fmt: skip
    a.out.mkdir(parents=True, exist_ok=True)
    for name, rows in tables.items():
        lines = ["\t".join(rows[0])] + ["\t".join(str(v) for v in r.values()) for r in rows]
        (a.out / f"{name}.tsv").write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
