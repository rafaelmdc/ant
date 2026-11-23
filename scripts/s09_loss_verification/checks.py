#!/usr/bin/env python3
"""Checks on a finished s09_loss_verification run, from its outputs (design system §1).

    checks.py --root . --run logs/s09_loss_verification/<run_id> \\
        --out docs/reports/s09_loss_verification/checks/run_checks.tsv

One row per check: check, expected, observed, pass ("info" rows only report). Exits 1 if any check
fails. Every loss of Step 8's analyses has a verdict, every branch with a loss one row, every
annotated copy was looked for in the control, all 63 genomes were searched, and every item of
Step 3's queue and every GAGA/RefSeq disagreement has a verdict. Standard library only.
"""

import argparse
import csv
import json
import sys
import tomllib
from collections import Counter
from pathlib import Path

FIELDS = ["check", "expected", "observed", "pass"]
GENOMES = 63


def _row(check: str, expected, observed, ok: bool | None) -> dict:
    verdict = "info" if ok is None else ("yes" if ok else "no")
    return {"check": check, "expected": expected, "observed": observed, "pass": verdict}


def _tsv(path: Path) -> list[dict]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def run_checks(root: Path, run_dir: Path, families: list[str]) -> list[dict]:
    out, s03 = root / "results/s09_loss_verification", root / "results/s03_homologs"
    r8 = root / "docs/reports/s08_reconciliation/tables"
    record = json.loads((run_dir / "provenance.json").read_text())
    clean = record.get("status") == "success" and record.get("git_dirty") is False
    rows = [_row("run succeeded from a clean tree", "success, clean",
                 f"{record.get('status')}, dirty={record.get('git_dirty')}", clean)]  # fmt: skip
    targets = (root / "data/interim/s09_loss_verification/targets.tsv").read_text().splitlines()
    rows.append(_row("genomes searched", GENOMES, len(targets), len(targets) == GENOMES))
    key = ("family", "method", "species_tree", "root", "branch")
    wanted = Counter()
    for e in _tsv(r8 / "events.tsv"):
        if e["mode"] != "raw" and int(e["losses"]):
            wanted[tuple(e[k] for k in key)] += int(e["losses"])
    found = Counter(tuple(r[k] for k in key) for r in _tsv(out / "losses.tsv"))
    rows.append(_row("losses with a verdict = losses of Step 8", sum(wanted.values()),
                     sum(found.values()), wanted == found))  # fmt: skip
    branches = {(r["family"], r["branch"]) for r in _tsv(r8 / "robust.tsv")
                if r["event"] == "losses"}  # fmt: skip
    mine = {(r["family"], r["branch"]) for r in _tsv(out / "branch_verdicts.tsv")}
    rows.append(_row("branches with a loss have one verdict row", len(branches), len(mine),
                     branches == mine))  # fmt: skip
    looked = Counter()
    for r in _tsv(out / "sensitivity.tsv"):
        looked[r["family"]] += int(r["copies"])
    loci = _tsv(out / "loci.tsv")
    for family in families:
        members = {(c["dataset_id"], c["source"], c["gene"])
                   for c in _tsv(s03 / family / "candidates.tsv")
                   if c["status"] == "included" and c["role"] != "refseq_comparison"}  # fmt: skip
        rows.append(_row(f"{family}: annotated copies looked for in the control", len(members),
                         looked[family], len(members) == looked[family]))  # fmt: skip
        two = [x["locus"] for x in loci if x["family"] == family and x["annotation"] == "member"
               and "," in x["genes"]]  # fmt: skip
        rows.append(_row(f"{family}: loci over two or more members", "", len(two), None))
    for r in _tsv(out / "sensitivity_rates.tsv"):
        rows.append(
            _row(f"{r['family']}: sensitivity (passes: {r['passes']})", "", r["rate"], None)
        )
    for name, source, keep in (("queue", "step9_queue", None),
                               ("comparison", "locus_comparison", "match")):  # fmt: skip
        want = [r for r in _tsv(s03 / f"{source}.tsv") if not keep or r["class"] != keep]
        got = _tsv(out / f"{name}.tsv")
        rows.append(_row(f"{name}: every item has a verdict", len(want), len(got),
                         len(want) == len(got) and all(r["verdict"] for r in got)))  # fmt: skip
    return rows


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    for flag in ("root", "run", "out"):
        parser.add_argument(f"--{flag}", type=Path, required=True)
    a = parser.parse_args(argv)
    families = tomllib.loads((a.root / "config/params.toml").read_text())["s03_homologs"][
        "families"
    ]
    rows = run_checks(a.root, a.run, families)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text("\t".join(FIELDS) + "\n" + "".join(
        "\t".join(str(r[f]) for f in FIELDS) + "\n" for r in rows))  # fmt: skip
    failed = [r for r in rows if r["pass"] == "no"]
    for r in rows:
        print("\t".join(str(r[f]) for f in FIELDS))
    print(f"{len(rows) - len(failed)} of {len(rows)} rows pass or report; {len(failed)} failed")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
