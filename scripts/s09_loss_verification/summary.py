#!/usr/bin/env python3
"""The numbers the Step 9 report cites, from the last run's tables (no new analysis).

    summary.py --root . --out docs/reports/s09_loss_verification/tables

Writes summary.tsv (item, value). Standard library only.
"""

import argparse
import csv
import sys
from collections import Counter
from pathlib import Path


def _tsv(path: Path) -> list[dict]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def rows(out: Path) -> list[dict]:
    t = {n: _tsv(out / f"{n}.tsv") for n in (
        "loci", "branch_verdicts", "surviving", "missed_copies", "absences", "queue",
        "comparison", "sensitivity_rates", "positions", "clusters")}  # fmt: skip
    found: list[tuple[str, object]] = []
    for r in t["sensitivity_rates"]:
        found.append((f"{r['family']} sensitivity", r["rate"]))
        found.append((f"{r['family']} sensitivity passes", r["passes"]))
    for family in sorted({r["family"] for r in t["branch_verdicts"]}):
        branches = [r for r in t["branch_verdicts"] if r["family"] == family]
        robust = sum(int(r["robust"]) for r in branches)
        found.append((f"{family} robust losses verified",
                      f"{sum(int(r['verified']) for r in branches)} of {robust}"))  # fmt: skip
        found.append((f"{family} branches ambiguous between analyses",
                      sum(r["ambiguous"] == "yes" for r in branches)))  # fmt: skip
        for kind in ("verified", "refuted", "unresolved"):
            values = [int(r[kind]) for r in t["surviving"] if r["family"] == family]
            found.append((f"{family} losses {kind} per analysis (lowest-highest)",
                          f"{min(values)}-{max(values)}"))  # fmt: skip
    for family in sorted({r["family"] for r in t["loci"]}):
        mine = [r for r in t["loci"] if r["family"] == family and r["sample"] == "yes"
                and r["annotation"] == "none" and r["call"] == "family"]  # fmt: skip
        found.append((f"{family} unannotated family loci in the sample", len(mine)))
        found.append((f"{family} unannotated family loci, incomplete without a verdict",
                      sum(r["status"] == "unresolved" for r in mine)))  # fmt: skip
        broken = [int(r["defects"]) for r in mine if r["status"] == "broken"]
        found.append((f"{family} broken loci, one defect", sum(d == 1 for d in broken)))
        found.append((f"{family} broken loci, several defects", sum(d > 1 for d in broken)))
        found.append(
            (
                f"{family} intact missed copies in the sample",
                sum(r["family"] == family and r["sample"] == "yes" for r in t["missed_copies"]),
            )
        )
    for family in sorted({r["family"] for r in t["positions"]}):
        mine = [r for r in t["positions"] if r["family"] == family]
        clusters = [r for r in t["clusters"] if r["family"] == family]
        pairs, sisters = (sum(int(r[k]) for r in clusters)
                          for k in ("neighbour_pairs", "sister_pairs"))  # fmt: skip
        found.append((f"{family} tandem clusters", len(clusters)))
        found.append((f"{family} copies in tandem clusters",
                      f"{sum(bool(r['cluster']) for r in mine)} of {len(mine)}"))  # fmt: skip
        found.append((f"{family} neighbours in clusters that are sister copies",
                      f"{sisters} of {pairs}"))  # fmt: skip
    for family, n in sorted(Counter((r["family"], r["class"]) for r in t["absences"]).items()):
        found.append((f"{family[0]} absences {family[1]}", n))
    for k, n in sorted(Counter(r["verdict"] for r in t["comparison"]).items()):
        found.append((f"GAGA/RefSeq disagreements: {k}", n))
    for k, n in sorted(Counter((r["reason"], r["verdict"]) for r in t["queue"]).items()):
        found.append((f"Step 3 queue {k[0]}: {k[1]}", n))
    return [{"item": k, "value": v} for k, v in found]


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    for flag in ("root", "out"):
        parser.add_argument(f"--{flag}", type=Path, required=True)
    a = parser.parse_args(argv)
    a.out.mkdir(parents=True, exist_ok=True)
    (a.out / "summary.tsv").write_text("item\tvalue\n" + "".join(
        f"{r['item']}\t{r['value']}\n"
        for r in rows(a.root / "results/s09_loss_verification")))  # fmt: skip
    return 0


if __name__ == "__main__":
    sys.exit(main())
