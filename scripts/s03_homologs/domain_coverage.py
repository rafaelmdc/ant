#!/usr/bin/env python3
"""Domain coverage of known complete proteins against the fragment rule (PDR, Step 3 rules).

A family member is flagged `fragment` when its best family-domain copy covers less than
`min_domain_coverage` of the Pfam model (domains.py). This checks the rule on proteins known to be
complete: the family's anchors (UniProt reviewed entries), scored by the same domain call, and the
included members by length.

    domain_coverage.py --family pla1 --pfam PF00151 --domtbl ANCHORS.domtbl \\
        --candidates results/s03_homologs/pla1/candidates.tsv --min-coverage 0.8 --out-dir DIR

writes DIR/<family>_anchor_coverage.tsv (one row per anchor) and DIR/<family>_member_coverage.tsv
(included members by length band: count, flagged as fragments, median coverage). Standard
library only.
"""

import argparse
import csv
import statistics
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from domains import domain_call, parse_domtbl  # noqa: E402

BANDS = [(0, 199), (200, 299), (300, 399), (400, 10**9)]


def anchor_rows(domtbl: Path, pfam: str, min_cov: float) -> list[dict]:
    rows = []
    for name, hits in sorted(parse_domtbl(domtbl).items()):
        call = domain_call(hits, pfam, {}, 0.5)
        rows.append({"anchor": name, "coverage": call.coverage,
                     "fragment_by_rule": "yes" if call.coverage < min_cov else "no"})  # fmt: skip
    return rows


def member_rows(candidates: Path, min_cov: float) -> list[dict]:
    with candidates.open(newline="") as handle:
        included = [r for r in csv.DictReader(handle, delimiter="\t") if r["status"] == "included"]
    rows = []
    for low, high in BANDS:
        band = [r for r in included if low <= int(r["length"]) <= high]
        covs = [float(r["domain_coverage"]) for r in band]
        rows.append({
            "length_aa": f"{low}-{high}" if high < 10**9 else f">={low}",
            "members": len(band),
            "fragment_by_rule": sum(c < min_cov for c in covs),
            "median_coverage": round(statistics.median(covs), 3) if covs else "",
        })  # fmt: skip
    return rows


def _write(path: Path, rows: list[dict]) -> None:
    fields = list(rows[0]) if rows else []
    lines = ["\t".join(fields)] + ["\t".join(str(r[f]) for f in fields) for r in rows]
    path.write_text("\n".join(lines) + "\n")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("--domtbl", "--candidates", "--out-dir"):
        parser.add_argument(flag, type=Path, required=True)
    parser.add_argument("--family", required=True)
    parser.add_argument("--pfam", required=True)
    parser.add_argument("--min-coverage", type=float, required=True)
    args = parser.parse_args(argv)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    anchors = anchor_rows(args.domtbl, args.pfam, args.min_coverage)
    members = member_rows(args.candidates, args.min_coverage)
    _write(args.out_dir / f"{args.family}_anchor_coverage.tsv", anchors)
    _write(args.out_dir / f"{args.family}_member_coverage.tsv", members)
    for row in anchors + members:
        print("\t".join(f"{k}={v}" for k, v in row.items()))
    return 0


if __name__ == "__main__":
    sys.exit(main())
