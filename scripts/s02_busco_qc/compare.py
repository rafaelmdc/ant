#!/usr/bin/env python3
"""Compare BUSCO results across annotations and with published values (s02_busco_qc).

Reads busco_summary.tsv and writes two tables:
- annotation_comparison.tsv: the GAGA and RefSeq annotations of each ant that has both, side by
  side; complete_difference is RefSeq minus GAGA.
- published_agreement.tsv: this step's complete % minus the published one, grouped by source and
  the BUSCO version of the published value (n, mean, min, max, and how many within 0.5 points).
Standard library only.
"""

import argparse
import csv
import sys
from pathlib import Path

MEASURES = ["complete", "duplicated", "fragmented", "missing"]
PAIR_FIELDS = [
    "dataset_id", "species", "refseq_accession",
    *(f"{source}_{m}" for m in MEASURES for source in ("gaga", "refseq")),
    "complete_difference",
]  # fmt: skip
AGREEMENT_FIELDS = [
    "source", "published_source", "published_busco_version", "n", "mean_difference",
    "min_difference", "max_difference", "within_0_5",
]  # fmt: skip


def annotation_pairs(rows: list[dict]) -> list[dict]:
    """One row per dataset_id with both a GAGA and a RefSeq result, in summary order."""
    refseq = {r["dataset_id"]: r for r in rows if r["source"] == "refseq"}
    pairs = []
    for gaga in rows:
        other = refseq.get(gaga["dataset_id"])
        if gaga["source"] != "gaga" or other is None:
            continue
        pair = {
            "dataset_id": gaga["dataset_id"],
            "species": gaga["species"],
            "refseq_accession": other["key"],
        }
        for measure in MEASURES:
            pair[f"gaga_{measure}"] = float(gaga[measure])
            pair[f"refseq_{measure}"] = float(other[measure])
        pair["complete_difference"] = round(pair["refseq_complete"] - pair["gaga_complete"], 1)
        pairs.append(pair)
    return pairs


def published_agreement(rows: list[dict]) -> list[dict]:
    """Differences from the published value, grouped by (source, published BUSCO version)."""
    groups: dict[tuple, list[float]] = {}
    names: dict[tuple, str] = {}
    for r in rows:
        if r["difference"] == "":
            continue
        group = (r["source"], r["published_busco_version"])
        groups.setdefault(group, []).append(float(r["difference"]))
        names[group] = r["published_source"]
    return [
        {
            "source": source,
            "published_source": names[(source, version)],
            "published_busco_version": version,
            "n": len(values),
            "mean_difference": round(sum(values) / len(values), 2),
            "min_difference": min(values),
            "max_difference": max(values),
            "within_0_5": sum(abs(v) <= 0.5 for v in values),
        }
        for (source, version), values in groups.items()
    ]


def _write(path: Path, fields: list[str], rows: list[dict]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--summary", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    args = parser.parse_args(argv)
    with args.summary.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    pairs = annotation_pairs(rows)
    _write(args.out_dir / "annotation_comparison.tsv", PAIR_FIELDS, pairs)
    _write(args.out_dir / "published_agreement.tsv", AGREEMENT_FIELDS, published_agreement(rows))
    print(f"compare: {len(pairs)} GAGA/RefSeq pairs")
    return 0


if __name__ == "__main__":
    sys.exit(main())
