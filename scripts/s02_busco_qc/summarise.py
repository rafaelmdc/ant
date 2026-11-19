#!/usr/bin/env python3
"""Summarise the BUSCO results of s02_busco_qc and keep what later steps need.

Reads each dataset's short_summary JSON from the cache, writes busco_summary.tsv (one row per
(source, dataset_id)) with the published value beside each result, and copies the summaries,
full table and single-copy BUSCO sequences (for Step 7) into results/. Standard library only.
"""

import argparse
import csv
import json
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "lib"))
from antpipe import params  # noqa: E402

FIELDS = [
    "dataset_id", "role", "source", "key", "species", "complete", "single", "duplicated",
    "fragmented", "missing", "n", "busco_version", "lineage", "lineage_release",
    "below_threshold", "published_complete", "published_source", "published_busco_version",
    "difference",
]  # fmt: skip


def read_summary(path: Path) -> dict:
    data = json.loads(Path(path).read_text())
    results = data["results"]
    return {
        "complete": round(results["Complete percentage"], 1),
        "single": round(results["Single copy percentage"], 1),
        "duplicated": round(results["Multi copy percentage"], 1),
        "fragmented": round(results["Fragmented percentage"], 1),
        "missing": round(results["Missing percentage"], 1),
        "n": int(results["n_markers"]),
        "busco_version": data["versions"]["busco"],
        "lineage": data["lineage_dataset"]["name"],
        "lineage_release": data["lineage_dataset"]["creation_date"],
    }


def flag(complete: float, threshold: float) -> str:
    return "yes" if complete < threshold else "no"


def published(source: str, dataset_id: str, key: str, inventory: dict, reports: dict) -> dict:
    """The published complete % for one dataset: GAGA's study table or NCBI's report."""
    if source == "gaga":
        value = inventory.get(dataset_id, {}).get("study_protein_busco_complete_pct", "")
        return {
            "published_complete": float(value) if value else None,
            "published_source": "GAGA study table",
            "published_busco_version": "",
        }
    busco = reports.get(key, {}).get("annotation_info", {}).get("busco", {})
    return {
        "published_complete": round(busco["complete"] * 100, 1) if "complete" in busco else None,
        "published_source": "NCBI annotation report",
        "published_busco_version": busco.get("busco_ver", ""),
    }


def _source(manifest_source: str) -> str:
    if manifest_source.startswith("GAGA"):
        return "gaga"
    if manifest_source.startswith("Pfam"):
        return "pfam"
    return "busco" if manifest_source.startswith("BUSCO") else "refseq"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--cache-dir", type=Path, required=True)
    parser.add_argument("--keys", type=Path, required=True)
    args = parser.parse_args(argv)
    root = args.root.resolve()
    threshold = params.get("s02_busco_qc.min_complete_pct", root / "config/params.toml")
    with (root / "data/inventory/gaga_species_inventory.tsv").open(newline="") as handle:
        inventory = {r["gaga_id"]: r for r in csv.DictReader(handle, delimiter="\t")}
    with (root / "data/inventory/download_manifest.tsv").open(newline="") as handle:
        species = {
            (_source(r["source"]), r["dataset_id"]): r.get("species", "")
            for r in csv.DictReader(handle, delimiter="\t")
        }
    snapshot = json.loads((root / "data/sources/sample/ncbi_refseq_assemblies.json").read_text())
    reports = {r["accession"]: r for r in snapshot["reports"]}
    with args.keys.open(newline="") as handle:
        jobs = list(csv.DictReader(handle, delimiter="\t"))

    rows, missing = [], []
    for job in jobs:
        result = args.cache_dir / job["cache_key"] / job["name"]
        summaries = sorted(result.glob("short_summary.specific.*.json"))
        if len(summaries) != 1:
            missing.append(job["name"])
            continue
        summary = read_summary(summaries[0])
        reference = published(job["source"], job["dataset_id"], job["key"], inventory, reports)
        value = reference["published_complete"]
        rows.append(
            {
                "dataset_id": job["dataset_id"],
                "role": job["role"],
                "source": job["source"],
                "key": job["key"],
                "species": species.get((job["source"], job["dataset_id"]), ""),
                **summary,
                "below_threshold": flag(summary["complete"], threshold),
                **reference,
                "published_complete": "" if value is None else value,
                "difference": "" if value is None else round(summary["complete"] - value, 1),
            }  # fmt: skip
        )
        kept = args.out_dir / "busco" / job["name"]
        kept.mkdir(parents=True, exist_ok=True)
        for path in result.glob("short_summary.specific.*"):
            shutil.copy2(path, kept)
        run = next(result.glob("run_*"))
        shutil.copy2(run / "full_table.tsv", kept)
        shutil.copytree(
            run / "busco_sequences/single_copy_busco_sequences",
            kept / "single_copy_busco_sequences",
            dirs_exist_ok=True,
        )

    args.out_dir.mkdir(parents=True, exist_ok=True)
    with (args.out_dir / "busco_summary.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    flagged = [f"{r['source']}:{r['dataset_id']}" for r in rows if r["below_threshold"] == "yes"]
    print(f"busco: {len(rows)} summarised; below {threshold}%: {', '.join(flagged) or 'none'}")
    for name in missing:
        print(f"  no BUSCO result for {name}", file=sys.stderr)
    return 1 if missing else 0


if __name__ == "__main__":
    sys.exit(main())
