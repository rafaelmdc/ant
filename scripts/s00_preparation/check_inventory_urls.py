#!/usr/bin/env python3
"""Check inventory download endpoints with HEAD requests; never download genomes.

Writes an explicit status per URL, including failures. Run after rebuilding the
inventory (make s00). These checks establish endpoint availability, not sequence identity or
the equivalence of RefSeq alternatives to GAGA study annotations.
"""

import csv
import datetime
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "data/inventory"


def check(item):
    record = dict(item, checked_at_utc=datetime.datetime.now(datetime.UTC).isoformat())
    try:
        request = urllib.request.Request(item["url"], method="HEAD")
        with urllib.request.urlopen(request, timeout=60) as response:
            record.update(
                status="available" if response.status == 200 else "review_http_status",
                http_status=response.status,
                final_url=response.url,
                content_length=response.headers.get("Content-Length", ""),
                content_type=response.headers.get("Content-Type", ""),
                detail="HEAD only; payload not downloaded",
            )
    except (urllib.error.URLError, TimeoutError, OSError) as error:
        record.update(
            status="unavailable_during_check",
            http_status="",
            final_url="",
            content_length="",
            content_type="",
            detail=str(error),
        )
    return record


def main():
    checks = []
    with (OUT / "proposed_taxa.tsv").open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            for url in filter(None, row["ncbi_genome_url_candidates"].split(";")):
                checks.append(
                    dict(
                        dataset_id=row["dataset_id"],
                        resource="NCBI_project_genome_candidate",
                        url=url,
                    )
                )
    with (OUT / "download_manifest.tsv").open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            for field in ("bundle_url", "protein_url", "cds_url", "gff_url", "genome_url"):
                for url in filter(None, row[field].split(";")):  # Pfam lists two files
                    checks.append(
                        dict(
                            dataset_id=row["dataset_id"],
                            resource=f"{row['role']}:{row['source']}:{field}",
                            url=url,
                        )
                    )
    for url in (
        "https://sid.erda.dk/sharelink/fU0yBp3NH5",
        "https://erda.ku.dk/archives/f31d56990b121c4a320b789d33e2810c/published-archive.html",
    ):
        checks.append(
            dict(dataset_id="GAGA_archive", resource="original_annotation_archive", url=url)
        )
    with ThreadPoolExecutor(max_workers=6) as pool:
        results = list(pool.map(check, checks))
    fields = [
        "dataset_id",
        "resource",
        "url",
        "checked_at_utc",
        "status",
        "http_status",
        "final_url",
        "content_length",
        "content_type",
        "detail",
    ]
    with (OUT / "url_checks.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)
    available = [r for r in results if r["status"] == "available"]
    print(f"Available: {len(available)}/{len(results)} checked endpoints")
    for row in results:
        if row["status"] != "available":
            print(row["dataset_id"], row["url"], row["detail"])
    manifest = [r for r in checks if ":" in r["resource"]]
    datasets = {(r["dataset_id"], r["resource"].split(":")[0]) for r in manifest}
    covered = {
        (r["dataset_id"], r["resource"].split(":")[0])
        for r in available
        if ":" in r["resource"] and r["resource"].endswith(("bundle_url", "genome_url"))
    }
    print(f"Manifest datasets with an available bundle or genome: {len(covered)}/{len(datasets)}")


if __name__ == "__main__":
    main()
