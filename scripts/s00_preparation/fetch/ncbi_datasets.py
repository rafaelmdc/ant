#!/usr/bin/env python3
"""Snapshot NCBI Datasets v2 assembly reports for the sample (network).

Writes to data/sources/sample/:
- ncbi_refseq_assemblies.json: the report of every pinned RefSeq accession in
  config/taxa_selection.tsv;
- ncbi_reference_lookup.json: NCBI's current RefSeq reference assembly for each
  RefSeq-annotated ant, which shows how each pinned accession was chosen.
Run with `make fetch-ncbi-datasets`; the offline builder build_sample_manifest.py reads them.
"""

import json
import sys
import urllib.parse
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import sample  # noqa: E402
import snapshot  # noqa: E402

API = "https://api.ncbi.nlm.nih.gov/datasets/v2/genome"
REFERENCE_ONLY = "filters.reference_only=true&filters.assembly_source=refseq"


def reports(url: str) -> dict:
    payload = json.loads(snapshot.get(url))
    if len(payload.get("reports", [])) != payload.get("total_count", 0):
        raise ValueError(f"Incomplete NCBI response (pagination): {url}")
    return payload


def main() -> int:
    rows = sample.load_selection(snapshot.ROOT / "config/taxa_selection.tsv")
    sample.validate_selection(rows)
    when = snapshot.retrieved(snapshot.SAMPLE)
    accessions = sorted({r["refseq_accession"] for r in rows if r["refseq_accession"]})
    url = f"{API}/accession/{','.join(accessions)}/dataset_report?page_size=100"
    entries = [
        snapshot.save_json(snapshot.SAMPLE, "ncbi_refseq_assemblies.json", reports(url), url, when)
    ]
    lookup = {
        r["species"]: reports(
            f"{API}/taxon/{urllib.parse.quote(r['species'])}/dataset_report?{REFERENCE_ONLY}"
        )
        for r in rows
        if r["annotation_source"] == "RefSeq" and r["role"] == "ant"
    }
    pattern = f"{API}/taxon/<species>/dataset_report?{REFERENCE_ONLY}"
    entries.append(
        snapshot.save_json(snapshot.SAMPLE, "ncbi_reference_lookup.json", lookup, pattern, when)
    )
    snapshot.record(snapshot.SAMPLE, entries)
    print(f"NCBI Datasets: {len(accessions)} accessions, {len(lookup)} lookups; retrieved {when}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
