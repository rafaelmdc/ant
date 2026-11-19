#!/usr/bin/env python3
"""Fetch metadata snapshots for the agreed sample into data/sources/sample/ (needs the network).

Saves, without downloading any sequence data:
- the ERDA listing of GAGA's per-species genome and annotation bundles;
- NCBI Datasets reports for every pinned RefSeq accession in config/taxa_selection.tsv;
- NCBI's current RefSeq reference assembly for each RefSeq-annotated ant (how each was chosen).

The offline builder (build_sample_manifest.py) turns these snapshots into committed tables.
"""

import datetime
import hashlib
import json
import sys
import urllib.parse
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import sample  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "data/sources/sample"
ERDA_LISTING = (
    "https://sid.erda.dk/cgi-sid/ls.py?share_id=fU0yBp3NH5"
    "&current_dir=01_Genome_and_annotations&flags=f"
)
NCBI_API = "https://api.ncbi.nlm.nih.gov/datasets/v2/genome"
HEADERS = {"User-Agent": "ant-s00-fetch/1.0"}
BUSCO_INDEX = "https://busco-data.ezlab.org/v5/data/file_versions.tsv"


def get(url: str) -> bytes:
    request = urllib.request.Request(url, headers=HEADERS)
    with urllib.request.urlopen(request, timeout=180) as response:
        return response.read()


def ncbi_json(url: str) -> dict:
    payload = json.loads(get(url))
    if len(payload.get("reports", [])) != payload.get("total_count", 0):
        raise ValueError(f"Incomplete NCBI response (pagination): {url}")
    return payload


def save(name: str, url: str, data: dict, retrieved: str) -> dict:
    path = OUT / name
    path.write_text(json.dumps(data, indent=1, sort_keys=True) + "\n", encoding="utf-8")
    return {
        "path": str(path.relative_to(ROOT)),
        "url": url,
        "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        "retrieved_utc": retrieved,
    }


def fetch_busco_index(retrieved: str) -> dict:
    """Save BUSCO's dataset index (lineage releases and MD5s) as a snapshot."""
    path = OUT / "busco_file_versions.tsv"
    path.write_bytes(get(BUSCO_INDEX))
    return {
        "path": str(path.relative_to(ROOT)),
        "url": BUSCO_INDEX,
        "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        "retrieved_utc": retrieved,
    }


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    if "--busco-only" in sys.argv[1:]:
        # Refresh only the BUSCO index; keep every other snapshot as it is.
        retrieved = datetime.datetime.now(datetime.UTC).replace(microsecond=0).isoformat()
        index = OUT / "sources.json"
        sources = [
            s
            for s in json.loads(index.read_text())
            if not s["path"].endswith("busco_file_versions.tsv")
        ]
        sources.append(fetch_busco_index(retrieved))
        index.write_text(json.dumps(sources, indent=1) + "\n", encoding="utf-8")
        print(f"BUSCO index saved; retrieved {retrieved}")
        return
    rows = sample.load_selection(ROOT / "config/taxa_selection.tsv")
    sample.validate_selection(rows)
    retrieved = datetime.datetime.now(datetime.UTC).replace(microsecond=0).isoformat()
    sources = []

    files = sample.parse_erda_listing(get(ERDA_LISTING).decode("utf-8", errors="replace"))
    sources.append(
        save(
            "erda_genome_bundles.json",
            ERDA_LISTING,
            {"url": ERDA_LISTING, "retrieved_utc": retrieved, "files": files},
            retrieved,
        )
    )

    accessions = sorted({r["refseq_accession"] for r in rows if r["refseq_accession"]})
    url = f"{NCBI_API}/accession/{','.join(accessions)}/dataset_report?page_size=100"
    sources.append(save("ncbi_refseq_assemblies.json", url, ncbi_json(url), retrieved))

    lookup, query = {}, "filters.reference_only=true&filters.assembly_source=refseq"
    for r in rows:
        if r["annotation_source"] == "RefSeq" and r["role"] == "ant":
            taxon = urllib.parse.quote(r["species"])
            lookup[r["species"]] = ncbi_json(f"{NCBI_API}/taxon/{taxon}/dataset_report?{query}")
    sources.append(
        save(
            "ncbi_reference_lookup.json",
            f"{NCBI_API}/taxon/<species>/dataset_report?{query}",
            lookup,
            retrieved,
        )
    )

    sources.append(fetch_busco_index(retrieved))
    (OUT / "sources.json").write_text(json.dumps(sources, indent=1) + "\n", encoding="utf-8")
    print(
        f"ERDA files listed: {len(files)}; RefSeq accessions: {len(accessions)}; "
        f"reference lookups: {len(lookup)}; retrieved {retrieved}"
    )


if __name__ == "__main__":
    main()
