#!/usr/bin/env python3
"""Save UniProt snapshots of reference proteins (network; run by hand, then FORCE=1 make s00).

For each accession, saves the UniProt JSON and FASTA records to data/sources/references/ and adds
or replaces their entries (path, url, retrieved_on, sha256) in that folder's sources.json, keeping
every other entry. prepare_reference_sequences.py then validates them against
data/references/reference_decisions.tsv. Standard library only.

Usage: fetch_reference_sources.py ACCESSION [ACCESSION ...]
"""

import datetime
import hashlib
import json
import sys
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SOURCES = ROOT / "data/sources/references"
UNIPROT = "https://rest.uniprot.org/uniprotkb"
HEADERS = {"User-Agent": "ant-pipeline (reference snapshot)"}


def get(url: str) -> bytes:
    request = urllib.request.Request(url, headers=HEADERS)
    with urllib.request.urlopen(request, timeout=60) as response:
        return response.read()


def snapshot(accession: str, retrieved: str) -> list[dict]:
    entries = []
    for ext in ("json", "fasta"):
        url = f"{UNIPROT}/{accession}.{ext}"
        data = get(url)
        path = SOURCES / f"{accession}.{ext}"
        path.write_bytes(data)
        entries.append(
            {
                "path": str(path.relative_to(ROOT)),
                "url": url,
                "retrieved_on": retrieved,
                "sha256": hashlib.sha256(data).hexdigest(),
            }
        )
    return entries


def main(argv: list[str] | None = None) -> int:
    accessions = sys.argv[1:] if argv is None else argv
    if not accessions:
        print(__doc__, file=sys.stderr)
        return 2
    retrieved = datetime.date.today().isoformat()
    index = SOURCES / "sources.json"
    sources = json.loads(index.read_text())
    new = [e for a in accessions for e in snapshot(a, retrieved)]
    replaced = {e["path"] for e in new}
    sources = [s for s in sources if s["path"] not in replaced] + new
    index.write_text(json.dumps(sources, indent=2) + "\n")
    print(f"saved {len(new)} snapshots for {len(accessions)} accessions; retrieved {retrieved}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
