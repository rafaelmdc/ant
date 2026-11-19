#!/usr/bin/env python3
"""Snapshot NCBI protein records of the reference proteins through E-utilities (network).

For the NCBI RefSeq protein accessions (NP_/XP_) in data/references/reference_decisions.tsv,
in table order, saves to data/sources/references/:
- ncbi_candidates.xml: the GenPept records (efetch, GBSeq XML), which
  prepare_reference_sequences.py validates;
- ncbi_status.json: the record summaries (esummary), looked up by the GIs in those records,
  which show whether each record is live, replaced or suppressed.
Run with `make fetch-ncbi-eutils`. UniProt records are fetched by uniprot.py.
"""

import csv
import re
import sys
import urllib.parse
import xml.etree.ElementTree as ET
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import snapshot  # noqa: E402

API = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
# RefSeq protein accessions with version (https://www.ncbi.nlm.nih.gov/books/NBK21091/).
ACCESSION = re.compile(r"^[NXWY]P_[0-9]+\.[0-9]+$")


def ncbi_accessions(decisions: Path) -> list[str]:
    """NCBI RefSeq protein accessions in the reference decisions, in table order."""
    with decisions.open(newline="") as handle:
        rows = csv.DictReader(handle, delimiter="\t")
        return [r["accession"] for r in rows if ACCESSION.match(r["accession"])]


def efetch_url(accessions: list[str]) -> str:
    query = {"db": "protein", "id": ",".join(accessions), "rettype": "gb", "retmode": "xml"}
    return f"{API}/efetch.fcgi?{urllib.parse.urlencode(query)}"


def gis(genpept_xml: bytes) -> list[str]:
    """The GI of each GenPept record, in record order."""
    found = []
    for entry in ET.fromstring(genpept_xml).findall("GBSeq"):
        ids = [i.text for i in entry.findall("GBSeq_other-seqids/GBSeqid")]
        found.extend(i.removeprefix("gi|") for i in ids if i and i.startswith("gi|"))
    return found


def esummary_url(uids: list[str]) -> str:
    query = {"db": "protein", "id": ",".join(uids), "retmode": "json"}
    return f"{API}/esummary.fcgi?{urllib.parse.urlencode(query)}"


def main() -> int:
    accessions = ncbi_accessions(snapshot.ROOT / "data/references/reference_decisions.tsv")
    when = snapshot.retrieved(snapshot.REFERENCES)
    url = efetch_url(accessions)
    records = snapshot.get(url)
    uids = gis(records)
    if len(uids) != len(accessions):
        raise ValueError(f"expected {len(accessions)} GenPept records, got {len(uids)}")
    entries = [snapshot.save(snapshot.REFERENCES, "ncbi_candidates.xml", records, url, when)]
    url = esummary_url(uids)
    entries.append(
        snapshot.save(snapshot.REFERENCES, "ncbi_status.json", snapshot.get(url), url, when)
    )
    snapshot.record(snapshot.REFERENCES, entries)
    print(f"NCBI E-utilities: {len(accessions)} protein records saved; retrieved {when}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
