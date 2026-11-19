#!/usr/bin/env python3
"""Snapshot UniProt records of the reference proteins (network).

For each UniProt accession in data/references/reference_decisions.tsv (or only those given on
the command line), saves the JSON and FASTA records to data/sources/references/ and replaces
their sources.json entries. Run with `make fetch-uniprot` (all) or
`make fetch-uniprot ACCESSIONS="Q05110 P48060"`; prepare_reference_sequences.py validates them.
NCBI protein records (NP_/XP_ accessions) are not UniProt's and are left alone.
"""

import csv
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import snapshot  # noqa: E402

API = "https://rest.uniprot.org/uniprotkb"
# UniProt accession format (https://www.uniprot.org/help/accession_numbers).
ACCESSION = re.compile(r"^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})$")


def uniprot_accessions(decisions: Path) -> list[str]:
    """UniProt accessions in the reference decisions, in table order."""
    with decisions.open(newline="") as handle:
        rows = csv.DictReader(handle, delimiter="\t")
        return [r["accession"] for r in rows if ACCESSION.match(r["accession"])]


def main(argv: list[str] | None = None) -> int:
    args = sys.argv[1:] if argv is None else argv
    accessions = args or uniprot_accessions(
        snapshot.ROOT / "data/references/reference_decisions.tsv"
    )
    unknown = [a for a in accessions if not ACCESSION.match(a)]
    if unknown:
        raise ValueError(f"not UniProt accessions: {', '.join(unknown)}")
    when = snapshot.retrieved(snapshot.REFERENCES)
    entries = []
    for accession in accessions:
        for ext in ("json", "fasta"):
            url = f"{API}/{accession}.{ext}"
            name = f"{accession}.{ext}"
            entries.append(snapshot.save(snapshot.REFERENCES, name, snapshot.get(url), url, when))
    snapshot.record(snapshot.REFERENCES, entries)
    print(f"UniProt: {len(accessions)} records saved; retrieved {when}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
