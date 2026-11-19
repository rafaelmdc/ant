"""BLAST tables, safe sequence names and FASTA reading for s03_homologs. Standard library only.

BLAST is run with `-outfmt "6 sseqid evalue bitscore qstart qend qlen sstart"`. Sequence names
in the exploratory tree are `{dataset_id}__{source}__{protein}` (anchors: `ANCHOR__{accession}`),
built only from `[A-Za-z0-9_.-]` so no tool renames them.
"""

import gzip
import re
from pathlib import Path
from typing import NamedTuple

BLAST_FORMAT = "6 sseqid evalue bitscore qstart qend qlen sstart"
SEPARATOR = "__"
SAFE = re.compile(r"^[A-Za-z0-9_.-]+$")


class Hit(NamedTuple):
    evalue: float
    bitscore: float
    qstart: int
    qcov: float
    sstart: int  # where the match starts in the protein


def parse_blast(path: Path) -> dict[str, Hit]:
    """Best hit per subject (highest bitscore, then lowest E-value), in first-seen order."""
    hits: dict[str, Hit] = {}
    for line in Path(path).read_text().splitlines():
        if not line.strip():
            continue
        subject, evalue, bitscore, qstart, qend, qlen, sstart = line.split("\t")
        hit = Hit(
            float(evalue),
            float(bitscore),
            int(qstart),
            round((int(qend) - int(qstart) + 1) / int(qlen), 3),
            int(sstart),
        )
        best = hits.get(subject)
        if best is None or (hit.bitscore, -hit.evalue) > (best.bitscore, -best.evalue):
            hits[subject] = hit
    return hits


def leaf_name(dataset_id: str, source: str, protein: str) -> str:
    for part in (dataset_id, source, protein):
        if not SAFE.match(part):
            raise ValueError(f"unsafe characters in sequence name part {part!r}")
        if SEPARATOR in part:
            raise ValueError(f"sequence name part contains {SEPARATOR!r}: {part!r}")
    return SEPARATOR.join((dataset_id, source, protein))


def split_leaf(name: str) -> tuple[str, str, str]:
    dataset_id, source, protein = name.split(SEPARATOR, 2)
    return dataset_id, source, protein


def read_fasta(path: Path) -> list[tuple[str, str]]:
    """(ID, sequence) pairs, ID = first header word; gzip or plain; file order kept."""
    opener = gzip.open if str(path).endswith(".gz") else open
    records, header, lines = [], None, []
    with opener(path, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(lines)))
                header, lines = line[1:].split(maxsplit=1)[0], []
            else:
                lines.append(line.strip())
    if header is not None:
        records.append((header, "".join(lines)))
    return records
