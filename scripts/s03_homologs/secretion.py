"""Secretion calls for s03_homologs (PDR, Step 3 rules). Standard library only.

SignalP 6.0 (`--organism eukarya --format none`, so no per-sequence plots) writes
`prediction_results.txt`: `#` header
lines, then one tab-separated row per sequence whose first column is the FASTA header and second
the prediction ("SP" or "OTHER" for eukaryotes).

A protein's N-terminus is incomplete when it does not start with M, or when its BLAST match starts
after the query's signal-peptide window (`window`) while the protein itself has no more than
`window` residues before the match: the model then lacks the region where a signal peptide would
be, so SignalP cannot judge it, and it is flagged rather than excluded. A full-length homolog that
matches only over the domain (signal peptides are poorly conserved) keeps its N-terminal region
and is judged by SignalP like any other protein.
"""

from pathlib import Path


def parse_signalp(path: Path) -> dict[str, bool]:
    """Sequence ID (first header word) -> True if SignalP predicts a signal peptide."""
    calls = {}
    for line in Path(path).read_text().splitlines():
        if line.startswith("#") or not line.strip():
            continue
        fields = line.split("\t")
        calls[fields[0].split()[0]] = fields[1].strip() != "OTHER"
    return calls


def n_terminus_incomplete(sequence: str, qstart: int, sstart: int, window: int) -> bool:
    return not sequence.startswith("M") or (qstart > window and sstart <= window)
