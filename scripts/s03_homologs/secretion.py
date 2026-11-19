"""Secretion calls for s03_homologs (PDR, Step 3 rules). Standard library only.

SignalP 6.0 (`--organism eukarya --format txt`) writes `prediction_results.txt`: `#` header
lines, then one tab-separated row per sequence whose first column is the FASTA header and second
the prediction ("SP" or "OTHER" for eukaryotes). A protein that does not start with M, or whose
BLAST alignment begins after the query's signal-peptide window, has an incomplete N-terminus; it
cannot be judged for a signal peptide, so it is flagged rather than excluded.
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


def n_terminus_incomplete(sequence: str, qstart: int, window: int) -> bool:
    return not sequence.startswith("M") or qstart > window
