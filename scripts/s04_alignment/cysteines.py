#!/usr/bin/env python3
"""Conserved cysteines in a family alignment (proposal Step 4; PDR, Steps 4-5 rules).

    cysteines.py --family ag5 --alignment ALN --names NAMES.tsv --min-fraction 0.9 \\
        --min-occupancy 0.5 --columns OUT_COLUMNS.tsv --sequences OUT_SEQUENCES.tsv

A column is a conserved cysteine when at least --min-occupancy of the sequences have a residue
there, and at least --min-fraction of those residues are C. Without the occupancy bar, a column
where a few divergent sequences share a C would count, in alignments that are mostly gaps. The
sequence table lists, per sequence, how many of those columns it has a C in and which it lacks
(1-based columns). Both tables append rows, so one run covers every family. The check reports; it
never removes anything. Standard library only.
"""

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "s03_homologs"))
from names import read_names  # noqa: E402
from search import read_fasta  # noqa: E402


def conserved_columns(
    aln: dict[str, str], min_fraction: float, min_occupancy: float = 0.0
) -> list[int]:
    width = len(next(iter(aln.values())))
    columns = []
    for i in range(width):
        residues = [seq[i] for seq in aln.values() if seq[i] not in "-?X"]
        if len(residues) < min_occupancy * len(aln) or not residues:
            continue
        if residues.count("C") / len(residues) >= min_fraction:
            columns.append(i + 1)
    return columns


def sequence_rows(aln: dict[str, str], columns: list[int]) -> list[dict]:
    rows = []
    for name, seq in aln.items():
        missing = [c for c in columns if seq[c - 1] != "C"]
        rows.append({"name": name, "conserved_columns": len(columns),
                     "cysteines": len(columns) - len(missing),
                     "missing": ",".join(map(str, missing))})  # fmt: skip
    return rows


def _append(path: Path, rows: list[dict], fields: list[str]) -> None:
    new = not path.exists()
    with path.open("a") as handle:
        if new:
            handle.write("\t".join(fields) + "\n")
        for row in rows:
            handle.write("\t".join(str(row[f]) for f in fields) + "\n")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--family", required=True)
    for flag in ("--alignment", "--names", "--columns", "--sequences"):
        parser.add_argument(flag, type=Path, required=True)
    parser.add_argument("--min-fraction", type=float, required=True)
    parser.add_argument("--min-occupancy", type=float, required=True)
    args = parser.parse_args(argv)
    back = read_names(args.names)
    aln = {back[name]: seq.upper() for name, seq in read_fasta(args.alignment)}
    columns = conserved_columns(aln, args.min_fraction, args.min_occupancy)
    _append(args.columns, [{"family": args.family, "column": c} for c in columns],
            ["family", "column"])  # fmt: skip
    rows = [{"family": args.family, **r} for r in sequence_rows(aln, columns)]
    _append(args.sequences, rows,
            ["family", "name", "conserved_columns", "cysteines", "missing"])  # fmt: skip
    lacking = sum(1 for r in rows if r["missing"])
    print(f"{args.family}: {len(columns)} conserved cysteine columns; {lacking} sequences lack one")
    return 0


if __name__ == "__main__":
    sys.exit(main())
