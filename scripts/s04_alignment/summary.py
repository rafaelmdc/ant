#!/usr/bin/env python3
"""One summary row per alignment (proposal Step 4).

    summary.py --family ag5 --version gappyout --alignment ALN --seconds 11 --out SUMMARY.tsv

Appends family, version, sequences, columns, empty_sequences (no residue left, for example
after trimming), gap_fraction and the seconds the alignment took. Standard library only.
"""

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "s03_homologs"))
from search import read_fasta  # noqa: E402

FIELDS = ["family", "version", "sequences", "columns", "empty_sequences", "gap_fraction",
          "seconds"]  # fmt: skip


def describe(aln: dict[str, str]) -> dict:
    seqs = list(aln.values())
    cells = sum(len(s) for s in seqs)
    gaps = sum(s.count("-") for s in seqs)
    return {"sequences": len(seqs), "columns": len(seqs[0]) if seqs else 0,
            "empty_sequences": sum(1 for s in seqs if not s.strip("-")),
            "gap_fraction": round(gaps / cells, 4) if cells else 0.0}  # fmt: skip


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("--family", "--version", "--seconds"):
        parser.add_argument(flag, required=True)
    parser.add_argument("--alignment", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args(argv)
    row = {"family": args.family, "version": args.version,
           **describe(dict(read_fasta(args.alignment))), "seconds": args.seconds}  # fmt: skip
    new = not args.out.exists()
    with args.out.open("a") as handle:
        if new:
            handle.write("\t".join(FIELDS) + "\n")
        handle.write("\t".join(str(row[f]) for f in FIELDS) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
