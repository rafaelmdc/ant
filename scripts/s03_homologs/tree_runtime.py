#!/usr/bin/env python3
"""Summarise exploratory-tree runs and alignment gappiness, for the Step 3 runtime report.

    tree_runtime.py logs NAME=IQTREE_LOG [...] [--at 300]
    tree_runtime.py columns NAME=ALIGNMENT [...] [--min-fraction 0.1]

`logs` prints one row per IQ-TREE log: alignment size, iterations, wall time, UFBoot
non-convergence notes, the best log-likelihood found by iteration --at and at the end.
`columns` prints one row per FASTA alignment: columns, columns with residues in at least
--min-fraction of the sequences (what trimAl -gt keeps), the share of residues in those
columns, and sequences left without a residue. Standard library only.
"""

import argparse
import re
import sys
from pathlib import Path

LOG_FIELDS = [
    "name", "sequences", "columns", "iterations", "wall_hours", "ufboot_not_converged",
    "best_loglik_at", "best_loglik_final", "gain_after",
]  # fmt: skip
COLUMN_FIELDS = ["name", "sequences", "columns", "kept_columns", "kept_residues", "empty_sequences"]


def log_summary(path: Path, at: int) -> dict:
    text = Path(path).read_text()
    size = re.search(r"Alignment has (\d+) sequences with (\d+) columns", text)
    better = [
        (int(i), float(v))
        for i, v in re.findall(r"BETTER TREE FOUND at iteration (\d+): (\S+)", text)
    ]
    done = re.search(r"TREE SEARCH COMPLETED AFTER (\d+) ITERATIONS", text)
    final = re.search(r"BEST SCORE FOUND : (\S+)", text)
    wall = re.search(r"Total wall-clock time used: ([\d.]+) sec", text)
    if not (size and done and final and wall):
        raise ValueError(f"{path}: not a finished IQ-TREE log")
    by_at = [v for i, v in better if i <= at]
    best_at = max(by_at) if by_at else None
    best_final = float(final.group(1))
    return {
        "sequences": int(size.group(1)),
        "columns": int(size.group(2)),
        "iterations": int(done.group(1)),
        "wall_hours": round(float(wall.group(1)) / 3600, 2),
        "ufboot_not_converged": text.count("UFBoot does not converge"),
        "best_loglik_at": "" if best_at is None else best_at,
        "best_loglik_final": best_final,
        "gain_after": "" if best_at is None else round(best_final - best_at, 3),
    }


def read_fasta(path: Path) -> list[str]:
    seqs: list[str] = []
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            seqs.append("")
        elif seqs:
            seqs[-1] += line.strip()
    return seqs


def column_summary(path: Path, min_fraction: float) -> dict:
    seqs = read_fasta(path)
    if not seqs or len({len(s) for s in seqs}) != 1:
        raise ValueError(f"{path}: not an alignment")
    n, width = len(seqs), len(seqs[0])
    kept = [i for i in range(width) if sum(s[i] != "-" for s in seqs) >= min_fraction * n]
    residues = sum(len(s) - s.count("-") for s in seqs)
    kept_residues = sum(s[i] != "-" for s in seqs for i in kept)
    empty = sum(all(s[i] == "-" for i in kept) for s in seqs)
    return {
        "sequences": n,
        "columns": width,
        "kept_columns": len(kept),
        "kept_residues": round(kept_residues / residues, 3),
        "empty_sequences": empty,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("kind", choices=["logs", "columns"])
    parser.add_argument("items", nargs="+", metavar="NAME=PATH")
    parser.add_argument("--at", type=int, default=300)
    parser.add_argument("--min-fraction", type=float, default=0.1)
    args = parser.parse_args(argv)
    fields = LOG_FIELDS if args.kind == "logs" else COLUMN_FIELDS
    print("\t".join(fields))
    for item in args.items:
        name, path = item.split("=", 1)
        row = (
            log_summary(Path(path), args.at)
            if args.kind == "logs"
            else column_summary(Path(path), args.min_fraction)
        )
        print("\t".join(str(v) for v in [name, *row.values()]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
