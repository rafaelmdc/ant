#!/usr/bin/env python3
"""Inputs of s10b_ancestral_states: the Step 10 tip matrices in ambiguity coding, and the run table.

    prepare.py --s10 results/s10_trait_evolution --taxa config/taxa_selection.tsv --out DIR

Writes DIR/runs.tsv, DIR/tips_<character>_<tips>.tsv (each row divided by its maximum, so every
possible state of a tip is 1), DIR/uncertain_<character>_<tips>.txt (tips with more than one
possible state: unknown or two-state) and DIR/outgroups.txt. Standard library only.
"""

import argparse
import csv
import sys
from pathlib import Path

STATES = {
    "sting": ["functional", "reduced", "lost"],
    "chemistry": ["protein", "alkaloid", "formic_acid", "non_venom_defence"],
}
# The spec's run table: each check against its main run (PDR, Step 10b rules).
_FIELDS = ("run", "character", "tree", "tips", "root")
RUNS = [
    dict(zip(_FIELDS, row, strict=True))
    for row in [
        ("sting_main", "sting", "concat", "full", "open"),
        ("sting_root", "sting", "concat", "full", "functional"),
        ("sting_species", "sting", "concat", "species", "open"),
        ("sting_astral", "sting", "astral", "full", "open"),
        ("chem_main", "chemistry", "concat", "full", "open"),
        ("chem_species", "chemistry", "concat", "species", "open"),
        ("chem_astral", "chemistry", "astral", "full", "open"),
    ]
]
MATRIX = {"full": "{character}_matrix.tsv", "species": "{character}_matrix_species_only.tsv"}


def rescale(rows: list[dict], states: list[str]) -> list[dict]:
    """Each tip row divided by its maximum: the possible states become 1, the others 0."""
    out = []
    for r in rows:
        values = [float(r[s]) for s in states]
        top = max(values)
        if top <= 0:
            raise ValueError(f"{r['dataset_id']}: no possible state")
        out.append(
            {"dataset_id": r["dataset_id"]}
            | {s: f"{v / top:g}" for s, v in zip(states, values, strict=True)}
        )
    return out


def uncertain_tips(rows: list[dict], states: list[str]) -> set[str]:
    """Tips with more than one possible state (unknown or two-state)."""
    return {r["dataset_id"] for r in rows if sum(float(r[s]) > 0 for s in states) > 1}


def _read(path: Path) -> list[dict]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _write(path: Path, rows: list[dict], fields: list[str]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--s10", type=Path, required=True, help="results/s10_trait_evolution")
    parser.add_argument("--taxa", type=Path, required=True, help="config/taxa_selection.tsv")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)
    _write(args.out / "runs.tsv", RUNS, list(RUNS[0]))
    for character, states in STATES.items():
        for tips, name in MATRIX.items():
            rows = _read(args.s10 / name.format(character=character))
            _write(
                args.out / f"tips_{character}_{tips}.tsv",
                rescale(rows, states),
                ["dataset_id", *states],
            )
            uncertain = sorted(uncertain_tips(rows, states))
            (args.out / f"uncertain_{character}_{tips}.txt").write_text(
                "".join(f"{t}\n" for t in uncertain)
            )
    outgroups = sorted(r["dataset_id"] for r in _read(args.taxa) if r["role"] == "outgroup")
    (args.out / "outgroups.txt").write_text("".join(f"{t}\n" for t in outgroups))
    return 0


if __name__ == "__main__":
    sys.exit(main())
