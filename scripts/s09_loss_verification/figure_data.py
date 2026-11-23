#!/usr/bin/env python3
"""The tables and trees Fig. S4 is drawn from: the losses checked in the genomes.

    figure_data.py --root . --out DIR

Per family and species tree: the species tree with each branch's losses as -verified/robust ("?"
when an analysis leaves one unresolved), the tips table, and panels.tsv for Step 8's figure.R.
Standard library only.
"""

import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "s03_homologs"))
from tree import leaf_names, parse_newick  # noqa: E402

NAMES = {"ag5": "Ag5", "pla1": "PLA1"}
TREES = {"concat": "Concatenated", "astral": "ASTRAL"}
LEGEND = ("Losses checked in the genomes|-verified/robust: losses the genomes support, of those "
          "robust in Step 8|?: an analysis leaves a loss unresolved")  # fmt: skip


def text(row: dict) -> str:
    if row["robust"] == "0" and row["verified"] == "0":
        return ""
    mark = "?" if int(row["unresolved_max"]) else ""
    return f"-{row['verified']}/{row['robust']}{mark}"


def _tsv(path: Path) -> list[dict]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    for flag in ("root", "out"):
        parser.add_argument(f"--{flag}", type=Path, required=True)
    a = parser.parse_args(argv)
    a.out.mkdir(parents=True, exist_ok=True)
    ids = {frozenset(b["members"].split(",")): b["branch"] for b in
           _tsv(a.root / "docs/reports/s08_reconciliation/tables/branches.tsv")}  # fmt: skip
    verdict = {(r["family"], r["branch"]): text(r) for r in
               _tsv(a.root / "results/s09_loss_verification/branch_verdicts.tsv")}  # fmt: skip
    taxa = _tsv(a.root / "results/s07_species_tree/taxa.tsv")
    panels = ["file\ttitle\tsubtitle\ttree\ttips\tlegend"]
    for i, (family, tree) in enumerate((f, t) for f in NAMES for t in TREES):
        species = (a.root / f"results/s07_species_tree/rooted/{tree}.tre").read_text()

        def walk(n, family=family) -> str:
            if not n.children:
                return n.name
            label = verdict.get((family, ids[frozenset(leaf_names(n))]), "")
            return f"({','.join(walk(c) for c in n.children)}){label}"

        stem = a.out / f"{family}_{tree}"
        Path(f"{stem}.tre").write_text(walk(parse_newick(species)) + ";\n")
        rows = ["dataset_id\tspecies\tsubfamily\trole\tevents"]
        for t in taxa:
            shown = verdict.get((family, ids[frozenset({t["dataset_id"]})]), "")
            rows.append("\t".join([t["dataset_id"], t["species"], t["subfamily"], t["role"],
                                   shown]))  # fmt: skip
        Path(f"{stem}_tips.tsv").write_text("\n".join(rows) + "\n")
        panels.append("\t".join([
            f"fig_s4_{family}_{tree}", f"Fig. S4{'abcd'[i]}. {NAMES[family]}: verified losses",
            f"{TREES[tree]} species tree; topology only. Losses checked in the genomes",
            f"{stem}.tre", f"{stem}_tips.tsv", LEGEND]))  # fmt: skip
    (a.out / "panels.tsv").write_text("\n".join(panels) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
