#!/usr/bin/env python3
"""The tables and trees Fig. S3 is drawn from.

    figure_data.py --results results/s08_reconciliation --taxa TAXA --rooted DIR --out DIR

Per family and species tree: <family>_<tree>.tre (the species tree without branch lengths, each
internal node labelled with its branch) and <family>_<tree>_tips.tsv, and panels.tsv for figure.R.
A branch reads "copies +duplications -losses": copies are lowest-highest over the analyses, events
are robust/highest. "_" stands for a space in the tree's labels. Standard library only.
"""

import argparse
import csv
import importlib.util
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "s03_homologs"))
from tree import leaf_names, parse_newick  # noqa: E402

_spec = importlib.util.spec_from_file_location("s08_branches", HERE / "branches.py")
branches_py = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(branches_py)

NAMES = {"ag5": "Ag5", "pla1": "PLA1"}
TREES = {"concat": "Concatenated", "astral": "ASTRAL"}
SUBTITLE = ("{tree} species tree; topology only. Reconciliation events, unverified: losses have "
            "not been checked in the genomes")  # fmt: skip
EVENTS = (("duplications", "+"), ("losses", "-"))


def text(family: str, branch: str, copies: dict, events: dict) -> str:
    low, high = copies[(family, branch)]
    parts = [str(low) if low == high else f"{low}-{high}"]
    for event, sign in EVENTS:
        if (family, branch, event) in events:
            robust, highest = events[(family, branch, event)]
            parts.append(f"{sign}{robust}/{highest}")
    return "_".join(parts)


def labelled(species: str, family: str, ids: dict[frozenset[str], str], copies: dict,
             events: dict) -> str:  # fmt: skip
    def walk(n) -> str:
        if not n.children:
            return n.name
        label = text(family, ids[frozenset(leaf_names(n))], copies, events)
        return f"({','.join(walk(c) for c in n.children)}){label}"

    return walk(parse_newick(species)) + ";"


def _tsv(path: Path) -> list[dict]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    for flag in ("results", "taxa", "rooted", "out"):
        parser.add_argument(f"--{flag}", type=Path, required=True)
    a = parser.parse_args(argv)
    a.out.mkdir(parents=True, exist_ok=True)
    ids = {frozenset(r["members"].split(",")): r["branch"]
           for r in _tsv(a.results / "branches.tsv")}  # fmt: skip
    copies = {(r["family"], r["branch"]): (int(r["lowest"]), int(r["highest"]))
              for r in _tsv(a.results / "copy_numbers.tsv")}  # fmt: skip
    events = {(r["family"], r["branch"], r["event"]): (int(r["robust"]), int(r["max"]))
              for r in _tsv(a.results / "robust.tsv")}  # fmt: skip
    taxa = _tsv(a.taxa)
    panels = ["file\ttitle\tsubtitle\ttree\ttips"]
    for i, (family, tree) in enumerate((f, t) for f in NAMES for t in TREES):
        stem = a.out / f"{family}_{tree}"
        species = (a.rooted / f"{tree}.tre").read_text()
        Path(f"{stem}.tre").write_text(labelled(species, family, ids, copies, events) + "\n")
        rows = ["dataset_id\tspecies\tsubfamily\trole\tevents"]
        for t in taxa:
            shown = text(family, ids[frozenset({t["dataset_id"]})], copies, events)
            rows.append("\t".join([t["dataset_id"], t["species"], t["subfamily"], t["role"],
                                   shown.replace("_", " ")]))  # fmt: skip
        Path(f"{stem}_tips.tsv").write_text("\n".join(rows) + "\n")
        title = f"Fig. S3{'abcd'[i]}. {NAMES[family]}: duplications and losses"
        panels.append("\t".join([f"fig_s3_{family}_{tree}", title,
                                 SUBTITLE.format(tree=TREES[tree]), f"{stem}.tre",
                                 f"{stem}_tips.tsv"]))  # fmt: skip
    (a.out / "panels.tsv").write_text("\n".join(panels) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
