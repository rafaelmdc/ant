#!/usr/bin/env python3
"""The tables and trees Fig. S4 is drawn from: the losses checked in the genomes.

    figure_data.py --root . --out DIR

Per family and species tree: the species tree with branch ids at its nodes, each branch's losses
(supported, unresolved or refuted by the genomes; absent when no species below has a copy), the
tips with their copy numbers, and panels.tsv for figure.R. Only robust losses are drawn. Standard
library only.
"""

import argparse
import csv
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "s03_homologs"))
from tree import leaf_names, parse_newick  # noqa: E402

NAMES = {"ag5": "Ag5", "pla1": "PLA1"}
TREES = {"concat": "Concatenated", "astral": "ASTRAL"}
SUBTITLE = "{tree} species tree, topology only. Losses inferred by every analysis are shown"
FIELDS = ["branch", "dataset_id", "supported", "unresolved", "refuted", "absent"]


def title(letter: str, family: str, verdicts: list[dict]) -> str:
    supported, robust = (sum(int(v[k]) for v in verdicts) for k in ("verified", "robust"))
    return (f"Fig. S4{letter}. {NAMES[family]}: {supported} of {robust} losses supported by the "
            "genomes")  # fmt: skip


def branch_rows(newick: str, ids: dict, verdicts: list[dict], copies: dict) -> list[dict]:
    """One row per branch of the tree; a robust loss on a branch the tree lacks is an error."""
    by_branch = {v["branch"]: v for v in verdicts if int(v["robust"])}
    out = []

    def walk(n) -> None:
        leaves = leaf_names(n)
        branch = ids.get(frozenset(leaves))
        if branch:
            v = by_branch.pop(branch, None)
            robust, supported = (int(v[k]) if v else 0 for k in ("robust", "verified"))
            refuted = min(int(v["refuted_max"]), robust - supported) if v else 0
            out.append({"branch": branch, "dataset_id": "" if n.children else n.name,
                        "supported": supported, "unresolved": robust - supported - refuted,
                        "refuted": refuted, "absent": "no" if v or any(
                            copies.get(x, 0) for x in leaves) else "yes"})  # fmt: skip
        for c in n.children:
            walk(c)

    walk(parse_newick(newick))
    if by_branch:
        raise SystemExit(f"robust losses on branches not in the tree: {sorted(by_branch)}")
    return out


def labelled(newick: str, ids: dict) -> str:
    """The tree with each internal node named by its branch id."""

    def walk(n) -> str:
        if not n.children:
            return n.name
        return f"({','.join(map(walk, n.children))}){ids.get(frozenset(leaf_names(n)), '')}"

    return walk(parse_newick(newick)) + ";"


def write_tsv(path: Path, rows: list[dict]) -> None:
    with path.open("w", newline="") as handle:
        out = csv.DictWriter(handle, list(rows[0]), delimiter="\t", lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def _tsv(path: Path) -> list[dict]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    for flag in ("root", "out"):
        parser.add_argument(f"--{flag}", type=Path, required=True)
    a = parser.parse_args(argv)
    a.out.mkdir(parents=True, exist_ok=True)
    results = a.root / "results/s09_loss_verification"
    ids = {frozenset(b["members"].split(",")): b["branch"] for b in
           _tsv(a.root / "docs/reports/s08_reconciliation/tables/branches.tsv")}  # fmt: skip
    verdicts = _tsv(results / "branch_verdicts.tsv")
    positions = _tsv(results / "positions.tsv")
    taxa = _tsv(a.root / "results/s07_species_tree/taxa.tsv")
    panels = []
    for i, (family, tree) in enumerate((f, t) for f in NAMES for t in TREES):
        newick = (a.root / f"results/s07_species_tree/rooted/{tree}.tre").read_text()
        mine = [v for v in verdicts if v["family"] == family]
        copies = Counter(p["dataset_id"] for p in positions if p["family"] == family)
        stem = a.out / f"{family}_{tree}"
        Path(f"{stem}.tre").write_text(labelled(newick, ids) + "\n")
        write_tsv(Path(f"{stem}_branches.tsv"), branch_rows(newick, ids, mine, copies))
        write_tsv(Path(f"{stem}_tips.tsv"), [
            {k: t[k] for k in ("dataset_id", "species", "subfamily", "role")}
            | {"copies": copies[t["dataset_id"]]} for t in taxa])  # fmt: skip
        panels.append({"file": f"fig_s4_{family}_{tree}", "title": title("abcd"[i], family, mine),
                       "subtitle": SUBTITLE.format(tree=TREES[tree]), "tree": f"{stem}.tre",
                       "branches": f"{stem}_branches.tsv", "tips": f"{stem}_tips.tsv"})  # fmt: skip
    write_tsv(a.out / "panels.tsv", panels)
    return 0


if __name__ == "__main__":
    sys.exit(main())
