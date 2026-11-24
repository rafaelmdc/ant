#!/usr/bin/env python3
"""The tables and trees Fig. S3 is drawn from.

    figure_data.py --results results/s08_reconciliation --taxa TAXA --rooted DIR --out DIR

Per family and species tree: <family>_<tree>.tre (the species tree without branch lengths, branch
ids at its nodes), <family>_<tree>_branches.tsv (each branch's robust duplications and inferred
losses, its copies as lowest-highest over the analyses, and absent when no species below has a
copy), <family>_<tree>_tips.tsv (copies per species), and panels.tsv for figure.R. Events that are
not robust are in the report's tables, not in the figure. Standard library only.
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
SUBTITLE = ("{tree} species tree, topology only. Events inferred by every analysis are shown; "
            "losses have not been checked in the genomes")  # fmt: skip


def title(letter: str, family: str, events: dict) -> str:
    def counted(event: str, word: str, plural: str) -> str:
        n = sum(r for (f, _, e), (r, _) in events.items() if (f, e) == (family, event))
        return f"{n} {word if n == 1 else plural}"

    return (f"Fig. S3{letter}. {NAMES[family]}: "
            f"{counted('duplications', 'duplication', 'duplications')} and "
            f"{counted('losses', 'loss', 'losses')} inferred, before the genome check")  # fmt: skip


def branch_rows(species: str, family: str, ids: dict[frozenset[str], str], copies: dict,
                events: dict, tips: dict[str, int]) -> list[dict]:  # fmt: skip
    """One row per branch of the tree; a robust event on a branch it lacks is an error."""
    left = {(b, e): r for (f, b, e), (r, _) in events.items() if f == family and r}
    out = []

    def walk(n) -> None:
        leaves = leaf_names(n)
        branch = ids[frozenset(leaves)]
        low, high = copies[(family, branch)]
        duplications, losses = (left.pop((branch, e), 0) for e in ("duplications", "losses"))
        held = any(tips.get(x, 0) for x in leaves)
        out.append({"branch": branch, "dataset_id": "" if n.children else n.name,
                    "duplications": duplications, "inferred": losses,
                    "absent": "no" if held or losses else "yes",
                    "copies": str(low) if low == high else f"{low}-{high}"})  # fmt: skip
        for c in n.children:
            walk(c)

    walk(parse_newick(species))
    if left:
        raise SystemExit(f"robust events on branches not in the tree: {sorted(left)}")
    return out


def labelled(species: str, ids: dict[frozenset[str], str]) -> str:
    """The tree with each internal node named by its branch id."""

    def walk(n) -> str:
        if not n.children:
            return n.name
        return f"({','.join(walk(c) for c in n.children)}){ids[frozenset(leaf_names(n))]}"

    return walk(parse_newick(species)) + ";"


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
    panels = []
    for i, (family, tree) in enumerate((f, t) for f in NAMES for t in TREES):
        stem = a.out / f"{family}_{tree}"
        species = (a.rooted / f"{tree}.tre").read_text()
        tips = {t["dataset_id"]: copies[(family, ids[frozenset({t["dataset_id"]})])][1]
                for t in taxa}  # fmt: skip
        Path(f"{stem}.tre").write_text(labelled(species, ids) + "\n")
        write_tsv(
            Path(f"{stem}_branches.tsv"), branch_rows(species, family, ids, copies, events, tips)
        )
        write_tsv(Path(f"{stem}_tips.tsv"), [
            {k: t[k] for k in ("dataset_id", "species", "subfamily", "role")}
            | {"copies": tips[t["dataset_id"]]} for t in taxa])  # fmt: skip
        panels.append({"file": f"fig_s3_{family}_{tree}", "title": title("abcd"[i], family, events),
                       "subtitle": SUBTITLE.format(tree=TREES[tree]), "tree": f"{stem}.tre",
                       "branches": f"{stem}_branches.tsv", "tips": f"{stem}_tips.tsv"})  # fmt: skip
    write_tsv(a.out / "panels.tsv", panels)
    return 0


if __name__ == "__main__":
    sys.exit(main())
