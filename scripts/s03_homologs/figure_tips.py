#!/usr/bin/env python3
"""Tip classes of a family's exploratory tree, for the supplementary figure (figure_trees.R).

    figure_tips.py --root . --family ag5 --results results/s03_homologs --out TIPS.tsv

writes one row per leaf: tip, class (member, in_anchor, out_anchor, other), label (the anchor's
name and what it is, empty otherwise), subfamily (of the protein's species, from
config/taxa_selection.tsv) and role (of its dataset, from the family's decision log: ant, outgroup
or refseq_comparison; "anchor" for anchors). Members are the anchored clade (tree.py), so the
figure shows exactly the family the step used. Standard library only.
"""

import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import context  # noqa: E402
from tree import anchored_family, leaf_names, parse_newick  # noqa: E402

NAMES = {  # what each anchor is (PDR, Step 3 rules): venom references in, non-venom relatives out
    "P35778": "Sol i 3, fire ant venom", "Q05110": "Ves v 5, wasp venom",
    "P48060": "GLIPR1, human, not venom", "Q9H4G4": "GAPR-1, human, not venom",
    "Q68KK0": "Sol i 1, fire ant venom", "P49369": "Ves v 1, wasp venom",
    "P16233": "pancreatic lipase, human, not venom",
    "P06858": "lipoprotein lipase, human, not venom",
}  # fmt: skip


def anchor_label(accession: str) -> str:
    return f"{NAMES.get(accession, accession)} ({accession})"


FIELDS = ["tip", "class", "label", "subfamily", "role"]


def dataset_roles(log: Path) -> dict[str, str]:
    """Tip name -> dataset role, from a family's decision log (candidates.tsv)."""
    return {
        f"{r['dataset_id']}__{r['source']}__{r['protein']}": r["role"]
        for r in context.read_tsv(log)
    }


def subfamilies(root: Path) -> dict[str, str]:
    """Dataset ID -> subfamily of its species, from config/taxa_selection.tsv."""
    with (root / "config/taxa_selection.tsv").open(newline="") as handle:
        return {r["dataset_id"]: r["subfamily"] for r in csv.DictReader(handle, delimiter="\t")}


def tips(
    ctx: context.Context, newick: str, family: str, subfamilies: dict[str, str] | None = None,
    roles: dict[str, str] | None = None,
) -> list[dict]:  # fmt: skip
    subfamilies, roles = subfamilies or {}, roles or {}
    anchors = {f"{context.ANCHOR}{a}": (side, a) for side, a, _ in context.anchors(ctx, family)}
    ins = {leaf for leaf, (side, _) in anchors.items() if side == "in"}
    outs = set(anchors) - ins
    root = parse_newick(newick)
    names = leaf_names(root)
    members = set(anchored_family(root, set(names), ins, outs).members)
    rows = []
    for leaf in names:
        side, accession = anchors.get(leaf, ("", ""))
        kind = f"{side}_anchor" if side else ("member" if leaf in members else "other")
        label = anchor_label(accession) if accession else ""
        rows.append({
            "tip": leaf, "class": kind, "label": label,
            "subfamily": "" if accession else subfamilies.get(leaf.split("__")[0], ""),
            "role": "anchor" if accession else roles.get(leaf, ""),
        })  # fmt: skip
    return rows


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--family", required=True)
    parser.add_argument("--results", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args(argv)
    ctx = context.load(args.root)
    folder = args.results / args.family
    rows = tips(ctx, (folder / "exploratory.treefile").read_text(), args.family,
                subfamilies(ctx.root), dataset_roles(folder / "candidates.tsv"))  # fmt: skip
    context.write_tsv(args.out, rows, FIELDS)
    return 0


if __name__ == "__main__":
    sys.exit(main())
