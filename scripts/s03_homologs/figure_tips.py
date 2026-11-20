#!/usr/bin/env python3
"""Tip classes of a family's exploratory tree, for the supplementary figure (figure_trees.R).

    figure_tips.py --root . --family ag5 --results results/s03_homologs --out TIPS.tsv

writes one row per leaf: tip, class (member, in_anchor, out_anchor, other) and label (the anchor's
name and what it is, empty otherwise). Members are the anchored clade (tree.py), so the figure
shows exactly the family the step used. Standard library only.
"""

import argparse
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


def tips(ctx: context.Context, newick: str, family: str) -> list[dict]:
    roles = {f"{context.ANCHOR}{a}": (role, a) for role, a, _ in context.anchors(ctx, family)}
    ins = {leaf for leaf, (role, _) in roles.items() if role == "in"}
    outs = set(roles) - ins
    root = parse_newick(newick)
    names = leaf_names(root)
    members = set(anchored_family(root, set(names), ins, outs).members)
    rows = []
    for leaf in names:
        role, accession = roles.get(leaf, ("", ""))
        kind = f"{role}_anchor" if role else ("member" if leaf in members else "other")
        label = anchor_label(accession) if accession else ""
        rows.append({"tip": leaf, "class": kind, "label": label})
    return rows


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--family", required=True)
    parser.add_argument("--results", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args(argv)
    ctx = context.load(args.root)
    tree = (args.results / args.family / "exploratory.treefile").read_text()
    context.write_tsv(args.out, tips(ctx, tree, args.family), ["tip", "class", "label"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
