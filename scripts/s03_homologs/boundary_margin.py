#!/usr/bin/env python3
"""How far a family's boundary lies from each out-anchor in its exploratory tree.

The Ag5 validation (docs/reports/s03_homologs/checks/exploratory_tree_method.md) showed fast trees
err where an out-anchor sits just outside the family. For each out-anchor this reports the smallest
side of the tree holding the family (with its in-anchors) and that out-anchor, how many other
leaves that side adds, and the edges on the path from the family to the out-anchor, with their
supports, the defining edge first. Each is an edge a tree error would have to cross to draw the
out-anchor into the family.

    boundary_margin.py --tree TREEFILE --family pla1 --in-anchors A,B --out-anchors C,D \
        [--names results/s03_homologs/names_vs_homology.tsv --name-pattern 'phospholipase a1']

prints one row per out-anchor (tab-separated, with a header). With --names, it then prints the
RefSeq proteins outside the family whose product name matches --name-pattern (case-insensitive
regular expression), each with the smallest side holding it and the family: a named protein
excluded only narrowly would sit in a small side. Standard library only.
"""

import argparse
import csv
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from tree import _sides, anchored_family, leaf_names, parse_newick  # noqa: E402

FIELDS = ["family", "family_side", "defining_support", "out_anchor", "joint_side", "added_leaves",
          "path_edges", "path_supports"]  # fmt: skip


def margins(newick: str, family: str, ins: set[str], outs: set[str]) -> list[dict]:
    root = parse_newick(newick)
    fam = anchored_family(root, set(leaf_names(root)), ins, outs)
    names, sides = _sides(root)
    bit = {n: 1 << i for i, n in enumerate(names)}
    core = sum(bit[m] for m in fam.members)
    rows = []
    for out in sorted(outs):
        want = core | bit[out]
        joint = min((m for m, _ in sides if m & want == want), key=int.bit_count)
        # Edges with the out-anchor on one side and the whole family on the other (no leaf edge).
        path = sorted(
            {(m, sup) for m, sup in sides if m & bit[out] and not m & core and m != bit[out]},
            key=lambda ms: -ms[0].bit_count(),
        )
        rows.append({
            "family": family, "family_side": core.bit_count(), "defining_support": fam.support,
            "out_anchor": out, "joint_side": joint.bit_count(),
            "added_leaves": joint.bit_count() - core.bit_count() - 1,
            "path_edges": len(path),
            "path_supports": ";".join("" if sup is None else f"{sup:g}" for _, sup in path),
        })  # fmt: skip
    return rows


def named_outside(newick: str, family: str, ins: set[str], outs: set[str], names_tsv: Path,
                  pattern: str) -> list[dict]:  # fmt: skip
    root = parse_newick(newick)
    fam = anchored_family(root, set(leaf_names(root)), ins, outs)
    names, sides = _sides(root)
    bit = {n: 1 << i for i, n in enumerate(names)}
    core = sum(bit[m] for m in fam.members)
    rows = []
    with names_tsv.open(newline="") as handle:
        for r in csv.DictReader(handle, delimiter="\t"):
            leaf = f"{r['dataset_id']}__refseq__{r['protein']}"
            if r["family"] != family or leaf not in bit or leaf in fam.members:
                continue
            if not re.search(pattern, r["product"], re.IGNORECASE):
                continue
            want = core | bit[leaf]
            joint = min((m for m, _ in sides if m & want == want), key=int.bit_count)
            rows.append({"protein": leaf, "product": r["product"], "status": r["status"],
                         "joint_side": joint.bit_count()})  # fmt: skip
    return sorted(rows, key=lambda r: (r["joint_side"], r["protein"]))


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tree", type=Path, required=True)
    for flag in ("--family", "--in-anchors", "--out-anchors"):
        parser.add_argument(flag, required=True)
    parser.add_argument("--names", type=Path)
    parser.add_argument("--name-pattern", default="")
    args = parser.parse_args(argv)
    rows = margins(args.tree.read_text(), args.family, set(args.in_anchors.split(",")),
                   set(args.out_anchors.split(",")))  # fmt: skip
    print("\t".join(FIELDS))
    for r in rows:
        print("\t".join(str(r[f]) for f in FIELDS))
    if args.names:
        ins, outs = set(args.in_anchors.split(",")), set(args.out_anchors.split(","))
        named = named_outside(
            args.tree.read_text(), args.family, ins, outs, args.names, args.name_pattern
        )
        print("\nprotein\tproduct\tstatus\tjoint_side")
        for r in named:
            print(f"{r['protein']}\t{r['product']}\t{r['status']}\tjoint_side={r['joint_side']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
