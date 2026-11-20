#!/usr/bin/env python3
"""Compare a family's members in two exploratory trees by protein and by gene.

Used when a rule change swaps isoforms in the tree input (docs/reports/s03_homologs/checks/
domain_coverage.md): both trees' families are the anchored clade (tree.py); a gene is a leaf
without its GAGA isoform suffix (`_i<N>`).

    compare_family_genes.py --before OLD.treefile --after NEW.treefile \\
        --in-anchors A,B --out-anchors C,D

prints the counts and the proteins in only one family. Standard library only.
"""

import argparse
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from tree import anchored_family, leaf_names, parse_newick  # noqa: E402


def gene(leaf: str) -> str:
    return re.sub(r"_i\d+$", "", leaf)


def family(newick: str, ins: set[str], outs: set[str]) -> tuple[set[str], set[str]]:
    root = parse_newick(newick)
    names = set(leaf_names(root))
    return names, set(anchored_family(root, names, ins, outs).members) - ins


def compare(before: str, after: str, ins: set[str], outs: set[str]) -> dict:
    old_names, old = family(before, ins, outs)
    new_names, new = family(after, ins, outs)
    return {
        "tree_leaves_before": len(old_names), "tree_leaves_after": len(new_names),
        "tree_leaves_swapped": len(new_names - old_names),
        "members_before": len(old), "members_after": len(new), "shared": len(old & new),
        "only_before": ";".join(sorted(old - new)), "only_after": ";".join(sorted(new - old)),
        "same_genes": "yes" if sorted(map(gene, old)) == sorted(map(gene, new)) else "no",
    }  # fmt: skip


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--before", type=Path, required=True)
    parser.add_argument("--after", type=Path, required=True)
    parser.add_argument("--in-anchors", required=True)
    parser.add_argument("--out-anchors", required=True)
    args = parser.parse_args(argv)
    result = compare(args.before.read_text(), args.after.read_text(),
                     set(args.in_anchors.split(",")), set(args.out_anchors.split(",")))  # fmt: skip
    print("\n".join(f"{k}\t{v}" for k, v in result.items()))
    return 0


if __name__ == "__main__":
    sys.exit(main())
