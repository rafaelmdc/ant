#!/usr/bin/env python3
"""Compare a family's membership in two exploratory trees (PDR, Step 3 rules).

Used to validate the FastTree exploratory tree against the IQ-TREE one for Ag5. Each tree's
family is the anchored clade (tree.py), and each member is certain or uncertain by that tree's
own support threshold. The test tree agrees with the reference when its defining split reaches
its threshold and every protein in only one of the two families is uncertain in the tree that
includes it.

    compare_trees.py --reference IQTREE.treefile --test FASTTREE.treefile --family ag5 \\
        --in-anchors A,B --out-anchors C,D --reference-min 95 --test-min 0.95 --out-dir DIR

writes DIR/<family>_tree_agreement.tsv (one summary row) and DIR/<family>_tree_differences.tsv
(one row per protein in only one family). Standard library only.
"""

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from tree import AnchorError, _sides, anchored_family, leaf_names, parse_newick, uncertain  # noqa: E402

SUMMARY_FIELDS = [
    "family", "reference_members", "test_members", "shared", "only_reference", "only_test",
    "jaccard", "reference_support", "test_support", "test_min", "test_anchor_error",
    "test_side_with_reference", "test_side_out_anchors", "test_side_with_anchors", "agrees",
]  # fmt: skip
DIFFERENCE_FIELDS = ["leaf", "in_reference", "in_test", "certain_where_member"]


def _family(newick: str, ins: set[str], outs: set[str], min_support: float):
    root = parse_newick(newick)
    names = set(leaf_names(root))
    fam = anchored_family(root, names, ins, outs)
    members = set(fam.members) - ins
    return names, members, members - uncertain(root, fam, ins, min_support), fam.support


def _side_holding(newick: str, chosen: set[str], outs: set[str]) -> tuple[int, str]:
    """Leaves in the smallest side of the tree holding all of `chosen`, and its out-anchors."""
    names, sides = _sides(parse_newick(newick))
    want = sum(1 << i for i, n in enumerate(names) if n in chosen)
    mask = min((m for m, _ in sides if m & want == want), key=int.bit_count)
    inside = sorted(
        n.replace("ANCHOR__", "") for i, n in enumerate(names) if mask >> i & 1 and n in outs
    )
    return mask.bit_count(), ";".join(inside)


def compare(
    reference: str, test: str, ins: set[str], outs: set[str], ref_min: float, test_min: float
) -> tuple[dict, list[dict]]:
    ref_names, ref, ref_certain, ref_support = _family(reference, ins, outs, ref_min)
    side, side_outs = _side_holding(test, ref | ins, outs)
    anchor_side = _side_holding(test, ins | outs, outs)[0]
    try:
        test_names, tst, test_certain, test_support = _family(test, ins, outs, test_min)
    except AnchorError as error:
        inside = str(error).split(": ", 1)[1]
        summary = dict.fromkeys(SUMMARY_FIELDS[1:], "")
        summary.update(
            reference_members=len(ref), reference_support=ref_support, test_min=test_min,
            test_anchor_error=inside.replace("ANCHOR__", ""), test_side_with_reference=side,
            test_side_out_anchors=side_outs, test_side_with_anchors=anchor_side, agrees="no",
        )  # fmt: skip
        return summary, []
    if ref_names != test_names:
        raise ValueError(f"the trees have different leaves: {sorted(ref_names ^ test_names)[:5]}")
    differences = [
        {
            "leaf": leaf,
            "in_reference": "yes" if leaf in ref else "no",
            "in_test": "yes" if leaf in tst else "no",
            "certain_where_member": "yes" if leaf in (ref_certain | test_certain) else "no",
        }
        for leaf in sorted(ref ^ tst)
    ]
    strong = test_support is not None and test_support >= test_min
    agrees = strong and all(d["certain_where_member"] == "no" for d in differences)
    union = ref | tst
    summary = {
        "reference_members": len(ref),
        "test_members": len(tst),
        "shared": len(ref & tst),
        "only_reference": len(ref - tst),
        "only_test": len(tst - ref),
        "jaccard": round(len(ref & tst) / len(union), 4) if union else 1.0,
        "reference_support": ref_support,
        "test_support": test_support,
        "test_min": test_min,
        "test_anchor_error": "",
        "test_side_with_reference": side,
        "test_side_out_anchors": side_outs,
        "test_side_with_anchors": anchor_side,
        "agrees": "yes" if agrees else "no",
    }
    return summary, differences


def _write(path: Path, rows: list[dict], fields: list[str]) -> None:
    lines = ["\t".join(fields)] + ["\t".join(str(r[f]) for f in fields) for r in rows]
    path.write_text("\n".join(lines) + "\n")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("--reference", "--test", "--out-dir"):
        parser.add_argument(flag, type=Path, required=True)
    for flag in ("--family", "--in-anchors", "--out-anchors"):
        parser.add_argument(flag, required=True)
    parser.add_argument("--reference-min", type=float, required=True)
    parser.add_argument("--test-min", type=float, required=True)
    args = parser.parse_args(argv)
    ins, outs = set(args.in_anchors.split(",")), set(args.out_anchors.split(","))
    summary, differences = compare(
        args.reference.read_text(), args.test.read_text(), ins, outs,
        args.reference_min, args.test_min,
    )  # fmt: skip
    args.out_dir.mkdir(parents=True, exist_ok=True)
    _write(args.out_dir / f"{args.family}_tree_agreement.tsv",
           [{"family": args.family, **summary}], SUMMARY_FIELDS)  # fmt: skip
    _write(args.out_dir / f"{args.family}_tree_differences.tsv", differences, DIFFERENCE_FIELDS)
    print("\t".join(f"{k}={v}" for k, v in summary.items()))
    return 0


if __name__ == "__main__":
    sys.exit(main())
