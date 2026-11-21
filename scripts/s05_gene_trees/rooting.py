"""Root decision for a gene tree (PDR, Steps 4-5 rules). Standard library only.

The outgroup copies are the members from datasets with role "outgroup". The tree is rooted on them
when they form one side of a split; the midpoint root is computed in every case. If the outgroup
copies are split, or absent, only the midpoint root is available; if the two roots differ, both
go on to Step 8.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "s03_homologs"))
from tree import leaf_names, midpoint_side, parse_newick, splits  # noqa: E402


def outgroup_tips(names: list[str], roles: dict[str, str]) -> set[str]:
    """Tips whose annotation ("<dataset_id>__<gaga|refseq>", as au.annotations) is an outgroup."""
    return {n for n in names if roles.get("__".join(n.split("__")[:2])) == "outgroup"}


def _canonical(side: frozenset[str], everything: frozenset[str]) -> frozenset[str]:
    return side if min(everything) not in side else everything - side


def root_decision(newick: str, outgroup: set[str]) -> dict:
    root = parse_newick(newick)
    everything = frozenset(leaf_names(root))
    midpoint = midpoint_side(root)
    side = _canonical(frozenset(outgroup), everything) if outgroup else frozenset()
    one_side = bool(outgroup) and (len(side) == 1 or len(everything - side) == 1
                                   or side in splits(root))  # fmt: skip
    agree = one_side and side == midpoint
    if not outgroup:
        roots, reason = ["midpoint"], "no outgroup copies in this family"
    elif not one_side:
        roots, reason = ["midpoint"], "the outgroup copies are not one side of any split"
    elif agree:
        roots, reason = ["outgroup"], "outgroup and midpoint roots agree"
    else:
        roots, reason = ["outgroup", "midpoint"], "outgroup and midpoint roots differ"
    return {"outgroup_copies": len(outgroup), "outgroup_is_one_side": one_side,
            "midpoint_side": ",".join(sorted(midpoint)), "agree": agree, "roots": roots,
            "reason": reason}  # fmt: skip


PLACEMENT_FIELDS = ("species", "copies", "own_clade", "own_support", "nearest_size",
                    "nearest_support", "nearest_others")  # fmt: skip


def outgroup_placement(newick: str, groups: dict[str, set[str]]) -> list[dict]:
    """Where each outgroup species' copies sit in an unrooted tree, one row per species.

    own_clade: whether the copies are one side of a split (with its label as own_support);
    nearest_*: the smallest split side that holds all the copies and at least one other tip, its
    label, and its other tips. When no side holds them all, it is the whole tree, without support.
    """
    root = parse_newick(newick)
    everything = frozenset(leaf_names(root))
    sides = []
    for side, label in splits(root).items():
        sides += [(side, label), (everything - side, label)]
    rows = []
    for species, copies in groups.items():
        copies = frozenset(copies)
        own = [label for side, label in sides if side == copies]
        holding = [(len(s), sorted(s), label) for s, label in sides if copies < s]
        size, members, label = min(holding, default=(len(everything), sorted(everything), ""))
        rows.append({
            "species": species, "copies": len(copies),
            "own_clade": "single copy" if len(copies) == 1 else ("yes" if own else "no"),
            "own_support": own[0] if own and len(copies) > 1 else "",
            "nearest_size": size, "nearest_support": label,
            "nearest_others": ",".join(m for m in members if m not in copies),
        })  # fmt: skip
    return rows


def use_constrained(decision: dict, au_rows: list[dict], hypothesis: str) -> bool:
    """Also root the hypothesis's constrained tree on the outgroup copies? Only when the ML tree
    splits them and the AU test does not reject the constraint (PDR, Steps 4-5 rules)."""
    row = next((r for r in au_rows if r["hypothesis"] == hypothesis), None)
    return (decision["outgroup_copies"] > 0 and not decision["outgroup_is_one_side"]
            and row is not None and row["rejected"] == "no")  # fmt: skip
