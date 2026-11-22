#!/usr/bin/env python3
"""Root, prune and compare the Step 7 species trees with each other and with the GAGA tree.

    compare.py --concat T --astral T --gaga T --taxa taxa.tsv \\
        --cf-concat PREFIX --cf-astral PREFIX --out DIR

`--cf-*` are IQ-TREE concordance prefixes (PREFIX.cf.stat, PREFIX.cf.branch). Writes to DIR:
`comparison.tsv` (each pair of trees pruned to their shared taxa: RF distance), `conflicts.tsv`
(splits in one species tree only, with support and concordance and discordance factors),
`decision.tsv` (the #18 rule), `pseudomyrmecinae.tsv`, `rooting.tsv`, and `rooted/concat.tre` and
`rooted/astral.tre` (rooted on the outgroups). Splits are compared unrooted. Standard library only.
"""

import argparse
import csv
import importlib.util
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "s03_homologs"))

# Step 5's compare.py, by path: this file has the same name and would shadow it.
_spec = importlib.util.spec_from_file_location(
    "s05_compare", HERE.parent / "s05_gene_trees/compare.py"
)
_s05 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_s05)
rf = _s05.rf
from tree import Node, leaf_names, parse_newick, reroot, splits, write_newick  # noqa: E402

__all__ = ["leaf_names", "parse_newick", "rf"]
PAIRS = (("concat", "astral"), ("concat", "gaga"), ("astral", "gaga"))


def prune(newick: str, keep: set[str]) -> str:
    """The tree with only the leaves in `keep`; nodes left with one child are merged away."""

    def walk(n: Node) -> Node | None:
        if not n.children:
            return n if n.name in keep else None
        kids = [k for k in (walk(c) for c in n.children) if k is not None]
        if not kids:
            return None
        if len(kids) == 1:
            only = kids[0]
            if n.length is not None or only.length is not None:
                only.length = (n.length or 0.0) + (only.length or 0.0)
            return only
        n.children = kids
        return n

    root = walk(parse_newick(newick))
    if root is None:
        raise ValueError("no leaves kept")
    root.length = None
    return write_newick(root)


def comparison(trees: dict[str, str]) -> list[dict]:
    """RF distance of each pair of trees, both pruned to the taxa they share."""
    rows = []
    for a, b in PAIRS:
        shared = set(leaf_names(parse_newick(trees[a]))) & set(leaf_names(parse_newick(trees[b])))
        distance, normalised = rf(prune(trees[a], shared), prune(trees[b], shared))
        rows.append({"a": a, "b": b, "shared_taxa": len(shared), "rf": distance,
                     "rf_normalised": normalised})  # fmt: skip
    return rows


def decision(rows: list[dict]) -> dict:
    """#18: one tree if the concatenated and ASTRAL topologies agree, otherwise both."""
    [row] = [r for r in rows if (r["a"], r["b"]) == ("concat", "astral")]
    if row["rf"] == 0:
        return {"trees": "concat", "reason": "the concatenated and ASTRAL topologies are the same"}
    return {"trees": "concat,astral",
            "reason": f"the topologies differ (RF {row['rf']}): Step 8 runs on both"}  # fmt: skip


CF_FIELDS = ["gCF", "gDF1", "gDF2", "gDFP", "sCF", "sDF1", "sDF2"]


def cf_table(stat_text: str, branch_newick: str) -> dict[frozenset[str], dict]:
    """Split -> {support, gCF, sCF and the discordance factors} from IQ-TREE's PREFIX.cf.stat
    and PREFIX.cf.branch. gDF1/gDF2 and sDF1/sDF2 are the two alternative resolutions of the
    branch; gDFP is the share of gene trees with neither."""
    lines = [line for line in stat_text.splitlines() if line and not line.startswith("#")]
    rows = list(csv.DictReader(lines, delimiter="\t"))
    by_id = {r["ID"]: r for r in rows}
    table = {}
    for side, branch_id in splits(parse_newick(branch_newick)).items():
        r = by_id.get(branch_id)
        if r is not None:
            table[side] = {"support": r.get("Label", ""),
                           **{k: r.get(k, "") for k in CF_FIELDS}}  # fmt: skip
    return table


def conflicts(concat: str, astral: str, cf: dict[str, dict]) -> list[dict]:
    """Splits found in one species tree only, with that tree's support, gCF and sCF."""
    trees = {
        "concat": set(splits(parse_newick(concat))),
        "astral": set(splits(parse_newick(astral))),
    }
    rows = []
    for name, other in (("concat", "astral"), ("astral", "concat")):
        for side in sorted(trees[name] - trees[other], key=lambda s: (len(s), sorted(s))):
            info = cf.get(name, {}).get(side, {})
            rows.append({"tree": name, "split": ",".join(sorted(side)),
                         "support": info.get("support", ""),
                         **{k: info.get(k, "") for k in CF_FIELDS}})  # fmt: skip
    return rows


def outgroup_is_one_side(newick: str, outgroup: set[str]) -> bool:
    """Whether the outgroup is one side of a split (a single outgroup always is).

    Not Step 5's root_decision: that also computes a midpoint root, which needs branch lengths
    that ASTRAL's terminal branches do not have.
    """
    root = parse_newick(newick)
    everything = frozenset(leaf_names(root))
    side = frozenset(outgroup)
    if not side or not side < everything:
        return False
    if len(side) == 1 or len(everything - side) == 1:
        return True
    canonical = side if min(everything) not in side else everything - side
    return canonical in splits(root)


def root_on(newick: str, outgroup: set[str]) -> str:
    """The tree rooted on the outgroup; ValueError if the outgroup is not one side of a split."""
    if not outgroup_is_one_side(newick, outgroup):
        raise ValueError("the outgroups are not one side of a split")
    root = parse_newick(newick)
    everything = frozenset(leaf_names(root))
    side = frozenset(outgroup)
    return write_newick(
        reroot(root, side if len(side) <= len(everything) / 2 else everything - side)
    )


def _clade_leaves(n: Node) -> frozenset[str]:
    return frozenset(leaf_names(n))


def pseudomyrmecinae(rooted: str, taxa: dict[str, str]) -> dict:
    """Whether the pseudomyrmecines form a clade, and the subfamilies of their sister clade."""
    group = {t for t, sub in taxa.items() if sub == "Pseudomyrmecinae"}
    root = parse_newick(rooted)
    found = {"monophyletic": False, "sister": ""}

    def walk(n: Node) -> None:
        for c in n.children:
            if _clade_leaves(c) == group:
                sisters = set().union(*(_clade_leaves(s) for s in n.children if s is not c))
                found.update(monophyletic=True,
                             sister=",".join(sorted({taxa[t] for t in sisters})))  # fmt: skip
            walk(c)

    walk(root)
    return found


def _write(path: Path, rows: list[dict]) -> None:
    keys = list(rows[0]) if rows else ["tree", "split", "support", "gCF", "sCF"]
    path.write_text("\t".join(keys) + "\n" + "".join(
        "\t".join(str(r[k]) for k in keys) + "\n" for r in rows))  # fmt: skip


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    for flag in ("concat", "astral", "gaga", "taxa", "cf-concat", "cf-astral", "out"):
        parser.add_argument(f"--{flag}", type=Path, required=True)
    a = parser.parse_args(argv)
    trees = {name: getattr(a, name).read_text().strip() for name in ("concat", "astral", "gaga")}
    with a.taxa.open(newline="") as handle:
        info = list(csv.DictReader(handle, delimiter="\t"))
    subfamily = {r["dataset_id"]: r["subfamily"] for r in info}
    outgroup = {r["dataset_id"] for r in info if r["role"] == "outgroup"}
    a.out.mkdir(parents=True, exist_ok=True)
    (a.out / "rooted").mkdir(exist_ok=True)

    rows = comparison(trees)
    _write(a.out / "comparison.tsv", rows)
    _write(a.out / "decision.tsv", [decision(rows)])
    cf = {name: cf_table(Path(f"{prefix}.cf.stat").read_text(),
                         Path(f"{prefix}.cf.branch").read_text())
          for name, prefix in (("concat", a.cf_concat), ("astral", a.cf_astral))}  # fmt: skip
    _write(a.out / "conflicts.tsv", conflicts(trees["concat"], trees["astral"], cf))
    placement, rooting = [], []
    for name in ("concat", "astral"):
        one_side = outgroup_is_one_side(trees[name], outgroup)
        rooting.append({"tree": name, "outgroups": len(outgroup),
                        "outgroup_is_one_side": one_side})  # fmt: skip
        rooted = root_on(trees[name], outgroup)
        (a.out / "rooted" / f"{name}.tre").write_text(rooted + "\n")
        placement.append({"tree": name, **pseudomyrmecinae(rooted, subfamily)})
    _write(a.out / "rooting.tsv", rooting)
    _write(a.out / "pseudomyrmecinae.tsv", placement)
    return 0


if __name__ == "__main__":
    sys.exit(main())
