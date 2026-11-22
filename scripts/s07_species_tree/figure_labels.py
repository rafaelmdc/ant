#!/usr/bin/env python3
"""The inputs of Fig. 1: a rooted species tree with support/gCF/sCF node labels, and the tips.

    figure_labels.py --tree ROOTED --cf PREFIX --taxa taxa.tsv --traits sting_traits.tsv \\
        --out-tree LABELLED.tre --out-tips TIPS.tsv [--cladogram]

PREFIX.cf.stat and PREFIX.cf.branch are IQ-TREE's concordance tables for that species tree.
A node label is `support/gCF/sCF` (gCF and sCF rounded to whole percent; support is SH-aLRT for
the concatenated tree, the local posterior probability for ASTRAL). The tips table has
`dataset_id`, `species`, `subfamily`, `role` and `sting` (the code from the literature,
`config/sting_traits.tsv`; `outgroup` for the outgroups, `unknown` for an ant without a row).
`--cladogram` drops the branch lengths (for the ASTRAL tree, whose lengths are coalescent units,
none on the terminal branches). Standard library only.
"""

import argparse
import csv
import importlib.util
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "s03_homologs"))
from tree import Node, leaf_names, parse_newick, write_newick  # noqa: E402

_spec = importlib.util.spec_from_file_location("s07_compare", HERE / "compare.py")
_compare = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_compare)
cf_table = _compare.cf_table

TIP_FIELDS = ["dataset_id", "species", "subfamily", "role", "sting"]


def label(rooted: str, cf: dict[frozenset[str], dict], lengths: bool = True) -> str:
    """The tree with each internal node labelled support/gCF/sCF (its split once, unlabelled if
    the split has no concordance row); without branch lengths if `lengths` is False."""
    root = parse_newick(rooted)
    everything = frozenset(leaf_names(root))
    first = min(everything)
    seen: set[frozenset[str]] = set()

    def walk(n: Node) -> frozenset[str]:
        below = frozenset({n.name}) if not n.children else frozenset().union(
            *(walk(c) for c in n.children))  # fmt: skip
        if n.children and n is not root:
            side = below if first not in below else everything - below
            info = cf.get(side) or cf.get(everything - side)  # either side of the split
            if info and side not in seen:
                gcf, scf = (f"{float(info[k]):.0f}" if info[k] else "NA" for k in ("gCF", "sCF"))
                n.label = f"{info['support']}/{gcf}/{scf}"
            else:
                n.label = ""
            seen.add(side)
        if not lengths:
            n.length = None
        return below

    walk(root)
    root.label = ""
    return write_newick(root)


def tips(taxa: list[dict], traits: list[dict]) -> list[dict]:
    """One row per taxon: dataset_id, species, subfamily, role and its sting code."""
    sting = {r["dataset_id"]: r["sting"] for r in traits}

    def code(t: dict) -> str:
        return "outgroup" if t["role"] == "outgroup" else sting.get(t["dataset_id"], "unknown")

    return [{**{k: t[k] for k in TIP_FIELDS[:4]}, "sting": code(t)} for t in taxa]


def _tsv(path: Path) -> list[dict]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    for flag in ("tree", "cf", "taxa", "traits", "out-tree", "out-tips"):
        parser.add_argument(f"--{flag}", type=Path, required=True)
    parser.add_argument("--cladogram", action="store_true")
    a = parser.parse_args(argv)
    cf = cf_table(Path(f"{a.cf}.cf.stat").read_text(), Path(f"{a.cf}.cf.branch").read_text())
    a.out_tree.write_text(label(a.tree.read_text(), cf, lengths=not a.cladogram) + "\n")
    rows = tips(_tsv(a.taxa), _tsv(a.traits))
    a.out_tips.write_text("\t".join(TIP_FIELDS) + "\n" + "".join(
        "\t".join(r[k] for k in TIP_FIELDS) + "\n" for r in rows))  # fmt: skip
    return 0


if __name__ == "__main__":
    sys.exit(main())
