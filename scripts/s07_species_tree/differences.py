#!/usr/bin/env python3
"""Where the species trees differ: for each pair of trees, the clades found in one tree only.

    differences.py --results results/s07_species_tree --gaga data/sources/gaga/reference_tree.tre \\
        --out docs/reports/s07_species_tree/checks/tree_differences

The trees are the concatenated tree, the ASTRAL tree and the published GAGA tree. Each pair is
pruned to the taxa it shares and compared unrooted, as `compare.py` does for the RF distances; a
split is shown as its smaller side (species names). Rows of our two trees carry their support, gCF
and sCF from the concordance tables; a clade on GAGA alone has none. Writes OUT/differences.tsv.
Standard library only.
"""

import argparse
import csv
import importlib.util
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "s03_homologs"))
from tree import leaf_names, parse_newick, splits  # noqa: E402

_spec = importlib.util.spec_from_file_location("s07_compare", HERE / "compare.py")
_compare = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_compare)

PAIRS = (("concat", "astral"), ("concat", "gaga"), ("astral", "gaga"))
FIELDS = ["a", "b", "shared_taxa", "only_in", "n", "clade", "support", "gCF", "sCF"]


def _info(name: str, side: frozenset[str], shared: frozenset[str], trees: dict, cf: dict) -> dict:
    """Support and concordance of the split of tree `name` that is `side` on the shared taxa."""
    table = cf.get(name)
    if not table:
        return {}
    full = frozenset(leaf_names(parse_newick(trees[name])))
    for split in sorted(splits(parse_newick(trees[name])), key=len):
        for s in (split, full - split):
            if s & shared in (side, shared - side) and s & shared:
                info = table.get(split) or table.get(full - split)
                if info:
                    return info
    return {}


def differences(trees: dict[str, str], species: dict[str, str], cf: dict) -> list[dict]:
    """One row per clade found in one tree of a pair only."""
    rows = []
    for a, b in PAIRS:
        if a not in trees or b not in trees:
            continue
        shared = frozenset(leaf_names(parse_newick(trees[a]))) & frozenset(
            leaf_names(parse_newick(trees[b])))  # fmt: skip
        found = {n: set(splits(parse_newick(_compare.prune(trees[n], shared)))) for n in (a, b)}
        for name, other in ((a, b), (b, a)):
            for side in sorted(found[name] - found[other], key=lambda s: (len(s), sorted(s))):
                small = min(side, shared - side, key=lambda s: (len(s), sorted(s)))
                info = _info(name, side, shared, trees, cf)
                rows.append({
                    "a": a, "b": b, "shared_taxa": str(len(shared)), "only_in": name,
                    "n": str(len(small)),
                    "clade": ", ".join(sorted(species.get(t, t) for t in small)),
                    **{k: info.get(k, "") for k in ("support", "gCF", "sCF")},
                })  # fmt: skip
    return rows


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    for flag in ("results", "gaga", "out"):
        parser.add_argument(f"--{flag}", type=Path, required=True)
    a = parser.parse_args(argv)
    r = a.results
    trees = {"concat": (r / "concat.treefile").read_text(),
             "astral": (r / "astral.tre").read_text(), "gaga": a.gaga.read_text()}  # fmt: skip
    with (r / "taxa.tsv").open(newline="") as handle:
        species = {t["dataset_id"]: t["species"] for t in csv.DictReader(handle, delimiter="\t")}
    cf = {n: _compare.cf_table((r / f"cf_{n}.cf.stat").read_text(),
                               (r / f"cf_{n}.cf.branch").read_text())
          for n in ("concat", "astral")}  # fmt: skip
    rows = differences(trees, species, cf)
    a.out.mkdir(parents=True, exist_ok=True)
    (a.out / "differences.tsv").write_text("\t".join(FIELDS) + "\n" + "".join(
        "\t".join(row[f] for f in FIELDS) + "\n" for row in rows))  # fmt: skip
    for row in rows:
        print("\t".join(row[f] for f in FIELDS))
    return 0


if __name__ == "__main__":
    sys.exit(main())
