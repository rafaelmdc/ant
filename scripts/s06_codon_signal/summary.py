#!/usr/bin/env python3
"""Report tables of a finished s06_codon_signal run: saturation by pair class, tree distances.

    summary.py --root . --out docs/reports/s06_codon_signal/tables

Writes OUT/saturation_summary.tsv (per family, codon positions and pair class: pairs, median
p-distance, median TN93 distance of the pairs where it is defined, pairs where it is undefined)
and OUT/tree_distances.tsv (per family and pair of trees, protein tree pruned to the nucleotide
trees' copies: Robinson-Foulds distance, resolved splits of each tree, and resolved splits found
resolved in both; resolved = UFBoot >= s05 min_ufboot and SH-aLRT >= min_alrt). Standard library
only.
"""

import argparse
import csv
import importlib.util
import statistics
import sys
import tomllib
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "s03_homologs"))
from tree import leaf_names, parse_newick, splits  # noqa: E402


def _load(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


_s05 = _load("s05_compare", HERE.parent / "s05_gene_trees/compare.py")
_s07 = _load("s07_compare", HERE.parent / "s07_species_tree/compare.py")
SAT_FIELDS = ["family", "positions", "pairs_of", "pairs", "median_p", "median_corrected",
              "undefined"]  # fmt: skip
TREE_FIELDS = ["family", "a", "b", "copies", "rf", "rf_normalised", "resolved_a", "resolved_b",
               "resolved_in_both"]  # fmt: skip
CLASSES = ("within a subfamily", "between subfamilies", "with an outgroup")


def pair_class(a: str, b: str, taxa: dict[str, tuple[str, str]]) -> str:
    (ra, sa), (rb, sb) = taxa[a.split("__")[0]], taxa[b.split("__")[0]]
    if "outgroup" in (ra, rb):
        return "with an outgroup"
    return "within a subfamily" if sa == sb else "between subfamilies"


def saturation(rows: list[dict], taxa: dict[str, tuple[str, str]]) -> list[dict]:
    """Per codon positions and pair class: pairs, medians, and pairs with no TN93 distance."""
    groups: dict[tuple[str, str], list[dict]] = {}
    for r in rows:
        groups.setdefault((r["positions"], pair_class(r["a"], r["b"], taxa)), []).append(r)
    out = []
    for positions in ("12", "3"):
        for cls in CLASSES:
            g = groups.get((positions, cls), [])
            if not g:
                continue
            defined = [float(r["corrected"]) for r in g if r["corrected"] not in ("NA", "")]
            out.append({"positions": positions, "pairs_of": cls, "pairs": len(g),
                        "median_p": round(statistics.median(float(r["p"]) for r in g), 4),
                        "median_corrected": round(statistics.median(defined), 4) if defined
                        else "NA", "undefined": len(g) - len(defined)})  # fmt: skip
    return out


def _resolved(newick: str, min_ufboot: float, min_alrt: float) -> set[frozenset[str]]:
    found = set()
    for side, label in splits(parse_newick(newick)).items():
        try:
            alrt, ufboot = (float(v) for v in label.split("/"))
        except ValueError:
            continue
        if alrt >= min_alrt and ufboot >= min_ufboot:
            found.add(side)
    return found


def tree_distances(trees: dict[str, str], min_ufboot: float, min_alrt: float) -> list[dict]:
    """Each pair of trees: RF distance and their resolved splits."""
    names = list(trees)
    out = []
    for i, a in enumerate(names):
        for b in names[i + 1 :]:
            distance, normalised = _s05.rf(trees[a], trees[b])
            ra, rb = (_resolved(trees[n], min_ufboot, min_alrt) for n in (a, b))
            out.append({"a": a, "b": b, "copies": len(leaf_names(parse_newick(trees[a]))),
                        "rf": distance, "rf_normalised": normalised, "resolved_a": len(ra),
                        "resolved_b": len(rb), "resolved_in_both": len(ra & rb)})  # fmt: skip
    return out


def _write(path: Path, rows: list[dict], fields: list[str]) -> None:
    path.write_text("\t".join(fields) + "\n" + "".join(
        "\t".join(str(r[f]) for f in fields) + "\n" for r in rows))  # fmt: skip


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    for flag in ("root", "out"):
        parser.add_argument(f"--{flag}", type=Path, required=True)
    a = parser.parse_args(argv)
    params = tomllib.loads((a.root / "config/params.toml").read_text())
    s05 = params["s05_gene_trees"]
    results = a.root / "results/s06_codon_signal"
    with (a.root / "results/s07_species_tree/taxa.tsv").open(newline="") as handle:
        taxa = {r["dataset_id"]: (r["role"], r["subfamily"])
                for r in csv.DictReader(handle, delimiter="\t")}  # fmt: skip
    sat, dist = [], []
    for family in params["s03_homologs"]["families"]:
        d = results / family
        with (d / "saturation.tsv").open(newline="") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        sat += [{"family": family, **r} for r in saturation(rows, taxa)]
        nt = (d / "ml_nt.treefile").read_text().strip()
        keep = set(leaf_names(parse_newick(nt)))
        aa = (a.root / f"results/s05_gene_trees/{family}/ml_gappyout.treefile").read_text()
        trees = {"aa": _s07.prune(aa.strip(), keep), "nt": nt,
                 "nt12": (d / "ml_nt12.treefile").read_text().strip()}  # fmt: skip
        dist += [{"family": family, **r}
                 for r in tree_distances(trees, s05["min_ufboot"], s05["min_alrt"])]  # fmt: skip
    a.out.mkdir(parents=True, exist_ok=True)
    _write(a.out / "saturation_summary.tsv", sat, SAT_FIELDS)
    _write(a.out / "tree_distances.tsv", dist, TREE_FIELDS)
    return 0


if __name__ == "__main__":
    sys.exit(main())
