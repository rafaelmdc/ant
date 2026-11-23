#!/usr/bin/env python3
"""Post hoc: how many broken loci owe every in-frame stop to a splice boundary?

    splice_stops.py --root . --out docs/reports/s09_loss_verification/checks/splice_stops

Added after the results were seen; it changes no rule, class or verdict. miniprot can place an
intron boundary a few bases off and so read a stop that the gene does not have. Every broken
family locus of the sample genomes, on an annotated member or on no gene, is put in one kind:
frameshift, stop inside exon, or stop at splice boundary (every stop's codon centre within 2 codons
of a boundary). For the unannotated loci of the last kind it gives the class they would have
without the stop and the losses that would then change.

Writes OUT/kinds.tsv, OUT/loci.tsv and OUT/losses.tsv. Standard library only.
"""

import argparse
import csv
import importlib.util
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
NEAR = 2  # codons


def _load(name: str):
    spec = importlib.util.spec_from_file_location(f"s09_{name}", HERE / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules.setdefault(f"s09_{name}", module)
    spec.loader.exec_module(module)
    return module


loci9, verdicts = _load("loci9"), _load("verdicts")
KINDS = ("frameshift", "stop inside exon", "stop at splice boundary")


def stop_kind(m, frameshifts: int) -> str:
    if frameshifts:
        return KINDS[0]
    exons = m.cds if m.strand == "+" else m.cds[::-1]
    boundaries, done = [], 0
    for start, end in exons[:-1]:
        done += end - start + 1
        boundaries.append(done / 3)
    stops = [i for i, aa in enumerate(m.protein) if aa == "*"]
    near = stops and all(any(abs(i + 0.5 - b) <= NEAR for b in boundaries) for i in stops)
    return KINDS[2] if near else KINDS[1]


def class_without_stop(locus: dict, min_coverage: float) -> str:
    covered = (int(locus["qend"]) - int(locus["qstart"]) + 1) / int(locus["qlen"])
    return "intact" if covered >= min_coverage else "unresolved"


def affected(locus: dict, losses: list[dict], klass: str) -> list[dict]:
    """The losses whose lineage the locus is nearest to and whose species is a pseudogene there."""
    near = set(locus["nearest"].split(","))
    out = []
    for r in losses:
        statuses = dict(x.split("=") for x in r["statuses"].split(","))
        if (r["family"] != locus["family"] or not near <= set(r["sister_copies"].split(","))
                or statuses.get(locus["dataset_id"]) != "pseudogene"):  # fmt: skip
            continue
        statuses[locus["dataset_id"]] = "annotation_miss" if klass == "intact" else klass
        out.append({k: r[k] for k in ("family", "method", "species_tree", "root", "branch",
                                      "verdict")}
                   | {"locus": locus["locus"],
                      "verdict_without_stop": verdicts.loss_verdict(statuses)})  # fmt: skip
    return out


def write(out: Path, name: str, fields: list[str], rows: list[dict]) -> None:
    with (out / f"{name}.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _tsv(path: Path) -> list[dict]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    for flag in ("root", "out"):
        parser.add_argument(f"--{flag}", type=Path, required=True)
    a = parser.parse_args(argv)
    a.out.mkdir(parents=True, exist_ok=True)
    collect = _load("collect")
    results = a.root / "results/s09_loss_verification"
    coverage = collect._params(a.root)["s09_loss_verification"]["min_coverage"]
    entries = a.root / "data/interim/s09_loss_verification/entries.tsv"
    models = {}
    for g in collect._load_genomes(a.root, entries):
        models |= dict(zip(g.names(), (x.model for x in g.loci), strict=True))
    kinds, loci = Counter(), []
    for r in _tsv(results / "loci.tsv"):
        if (r["sample"] != "yes" or r["status"] != "broken" or r["call"] != "family"
                or r["annotation"] not in ("none", "member")):  # fmt: skip
            continue
        kind = stop_kind(models[r["locus"]], int(r["frameshifts"]))
        kinds[(r["family"], r["annotation"], kind)] += 1
        if kind == KINDS[2] and r["annotation"] == "none":
            loci.append(r | {"class_without_stop": class_without_stop(r, coverage)})
    write(
        a.out,
        "kinds",
        ["family", "annotation", "kind", "loci"],
        [
            {"family": f, "annotation": n, "kind": k, "loci": kinds[(f, n, k)]}
            for f in sorted({x[0] for x in kinds})
            for n in ("member", "none")
            for k in KINDS
        ],
    )
    write(a.out, "loci", ["locus", "dataset_id", "family", "qstart", "qend", "qlen", "stops",
                          "nearest", "class_without_stop"],
          [{k: r[k] for k in ("locus", "dataset_id", "family", "qstart", "qend", "qlen", "stops",
                              "nearest", "class_without_stop")} for r in loci])  # fmt: skip
    losses = _tsv(results / "losses.tsv")
    write(a.out, "losses", ["locus", "family", "method", "species_tree", "root", "branch",
                            "verdict", "verdict_without_stop"],
          [x for r in loci for x in affected(r, losses, r["class_without_stop"])])  # fmt: skip
    return 0


if __name__ == "__main__":
    sys.exit(main())
