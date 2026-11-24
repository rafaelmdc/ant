#!/usr/bin/env python3
"""Post hoc: intact gene models hidden behind a broken or incomplete unannotated locus.

    hidden_models.py prepare ROOT WORK      the best hidden model per locus and their proteins
    hidden_models.py report ROOT WORK OUT   OUT/models.tsv, OUT/losses.tsv (blastp.tsv in WORK)

Added after the results were seen; it changes no rule, class or verdict. The best-scoring model
stands for a locus, so one with a defect can hide others that read the place as whole. For every
unannotated locus of the sample genomes that is not intact, and of the family or undetermined, the
hidden models are those that share `locus_overlap` of the shorter coding sequence, have no defect,
cover `min_coverage` of their query and lie on no annotated gene. The best-scoring one gets the
family call of the rules (call) and the call with every isoform of an accepted gene taken as a
member (call_by_gene), its nearest copies, and the losses that an intact copy there would refute.
An alignment can step around real damage, so a hidden model is not proof of a working gene.
Standard library only.
"""

import csv
import importlib.util
import sys
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent


def _load(name: str):
    spec = importlib.util.spec_from_file_location(f"hidden_{name}", HERE / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules.setdefault(f"hidden_{name}", module)
    spec.loader.exec_module(module)
    return module


loci9, classify, verdicts = _load("loci9"), _load("classify"), _load("verdicts")
MODELS = ["locus", "dataset_id", "family", "scaffold", "start", "end", "strand", "status",
          "defects", "hidden_models", "best_query", "best_start", "best_end", "best_qstart",
          "best_qend", "best_qlen", "best_score", "locus_call", "call", "call_by_gene",
          "nearest", "top"]  # fmt: skip
LOSSES = ["locus", "family", "method", "species_tree", "root", "branch", "robust", "verdict",
          "verdict_with_model", "call", "call_by_gene"]  # fmt: skip


def looked_at(r: dict) -> bool:
    return (r["sample"] == "yes" and r["annotation"] == "none" and r["status"] != "intact"
            and r["call"] != "not_family")  # fmt: skip


def _bases(cds) -> int:
    return sum(b - a + 1 for a, b in cds)


def intact(rep, models: list, genes: list, min_coverage: float, share: float) -> list:
    """The intact models in the place of `rep`, on no annotated gene; best score first."""
    out = []
    for m in models:
        if (m.scaffold, m.strand) != (rep.scaffold, rep.strand) or m.frameshifts or m.stops:
            continue
        if (m.qend - m.qstart + 1) / m.qlen < min_coverage:
            continue
        if loci9.overlap(m.cds, rep.cds) < share * min(_bases(m.cds), _bases(rep.cds)):
            continue
        if any((g.scaffold, g.strand) == (m.scaffold, m.strand) and loci9.overlap(m.cds, g.cds)
               for g in genes):  # fmt: skip
            continue
        out.append(m)
    return sorted(out, key=lambda m: (-m.score, m.start, m.query))


def gene_kinds(kinds: dict[str, str], genes: dict[str, tuple]) -> dict[str, str]:
    """Each subject's kind, with every isoform of a gene that has a member taken as a member."""
    accepted = {genes[n] for n, k in kinds.items() if k == "member" and n in genes}
    return {n: "member" if genes.get(n) in accepted else k for n, k in kinds.items()}


def affected(dataset: str, family: str, nearest: set[str], losses: list[dict]) -> list[dict]:
    out = []
    for r in losses:
        statuses = dict(x.split("=") for x in r["statuses"].split(","))
        if (r["family"] != family or dataset not in statuses or not nearest
                or not nearest <= set(r["sister_copies"].split(","))):  # fmt: skip
            continue
        statuses[dataset] = "annotation_miss"
        out.append({k: r[k] for k in ("family", "method", "species_tree", "root", "branch",
                                      "verdict")}
                   | {"verdict_with_model": verdicts.loss_verdict(statuses)})  # fmt: skip
    return out


def _tsv(path: Path) -> list[dict]:
    with Path(path).open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _write(path: Path, fields: list[str], rows: list[dict]) -> None:
    with path.open("w", newline="") as handle:
        out = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n",
                             extrasaction="ignore")  # fmt: skip
        out.writeheader()
        out.writerows(rows)


def prepare(root: Path, work: Path) -> None:
    collect = _load("collect")
    p = collect._params(root)["s09_loss_verification"]
    rows = {r["locus"]: r for r in _tsv(root / "results/s09_loss_verification/loci.tsv")}
    family_of, candidates = collect._query_family(root), collect._candidates(root)
    entries = {r["key"]: Path(r["entry"])
               for r in _tsv(root / "data/interim/s09_loss_verification/entries.tsv")}  # fmt: skip
    out = []
    with (work / "models.faa").open("w") as handle:
        for t in collect.genomes.targets(root):
            g = collect.Genome(t, entries[t.key], p)
            mine = [(n, x.model) for n, x in zip(g.names(), g.loci, strict=True)
                    if looked_at(rows[n])]  # fmt: skip
            if not mine:
                continue
            statuses: dict[str, str] = {}
            for f in candidates:
                statuses |= classify.gene_statuses(candidates[f], t.dataset_id, t.source)
            genes = defaultdict(list)
            for x in classify.gff_genes(t.gff, t.source, statuses):
                genes[x.scaffold].append(x)
            for name, rep in mine:
                r = rows[name]
                models = [m for m in g.models if family_of[m.query] == r["family"]]
                found = intact(rep, models, genes[rep.scaffold], p["min_coverage"],
                               p["locus_overlap"])  # fmt: skip
                if not found:
                    continue
                best = found[0]
                handle.write(f">{name}\n{best.protein}\n")
                out.append({**r, "locus_call": r["call"], "hidden_models": len(found),
                            "best_query": best.query, "best_start": best.start,
                            "best_end": best.end, "best_qstart": best.qstart,
                            "best_qend": best.qend, "best_qlen": best.qlen,
                            "best_score": best.score})  # fmt: skip
    _write(work / "models.tsv", [f for f in MODELS if f not in (
        "call", "call_by_gene", "nearest", "top")], out)  # fmt: skip


def report(root: Path, work: Path, out: Path) -> None:
    collect = _load("collect")
    out.mkdir(parents=True, exist_ok=True)
    s09 = root / "data/interim/s09_loss_verification"
    kinds = {r["name"]: r["kind"] for r in _tsv(s09 / "subjects.tsv")}
    genes = {f"{c['dataset_id']}__{c['source']}__{c['protein']}":
             (c["dataset_id"], c["source"], c["gene"])
             for rows in collect._candidates(root).values() for c in rows}  # fmt: skip
    by_gene, family_of = gene_kinds(kinds, genes), collect._query_family(root)
    hits: dict[str, dict[str, float]] = defaultdict(dict)
    for line in (work / "blastp.tsv").read_text().splitlines():
        q, s, score = line.split("\t")
        hits[q][s] = max(float(score), hits[q].get(s, 0.0))
    losses = _tsv(root / "results/s09_loss_verification/losses.tsv")
    robust = {(r["family"], r["branch"]): r["robust"] for r in
              _tsv(root / "results/s09_loss_verification/branch_verdicts.tsv")}  # fmt: skip
    models, changed = [], []
    for r in _tsv(work / "models.tsv"):
        best = list(hits[r["locus"]].items())
        near = classify.nearest(best, {c for c, f in family_of.items() if f == r["family"]})
        top = max((x for _, x in best), default=None)
        r |= {"call": classify.family_call(best, kinds),
              "call_by_gene": classify.family_call(best, by_gene),
              "nearest": ",".join(sorted(near)),
              "top": ",".join(sorted(s for s, x in best if x == top))}  # fmt: skip
        models.append(r)
        if r["call_by_gene"] == "family":
            changed += [x | {"locus": r["locus"], "call": r["call"],
                             "call_by_gene": r["call_by_gene"],
                             "robust": robust.get((x["family"], x["branch"]), "0")}
                        for x in affected(r["dataset_id"], r["family"], near, losses)]  # fmt: skip
    _write(out / "models.tsv", MODELS, models)
    _write(out / "losses.tsv", LOSSES, changed)


def main(argv: list[str]) -> int:
    command, *paths = argv
    {"prepare": prepare, "report": report}[command](*map(Path, paths))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
