#!/usr/bin/env python3
"""Apply the Step 3 rules to one family's candidates (PDR, Step 3 rules).

Three stages, run by run.sh around the tools:
- extract: BLAST tables -> every hit protein with a safe name (candidates.faa, hits.tsv);
- filter: Pfam domains, SignalP and the gene maps -> pre-tree statuses and one protein per gene
  (stage.tsv), and the exploratory tree's input with the anchors (tree_input.faa);
- finish: the tree -> family membership, the decision log (candidates.tsv), the family FASTA and
  a family summary. If an out-anchor sits among the in-anchors, the pre-tree log is still
  written and the stage exits 2.
Every BLAST hit ends with a status and the rule that set it. Standard library only.
"""

import argparse
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import context  # noqa: E402
from choose import Candidate, choose, prefilter  # noqa: E402
from domains import DomainCall, domain_call, load_clans, parse_domtbl  # noqa: E402
from genes import gaga_genes, gene_of, refseq_genes  # noqa: E402
from search import Hit, leaf_name, parse_blast, read_fasta  # noqa: E402
from secretion import n_terminus_incomplete, parse_signalp  # noqa: E402
from tree import AnchorError, anchored_family, parse_newick, uncertain  # noqa: E402

HIT_FIELDS = [
    "leaf", "dataset_id", "source", "role", "protein", "length", "file_index", "evalue",
    "bitscore", "qstart", "qcov", "sstart",
]  # fmt: skip
STAGE_FIELDS = HIT_FIELDS + [
    "gene", "gene_source", "has_domain", "domain_coverage", "repeated_domain", "extra_domains",
    "signal_peptide", "n_terminus_incomplete", "status", "rule",
]  # fmt: skip
LOG_FIELDS = [
    "dataset_id", "source", "role", "protein", "gene", "gene_source", "length", "evalue",
    "bitscore", "qstart", "sstart", "qcov", "has_domain", "domain_coverage", "repeated_domain",
    "extra_domains", "signal_peptide", "n_terminus_incomplete", "in_family", "flags", "status",
    "rule",
]  # fmt: skip
FAMILY_FIELDS = [
    "family", "members", "support_measure", "defining_support", "weakly_supported", "min_support",
    "complete_domain_coverage", "in_anchors", "out_anchors",
]  # fmt: skip


def yes(value: bool) -> str:
    return "yes" if value else "no"


def write_fasta(path: Path, records: list[tuple[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("".join(f">{name}\n{seq}\n" for name, seq in records))


def extract(ctx: context.Context, interim: Path, family: str) -> int:
    rows, sequences = [], []
    for d in ctx.datasets:
        hits = parse_blast(interim / "blast" / family / f"{context.name(d)}.tsv")
        if not hits:
            continue
        found = set()
        for index, (protein, sequence) in enumerate(read_fasta(context.files(ctx, d)["protein"])):
            if protein not in hits:
                continue
            found.add(protein)
            leaf, hit = leaf_name(d.dataset_id, d.source, protein), hits[protein]
            rows.append(
                {
                    "leaf": leaf,
                    "dataset_id": d.dataset_id,
                    "source": d.source,
                    "role": d.role,
                    "protein": protein,
                    "length": len(sequence),
                    "file_index": index,
                    "evalue": hit.evalue,
                    "bitscore": hit.bitscore,
                    "qstart": hit.qstart,
                    "qcov": hit.qcov,
                    "sstart": hit.sstart,
                }  # fmt: skip
            )
            sequences.append((leaf, sequence))
        if found != set(hits):
            raise ValueError(
                f"{context.name(d)}: BLAST hits not in the proteome: {set(hits) - found}"
            )
    rows.sort(key=lambda r: r["leaf"])
    context.write_tsv(interim / family / "hits.tsv", rows, HIT_FIELDS)
    write_fasta(interim / family / "candidates.faa", sorted(sequences))
    print(f"extract {family}: {len(rows)} candidates")
    return 0


def _gene_maps(ctx: context.Context, keys: set[tuple[str, str]]) -> dict:
    maps = {}
    for d in ctx.datasets:
        if (d.dataset_id, d.source) in keys:
            f = context.files(ctx, d)
            maps[(d.dataset_id, d.source)] = (
                gaga_genes(f["gff"]) if d.source == "gaga" else refseq_genes(f["cds"])
            )
    return maps


def complete_bar(ctx: context.Context, folder: Path, family: str, clans: dict[str, str]) -> float:
    """Domain coverage a member needs to count as complete (PDR, Step 3 rules).

    `min_domain_coverage` times the lowest coverage among the family's in-anchors, which are
    complete proteins scored by the same hmmscan call (anchors.domtbl). A family whose model fits
    its anchors keeps the plain threshold; a family whose members diverge from the Pfam model is
    measured against what a known complete member covers.
    """
    hits = parse_domtbl(folder / "anchors.domtbl")
    pfam, overlap = ctx.params["pfam"][family], ctx.params["domain_copy_overlap"]
    coverages = {}
    for role, accession, _ in context.anchors(ctx, family):
        if role != "in":
            continue
        call = domain_call(hits.get(accession, []), pfam, clans, overlap)
        if not call.has_domain:
            raise ValueError(f"{family}: in-anchor {accession} has no {pfam} hit (anchors.domtbl)")
        coverages[accession] = call.coverage
    return round(ctx.params["min_domain_coverage"] * min(coverages.values()), 3)


def filter_(ctx: context.Context, interim: Path, family: str) -> int:
    folder = interim / family
    hits = context.read_tsv(folder / "hits.tsv")
    sequences = dict(read_fasta(folder / "candidates.faa"))
    domains = parse_domtbl(folder / "domains.domtbl")
    signal = parse_signalp(folder / "signalp/prediction_results.txt")
    missing = sorted(r["leaf"] for r in hits if r["leaf"] not in signal)
    if missing:
        raise ValueError(f"SignalP gave no prediction for: {', '.join(missing[:5])}")
    clans = load_clans(context.clans_path(ctx))
    maps = _gene_maps(ctx, {(r["dataset_id"], r["source"]) for r in hits})
    pfam, p = ctx.params["pfam"][family], ctx.params
    cands, passing = {}, []
    for r in hits:
        gene, gene_source = gene_of(r["protein"], maps[(r["dataset_id"], r["source"])])
        hit = Hit(
            float(r["evalue"]), float(r["bitscore"]), int(r["qstart"]), float(r["qcov"]),
            int(r["sstart"]),
        )  # fmt: skip
        c = Candidate(
            r["dataset_id"], r["source"], r["role"], r["protein"], gene, gene_source,
            int(r["length"]), int(r["file_index"]), hit,
            domain_call(domains.get(r["leaf"], []), pfam, clans, p["domain_copy_overlap"]),
            signal[r["leaf"]],
            n_terminus_incomplete(
                sequences[r["leaf"]], hit.qstart, hit.sstart, p["n_terminus_window"]
            ),
        )  # fmt: skip
        verdict = prefilter(c)
        if verdict:
            c.status, c.rule = verdict
        else:
            passing.append(c)
        cands[r["leaf"]] = c
    choose(passing, complete_bar(ctx, folder, family, clans))
    rows = [_stage_row(r, cands[r["leaf"]]) for r in hits]
    context.write_tsv(folder / "stage.tsv", rows, STAGE_FIELDS)
    selected = [(r["leaf"], sequences[r["leaf"]]) for r in rows if r["status"] == "selected"]
    tree_input = selected + [
        (f"{context.ANCHOR}{acc}", seq) for _, acc, seq in context.anchors(ctx, family)
    ]
    write_fasta(folder / "tree_input.faa", tree_input)
    print(f"filter {family}: {len(selected)} selected of {len(rows)}")
    return 0


def _stage_row(hit_row: dict, c: Candidate) -> dict:
    d: DomainCall = c.domain
    return {
        **hit_row, "gene": c.gene, "gene_source": c.gene_source, "has_domain": yes(d.has_domain),
        "domain_coverage": d.coverage, "repeated_domain": yes(d.repeated),
        "extra_domains": ";".join(d.extra), "signal_peptide": yes(c.signal_peptide),
        "n_terminus_incomplete": yes(c.n_incomplete), "status": c.status, "rule": c.rule,
    }  # fmt: skip


def finish(ctx: context.Context, interim: Path, out: Path, family: str) -> int:
    folder, target = interim / family, out / family
    rows = context.read_tsv(folder / "stage.tsv")
    anchor_list = context.anchors(ctx, family)
    ins = {f"{context.ANCHOR}{a}" for role, a, _ in anchor_list if role == "in"}
    outs = {f"{context.ANCHOR}{a}" for role, a, _ in anchor_list if role == "out"}
    known = {r["leaf"] for r in rows if r["status"] == "selected"} | ins | outs
    measure, min_support, tree_files = context.tree_method(ctx, family)
    label = measure.split(" (")[0]
    root = parse_newick((folder / "tree/exploratory.treefile").read_text())
    try:
        fam = anchored_family(root, known, ins, outs)
    except AnchorError as error:
        _write_log(target, rows)
        print(f"finish {family}: {error}", file=sys.stderr)
        return 2
    weak = uncertain(root, fam, ins, min_support)
    min_cov = complete_bar(ctx, folder, family, load_clans(context.clans_path(ctx)))
    for r in rows:
        r["in_family"], r["flags"] = "", ""
        if r["status"] != "selected":
            continue
        inside = r["leaf"] in fam.members
        r["in_family"] = yes(inside)
        if not inside:
            r["status"], r["rule"] = "excluded:outside_clade", "outside the anchored clade"
            continue
        flags = [
            name
            for name, on in (
                ("fragment", float(r["domain_coverage"]) < min_cov),
                ("uncertain", r["leaf"] in weak),
                ("repeated_domain", r["repeated_domain"] == "yes"),
            )
            if on
        ]
        r["flags"] = ";".join(flags)
        if r["extra_domains"]:
            r["status"] = "excluded:extra_domain_in_family"
            r["rule"] = (
                f"in the anchored clade but carries {r['extra_domains']} (single-domain rule)"
            )
        else:
            r["status"] = "included"
            r["rule"] = "in the anchored clade (" + (
                f"defining {label} support {fam.support:g})"
                if fam.support is not None
                else "defining split has no support label)"
            )
    _write_log(target, rows)
    sequences = dict(read_fasta(folder / "candidates.faa"))
    members = sorted(
        r["leaf"] for r in rows if r["status"] == "included" and r["role"] in context.ANALYSED
    )
    write_fasta(target / f"{family}.faa", [(leaf, sequences[leaf]) for leaf in members])
    candidates = [m for m in fam.members if not m.startswith(context.ANCHOR)]
    support = fam.support if fam.support is not None else ""
    context.write_tsv(
        target / "family.tsv",
        [
            {
                "family": family,
                "members": len(candidates),
                "support_measure": measure,
                "defining_support": support,
                "weakly_supported": yes(fam.support is None or fam.support < min_support),
                "min_support": min_support,
                "complete_domain_coverage": min_cov,
                "in_anchors": ";".join(sorted(ins)),
                "out_anchors": ";".join(sorted(outs)),
            }  # fmt: skip
        ],
        FAMILY_FIELDS,
    )
    for name in tree_files:
        shutil.copy2(folder / "tree" / name, target / name)
    included = sum(r["status"] == "included" for r in rows)
    print(f"finish {family}: {included} included; defining {label} support {support}")
    return 0


def _write_log(target: Path, rows: list[dict]) -> None:
    for r in rows:
        r.setdefault("in_family", "")
        r.setdefault("flags", "")
    context.write_tsv(
        target / "candidates.tsv", [{k: r[k] for k in LOG_FIELDS} for r in rows], LOG_FIELDS
    )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["datasets", "query", "extract", "filter", "finish"])
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--interim-dir", type=Path)
    parser.add_argument("--out-dir", type=Path)
    parser.add_argument("--family")
    args = parser.parse_args(argv)
    ctx = context.load(args.root)
    if args.stage == "datasets":  # for run.sh's BLAST loop: <source>_<key> TAB proteome
        for d in ctx.datasets:
            print(f"{context.name(d)}\t{context.files(ctx, d)['protein']}")
        return 0
    if args.family is None:
        parser.error(f"{args.stage} needs --family")
    if args.stage == "query":
        print(ctx.root / ctx.families[args.family]["default_query_fasta"])
        return 0
    if args.interim_dir is None:
        parser.error(f"{args.stage} needs --interim-dir")
    if args.stage == "extract":
        return extract(ctx, args.interim_dir, args.family)
    if args.stage == "filter":
        return filter_(ctx, args.interim_dir, args.family)
    if args.out_dir is None:
        parser.error("finish needs --out-dir")
    return finish(ctx, args.interim_dir, args.out_dir, args.family)


if __name__ == "__main__":
    sys.exit(main())
