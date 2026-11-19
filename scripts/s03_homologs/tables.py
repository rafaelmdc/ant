#!/usr/bin/env python3
"""Summary tables of s03_homologs, from each family's decision log (candidates.tsv).

- copy_number.tsv: per dataset and family, analysed members (of which fragments, uncertain and
  repeated-domain), extra-domain members kept out of the analysis, and BUSCO completeness.
- names_vs_homology.tsv: RefSeq product names of every candidate with the family domain, beside
  its status, to show whether names track homology.
- annotation_comparison.tsv: GAGA vs RefSeq member counts for the ants annotated by both.
- locus_comparison.tsv: in the ants sharing an assembly, each locus classed as matching, split,
  merged, complex, GAGA-only, RefSeq-only or not comparable. No count is changed (PDR).
- step9_queue.tsv: everything the Step 9 genome search must check, with a reason: absent,
  extra_domain_in_family, repeated_domain, refseq_only_locus (shared assembly), refseq_surplus
  (different assembly, RefSeq has more members), fragment_in_gaga (RefSeq has a complete copy).
Standard library only.
"""

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import context  # noqa: E402
from consistency import scan_fasta  # noqa: E402
from genes import gene_spans, refseq_products  # noqa: E402
from loci import LocusGroup, compare_loci, sequence_map  # noqa: E402

COPY_FIELDS = [
    "dataset_id", "source", "role", "species", "family", "members", "fragments", "uncertain",
    "repeated_domain", "extra_domain_members", "busco_complete", "busco_below_threshold",
]  # fmt: skip
NAME_FIELDS = ["dataset_id", "protein", "product", "family", "status"]
PAIR_FIELDS = [
    "dataset_id", "species", "family", "gaga_members", "refseq_members", "difference",
    "pct_gaga_bp_identical", "shared_assembly",
]  # fmt: skip
LOCUS_FIELDS = ["dataset_id", "family", "gaga_genes", "refseq_genes", "class"]
QUEUE_FIELDS = ["dataset_id", "source", "family", "reason", "item", "detail"]
COUNTED = ("included", "excluded:extra_domain_in_family")  # gene copies, analysed or not


def _is(row: dict, flag: str) -> bool:
    return flag in row["flags"].split(";")


def _flagged(rows: list[dict], flag: str) -> int:
    return sum(flag in r["flags"].split(";") for r in rows if r["status"] == "included")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    args = parser.parse_args(argv)
    ctx = context.load(args.root)
    root, out = ctx.root, args.out_dir
    families = list(ctx.params["families"])
    log = {f: context.read_tsv(out / f / "candidates.tsv") for f in families}
    busco = {
        (r["source"], r["dataset_id"]): r
        for r in context.read_tsv(root / "results/s02_busco_qc/busco_summary.tsv")
    }
    genomes = {
        r["dataset_id"]: r
        for r in context.read_tsv(root / "results/s01_download/genome_comparison.tsv")
    }

    copies, queue, names, pairs, loci_rows = [], [], [], [], []
    for d in ctx.datasets:
        b = busco.get((d.source, d.dataset_id), {})
        for f in families:
            mine = [r for r in log[f] if (r["dataset_id"], r["source"]) == (d.dataset_id, d.source)]
            members = [r for r in mine if r["status"] == "included"]
            extra = [r for r in mine if r["status"] == "excluded:extra_domain_in_family"]
            copies.append(
                {
                    "dataset_id": d.dataset_id,
                    "source": d.source,
                    "role": d.role,
                    "species": ctx.species.get((d.dataset_id, d.role), ""),
                    "family": f,
                    "members": len(members),
                    "fragments": _flagged(mine, "fragment"),
                    "uncertain": _flagged(mine, "uncertain"),
                    "repeated_domain": _flagged(mine, "repeated_domain"),
                    "extra_domain_members": len(extra),
                    "busco_complete": b.get("complete", ""),
                    "busco_below_threshold": b.get("below_threshold", ""),
                }  # fmt: skip
            )
            base = {"dataset_id": d.dataset_id, "source": d.source, "family": f}
            if not members:
                detail = f"BUSCO {b.get('complete', '?')}% complete"
                queue.append({**base, "reason": "absent", "item": "", "detail": detail})
            for r in extra:
                queue.append({**base, "reason": "extra_domain_in_family", "item": r["protein"],
                              "detail": r["extra_domains"]})  # fmt: skip
            for r in members:
                if "repeated_domain" in r["flags"].split(";"):
                    queue.append({**base, "reason": "repeated_domain", "item": r["protein"],
                                  "detail": "two or more family-domain copies"})  # fmt: skip
        if d.source == "refseq":
            named = [(f, r) for f in families for r in log[f]
                     if r["dataset_id"] == d.dataset_id and r["source"] == "refseq"
                     and r["has_domain"] == "yes"]  # fmt: skip
            if named:
                products = refseq_products(context.files(ctx, d)["protein"])
                names += [
                    {"dataset_id": d.dataset_id, "protein": r["protein"],
                     "product": products.get(r["protein"], ""), "family": f, "status": r["status"]}
                    for f, r in named
                ]  # fmt: skip

    by_key = {(d.dataset_id, d.source): d for d in ctx.datasets}
    minimum = float(ctx.params["shared_assembly_min_pct"])
    for d in ctx.datasets:
        r_dataset = by_key.get((d.dataset_id, "refseq"))
        if d.source != "gaga" or r_dataset is None or r_dataset.role != "refseq_comparison":
            continue
        pct = genomes.get(d.dataset_id, {}).get("pct_gaga_bp_identical", "")
        shared = pct != "" and float(pct) >= minimum
        seqmap = None
        for f in families:
            g_rows = [
                r for r in log[f] if r["dataset_id"] == d.dataset_id and r["source"] == "gaga"
            ]
            r_rows = [
                r for r in log[f] if r["dataset_id"] == d.dataset_id and r["source"] == "refseq"
            ]
            g_n = sum(r["status"] == "included" for r in g_rows)
            r_n = sum(r["status"] == "included" for r in r_rows)
            pairs.append(
                {
                    "dataset_id": d.dataset_id,
                    "species": ctx.species.get((d.dataset_id, d.role), ""),
                    "family": f,
                    "gaga_members": g_n,
                    "refseq_members": r_n,
                    "difference": r_n - g_n,
                    "pct_gaga_bp_identical": pct,
                    "shared_assembly": "yes" if shared else "no",
                }  # fmt: skip
            )
            base = {"dataset_id": d.dataset_id, "source": "gaga", "family": f}
            g_inc = [r for r in g_rows if r["status"] == "included"]
            r_inc = [r for r in r_rows if r["status"] == "included"]
            r_complete = [r for r in r_inc if not _is(r, "fragment")]
            if not shared:
                # PDR: a copy absent or fragmented in GAGA but intact in RefSeq goes to Step 9.
                # With different assemblies the copies cannot be paired, so every RefSeq member
                # is queued when RefSeq has more, and every GAGA fragment when RefSeq has a
                # complete copy.
                if r_n > g_n:
                    queue += [
                        {**base, "reason": "refseq_surplus", "item": r["protein"],
                         "detail": f"RefSeq {r_n} vs GAGA {g_n} members (different assembly)"}
                        for r in r_inc
                    ]  # fmt: skip
                if r_complete:
                    queue += [
                        {**base, "reason": "fragment_in_gaga", "item": g["protein"],
                         "detail": "fragment in GAGA; RefSeq has a complete copy"}
                        for g in g_inc if _is(g, "fragment")
                    ]  # fmt: skip
                continue
            g_files, r_files = context.files(ctx, d), context.files(ctx, r_dataset)
            if seqmap is None:
                seqmap = sequence_map(
                    scan_fasta(g_files["genome"], True)[1], scan_fasta(r_files["genome"], True)[1]
                )
            for group in _loci(g_rows, r_rows, g_files, r_files, seqmap):
                loci_rows.append(
                    {
                        "dataset_id": d.dataset_id,
                        "family": f,
                        "gaga_genes": ";".join(group.gaga_genes),
                        "refseq_genes": ";".join(group.refseq_genes),
                        "class": group.klass,
                    }
                )
                if group.klass == "refseq_only":
                    queue += [
                        {**base, "reason": "refseq_only_locus", "item": gene,
                         "detail": "found only in RefSeq, on the shared assembly"}
                        for gene in group.refseq_genes
                    ]  # fmt: skip
                complete_here = [r for r in r_complete if r["gene"] in group.refseq_genes]
                if complete_here:
                    queue += [
                        {**base, "reason": "fragment_in_gaga", "item": g["protein"],
                         "detail": f"fragment in GAGA; RefSeq {complete_here[0]['gene']} is "
                         "complete at the same locus"}
                        for g in g_inc
                        if g["gene"] in group.gaga_genes and _is(g, "fragment")
                    ]  # fmt: skip

    context.write_tsv(out / "copy_number.tsv", copies, COPY_FIELDS)
    context.write_tsv(out / "names_vs_homology.tsv", names, NAME_FIELDS)
    context.write_tsv(out / "annotation_comparison.tsv", pairs, PAIR_FIELDS)
    context.write_tsv(out / "locus_comparison.tsv", loci_rows, LOCUS_FIELDS)
    context.write_tsv(out / "step9_queue.tsv", queue, QUEUE_FIELDS)
    print(f"tables: {len(copies)} copy-number rows, {len(queue)} Step 9 items")
    return 0


def _loci(g_rows, r_rows, g_files, r_files, seqmap) -> list[LocusGroup]:
    """Locus groups of one family's gene copies (analysed or extra-domain) in one ant."""
    g_genes = sorted({r["gene"] for r in g_rows if r["status"] in COUNTED})
    r_genes = sorted({r["gene"] for r in r_rows if r["status"] in COUNTED})
    g_spans, r_spans = gene_spans(g_files["gff"], "gaga"), gene_spans(r_files["gff"], "refseq")
    groups = [LocusGroup((g,), (), "not_comparable") for g in g_genes if g not in g_spans]
    groups += [LocusGroup((), (r,), "not_comparable") for r in r_genes if r not in r_spans]
    return groups + compare_loci(
        {g: g_spans[g] for g in g_genes if g in g_spans},
        {r: r_spans[r] for r in r_genes if r in r_spans},
        seqmap,
    )


if __name__ == "__main__":
    sys.exit(main())
