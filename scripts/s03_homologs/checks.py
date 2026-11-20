#!/usr/bin/env python3
"""Checks on a finished s03_homologs run, from its outputs (design system §1; PDR, Step 3 rules).

    checks.py --root . --run logs/s03_homologs/<run_id> \\
        --out docs/reports/s03_homologs/checks/run_checks.tsv

One row per check: what is checked, what is expected, what was found, and pass or fail. Rows with
pass "info" only count. Exits 1 if any check fails. Standard library only.

- run: the provenance record says success from a clean working tree;
- per family: in-anchors inside and out-anchors outside the anchored clade of the step's tree;
  defining support at or above the method's threshold; every logged hit has a status and a rule;
  the family FASTA holds exactly the included members of the analysed datasets, and the
  copy-number table counts the same members;
- S. invicta: the RefSeq models of the venom references (Sol i 3, Sol i 1) are included, and the
  GAGA model chosen for the same gene has the reference model's length (the representative file
  had a truncated Ag5 and an extended PLA1 model; PDR, Data and annotation);
- counts per status and per Step 9 reason (info).
"""

import argparse
import json
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import context  # noqa: E402
from search import read_fasta  # noqa: E402
from tree import AnchorError, anchored_family, leaf_names, parse_newick  # noqa: E402

FIELDS = ["family", "check", "expected", "observed", "pass"]
# Venom reference -> its RefSeq model in S. invicta (NCBI-0002), as identified in the PDR.
KNOWN_MODELS = {
    "ag5": ("P35778 Sol i 3", "NCBI-0002", "NP_001291520.1"),
    "pla1": ("Q68KK0 Sol i 1", "NCBI-0002", "NP_001291510.1"),
}


def _row(family: str, check: str, expected, observed, ok: bool | None) -> dict:
    verdict = "info" if ok is None else ("yes" if ok else "no")
    return {"family": family, "check": check, "expected": expected, "observed": observed,
            "pass": verdict}  # fmt: skip


def run_checks(run_dir: Path) -> list[dict]:
    record = json.loads((run_dir / "provenance.json").read_text())
    observed = f"status {record.get('status')}, git_dirty {record.get('git_dirty')}"
    clean = record.get("status") == "success" and record.get("git_dirty") is False
    return [_row("", "run succeeded from a clean tree", "status success, git_dirty False",
                 observed, clean)]  # fmt: skip


def family_checks(ctx: context.Context, out: Path, family: str, known=KNOWN_MODELS) -> list[dict]:
    folder = out / family
    rows = []
    anchor_list = context.anchors(ctx, family)
    ins = {f"{context.ANCHOR}{a}" for role, a, _ in anchor_list if role == "in"}
    outs = {f"{context.ANCHOR}{a}" for role, a, _ in anchor_list if role == "out"}
    root = parse_newick((folder / "exploratory.treefile").read_text())
    bare = lambda names: ";".join(sorted(n.removeprefix(context.ANCHOR) for n in names))  # noqa: E731
    try:
        members = set(anchored_family(root, set(leaf_names(root)), ins, outs).members)
        outside = bare(outs & members) or "none inside"
    except AnchorError as error:  # an out-anchor among the in-anchors: no family
        members, outside = set(), str(error).replace(context.ANCHOR, "")
    rows.append(_row(family, "in-anchors inside the family", bare(ins), bare(ins & members),
                     ins <= members))  # fmt: skip
    rows.append(_row(family, "out-anchors outside the family", "none inside", outside,
                     outside == "none inside"))  # fmt: skip

    [summary] = context.read_tsv(folder / "family.tsv")
    support, minimum = summary["defining_support"], float(summary["min_support"])
    strong = bool(support) and float(support) >= minimum
    check = f"defining support ({summary['support_measure']})"
    rows.append(_row(family, check, f">= {minimum:g}", support or "no label", strong))

    log = context.read_tsv(folder / "candidates.tsv")
    unlabelled = sum(not (r["status"] and r["rule"]) for r in log)
    rows.append(_row(family, "every logged hit has a status and a rule", 0, unlabelled,
                     unlabelled == 0))  # fmt: skip
    analysed = {
        f"{r['dataset_id']}__{r['source']}__{r['protein']}"
        for r in log
        if r["status"] == "included" and r["role"] in context.ANALYSED
    }
    fasta = {name for name, _ in read_fasta(folder / f"{family}.faa")}
    rows.append(_row(family, "family FASTA = included members of analysed datasets",
                     len(analysed), len(fasta), fasta == analysed))  # fmt: skip
    copies = context.read_tsv(out / "copy_number.tsv")
    counted = sum(int(r["members"]) for r in copies
                  if r["family"] == family and r["role"] in context.ANALYSED)  # fmt: skip
    rows.append(_row(family, "copy-number table counts the FASTA's members", len(fasta), counted,
                     counted == len(fasta)))  # fmt: skip

    if family in known and known[family][1] not in {d.dataset_id for d in ctx.datasets}:
        rows.append(_row(family, f"S. invicta model of {known[family][0]}", "",
                         f"{known[family][1]} not in this sample", None))  # fmt: skip
    elif family in known:
        reference, dataset, model = known[family]
        by_protein = {(r["dataset_id"], r["source"], r["protein"]): r for r in log}
        hit = by_protein.get((dataset, "refseq", model))
        status = hit["status"] if hit else "not a hit"
        rows.append(_row(family, f"S. invicta RefSeq model of {reference} ({model})", "included",
                         status, status == "included"))  # fmt: skip
        gaga = [r for r in log if r["dataset_id"] == dataset and r["source"] == "gaga"
                and r["status"] == "included"]  # fmt: skip
        best = max(gaga, key=lambda r: float(r["bitscore"]), default=None)
        expected_len = hit["length"] if hit else "?"
        found = f"{best['protein']} {best['length']} aa" if best else "none"
        rows.append(_row(family, f"S. invicta GAGA model of {reference} (best-scoring member)",
                         f"{expected_len} aa", found,
                         bool(best and hit) and best["length"] == hit["length"]))  # fmt: skip

    for status, n in sorted(Counter(r["status"] for r in log).items()):
        rows.append(_row(family, f"hits with status {status}", "", n, None))
    return rows


def queue_counts(out: Path) -> list[dict]:
    queue = context.read_tsv(out / "step9_queue.tsv")
    counts = Counter((r["family"], r["reason"]) for r in queue)
    return [
        _row(f, f"Step 9 items: {reason}", "", n, None) for (f, reason), n in sorted(counts.items())
    ]


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--run", type=Path, required=True, help="logs/s03_homologs/<run_id>")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--results", type=Path, help="default: <root>/results/s03_homologs")
    args = parser.parse_args(argv)
    ctx = context.load(args.root)
    out = args.results or ctx.root / "results/s03_homologs"
    rows = run_checks(args.run)
    for family in ctx.params["families"]:
        rows += family_checks(ctx, out, family)
    rows += queue_counts(out)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    context.write_tsv(args.out, rows, FIELDS)
    failed = [r for r in rows if r["pass"] == "no"]
    for r in rows:
        print("\t".join(str(r[f]) for f in FIELDS))
    print(f"{len(rows) - len(failed)} of {len(rows)} rows pass or count; {len(failed)} failed")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
