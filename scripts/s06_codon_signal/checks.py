#!/usr/bin/env python3
"""Checks on a finished s06_codon_signal run, from its outputs (design system §1).

    checks.py --root . --run logs/s06_codon_signal/<run_id> \\
        --out docs/reports/s06_codon_signal/checks/run_checks.tsv

One row per check: check, expected, observed, pass ("info" rows only report). Exits 1 if any check
fails. Per family: the codon alignment holds the kept copies, is 3 x the Step 4 gappyout columns
and translates back to them (gapped codons counted); both nucleotide trees hold its copies; every
copy's species is a species-tree taxon. Then: the comparison has every family, data type and
species tree, and the decision one row per family; whether the decision stands at every tied
root is reported. Standard library only.
"""

import argparse
import csv
import importlib.util
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "s03_homologs"))
import codons  # noqa: E402

# compare.py by path: Steps 5 and 7 have modules of the same name.
_spec = importlib.util.spec_from_file_location("s06_compare", HERE / "compare.py")
compare = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(compare)
from tree import leaf_names, parse_newick  # noqa: E402

FIELDS = ["check", "expected", "observed", "pass"]


def _row(check: str, expected, observed, ok: bool | None) -> dict:
    verdict = "info" if ok is None else ("yes" if ok else "no")
    return {"check": check, "expected": expected, "observed": observed, "pass": verdict}


def _tsv(path: Path) -> list[dict]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _family(out: Path, s04: Path, family: str, taxa: set[str]) -> list[dict]:
    d, a = out / family, s04 / family
    match = _tsv(d / "cds_match.tsv")
    kept = {r["name"] for r in match if r["kept"] == "yes"}
    codon = codons.parse_fasta((d / "codon_gappyout.fna").read_text())
    names = dict(r.split("\t")[:2] for r in (a / "names.tsv").read_text().splitlines()[1:] if r)
    protein = [(names[n], s) for n, s in codons.parse_fasta((a / "gappyout.aln").read_text())]
    columns = len(protein[0][1])
    lengths = sorted({len(s) for _, s in codon})
    rows = [
        _row(f"{family}: copies in the codon alignment = kept copies", len(kept), len(codon),
             {n for n, _ in codon} == kept),
        _row(f"{family}: codon alignment = 3 x gappyout columns", 3 * columns,
             ",".join(map(str, lengths)), lengths == [3 * columns]),
    ]  # fmt: skip
    if lengths == [3 * columns]:
        mismatched = sum(int(r["mismatched_codons"]) for r in match if r["kept"] == "yes")
        text = lambda recs: "".join(f">{n}\n{s}\n" for n, s in recs)  # noqa: E731
        try:
            masked = codons.masked_codons(text(protein), text(codon))
            rows.append(_row(f"{family}: codons gapped (encode another residue)",
                             f"<= {mismatched}", masked, masked <= mismatched))  # fmt: skip
        except ValueError as error:
            rows.append(_row(f"{family}: codons gapped (encode another residue)",
                             f"<= {mismatched}", str(error), False))  # fmt: skip
    trees = {t: set(leaf_names(parse_newick((d / f"ml_{t}.treefile").read_text())))
             for t in ("nt", "nt12")}  # fmt: skip
    rows.append(_row(f"{family}: nucleotide trees hold the codon alignment's copies",
                     len(codon), ",".join(str(len(v)) for v in trees.values()),
                     all(v == {n for n, _ in codon} for v in trees.values())))  # fmt: skip
    outside = sorted(n for n, _ in codon if n.split("__")[0] not in taxa)
    rows.append(_row(f"{family}: every copy's species is in the species trees", 0,
                     len(outside), not outside))  # fmt: skip
    return rows


def run_checks(out: Path, s04: Path, taxa_tsv: Path, run_dir: Path) -> list[dict]:
    record = json.loads((run_dir / "provenance.json").read_text())
    clean = record.get("status") == "success" and record.get("git_dirty") is False
    rows = [_row("run succeeded from a clean tree", "success, clean",
                 f"{record.get('status')}, dirty={record.get('git_dirty')}", clean)]  # fmt: skip
    taxa = {r["dataset_id"] for r in _tsv(taxa_tsv)}
    families = sorted(p.name for p in out.iterdir() if (p / "cds_match.tsv").exists())
    for family in families:
        rows += _family(out, s04, family, taxa)
    comparison = _tsv(out / "comparison.tsv")
    combos = {(r["family"], r["data"], r["species_tree"]) for r in comparison}
    rows.append(_row("comparison rows = families x 3 data types x 2 species trees",
                     len(families) * 6, len(comparison),
                     len(comparison) == len(combos) == len(families) * 6))  # fmt: skip
    decision = _tsv(out / "decision.tsv")
    rows.append(_row("decision: one row per family", len(families), len(decision),
                     sorted(r["family"] for r in decision) == families))  # fmt: skip
    stands = compare.robust(comparison)
    for r in decision:
        rows.append(_row(f"{r['family']}: decision", "", f"{r['data']}: {r['reason']}", None))
        # Equally parsimonious roots can count supported nodes differently: report, not fail.
        rows.append(_row(f"{r['family']}: decision the same at every tied root", "yes",
                         "yes" if stands.get(r["family"]) else "no", None))  # fmt: skip
    return rows


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    for flag in ("root", "run", "out"):
        parser.add_argument(f"--{flag}", type=Path, required=True)
    a = parser.parse_args(argv)
    rows = run_checks(a.root / "results/s06_codon_signal", a.root / "results/s04_alignment",
                      a.root / "results/s07_species_tree/taxa.tsv", a.run)  # fmt: skip
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text("\t".join(FIELDS) + "\n" + "".join(
        "\t".join(str(r[f]) for f in FIELDS) + "\n" for r in rows))  # fmt: skip
    failed = [r for r in rows if r["pass"] == "no"]
    for r in rows:
        print("\t".join(str(r[f]) for f in FIELDS))
    print(f"{len(rows) - len(failed)} of {len(rows)} rows pass or report; {len(failed)} failed")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
