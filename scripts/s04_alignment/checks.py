#!/usr/bin/env python3
"""Checks on a finished s04_alignment run, from its outputs (design system §1).

    checks.py --root . --run logs/s04_alignment/<run_id> \\
        --out docs/reports/s04_alignment/checks/run_checks.tsv

One row per check: family, check, expected, observed, pass. Exits 1 if any check fails.

- run: the provenance record says success from a clean working tree;
- per family: the safe-name table maps exactly the gene set's sequences; every version holds every
  gene-set sequence, once, with rows of equal length; the untrimmed alignment, without gaps, is
  the gene set's sequences unchanged.

Standard library only.
"""

import argparse
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "s03_homologs"))
from names import read_names  # noqa: E402
from search import read_fasta  # noqa: E402

FIELDS = ["family", "check", "expected", "observed", "pass"]
VERSIONS = ("untrimmed", "gappyout", "automated1")


def _row(family: str, check: str, expected, observed, ok: bool) -> dict:
    return {"family": family, "check": check, "expected": expected, "observed": observed,
            "pass": "yes" if ok else "no"}  # fmt: skip


def run_checks(run_dir: Path) -> list[dict]:
    record = json.loads((run_dir / "provenance.json").read_text())
    clean = record.get("status") == "success" and record.get("git_dirty") is False
    observed = f"status {record.get('status')}, git_dirty {record.get('git_dirty')}"
    return [_row("", "run succeeded from a clean tree", "status success, git_dirty False",
                 observed, clean)]  # fmt: skip


def family_checks(s03: Path, s04: Path, family: str) -> list[dict]:
    gene_set = dict(read_fasta(s03 / family / f"{family}.faa"))
    back = read_names(s04 / family / "names.tsv")
    rows = [_row(family, "names table maps the gene set", len(gene_set), len(back),
                 set(back.values()) == set(gene_set))]  # fmt: skip
    for version in VERSIONS:
        records = read_fasta(s04 / family / f"{version}.aln")
        names = [back.get(name, name) for name, _ in records]
        rows.append(_row(family, f"{version} holds every gene-set sequence", len(gene_set),
                         len(set(names)), sorted(names) == sorted(gene_set)))  # fmt: skip
        widths = {len(seq) for _, seq in records}
        rows.append(_row(family, f"{version} rows have equal length", 1, len(widths),
                         len(widths) == 1))  # fmt: skip
    changed = sum(gene_set.get(back.get(name, name), "") != seq.replace("-", "")
                  for name, seq in read_fasta(s04 / family / "untrimmed.aln"))  # fmt: skip
    rows.append(_row(family, "untrimmed without gaps is the gene set", 0, changed, changed == 0))
    return rows


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--run", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--families", default="ag5,pla1")
    args = parser.parse_args(argv)
    rows = run_checks(args.run)
    for family in args.families.split(","):
        rows += family_checks(args.root / "results/s03_homologs",
                              args.root / "results/s04_alignment", family)  # fmt: skip
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text("\t".join(FIELDS) + "\n" + "".join(
        "\t".join(str(r[f]) for f in FIELDS) + "\n" for r in rows))  # fmt: skip
    failed = [r for r in rows if r["pass"] == "no"]
    for r in rows:
        print("\t".join(str(r[f]) for f in FIELDS))
    print(f"{len(rows) - len(failed)} of {len(rows)} checks pass")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
