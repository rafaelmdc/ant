#!/usr/bin/env python3
"""Checks on a finished s07_species_tree run, from its outputs (design system §1).

    checks.py --root . --run logs/s07_species_tree/<run_id> \\
        --out docs/reports/s07_species_tree/checks/run_checks.tsv

One row per check: check, expected, observed, pass ("info" rows only report). Exits 1 if any check
fails. The checks: the run succeeded from a clean tree; every species tree (unrooted and rooted)
holds exactly the taxa of taxa.tsv; selected genes = used + excluded; the concatenation used
`concat_genes` genes; both trees are rooted on the outgroups; the comparison has its 3 pairs; the
decision is recorded. Standard library only.
"""

import argparse
import csv
import json
import sys
import tomllib
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "s03_homologs"))
from tree import leaf_names, parse_newick  # noqa: E402

FIELDS = ["check", "expected", "observed", "pass"]
TREES = ("concat.treefile", "astral.tre", "rooted/concat.tre", "rooted/astral.tre")


def _row(check: str, expected, observed, ok: bool | None) -> dict:
    verdict = "info" if ok is None else ("yes" if ok else "no")
    return {"check": check, "expected": expected, "observed": observed, "pass": verdict}


def _tsv(path: Path) -> list[dict]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _lines(path: Path) -> list[str]:
    return [line for line in path.read_text().splitlines() if line]


def run_checks(out: Path, run_dir: Path, concat_genes: int) -> list[dict]:
    record = json.loads((run_dir / "provenance.json").read_text())
    clean = record.get("status") == "success" and record.get("git_dirty") is False
    rows = [
        _row(
            "run succeeded from a clean tree",
            "status success, git_dirty False",
            f"status {record.get('status')}, git_dirty {record.get('git_dirty')}",
            clean,
        )
    ]
    taxa = {r["dataset_id"] for r in _tsv(out / "taxa.tsv")}
    for name in TREES:
        tips = leaf_names(parse_newick((out / name).read_text()))
        missing, extra = sorted(taxa - set(tips)), sorted(set(tips) - taxa)
        observed = f"{len(tips)} tips; missing {missing or '-'}; extra {extra or '-'}"
        ok = len(tips) == len(set(tips)) and not missing and not extra
        rows.append(_row(f"{name} holds the {len(taxa)} taxa", len(taxa), observed, ok))
    selected, used = _lines(out / "selected.txt"), _lines(out / "used.txt")
    excluded = [r["gene"] for r in _tsv(out / "excluded.tsv")]
    rows.append(_row("selected genes = used + excluded", len(selected),
                     f"{len(used)} used + {len(excluded)} excluded",
                     sorted(selected) == sorted(used + excluded)))  # fmt: skip
    n = len(_lines(out / "concat_genes.txt"))
    rows.append(_row("the concatenation used concat_genes genes", concat_genes, n,
                     n == concat_genes))  # fmt: skip
    for r in _tsv(out / "rooting.tsv"):
        side = r["outgroup_is_one_side"]
        rows.append(_row(f"{r['tree']} root on the {r['outgroups']} outgroups", "True", side,
                         side == "True"))  # fmt: skip
    comparison = _tsv(out / "comparison.tsv")
    rows.append(_row("comparison has the 3 pairs", 3, len(comparison), len(comparison) == 3))
    for r in comparison:
        rows.append(_row(f"RF {r['a']} vs {r['b']} ({r['shared_taxa']} shared taxa)", "",
                         f"{r['rf']} ({r['rf_normalised']})", None))  # fmt: skip
    decision = _tsv(out / "decision.tsv")
    rows.append(_row("decision recorded", 1, len(decision), len(decision) == 1))
    if decision:
        rows.append(_row("decision", "", f"{decision[0]['trees']}: {decision[0]['reason']}", None))
    return rows


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    for flag in ("root", "run", "out"):
        parser.add_argument(f"--{flag}", type=Path, required=True)
    a = parser.parse_args(argv)
    params = tomllib.loads((a.root / "config/params.toml").read_text())
    rows = run_checks(a.root / "results/s07_species_tree", a.run,
                      params["s07_species_tree"]["concat_genes"])  # fmt: skip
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
