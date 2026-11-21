#!/usr/bin/env python3
"""Checks on a finished s05_gene_trees run, from its outputs (design system §1).

    checks.py --root . --run logs/s05_gene_trees/<run_id> \\
        --out docs/reports/s05_gene_trees/checks/run_checks.tsv

One row per check: family, check, expected, observed, pass ("info" rows only report). Exits 1 if
any check fails.

- run: the provenance record says success from a clean working tree;
- per family: every tree (three ML, NJ, MrBayes consensus, rooted) holds exactly the gene set;
  the robust-node table has one row per split of the gappyout ML tree, and a robust node is
  resolved and in all three trees; the MrBayes run stopped by its rule or at its cap, not beyond;
  every root listed has its rooted tree; the AU table holds the ML tree;
- per family, when the MrBayes cache entry is given: MrBayes sampled every robust node, and the
  two runs agree on each of them (standard deviation of its split frequency between runs at most
  `max_split_sd`; agreement.py), with a per-node table and the SD of all splits by posterior;
- info: ASDSF, ESS and convergence of MrBayes; robust and alignment-sensitive node counts.

Standard library only.
"""

import argparse
import csv
import json
import sys
import tomllib
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "s03_homologs"))
sys.path.insert(0, str(HERE.parent / "s04_alignment"))
from agreement import robust_agreement, sd_by_support, summary  # noqa: E402
from names import read_names  # noqa: E402
from tree import leaf_names, parse_newick, splits  # noqa: E402

FIELDS = ["family", "check", "expected", "observed", "pass"]
TREES = ("ml_untrimmed.treefile", "ml_gappyout.treefile", "ml_automated1.treefile",
         "nj.treefile", "bayes.con.tre")  # fmt: skip


def _row(family, check, expected, observed, ok: bool | None) -> dict:
    verdict = "info" if ok is None else ("yes" if ok else "no")
    return {"family": family, "check": check, "expected": expected, "observed": observed,
            "pass": verdict}  # fmt: skip


def _tsv(path: Path) -> list[dict]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _write(path: Path, rows: list[dict], keys: tuple[str, ...]) -> None:
    lines = ["\t".join("" if r[k] is None else str(r[k]) for k in keys) for r in rows]
    path.write_text("\n".join(["\t".join(keys), *lines]) + "\n")


def run_checks(run_dir: Path) -> list[dict]:
    record = json.loads((run_dir / "provenance.json").read_text())
    clean = record.get("status") == "success" and record.get("git_dirty") is False
    observed = f"status {record.get('status')}, git_dirty {record.get('git_dirty')}"
    return [_row("", "run succeeded from a clean tree", "status success, git_dirty False",
                 observed, clean)]  # fmt: skip


def mrbayes_entry(cache: Path, nexus: Path) -> Path:
    """The cache entry that ran this MrBayes input (its mb.nex is the same file)."""
    text = nexus.read_text()
    [entry] = [e.parent for e in sorted(cache.glob("*/mb.nex")) if e.read_text() == text]
    return entry


def agreement_checks(family: str, robust: list[dict], names: dict[str, str], mrbayes: Path,
                     max_sd: float, out: Path | None) -> list[dict]:  # fmt: skip
    rows = robust_agreement(robust, (mrbayes / "mb.nex.parts").read_text(),
                            (mrbayes / "mb.nex.tstat").read_text(),
                            (mrbayes / "mb.nex").read_text(), names)  # fmt: skip
    if out is not None:
        out.parent.mkdir(parents=True, exist_ok=True)
        _write(out, rows, ("split", "pp", "sd", "min", "max"))
        classes = sd_by_support((mrbayes / "mb.nex.tstat").read_text())
        _write(out.with_name(f"{out.stem}_by_support.tsv"), classes,
               ("pp_from", "pp_to", "splits", "mean_sd", "max_sd"))  # fmt: skip
    s = summary(rows, max_sd)
    observed = f"max SD {s['max_sd']}, {s['over']} over, min PP {s['min_pp']}"
    return [_row(family, "MrBayes sampled every robust node", 0, s["missing"], not s["missing"]),
            _row(family, "robust nodes agree between the MrBayes runs", f"SD <= {max_sd}",
                 observed, s["over"] == 0)]  # fmt: skip


def family_checks(
    s04: Path, s05: Path, family: str, cap: int, mrbayes: Path | None = None,
    max_sd: float = 0.01, agreement_out: Path | None = None,
) -> list[dict]:  # fmt: skip
    d = s05 / family
    names = read_names(s04 / family / "names.tsv")
    gene_set = set(names.values())
    rows = []
    roots = _tsv(d / "rooting.tsv")[0]["roots"].split(",")
    rooted = [f"rooted_{r}.treefile" for r in roots if (d / f"rooted_{r}.treefile").exists()]
    trees = [*TREES, *rooted]
    wrong = [t for t in trees if set(leaf_names(parse_newick((d / t).read_text()))) != gene_set]
    rows.append(_row(family, "every tree holds exactly the gene set", 0, ",".join(wrong) or 0,
                     not wrong))  # fmt: skip
    missing = [r for r in roots if not (d / f"rooted_{r}.treefile").exists()]
    rows.append(_row(family, "a rooted tree for every root", ",".join(roots),
                     ",".join(missing) or "all present", not missing))  # fmt: skip

    robust = _tsv(d / "robust_nodes.tsv")
    ml_splits = splits(parse_newick((d / "ml_gappyout.treefile").read_text()))
    rows.append(_row(family, "robust-node table covers the gappyout ML splits", len(ml_splits),
                     len(robust), len(robust) == len(ml_splits)))  # fmt: skip
    bad = [r["split"] for r in robust if r["robust"] == "yes"
           and not (r["resolved"] == r["in_bayes"] == r["in_nj"] == "yes")]  # fmt: skip
    rows.append(_row(family, "robust nodes are resolved and in all three trees", 0, len(bad),
                     not bad))  # fmt: skip
    if mrbayes is not None:
        rows += agreement_checks(family, robust, names, mrbayes, max_sd, agreement_out)

    [diag] = _tsv(d / "mrbayes_diagnostics.tsv")
    generations = int(diag["generations"])
    rows.append(_row(family, "MrBayes stopped by its rule or at its cap", f"<= {cap}",
                     f"{generations} ({diag['stopped_by']})",
                     generations <= cap and diag["stopped_by"] in ("cap", "stoprule")))  # fmt: skip
    au = _tsv(d / "au.tsv")
    held = ",".join(r["hypothesis"] for r in au)
    rows.append(_row(family, "AU table holds the ML tree", "ml", held, "ml" in held.split(",")))

    summary = f"{diag['asdsf']} / {diag['min_ess']} / {diag['converged']}"
    rows.append(_row(family, "MrBayes final ASDSF / min ESS / converged", "", summary, None))
    rows.append(_row(family, "robust nodes", "", sum(r["robust"] == "yes" for r in robust), None))
    sensitive = d / "sensitive_splits.tsv"
    if sensitive.exists():
        count = sum(r["sensitive"] == "yes" for r in _tsv(sensitive))
        rows.append(_row(family, "alignment-sensitive splits", "", count, None))
    return rows


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--run", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args(argv)
    params = tomllib.loads((args.root / "config/params.toml").read_text())
    step = params["s05_gene_trees"]
    rows = run_checks(args.run)
    for family in params["s03_homologs"]["families"]:
        s04, s05 = args.root / "results/s04_alignment", args.root / "results/s05_gene_trees"
        nexus = args.root / "data/interim/s05_gene_trees" / family / "mb.nex"
        entry = mrbayes_entry(args.root / "data/cache/s05_gene_trees", nexus)
        rows += family_checks(s04, s05, family, step["mrbayes_ngen"][family], entry,
                              step["max_split_sd"],
                              args.out.parent / "robust_agreement" / f"{family}.tsv")  # fmt: skip
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text("\t".join(FIELDS) + "\n" + "".join(
        "\t".join(str(r[f]) for f in FIELDS) + "\n" for r in rows))  # fmt: skip
    failed = [r for r in rows if r["pass"] == "no"]
    for r in rows:
        print("\t".join(str(r[f]) for f in FIELDS))
    print(f"{len(rows) - len(failed)} of {len(rows)} rows pass or report; {len(failed)} failed")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
