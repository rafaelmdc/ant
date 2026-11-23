#!/usr/bin/env python3
"""Checks on a finished s08_reconciliation run, from its outputs (design system §1).

    checks.py --root . --run logs/s08_reconciliation/<run_id> \\
        --out docs/reports/s08_reconciliation/checks/run_checks.tsv

One row per check: check, expected, observed, pass ("info" rows only report). Exits 1 if any check
fails. Per family and analysis: the copies at every tip are the family's gene copies in that
species, and every branch of the species tree has a row. Every tree holds the family's copies, no
result holds a safe name, and every inferred loss is queued for the genome check with all the
species below its branch. Standard library only.
"""

import argparse
import csv
import json
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "s03_homologs"))
from tree import leaf_names, parse_newick  # noqa: E402

FIELDS = ["check", "expected", "observed", "pass"]
SAFE = re.compile(r"\bg\d{3,}_S\d{2,}|\bS\d{2}\b")


def _row(check: str, expected, observed, ok: bool | None) -> dict:
    verdict = "info" if ok is None else ("yes" if ok else "no")
    return {"check": check, "expected": expected, "observed": observed, "pass": verdict}


def _tsv(path: Path) -> list[dict]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _leaves(path: Path) -> set[str]:
    text = path.read_text().replace("*LOST", "")
    return set(leaf_names(parse_newick(text)))


def _family(family: str, out: Path, gene_tree: Path, branches: list[dict], events: list[dict],
            species_trees: dict[str, set[str]]) -> list[dict]:  # fmt: skip
    names = leaf_names(parse_newick(gene_tree.read_text()))
    genes = Counter(n.split("__")[0] for n in names)
    tips = {b["branch"]: b["members"] for b in branches if b["n_taxa"] == "1"}
    runs = defaultdict(dict)
    for r in events:
        key = (r["method"], r["mode"], r["species_tree"], r["root"], r["optimum"])
        runs[key][r["branch"]] = r
    wrong, incomplete = [], []
    for key, found in runs.items():
        wrong += [f"{'/'.join(key)}:{b}" for b, s in tips.items()
                  if b not in found or int(found[b]["copies"]) != genes[s]]  # fmt: skip
        if set(found) != species_trees[key[2]]:
            incomplete.append("/".join(key))
    trees = sorted((out / family).glob("*.nwk"))
    odd = [p.name for p in trees if p.name != "constrained.nwk" and _leaves(p) != set(names)]
    return [
        _row(f"{family}: analyses", "", len(runs), None),
        _row(f"{family}: copies at every tip = gene copies of that species", 0, len(wrong),
             bool(runs) and not wrong),
        _row(f"{family}: every branch of the species tree has a row in every analysis", 0,
             len(incomplete), bool(runs) and not incomplete),
        _row(f"{family}: every gene tree holds the Step 6 copies", len(names),
             f"{len(trees) - len(odd)} of {len(trees)} trees", bool(trees) and not odd),
    ]  # fmt: skip


def run_checks(root: Path, run_dir: Path) -> list[dict]:
    out = root / "results/s08_reconciliation"
    record = json.loads((run_dir / "provenance.json").read_text())
    clean = record.get("status") == "success" and record.get("git_dirty") is False
    rows = [_row("run succeeded from a clean tree", "success, clean",
                 f"{record.get('status')}, dirty={record.get('git_dirty')}", clean)]  # fmt: skip
    branches, events = _tsv(out / "branches.tsv"), _tsv(out / "events.tsv")
    by_tree = {t: {b["branch"] for b in branches if t in b["trees"].split(",")}
               for t in ("concat", "astral")}  # fmt: skip
    families = sorted(p.name for p in out.iterdir() if (p / "roots.tsv").exists())
    for family in families:
        gene_tree = root / f"results/s06_codon_signal/{family}/ml_nt.treefile"
        found = [e for e in events if e["family"] == family]
        rows += _family(family, out, gene_tree, branches, found, by_tree)
        roots = {r["root"] for r in _tsv(out / family / "roots.tsv")}
        ran = {e["root"] for e in found if e["method"] == "notung" and e["mode"] == "rearranged"}
        rows.append(_row(f"{family}: Notung ran on every root", ",".join(sorted(roots)),
                         ",".join(sorted(ran)), roots == ran))  # fmt: skip
        optima = [int(t["optima"]) for t in _tsv(out / "totals.tsv") if t["family"] == family] \
            if (out / "totals.tsv").exists() else []  # fmt: skip
        most = max(optima, default=1)
        rows.append(_row(f"{family}: most tied optima in one Notung run", "", most, None))
    members = {b["branch"]: set(b["members"].split(",")) for b in branches}
    queue = defaultdict(set)
    for r in _tsv(out / "losses_to_verify.tsv"):
        queue[(r["family"], r["branch"])].add(r["dataset_id"])
    losses = [r for r in _tsv(out / "robust.tsv") if r["event"] == "losses"]
    missing = [r for r in losses if queue[(r["family"], r["branch"])] != members[r["branch"]]]
    rows.append(_row("every inferred loss is queued with the species below its branch",
                     len(losses), len(losses) - len(missing), not missing))  # fmt: skip
    named = [str(p.relative_to(out)) for p in sorted(out.rglob("*"))
             if p.is_file() and p.suffix in (".tsv", ".nwk")
             and SAFE.search(p.read_text())]  # fmt: skip
    rows.append(_row("no result holds a safe name", 0, ",".join(named) or 0, not named))
    return rows


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    for flag in ("root", "run", "out"):
        parser.add_argument(f"--{flag}", type=Path, required=True)
    a = parser.parse_args(argv)
    rows = run_checks(a.root, a.run)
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
