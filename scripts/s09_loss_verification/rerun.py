#!/usr/bin/env python3
"""The one triggered rerun: the intact missed copies added to the gene sets (PDR, Step 9 rules).

    rerun.py trigger MISSED_COPIES          exit 3, saying so, when no sample genome holds one
    rerun.py copies ROOT OUT WORK           OUT/copies.tsv; WORK/<family>/<family>.faa, extra.fna
    rerun.py present ROOT OUT WORK          fails unless every copy is in every alignment and tree
    rerun.py compare ROOT OUT               OUT/comparison.tsv, OUT/branch_changes.tsv

A copy is named <dataset>__genome__<scaffold>_<start>. Standard library only.
"""

import csv
import importlib.util
import sys
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "s03_homologs"))
from tree import leaf_names, parse_newick  # noqa: E402


def _load(name: str, folder: str = "s09_loss_verification"):
    spec = importlib.util.spec_from_file_location(
        f"rerun_{name}", HERE.parent / folder / f"{name}.py"
    )
    module = importlib.util.module_from_spec(spec)
    sys.modules.setdefault(f"rerun_{name}", module)
    spec.loader.exec_module(module)
    return module


codons = _load("codons", "s06_codon_signal")
COMPLEMENT = str.maketrans("ACGTN", "TGCAN")
FAMILIES = ("ag5", "pla1")


def copies(missed: list[dict]) -> list[dict]:
    """All intact missed copies of the sample genomes, named by their place."""
    out = [{**r, "name": f"{r['dataset_id']}__genome__{r['scaffold']}_{r['start']}"}
           for r in missed if r["sample"] == "yes"]  # fmt: skip
    repeated = [n for n, k in Counter(r["name"] for r in out).items() if k > 1]
    if repeated:
        raise SystemExit(f"copies with the same name: {repeated}")
    return out


def spliced(scaffold: str, model) -> str:
    """The model's coding sequence, in reading order."""
    seq = "".join(scaffold[a - 1 : b] for a, b in model.cds).upper()
    return seq if model.strand == "+" else seq.translate(COMPLEMENT)[::-1]


def check_encodes(name: str, cds: str, protein: str) -> None:
    if codons.match(protein, [cds])["status"] != "exact":
        raise SystemExit(f"{name}: its coding sequence does not encode its protein")


def check_present(names: list[str], files: list[Path]) -> None:
    for path in files:
        text = path.read_text()
        held = ({line[1:].split()[0] for line in text.splitlines() if line.startswith(">")}
                if text.startswith(">") else
                set(leaf_names(parse_newick(text.replace("*LOST", "")))))  # fmt: skip
        absent = sorted(set(names) - held)
        if absent:
            raise SystemExit(f"{path}: without {absent}")


def branch_changes(before: list[dict], after: list[dict], labels: dict[str, str]) -> list[dict]:
    """The branches where the robust or highest count differs; 0 where a run has no row."""
    key = ("family", "event", "branch")
    old, new = ({tuple(r[k] for k in key): r for r in rows} for rows in (before, after))
    none = {"robust": "0", "max": "0"}
    out = []
    for k in sorted(old.keys() | new.keys()):
        a, b = old.get(k, none), new.get(k, none)
        if (a["robust"], a["max"]) != (b["robust"], b["max"]):
            out.append({**dict(zip(key, k, strict=True)), "label": labels.get(k[2], ""),
                        "robust": a["robust"], "max": a["max"],
                        "rerun_robust": b["robust"], "rerun_max": b["max"]})  # fmt: skip
    return out


def summary_rows(before, after, roots_before, roots_after, n_copies, stem: str) -> list[dict]:
    def robust_sum(rows, family, event):
        return sum(int(r["robust"]) for r in rows if (r["family"], r["event"]) == (family, event))

    def at_stem(rows, family):
        found = [r for r in rows if (r["family"], r["event"], r["branch"]) == (
            family, "losses", stem)]  # fmt: skip
        return f"{found[0]['robust']}/{found[0]['max']}" if found else "0/0"

    out = []
    for f in sorted(n_copies):
        pairs = [
            ("copies", *n_copies[f]),
            ("roots", ",".join(roots_before[f]), ",".join(roots_after[f])),
            *((f"robust {e}", robust_sum(before, f, e), robust_sum(after, f, e))
              for e in ("duplications", "losses")),
            ("Formicinae stem: losses, robust/highest", at_stem(before, f), at_stem(after, f)),
        ]  # fmt: skip
        out += [{"family": f, "item": i, "main": a, "rerun": b} for i, a, b in pairs]
    return out


def _tsv(path: Path) -> list[dict]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _write(path: Path, rows: list[dict], fields: list[str]) -> None:
    with path.open("w", newline="") as handle:
        out = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n",
                             extrasaction="ignore")  # fmt: skip
        out.writeheader()
        out.writerows(rows)


def _copies(root: Path, out: Path, work: Path) -> None:
    collect = _load("collect")
    chosen = copies(_tsv(root / "results/s09_loss_verification/missed_copies.tsv"))
    entries = root / "data/interim/s09_loss_verification/entries.tsv"
    wanted, sequences = {r["locus"] for r in chosen}, defaultdict(list)
    models, genome = {}, {}
    for g in collect._load_genomes(root, entries):
        for name, locus in zip(g.names(), g.loci, strict=True):
            if name in wanted:
                models[name], genome[name] = locus.model, g.target.genome
    for r in chosen:
        sequences[genome[r["locus"]]].append(r)
    for path, rows in sequences.items():
        need = {r["scaffold"] for r in rows}
        found = {n: s for n, s in collect.genomes.sequences(path) if n in need}
        for r in rows:
            r["cds"] = spliced(found[r["scaffold"]], models[r["locus"]])
            check_encodes(r["name"], r["cds"], r["protein"])
    (work / "extra.fna").write_text("".join(f">{r['name']}\n{r['cds']}\n" for r in chosen))
    _write(out / "copies.tsv", chosen, ["name", "locus", "family", "scaffold", "start", "end",
                                        "strand", "nearest", "protein", "cds"])  # fmt: skip
    for family in FAMILIES:
        (work / family).mkdir(parents=True, exist_ok=True)
        base = (root / f"results/s03_homologs/{family}/{family}.faa").read_text()
        (work / family / f"{family}.faa").write_text(
            base.rstrip("\n")
            + "\n"
            + "".join(f">{r['name']}\n{r['protein']}\n" for r in chosen if r["family"] == family)
        )


def _present(root: Path, out: Path, work: Path) -> None:
    for family in FAMILIES:
        names = [r["name"] for r in _tsv(out / "copies.tsv") if r["family"] == family]
        files = [out / family / n for n in ("untrimmed.aln", "gappyout.aln", "codon_gappyout.fna",
                                            "ml_nt.treefile")]  # fmt: skip
        trees = sorted((out / "s08_reconciliation" / family).glob("*.nwk"))
        check_present(names, files + [t for t in trees if t.name != "constrained.nwk"])


def _compare(root: Path, out: Path) -> None:
    tables = root / "docs/reports/s08_reconciliation/tables"
    new = out / "s08_reconciliation"
    before, after = _tsv(tables / "robust.tsv"), _tsv(new / "robust.tsv")
    branches = {b["branch"]: b["label"] for b in _tsv(new / "branches.tsv")}
    [stem] = [b for b, label in branches.items() if label == "Formicinae"]
    roots_before = {f: [r["root"] for r in _tsv(tables / f"roots_{f}.tsv")] for f in FAMILIES}
    roots_after = {f: [r["root"] for r in _tsv(new / f / "roots.tsv")] for f in FAMILIES}
    n = {f: tuple(len(leaf_names(parse_newick(p.read_text()))) for p in (
        root / f"results/s06_codon_signal/{f}/ml_nt.treefile", out / f / "ml_nt.treefile"))
        for f in FAMILIES}  # fmt: skip
    _write(out / "comparison.tsv",
           summary_rows(before, after, roots_before, roots_after, n, stem),
           ["family", "item", "main", "rerun"])  # fmt: skip
    _write(
        out / "branch_changes.tsv",
        branch_changes(before, after, branches),
        ["family", "event", "branch", "label", "robust", "max", "rerun_robust", "rerun_max"],
    )


def main(argv: list[str]) -> int:
    command, *paths = argv
    args = [Path(p) for p in paths]
    if command == "trigger":
        n = sum(r["sample"] == "yes" for r in _tsv(args[0]))
        if not n:
            print("no intact missed copy in a sample genome: no rerun")
            return 3
        print(f"intact missed copies in the sample genomes: {n}")
        return 0
    {"copies": _copies, "present": _present, "compare": _compare}[command](*args)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
