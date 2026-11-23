#!/usr/bin/env python3
"""Duplications and losses per species-tree branch, from Notung and GeneRax (PDR, Step 8 rules).

    events.py inputs FAMILY GENE_TREE ALIGNMENT ROOTS_DIR OUT MODEL MIN_UFBOOT MIN_ALRT SPECIES...
    events.py histories LOG MAXTREES
    events.py generax-log LOG FAMILY
    events.py collect RESULTS INTERIM TAXA QUEUE SPECIES...

SPECIES is NAME=ROOTED_TREE. `inputs` writes a family's Notung and GeneRax input in safe names.
`histories` stops when Notung found more optimal rearrangements than it kept. `generax-log` stops
when GeneRax discarded the family. `collect` reads every run under INTERIM/<family>/ and writes
the tables of RESULTS (README.md, Outputs). Standard library only.
"""

import csv
import importlib.util
import re
import sys
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "s03_homologs"))
from tree import leaf_names, parse_newick  # noqa: E402


def _load(name: str):
    spec = importlib.util.spec_from_file_location(f"s08_{name}", HERE / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


branches, generax, notung = _load("branches"), _load("generax"), _load("notung")

EVENTS = ("duplications", "losses")
FIELDS = {
    "branches": ["branch", "label", "trees", "n_taxa", "members"],
    "events": ["family", "method", "mode", "species_tree", "root", "optimum", "branch",
               "duplications", "losses", "copies"],
    "robust": ["family", "event", "branch", "robust", "max", "depends_on"],
    "copy_numbers": ["family", "branch", "lowest", "highest"],
    "totals": ["family", "method", "mode", "species_tree", "root", "duplications", "losses",
               "optima"],
    "losses_to_verify": ["family", "branch", "dataset_id", "species", "robust_losses",
                         "max_losses", "depends_on", "in_step3_queue"],
}  # fmt: skip


def _depends_on(low: dict, trees: tuple[str, ...], absent: bool) -> list[str]:
    """What the counts of one branch depend on; `low` is (method, root, tree) -> lowest count."""
    found = []
    per_tree = defaultdict(lambda: defaultdict(list))
    for (method, _, tree), n in low.items():
        per_tree[tree][method].append(n)
    if any(not min(m["notung"]) <= n <= max(m["notung"])
           for m in per_tree.values() if m["notung"] for n in m["generax"]):  # fmt: skip
        found.append("method")
    if any(len(set(m["notung"])) > 1 for m in per_tree.values()):
        found.append("root")
    runs = {(method, root) for method, root, _ in low}
    if absent or any(len({low[(m, r, t)] for t in trees if (m, r, t) in low}) > 1 for m, r in runs):
        found.append("species_tree")
    return found


def robust(rows: list[dict], trees: tuple[str, ...], required: tuple[str, ...] = ()) -> list[dict]:
    """Per family, event and branch with any event: robust and highest counts, and why they
    differ. A branch without rows for a tree is absent from it. `required` methods must have run
    on every tree."""
    table = defaultdict(list)
    ran = defaultdict(set)
    for r in rows:
        if r["mode"] != "raw":
            table[(r["family"], r["branch"])].append(r)
            ran[r["family"]].add((r["method"], r["species_tree"]))
    for family, done in ran.items():
        for method in required:
            for tree in trees:
                if (method, tree) not in done:
                    raise ValueError(f"{family}: no {method} run on the {tree} tree")
    out = []
    for (family, branch), found in sorted(table.items()):
        for event in EVENTS:
            counts = defaultdict(list)
            for r in found:
                counts[(r["method"], r["root"], r["species_tree"])].append(int(r[event]))
            low = {k: min(v) for k, v in counts.items()}
            highest = max(max(v) for v in counts.values())
            if not highest:
                continue
            absent = {t for _, _, t in counts} != set(trees)
            lowest = 0 if absent else min(low.values())
            why = _depends_on(low, trees, absent) if highest > lowest else []
            if highest > lowest and not why:
                why = ["optimum"]
            out.append({"family": family, "event": event, "branch": branch, "robust": lowest,
                        "max": highest, "depends_on": ",".join(why)})  # fmt: skip
    return out


def to_verify(robust_rows: list[dict], members: dict[str, frozenset[str]],
              species: dict[str, str], queued: set[tuple[str, str]]) -> list[dict]:  # fmt: skip
    return [
        {"family": r["family"], "branch": r["branch"], "dataset_id": d, "species": species[d],
         "robust_losses": r["robust"], "max_losses": r["max"], "depends_on": r["depends_on"],
         "in_step3_queue": "yes" if (r["family"], d) in queued else "no"}
        for r in robust_rows if r["event"] == "losses"
        for d in sorted(members[r["branch"]])
    ]  # fmt: skip


def copy_numbers(rows: list[dict]) -> list[dict]:
    found = defaultdict(list)
    for r in rows:
        if r["mode"] != "raw":
            found[(r["family"], r["branch"])].append(int(r["copies"]))
    return [{"family": f, "branch": b, "lowest": min(v), "highest": max(v)}
            for (f, b), v in sorted(found.items())]  # fmt: skip


def totals(rows: list[dict]) -> list[dict]:
    key = ("family", "method", "mode", "species_tree", "root")
    found = defaultdict(lambda: defaultdict(lambda: dict.fromkeys(EVENTS, 0)))
    for r in rows:
        for event in EVENTS:
            found[tuple(r[k] for k in key)][r["optimum"]][event] += int(r[event])

    def span(values: list[int]) -> str:
        return str(min(values)) if min(values) == max(values) else f"{min(values)}-{max(values)}"

    return [
        {**dict(zip(key, k, strict=True)), "optima": len(optima),
         **{e: span([o[e] for o in optima.values()]) for e in EVENTS}}
        for k, optima in sorted(found.items())
    ]  # fmt: skip


def _tsv(path: Path) -> list[dict]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _write(out: Path, name: str, rows: list[dict]) -> None:
    fields = FIELDS[name]
    text = "\t".join(fields) + "\n"
    text += "".join("\t".join(str(r[f]) for f in fields) + "\n" for r in rows)
    (out / f"{name}.tsv").write_text(text)


def _species(specs: list[str]) -> dict[str, str]:
    pairs = (s.split("=", 1) for s in specs)
    return {name: Path(path).read_text().strip() for name, path in pairs}


def _restore(text: str, safe: dict[str, str]) -> str:
    back = {v: k for k, v in safe.items()}
    return re.sub(r"g\d{3,}_S\d{2,}", lambda m: back[m[0]], text)


def _rows(family: str, method: str, mode: str, tree: str, root: str, optimum: int, b,
          events: dict[str, dict]) -> list[dict]:  # fmt: skip
    """One row per branch of the tree; `events` is branch -> duplications, losses, copies."""
    return [{"family": family, "method": method, "mode": mode, "species_tree": tree, "root": root,
             "optimum": optimum, "branch": branch, **events[branch]}
            for branch in sorted(b.parent[tree])]  # fmt: skip


def _read_notung(text: str, b, tree: str) -> dict[str, dict]:
    raw = notung.parse(text)
    found = {"root": b.branch(raw["root"]),
             "dup": {b.branch(k): v for k, v in raw["dup"].items()},
             "loss": {b.branch(k): v for k, v in raw["loss"].items()}}  # fmt: skip
    copies = notung.copies(found, b.parent[tree])
    return {k: {"duplications": found["dup"].get(k, 0), "losses": found["loss"].get(k, 0),
                "copies": copies[k]} for k in b.parent[tree]}  # fmt: skip


def _read_generax(text: str, b, tree: str) -> dict[str, dict]:
    """GeneRax leaves out the branches below a branch that lost every copy: they have none."""
    found = {b.branch(k): v for k, v in generax.parse(text).items()}
    parent = b.parent[tree]
    out = dict(found)
    for branch in sorted(set(parent) - set(found)):
        above = parent[branch]
        while above and above not in found:
            above = parent[above]
        if not above or found[above]["copies"]:
            raise ValueError(f"GeneRax's table lacks branch {branch}")
        out[branch] = {"duplications": 0, "losses": 0, "copies": 0}
    return out


def _collect_family(family: str, work: Path, out: Path, b) -> list[dict]:
    names = leaf_names(parse_newick((work / "gene_tree.nwk").read_text()))
    safe = branches.safe_copies(names, b)
    rows = []
    for run in sorted(work.glob("notung_*")):
        mode, tree, root = run.name.removeprefix("notung_").split(".")
        tables = sorted(run.glob("*.parsable.txt"), key=lambda p: (len(p.name), p.name))
        if mode == "rearranged":
            expected = notung.histories((run / "notung.log").read_text())
        else:
            expected = 1
        if len(tables) != expected:
            raise ValueError(f"{run.name}: {len(tables)} tables for {expected} optima")
        for i, table in enumerate(tables):
            rows += _rows(family, "notung", mode, tree, root, i, b,
                          _read_notung(table.read_text(), b, tree))  # fmt: skip
            newick = Path(str(table).removesuffix(".parsable.txt")).read_text()
            name = f"notung_{mode}_{tree}_{root}" + (f"_{i}" if expected > 1 else "")
            (out / f"{name}.nwk").write_text(_restore(newick.strip(), safe) + "\n")
    for tree in b.parent:
        run = work / f"generax_{tree}/run"
        table = run / f"reconciliations/{family}_speciesEventCounts.txt"
        rows += _rows(family, "generax", "joint", tree, "own", 0, b,
                      _read_generax(table.read_text(), b, tree))  # fmt: skip
        newick = (run / f"results/{family}/geneTree.newick").read_text()
        (out / f"generax_{tree}.nwk").write_text(_restore(newick.strip(), safe) + "\n")
    return rows


def main(argv: list[str]) -> int:
    command, *args = argv
    if command == "inputs":
        family, gene, aln, roots, out, model, min_ufboot, min_alrt, *specs = args
        b, work = branches.Branches(_species(specs)), Path(out)
        work.mkdir(parents=True, exist_ok=True)
        (work / "gene_tree.nwk").write_text(Path(gene).read_text())
        for tree in b.parent:
            (work / f"species_{tree}.nwk").write_text(b.newick(tree) + "\n")
            safe = generax.prepare(family, Path(gene), Path(aln), b, tree, model,
                                   work / f"generax_{tree}")  # fmt: skip
        for rooted in sorted(Path(roots).glob("rooted_*.nwk")):
            text = notung.gene_newick(rooted.read_text(), safe, float(min_ufboot),
                                      float(min_alrt))  # fmt: skip
            (work / f"gene_{rooted.stem.removeprefix('rooted_')}.nwk").write_text(text + "\n")
        return 0
    if command == "histories":
        found = notung.histories(Path(args[0]).read_text())
        if found > int(args[1]):
            print(f"Notung found {found} optimal histories, more than {args[1]}", file=sys.stderr)
            return 1
        return 0
    if command == "generax-log":
        generax.check_log(Path(args[0]).read_text(), args[1])
        return 0
    if command == "collect":
        results, interim, taxa_tsv, queue, *specs = args
        out, taxa = Path(results), _tsv(Path(taxa_tsv))
        b = branches.Branches(_species(specs))
        rows = []
        for work in sorted(p for p in Path(interim).iterdir() if p.is_dir()):
            rows += _collect_family(work.name, work, out / work.name, b)
        trees = tuple(b.parent)
        combined = robust(rows, trees, ("notung", "generax"))
        queued = {(r["family"], r["dataset_id"]) for r in _tsv(Path(queue))}
        species = {t["dataset_id"]: t["species"] for t in taxa}
        _write(out, "branches", branches.rows(b, taxa))
        _write(out, "events", rows)
        _write(out, "robust", combined)
        _write(out, "copy_numbers", copy_numbers(rows))
        _write(out, "totals", totals(rows))
        _write(out, "losses_to_verify", to_verify(combined, b.members, species, queued))
        return 0
    raise SystemExit(f"unknown command {command}")


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
