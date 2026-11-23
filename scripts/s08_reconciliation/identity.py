#!/usr/bin/env python3
"""Post hoc: do the analyses behind a robust duplication duplicate the same copies?

    identity.py --root . --out docs/reports/s08_reconciliation/checks/duplication_identity

The robust rule compares counts per branch. This check, added after the results were seen, finds
in every analysis' gene tree (Notung rearranged, GeneRax; the report's trees/) the duplications on
each branch with a robust duplication, and counts those found in every analysis with the same
copies below them, and those also split the same way. It changes no rule and no count. The
duplications found on every branch must number those of events.tsv.

Writes OUT/branches.tsv (one row per branch with a robust duplication), OUT/sides.tsv (the number
of copies on the two sides of each duplication, per analysis) and OUT/summary.tsv. Standard
library only.
"""

import argparse
import csv
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "s03_homologs"))
from tree import Node, parse_newick  # noqa: E402

Sides = frozenset  # the two sides of a duplication, each a frozenset of copies


def _clades(newick: str) -> list[frozenset[str]]:
    out = []

    def walk(n: Node) -> frozenset[str]:
        here = frozenset({n.name}) if not n.children else frozenset().union(
            *(walk(c) for c in n.children))  # fmt: skip
        out.append(here)
        return here

    walk(parse_newick(newick))
    return sorted(out, key=len)


def duplications(gene: str, species: str) -> dict[frozenset[str], list[Sides]]:
    """Species clade -> the duplications mapped to it (each node's clade is the smallest that
    holds its copies' species; it is a duplication when a child maps to the same clade)."""
    clades = _clades(species)
    found: dict[frozenset[str], list[Sides]] = defaultdict(list)

    def smallest(copies: frozenset[str]) -> frozenset[str]:
        wanted = {c.split("__")[0] for c in copies}
        return next(c for c in clades if wanted <= c)

    def walk(n: Node) -> frozenset[str]:
        if not n.children:
            return frozenset({n.name})
        kids = [walk(c) for c in n.children]
        here = frozenset().union(*kids)
        clade = smallest(here)
        if any(smallest(k) == clade for k in kids):
            found[clade].append(frozenset(kids))
        return here

    walk(parse_newick(gene))
    return dict(found)


def shared(analyses: list[list[Sides]]) -> tuple[int, int]:
    """Duplications found in every analysis: with the same copies, and also split the same way."""
    copies = [Counter(frozenset().union(*s) for s in a) for a in analyses]
    sides = [Counter(a) for a in analyses]

    def common(counters: list[Counter]) -> int:
        return sum(min(c[k] for c in counters) for k in counters[0])

    return common(copies), common(sides)


def confirm(found: dict, counts: dict[str, int], ids: dict[frozenset[str], str],
            name: str) -> None:  # fmt: skip
    mine = {ids[c]: len(v) for c, v in found.items()}
    for branch in sorted(set(mine) | set(counts)):
        if mine.get(branch, 0) != counts.get(branch, 0):
            raise ValueError(f"{name}: branch {branch} has {mine.get(branch, 0)} duplications, "
                             f"the run counted {counts.get(branch, 0)}")  # fmt: skip


def _tsv(path: Path) -> list[dict]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _write(path: Path, rows: list[dict]) -> None:
    lines = ["\t".join(rows[0])] + ["\t".join(str(v) for v in r.values()) for r in rows]
    path.write_text("\n".join(lines) + "\n")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    for flag in ("root", "out"):
        parser.add_argument(f"--{flag}", type=Path, required=True)
    a = parser.parse_args(argv)
    report = a.root / "docs/reports/s08_reconciliation"
    species = {t: (a.root / f"docs/reports/s07_species_tree/trees/{t}_rooted.tre").read_text()
               for t in ("concat", "astral")}  # fmt: skip
    branches = _tsv(report / "tables/branches.tsv")
    ids = {frozenset(b["members"].split(",")): b["branch"] for b in branches}
    members, label = {v: k for k, v in ids.items()}, {b["branch"]: b["label"] for b in branches}
    events = _tsv(report / "tables/events.tsv")
    if any(e["optimum"] != "0" for e in events):
        raise ValueError("this check does not handle tied optima")
    runs = sorted({(e["family"], e["method"], e["species_tree"], e["root"]) for e in events
                   if e["mode"] != "raw"})  # fmt: skip
    found = {}
    for run in runs:
        family, method, tree, root = run
        name = f"notung_rearranged_{tree}_{root}" if method == "notung" else f"generax_{tree}"
        found[run] = duplications((report / f"trees/{family}_{name}.nwk").read_text(),
                                  species[tree])  # fmt: skip
        counts = {e["branch"]: int(e["duplications"]) for e in events if e["mode"] != "raw"
                  and (e["family"], e["method"], e["species_tree"], e["root"]) == run}  # fmt: skip
        confirm(found[run], {k: v for k, v in counts.items() if v}, ids, " ".join(run))
    rows, sides = [], []
    for r in _tsv(report / "tables/robust.tsv"):
        if r["event"] != "duplications" or r["robust"] == "0":
            continue
        clade, mine = members[r["branch"]], [x for x in runs if x[0] == r["family"]]
        per_run = [found[x].get(clade, []) for x in mine]
        copies, split = shared(per_run)
        place = "terminal" if len(clade) == 1 else "internal"
        rows.append({"family": r["family"], "branch": r["branch"], "label": label[r["branch"]],
                     "place": place, "robust": int(r["robust"]),
                     "same_copies": min(copies, int(r["robust"])),
                     "same_split": min(split, int(r["robust"]))})  # fmt: skip
        for x, dups in zip(mine, per_run, strict=True):
            sizes = sorted(sorted(len(s) for s in d) for d in dups)
            sides.append({"family": r["family"], "branch": r["branch"], "label": label[r["branch"]],
                          "method": x[1], "species_tree": x[2], "root": x[3],
                          "copies_per_side": "; ".join(" and ".join(map(str, s))
                                                       for s in sizes)})  # fmt: skip
    summary = []
    for family in sorted({r["family"] for r in rows}):
        for place in ("internal", "terminal"):
            part = [r for r in rows if (r["family"], r["place"]) == (family, place)]
            summary.append({"family": family, "place": place,
                            **{k: sum(r[k] for r in part)
                               for k in ("robust", "same_copies", "same_split")}})  # fmt: skip
    a.out.mkdir(parents=True, exist_ok=True)
    for name, table in (("branches", rows), ("sides", sides), ("summary", summary)):
        _write(a.out / f"{name}.tsv", table)
    return 0


if __name__ == "__main__":
    sys.exit(main())
