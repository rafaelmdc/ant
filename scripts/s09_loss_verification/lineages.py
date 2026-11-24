"""Which copies are sister to each lost copy, from Step 8's gene trees.

Every gene-tree node is mapped to the smallest species clade holding its copies' species. A child
mapped lower than its parent (or than its parent's clade, after a duplication) has lost the
species branches it skips: each is a loss, and the child's copies are the lost copy's sisters.
The losses on every branch must number those of Step 8's events.tsv. Standard library only.
"""

import csv
import sys
from collections import Counter
from pathlib import Path
from typing import NamedTuple

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "s03_homologs"))
from tree import Node, parse_newick  # noqa: E402


class Loss(NamedTuple):
    clade: frozenset[str]  # the species below the branch
    sister: frozenset[str]  # the copies that kept the lineage


def _parents(species: str) -> dict[frozenset[str], frozenset[str] | None]:
    out: dict[frozenset[str], frozenset[str] | None] = {}

    def walk(n: Node) -> frozenset[str]:
        kids = [walk(c) for c in n.children]
        here = frozenset().union(*kids) if kids else frozenset({n.name})
        out.setdefault(here, None)
        for k in kids:
            out[k] = here
        return here

    walk(parse_newick(species))
    return out


def losses(gene: str, species: str) -> list[Loss]:
    parent = _parents(species)
    kids: dict[frozenset[str], list[frozenset[str]]] = {}
    for c, p in parent.items():
        if p:
            kids.setdefault(p, []).append(c)
    clades = sorted(parent, key=len)
    out: list[Loss] = []

    def walk(n: Node) -> tuple[frozenset[str], frozenset[str]]:
        if not n.children:
            return frozenset({n.name.split("__")[0]}), frozenset({n.name})
        parts = [walk(c) for c in n.children]
        here = next(c for c in clades if frozenset().union(*(p[0] for p in parts)) <= c)
        duplication = any(p[0] == here for p in parts)
        for mapped, copies in parts:
            v = mapped
            while v != here and (duplication or parent[v] != here):
                out.extend(Loss(s, copies) for s in kids[parent[v]] if s != v)
                v = parent[v]
        return here, frozenset().union(*(p[1] for p in parts))

    walk(parse_newick(gene))
    return out


def confirm(found: list[Loss], counts: dict[str, int], ids: dict[frozenset[str], str],
            name: str) -> None:  # fmt: skip
    mine = Counter(ids[x.clade] for x in found)
    for branch in sorted(set(mine) | set(counts)):
        if mine[branch] != counts.get(branch, 0):
            raise ValueError(f"{name}: branch {branch} has {mine[branch]} losses, "
                             f"Step 8 counted {counts.get(branch, 0)}")  # fmt: skip


def _tsv(path: Path) -> list[dict]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def load_analyses(root: Path) -> dict[tuple[str, str, str, str], list[Loss]]:
    """(family, method, species tree, root) -> its losses, for the analyses of Step 8's robust
    rule. Stops if a branch's losses differ from events.tsv."""
    report = Path(root) / "docs/reports/s08_reconciliation"
    trees = Path(root) / "docs/reports/s07_species_tree/trees"
    species = {t: (trees / f"{t}_rooted.tre").read_text() for t in ("concat", "astral")}
    ids = {frozenset(b["members"].split(",")): b["branch"]
           for b in _tsv(report / "tables/branches.tsv")}  # fmt: skip
    events = _tsv(report / "tables/events.tsv")
    if any(e["optimum"] != "0" for e in events):
        raise ValueError("tied optima are not handled")
    out = {}
    for run in sorted({(e["family"], e["method"], e["species_tree"], e["root"]) for e in events
                       if e["mode"] != "raw"}):  # fmt: skip
        family, method, tree, root_name = run
        name = f"notung_rearranged_{tree}_{root_name}" if method == "notung" else f"generax_{tree}"
        found = losses((report / f"trees/{family}_{name}.nwk").read_text(), species[tree])
        counts = {e["branch"]: int(e["losses"]) for e in events if e["mode"] != "raw"
                  and (e["family"], e["method"], e["species_tree"], e["root"]) == run}  # fmt: skip
        confirm(found, {k: v for k, v in counts.items() if v}, ids, " ".join(run))
        out[run] = found
    return out
