#!/usr/bin/env python3
"""How well each data type's gene tree agrees with the species trees: LCA reconciliation.

    compare.py family --family F --aa T --nt T --nt12 T --species concat=T astral=T \\
        --taxa taxa.tsv --min-ufboot 95 --min-alrt 80 --out DIR
    compare.py decide --out DIR

Each gene-tree node maps to the smallest species clade holding the species of its copies; it is
a duplication when a child maps to the same clade. Every edge of the unrooted gene tree is tried
as the root, and the root with the fewest duplications is kept (then the fewest losses, then the
smaller side's names). A node is supported when each of its child branches leads to a leaf or
has SH-aLRT >= min_alrt and UFBoot >= min_ufboot; it is deep when its species clade holds more
than one group (the subfamily of an ant; each outgroup species is its own group). The protein
tree is first pruned to the copies of the nucleotide trees.

`family` appends the family's rows to DIR/comparison.tsv; `decide`, after every family, writes
DIR/decision.tsv: amino acids, unless a nucleotide tree has a lower share of duplications among
its supported nodes under every species tree. Standard library only.
"""

import argparse
import csv
import importlib.util
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "s03_homologs"))
from tree import Node, leaf_names, parse_newick  # noqa: E402

_spec = importlib.util.spec_from_file_location(
    "s07_compare", HERE.parent / "s07_species_tree/compare.py"
)
_s07 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_s07)

FIELDS = ["family", "data", "species_tree", "tips", "root", "duplications", "losses",
          "supported_nodes", "supported_duplications", "deep_nodes", "deep_duplications",
          "shallow_nodes", "shallow_duplications", "share", "tied_roots", "share_min",
          "share_max"]  # fmt: skip
DECISION_FIELDS = ["family", "data", "reason"]


def species_of(copy: str) -> str:
    return copy.split("__")[0]


class SpeciesTree:
    """Clades of a rooted species tree, with depths and the smallest clade over a set."""

    def __init__(self, newick: str) -> None:
        self.clades: list[frozenset[str]] = []
        self.depth: list[int] = []
        self.parent: list[int] = []

        def walk(n: Node, parent: int, depth: int) -> frozenset[str]:
            i = len(self.clades)
            self.clades.append(frozenset())
            self.depth.append(depth)
            self.parent.append(parent)
            below = frozenset({n.name}) if not n.children else frozenset().union(
                *(walk(c, i, depth + 1) for c in n.children))  # fmt: skip
            self.clades[i] = below
            return below

        walk(parse_newick(newick), -1, 0)
        self.leaf = {next(iter(c)): i for i, c in enumerate(self.clades) if len(c) == 1}

    def lca(self, a: int, b: int) -> int:
        while not self.clades[b] <= self.clades[a]:
            a = self.parent[a]
        return a


def _resolved(label: str, min_ufboot: float, min_alrt: float) -> bool:
    try:
        alrt, ufboot = (float(v) for v in label.split("/"))
    except ValueError:
        return False
    return alrt >= min_alrt and ufboot >= min_ufboot


def _weaker(a: str, b: str) -> str:
    """The label of an edge merged from two (a bifurcating root): the less supported one."""
    if not a or not b:
        return a or b
    key = [tuple(float(v) for v in x.split("/")) if "/" in x else (0.0, 0.0) for x in (a, b)]
    return a if min(key[0]) <= min(key[1]) else b


def _graph(newick: str) -> tuple[dict[int, list[tuple[int, str]]], dict[int, str]]:
    """Unrooted gene tree: node id -> [(neighbour id, edge label)], and leaf id -> name."""
    adj: dict[int, list[tuple[int, str]]] = {}
    names: dict[int, str] = {}

    def walk(n: Node) -> int:
        me = len(adj)
        adj[me] = []
        if not n.children:
            names[me] = n.name
        for c in n.children:
            k = walk(c)
            adj[me].append((k, c.label))
            adj[k].append((me, c.label))
        return me

    walk(parse_newick(newick))
    if len(adj[0]) == 2 and 0 not in names:  # a bifurcating root is no node of the unrooted tree
        (a, la), (b, lb) = adj.pop(0)
        label = _weaker(la, lb)
        adj[a] = [(b, label) if k == 0 else (k, x) for k, x in adj[a]]
        adj[b] = [(a, label) if k == 0 else (k, x) for k, x in adj[b]]
    return adj, names


def reconcile(gene: str, species: str, groups: dict[str, str], min_ufboot: float,
              min_alrt: float) -> dict:  # fmt: skip
    """The minimum-duplication rooting of `gene` against `species`, with its nodes."""
    sp = SpeciesTree(species)
    adj, names = _graph(gene)
    for name in sorted(names.values()):
        if species_of(name) not in sp.leaf:
            raise ValueError(f"{name}: species {species_of(name)} is not in the species tree")
    memo: dict[tuple[int, int], tuple[int, int, int, frozenset[str]]] = {}

    def down(node: int, came: int) -> tuple[int, int, int, frozenset[str]]:
        """(species clade, duplications, losses, leaves) of the subtree at `node` away from
        `came`; iterative over the directed edges, memoised."""
        stack = [(node, came, False)]
        while stack:
            here, parent, ready = stack.pop()
            if (here, parent) in memo:
                continue
            kids = [k for k, _ in adj[here] if k != parent]
            if not kids:
                memo[(here, parent)] = (sp.leaf[species_of(names[here])], 0, 0,
                                        frozenset({names[here]}))  # fmt: skip
            elif ready:
                memo[(here, parent)] = _join([memo[(k, here)] for k in kids], sp)
            else:
                stack.append((here, parent, True))
                stack.extend((k, here, False) for k in kids if (k, here) not in memo)
        return memo[(node, came)]

    everything = frozenset(names.values())
    roots = []
    for u in adj:
        for v, _label in adj[u]:
            if u > v:
                continue
            a, b = down(v, u), down(u, v)
            mapped, dups, losses, _ = _join([a, b], sp)
            small = min(a[3], b[3], key=lambda s: (len(s), sorted(s)))
            roots.append(((dups, losses, sorted(small)), u, v, small))
    roots.sort(key=lambda r: r[0])
    # Roots with as few duplications and losses as the chosen one: equally parsimonious, so the
    # counts at supported nodes are reported over all of them too.
    tied = [r for r in roots if r[0][:2] == roots[0][0][:2]]
    keep = ("clade", "duplication", "supported", "deep")

    def nodes_at(r) -> list[dict]:
        found = _nodes(adj, names, r[1], r[2], sp, groups, min_ufboot, min_alrt)
        assert found[0]["leaves"] == everything
        return [{k: n[k] for k in keep} for n in found]

    (dups, losses, _), _, _, small = roots[0]
    return {"root": ",".join(sorted(small)), "duplications": dups, "losses": losses,
            "nodes": nodes_at(roots[0]), "tied_roots": len(tied),
            "tied_nodes": [nodes_at(r) for r in tied]}  # fmt: skip


def _join(children: list[tuple[int, int, int, frozenset[str]]], sp: SpeciesTree):
    """A gene node over `children`: its species clade, duplications, losses and leaves."""
    mapped = children[0][0]
    for c in children[1:]:
        mapped = sp.lca(mapped, c[0])
    dup = any(c[0] == mapped for c in children)
    losses = sum(sp.depth[c[0]] - sp.depth[mapped] - 1 + dup for c in children)
    return (mapped, int(dup) + sum(c[1] for c in children), losses + sum(c[2] for c in children),
            frozenset().union(*(c[3] for c in children)))  # fmt: skip


def _nodes(adj, names, u, v, sp, groups, min_ufboot, min_alrt) -> list[dict]:
    """Every internal node of the tree rooted on edge (u, v), the root first."""
    root_label = next(x for k, x in adj[u] if k == v)
    out = []

    def visit(edges: list[tuple[int, int, str]]) -> tuple[int, frozenset[str]]:
        """A gene node whose child branches are `edges` (child, its parent, label)."""
        kids = [walk(k, p) for k, p, _ in edges]
        mapped = kids[0][0]
        for k in kids[1:]:
            mapped = sp.lca(mapped, k[0])
        # A branch to a single copy is resolved; so is either half of a root placed on a
        # terminal branch, whose split is trivial (k or p is the copy).
        supported = all(k in names or p in names or _resolved(x, min_ufboot, min_alrt)
                        for k, p, x in edges)  # fmt: skip
        clade = sp.clades[mapped]
        out.append({"clade": frozenset(clade), "duplication": any(k[0] == mapped for k in kids),
                    "supported": supported, "deep": len({groups[s] for s in clade}) > 1,
                    "leaves": frozenset().union(*(k[1] for k in kids))})  # fmt: skip
        return mapped, out[-1]["leaves"]

    def walk(node: int, came: int) -> tuple[int, frozenset[str]]:
        if node in names:
            return sp.leaf[species_of(names[node])], frozenset({names[node]})
        return visit([(k, node, x) for k, x in adj[node] if k != came])

    visit([(v, u, root_label), (u, v, root_label)])
    out.insert(0, out.pop())  # the root, appended last, first
    return out


def summary(family: str, data: str, species_tree: str, rec: dict) -> dict:
    nodes = rec["nodes"]
    sup = [n for n in nodes if n["supported"]]

    def count(rows, deep=None):
        rows = [n for n in rows if deep is None or n["deep"] == deep]
        return len(rows), sum(n["duplication"] for n in rows)

    tips = len(nodes) + 1  # a rooted binary tree has one more leaf than internal nodes
    n_sup, d_sup = count(sup)
    shares = []
    for alt in rec.get("tied_nodes", [nodes]):
        n, d = count([x for x in alt if x["supported"]])
        shares.append(round(d / n, 3) if n else 0.0)
    return {"family": family, "data": data, "species_tree": species_tree, "tips": tips,
            "root": rec["root"], "duplications": rec["duplications"], "losses": rec["losses"],
            "supported_nodes": n_sup, "supported_duplications": d_sup,
            "deep_nodes": count(sup, True)[0], "deep_duplications": count(sup, True)[1],
            "shallow_nodes": count(sup, False)[0], "shallow_duplications": count(sup, False)[1],
            "share": round(d_sup / n_sup, 3) if n_sup else 0.0,
            "tied_roots": rec.get("tied_roots", 1), "share_min": min(shares),
            "share_max": max(shares)}  # fmt: skip


def decision(rows: list[dict]) -> list[dict]:
    """Per family: `aa`, unless a nucleotide tree has a lower share under every species tree."""
    out = []
    for family in sorted({r["family"] for r in rows}):
        share = {(r["data"], r["species_tree"]): float(r["share"]) for r in rows
                 if r["family"] == family}  # fmt: skip
        trees = sorted({t for _, t in share})
        wins = [
            d
            for d in ("nt", "nt12")
            if all((d, t) in share and share[(d, t)] < share[("aa", t)] for t in trees)
        ]
        if not wins:
            out.append({"family": family, "data": "aa",
                        "reason": "no nucleotide tree has fewer duplications per supported node "
                                  "under every species tree"})  # fmt: skip
            continue
        data = min(wins, key=lambda d: sum(share[(d, t)] for t in trees))
        out.append({"family": family, "data": data,
                    "reason": f"{data} has fewer duplications per supported node than aa under "
                              f"every species tree"})  # fmt: skip
    return out


def robust(rows: list[dict]) -> dict[str, bool]:
    """Per family: whether the decision stands at every tied root, i.e. when the chosen data
    type takes its highest share over its tied roots and every other its lowest."""
    out = {}
    for d in decision(rows):
        worst = [{**r, "share": r["share_max"] if r["data"] == d["data"] else r["share_min"]}
                 for r in rows if r["family"] == d["family"]]  # fmt: skip
        out[d["family"]] = decision(worst)[0]["data"] == d["data"]
    return out


def _write(path: Path, rows: list[dict], fields: list[str], append: bool = False) -> None:
    new = not (append and path.exists())
    with path.open("w" if new else "a") as handle:
        if new:
            handle.write("\t".join(fields) + "\n")
        for r in rows:
            handle.write("\t".join(str(r[f]) for f in fields) + "\n")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = parser.add_subparsers(dest="command", required=True)
    f = sub.add_parser("family")
    f.add_argument("--family", required=True)
    for flag in ("aa", "nt", "nt12", "taxa", "out"):
        f.add_argument(f"--{flag}", type=Path, required=True)
    f.add_argument("--species", nargs="+", required=True, help="NAME=ROOTED_TREE")
    f.add_argument("--min-ufboot", type=float, required=True)
    f.add_argument("--min-alrt", type=float, required=True)
    d = sub.add_parser("decide")
    d.add_argument("--out", type=Path, required=True)
    a = parser.parse_args(argv)
    if a.command == "decide":
        with (a.out / "comparison.tsv").open(newline="") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        _write(a.out / "decision.tsv", decision(rows), DECISION_FIELDS)
        return 0
    with a.taxa.open(newline="") as handle:
        taxa = list(csv.DictReader(handle, delimiter="\t"))
    groups = {t["dataset_id"]: t["dataset_id"] if t["role"] == "outgroup" else t["subfamily"]
              for t in taxa}  # fmt: skip
    nt = a.nt.read_text().strip()
    keep = set(leaf_names(parse_newick(nt)))
    trees = {"aa": _s07.prune(a.aa.read_text().strip(), keep), "nt": nt,
             "nt12": a.nt12.read_text().strip()}  # fmt: skip
    rows = []
    for spec in a.species:
        name, path = spec.split("=", 1)
        species = Path(path).read_text().strip()
        for data, gene in trees.items():
            rec = reconcile(gene, species, groups, a.min_ufboot, a.min_alrt)
            rows.append(summary(a.family, data, name, rec))
    a.out.mkdir(parents=True, exist_ok=True)
    _write(a.out / "comparison.tsv", rows, FIELDS, append=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
