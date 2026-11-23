"""The branches of the species trees, under names that Notung and GeneRax can read.

A branch is identified by the species below it, so a branch found in both species trees has one
ID (B001, B002, ...; by size, then members). Species become S01, S02, ... and gene copies
g001_S01, ...: dataset IDs hold "_", "." and "-", which Notung reads as separators.
Standard library only.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "s03_homologs"))
from tree import Node, parse_newick  # noqa: E402


def species_of(copy: str) -> str:
    return copy.split("__")[0]


class Branches:
    def __init__(self, trees: dict[str, str]) -> None:
        self._roots = {name: parse_newick(text) for name, text in trees.items()}
        self._clades: dict[str, dict[frozenset[str], frozenset[str] | None]] = {}
        self._first: dict[frozenset[str], list[str]] = {}  # first leaf of each child
        for name, root in self._roots.items():
            self._clades[name] = {}
            self._collect(name, root, None)
        species = {name: max(c, key=len) for name, c in self._clades.items()}
        if len(set(species.values())) != 1:
            raise ValueError("the species trees do not hold the same species")
        self.safe = {s: f"S{i:02d}" for i, s in enumerate(sorted(next(iter(species.values()))), 1)}
        clades = sorted(set().union(*self._clades.values()), key=lambda c: (len(c), sorted(c)))
        self.id = {c: f"B{i:03d}" for i, c in enumerate(clades, 1)}
        self.members = {i: c for c, i in self.id.items()}
        self.parent = {
            name: {self.id[c]: self.id[p] if p else None for c, p in found.items()}
            for name, found in self._clades.items()
        }
        self._by_label = {safe: self.id[frozenset({s})] for s, safe in self.safe.items()}
        self._by_label |= {i: i for i in self.members}

    @staticmethod
    def _leaves(n: Node) -> frozenset[str]:
        if not n.children:
            return frozenset({n.name})
        return frozenset().union(*(Branches._leaves(c) for c in n.children))

    def _collect(self, name: str, n: Node, parent: frozenset[str] | None) -> None:
        here = self._leaves(n)
        self._clades[name][here] = parent
        if n.children:
            self._first.setdefault(here, [min(self._leaves(c)) for c in n.children])
        for c in n.children:
            self._collect(name, c, here)

    def newick(self, tree: str) -> str:
        """The species tree with safe species, and internal nodes labelled by branch ID."""

        def walk(n: Node) -> str:
            if not n.children:
                return self.safe[n.name]
            return f"({','.join(walk(c) for c in n.children)}){self.id[self._leaves(n)]}"

        return walk(self._roots[tree]) + ";"

    def branch(self, label: str) -> str:
        if label not in self._by_label:
            raise ValueError(f"{label} is not a species or a branch of the species trees")
        return self._by_label[label]


def rows(b: Branches, taxa: list[dict]) -> list[dict]:
    """One row per branch: branch, label, trees, n_taxa, members."""
    species = {t["dataset_id"]: t["species"] for t in taxa}
    groups: dict[frozenset[str], str] = {}
    ants = [t for t in taxa if t["role"] == "ant"]
    groups[frozenset(t["dataset_id"] for t in ants)] = "Formicidae"
    for sub in {t["subfamily"] for t in ants}:
        groups.setdefault(frozenset(t["dataset_id"] for t in ants if t["subfamily"] == sub), sub)
    out = []
    for branch, clade in sorted(b.members.items()):
        if len(clade) == 1:
            label = species[next(iter(clade))]
        else:
            label = groups.get(clade) or "MRCA of " + " + ".join(
                species[s] for s in b._first[clade]
            )
        out.append({"branch": branch, "label": label,
                    "trees": ",".join(t for t in b.parent if branch in b.parent[t]),
                    "n_taxa": len(clade), "members": ",".join(sorted(clade))})  # fmt: skip
    return out


def safe_copies(names: list[str], b: Branches) -> dict[str, str]:
    out = {}
    for i, name in enumerate(sorted(names), 1):
        if species_of(name) not in b.safe:
            raise ValueError(f"{name}: species {species_of(name)} is not in the species trees")
        out[name] = f"g{i:03d}_{b.safe[species_of(name)]}"
    return out
