"""Where the copies lie: tandem clusters and their place in the gene tree (PDR, Step 9 rules).

Genes are classify.Gene; `copies` are the names of the family's member genes. Standard library only.
"""

import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "s03_homologs"))
from tree import Node, parse_newick  # noqa: E402


def clusters(genes: list, copies: set[str], max_between: int) -> list[tuple[str, ...]]:
    """Runs of copies on one scaffold with at most `max_between` genes between neighbours."""
    by_scaffold = defaultdict(list)
    for g in genes:
        by_scaffold[g.scaffold].append(g)
    out = []
    for scaffold in sorted(by_scaffold):
        ordered = sorted(by_scaffold[scaffold], key=lambda g: (g.cds[0][0], g.name))
        here: list[str] = []
        last = None
        for i, g in enumerate(ordered):
            if g.name not in copies:
                continue
            if last is not None and i - last - 1 <= max_between:
                here.append(g.name)
            else:
                if len(here) > 1:
                    out.append(tuple(here))
                here = [g.name]
            last = i
        if len(here) > 1:
            out.append(tuple(here))
    return out


def n50(lengths: list[int]) -> int:
    total, run = sum(lengths), 0
    for n in sorted(lengths, reverse=True):
        run += n
        if run * 2 >= total:
            return n
    return 0


def end_distance(gene, lengths: dict[str, int]) -> int:
    """Bases between the gene's coding sequence and the nearer scaffold end."""
    return min(gene.cds[0][0] - 1, lengths[gene.scaffold] - gene.cds[-1][1])


def cherries(newick: str) -> set[frozenset[str]]:
    """Pairs of copies that are each other's closest in the gene tree."""
    out = set()

    def walk(n: Node) -> None:
        if len(n.children) == 2 and not any(c.children for c in n.children):
            out.add(frozenset(c.name for c in n.children))
        for c in n.children:
            walk(c)

    walk(parse_newick(newick))
    return out
