"""Notung 2.9.1.5: its gene-tree input and its --parsable output (PDR, Step 8 rules).

Notung reads one weight per branch. A branch that passes both support thresholds gets 100, any
other 0. The root edge always gets 100: Notung would otherwise move a weakly supported root to
reduce events, and the roots are chosen independently of events. Standard library only.
"""

import copy
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "s03_homologs"))
from tree import Node, parse_newick, write_newick  # noqa: E402

STRONG, WEAK = "100", "0"


def _weight(label: str, min_ufboot: float, min_alrt: float) -> str:
    try:
        alrt, ufboot = (float(v) for v in label.split("/"))
    except ValueError:
        raise ValueError(f"a branch has no SH-aLRT/UFBoot support: {label!r}") from None
    return STRONG if ufboot >= min_ufboot and alrt >= min_alrt else WEAK


def gene_newick(rooted: str, safe: dict[str, str], min_ufboot: float, min_alrt: float) -> str:
    root = copy.deepcopy(parse_newick(rooted))
    if len(root.children) != 2:
        raise ValueError("the gene tree is not rooted on a branch")

    def walk(n: Node, at_root: bool) -> None:
        if not n.children:
            n.name = safe[n.name]
            return
        n.label = STRONG if at_root else _weight(n.label, min_ufboot, min_alrt)
        for c in n.children:
            walk(c, False)

    for child in root.children:
        walk(child, True)
    root.label = ""
    return write_newick(root)


def parse(text: str) -> dict:
    """Costs, totals and per-species events of one --parsable table."""
    lines = [line.split("\t") for line in text.splitlines()]
    cost, dups, codivergences, transfers, losses = (float(v) for v in lines[0][:5])
    if codivergences or transfers:
        raise ValueError("Notung inferred transfers or co-divergences")
    table = [r for r in lines if r[0] == "#S" and r[1] != "Species"]
    roots = [r[1] for r in lines if r[0] == "#R" and r[1] != "SpeciesAtRoot"]
    found = {"cost": cost, "duplications": int(dups), "losses": int(losses), "root": roots[0],
             "dup": {r[1]: int(r[2]) for r in table},
             "loss": {r[1]: int(r[6]) for r in table}}  # fmt: skip
    for total, part in (("duplications", "dup"), ("losses", "loss")):
        if sum(found[part].values()) != found[total]:
            raise ValueError(f"Notung's {total} per species do not add up to its total")
    return found


def copies(parsed: dict, parent: dict[str, str | None]) -> dict[str, int]:
    """Copies at the end of each branch, from one copy at the root's branch."""
    kids: dict[str, list[str]] = {}
    for k, p in parent.items():
        kids.setdefault(p, []).append(k)
    out = dict.fromkeys(parent, 0)
    root = parsed["root"]
    out[root] = 1 + parsed["dup"].get(root, 0)
    stack = [root]
    while stack:
        here = stack.pop()
        for k in kids.get(here, []):
            out[k] = out[here] + parsed["dup"].get(k, 0) - parsed["loss"].get(k, 0)
            if out[k] < 0:
                raise ValueError(f"negative copy number on branch {k}")
            stack.append(k)
    return out


def histories(log: str) -> int:
    """How many equally cheap rearrangements Notung found."""
    found = re.search(r"(\d+) optimal histories found", log)
    if not found:
        raise ValueError("Notung's log does not say how many optimal histories it found")
    return int(found[1])
