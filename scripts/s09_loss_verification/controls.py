"""The sensitivity control: are known copies found by other species' queries? (PDR, Step 9).

Standard library only.
"""

import importlib.util
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def _load(name: str):
    spec = importlib.util.spec_from_file_location(f"s09_{name}", HERE / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules.setdefault(f"s09_{name}", module)
    spec.loader.exec_module(module)
    return module


loci9 = _load("loci9")


def held_out_regions(hits: list, dataset_id: str, family: str, query_family: dict[str, str],
                     lengths: dict[str, int], gap: int, flank: int) -> list:  # fmt: skip
    """The regions of a genome that the family's queries from other species open."""
    others = [h for h in hits if query_family[h.query] == family
              and h.query.split("__")[0] != dataset_id]  # fmt: skip
    return loci9.regions(others, lengths, gap, flank)


def recovered(models: list, members: list, dataset_id: str, regions: list) -> set[str]:
    """Member genes sharing coding sequence with a model of another species' query.

    The model must lie in a region that other species' queries open (`held_out_regions`).
    """
    others = [m for m in loci9.without_queries(models, dataset_id)
              if any(r.scaffold == m.scaffold and r.start <= m.start and m.end <= r.end
                     for r in regions)]  # fmt: skip
    return {g.name for g in members if any(
        (m.scaffold, m.strand) == (g.scaffold, g.strand) and loci9.overlap(m.cds, g.cds)
        for m in others)}  # fmt: skip


def rates(rows: list[dict], minimum: float) -> list[dict]:
    """Per family: copies, recovered, rate, and whether the rate reaches the minimum."""
    out = []
    for family in sorted({r["family"] for r in rows}):
        mine = [r for r in rows if r["family"] == family]
        copies, found = (sum(int(r[k]) for r in mine) for k in ("copies", "recovered"))
        rate = round(found / copies, 3) if copies else 0.0
        out.append({"family": family, "copies": copies, "recovered": found, "rate": rate,
                    "passes": "yes" if copies and found / copies >= minimum else "no"})  # fmt: skip
    return out
