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


def recovered(models: list, members: list, dataset_id: str) -> set[str]:
    """Member genes sharing coding sequence with a model of another species' query."""
    others = loci9.without_queries(models, dataset_id)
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
