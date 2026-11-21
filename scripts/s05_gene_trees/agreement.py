"""Between-run agreement of MrBayes on the robust nodes (a check on a finished s05 run).

The overall ASDSF averages over every split sampled at 10% or more in a run, so poorly supported
splits, which drift between runs, dominate it. The nodes this study interprets are the robust ones
(PDR, Steps 4-5 rules); this reads, for each of them, its posterior probability and the standard
deviation of its frequency between the two runs, from the split tables of MrBayes's sumt:

- `.parts`: split ID and the split as `.`/`*` over the taxa in matrix order (the `*` side);
- `.tstat`: split ID, #obs, probability, standard deviation, min and max over runs, runs.

Robust-node splits use the gene-set names (robust_nodes.tsv); MrBayes uses the safe names, mapped
back with names.tsv. A split matches on either side. Standard library only.
"""

import re


def matrix_taxa(nexus: str) -> list[str]:
    """Taxon names in the order of the NEXUS matrix (the order of `.parts` columns)."""
    block = re.search(r"\bmatrix\b(.*?);", nexus, re.S | re.I).group(1)
    return [line.split()[0] for line in block.splitlines() if line.strip()]


def _rows(text: str) -> list[list[str]]:
    """Table rows, without the [ID: ...] line or headers (a long run's .parts repeats its table)."""
    rows = [line.split() for line in text.splitlines() if line.strip() and line[0] != "["]
    return [row for row in rows if row[0] != "ID"]


def read_parts(text: str, taxa: list[str]) -> dict[int, frozenset[str]]:
    return {int(i): frozenset(t for t, c in zip(taxa, code, strict=True) if c == "*")
            for i, code in _rows(text)}  # fmt: skip


def read_tstat(text: str) -> dict[int, dict]:
    stats = {}
    for i, _obs, pp, sd, low, high, nruns in _rows(text):
        stats[int(i)] = {"pp": float(pp), "sd": float(sd), "min": float(low), "max": float(high),
                         "nruns": int(nruns)}  # fmt: skip
    return stats


def robust_agreement(robust: list[dict], parts: str, tstat: str, nexus: str,
                     names: dict[str, str]) -> list[dict]:  # fmt: skip
    """One row per robust node: split, pp, sd, min, max (None when MrBayes never sampled it)."""
    taxa = matrix_taxa(nexus)
    every = frozenset(names[t] for t in taxa)
    stats = read_tstat(tstat)
    by_split = {}
    for i, side in read_parts(parts, taxa).items():
        if i in stats:
            named = frozenset(names[t] for t in side)
            by_split[named] = by_split[every - named] = stats[i]
    rows = []
    for r in robust:
        if r["robust"] != "yes":
            continue
        s = by_split.get(frozenset(r["split"].split(",")))
        rows.append({"split": r["split"], **{k: s[k] if s else None
                                             for k in ("pp", "sd", "min", "max")}})  # fmt: skip
    return rows


def summary(rows: list[dict], max_sd: float) -> dict:
    found = [r for r in rows if r["sd"] is not None]
    return {"robust": len(rows), "missing": len(rows) - len(found),
            "max_sd": max((r["sd"] for r in found), default=None),
            "min_pp": min((r["pp"] for r in found), default=None),
            "over": sum(r["sd"] > max_sd for r in found)}  # fmt: skip


def sd_by_support(tstat: str, bins: tuple[float, ...] = (0.95, 0.5, 0.1)) -> list[dict]:
    """Between-run SD of all sampled splits, by class of posterior: [0.95, 1], [0.5, 0.95)...

    Shows where the overall ASDSF comes from: well-supported splits or weak ones.
    """
    stats = list(read_tstat(tstat).values())
    rows, top = [], 1.0
    for low in bins:
        sds = [s["sd"] for s in stats if low <= s["pp"] and (s["pp"] < top or top == 1.0)]
        rows.append({"pp_from": low, "pp_to": top, "splits": len(sds),
                     "mean_sd": sum(sds) / len(sds) if sds else None,
                     "max_sd": max(sds, default=None)})  # fmt: skip
        top = low
    return rows
