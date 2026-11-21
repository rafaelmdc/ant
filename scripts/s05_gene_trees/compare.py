"""Tree comparisons for Step 5 (PDR, Steps 4-5 rules). Standard library only.

Splits are compared on the unrooted trees (tree.splits). A split is written as the comma-joined
names of its side without the alphabetically first leaf. IQ-TREE labels are "SH-aLRT/UFBoot";
MrBayes consensus labels are posterior probabilities; NJ labels are bootstrap percentages.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "s03_homologs"))
from tree import parse_newick, splits  # noqa: E402


def _splits(newick: str) -> dict[frozenset[str], str]:
    return splits(parse_newick(newick))


def _name(side: frozenset[str]) -> str:
    return ",".join(sorted(side))


def _float(text: str) -> float | None:
    try:
        return float(text)
    except ValueError:
        return None


def rf(a: str, b: str) -> tuple[int, float]:
    """Robinson-Foulds distance and its normalised value (over all splits of both trees)."""
    sa, sb = set(_splits(a)), set(_splits(b))
    distance = len(sa ^ sb)
    total = len(sa) + len(sb)
    return distance, round(distance / total, 4) if total else 0.0


def sensitive_splits(reference: str, others: dict[str, str]) -> list[dict]:
    """Each split of the reference tree, and which other trees (by name) lack it."""
    other = {name: set(_splits(text)) for name, text in others.items()}
    rows = []
    for side in sorted(_splits(reference), key=_name):
        missing = [name for name, found in other.items() if side not in found]
        rows.append({"split": _name(side), "size": len(side),
                     "sensitive": "yes" if missing else "no",
                     "missing_from": ",".join(missing)})  # fmt: skip
    return rows


def robust_nodes(ml: str, bayes: str, nj: str, min_ufboot: float, min_alrt: float) -> list[dict]:
    """Each split of the ML tree with its supports; robust when resolved and in all three trees."""
    bayes_splits, nj_splits = _splits(bayes), _splits(nj)
    rows = []
    for side, label in sorted(_splits(ml).items(), key=lambda item: _name(item[0])):
        alrt, ufboot = (_float(v) for v in label.split("/")) if "/" in label else (None, None)
        resolved = alrt is not None and alrt >= min_alrt and ufboot >= min_ufboot
        in_bayes, in_nj = side in bayes_splits, side in nj_splits
        rows.append({
            "split": _name(side), "size": len(side), "alrt": alrt, "ufboot": ufboot,
            "pp": _float(bayes_splits[side]) if in_bayes else None,
            "nj_bootstrap": _float(nj_splits[side]) if in_nj else None,
            "resolved": "yes" if resolved else "no", "in_bayes": "yes" if in_bayes else "no",
            "in_nj": "yes" if in_nj else "no",
            "robust": "yes" if resolved and in_bayes and in_nj else "no",
        })  # fmt: skip
    return rows
