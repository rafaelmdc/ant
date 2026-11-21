"""AU tests of gene-tree hypotheses (PDR, Steps 4-5 rules). Standard library only.

A hypothesis names a clade by a rule over the tips' datasets: "role=<role>" or
"subfamily=<name>" (download manifest columns), or several values separated by commas
("role=ant,refseq_comparison": every ant copy). Its constraint tree makes that clade
monophyletic and leaves everything else free; IQ-TREE then finds the best tree under the
constraint, and the AU test compares it with the unconstrained ML tree.
"""

from pathlib import Path


def clade_for(rule: str, tips: list[str], datasets: dict[str, dict]) -> set[str]:
    field, _, value = rule.partition("=")
    if field not in ("role", "subfamily") or not value:
        raise ValueError(f"unknown clade rule {rule!r}")
    values = set(value.split(","))  # role=ant,refseq_comparison: either role
    return {t for t in tips if datasets.get(t.split("__")[0], {}).get(field) in values}


def constraint(names: list[str], clade: set[str]) -> str:
    inside = [n for n in names if n in clade]
    outside = [n for n in names if n not in clade]
    return f"(({','.join(inside)}),{','.join(outside)});"


def read_au(iqtree_report: Path) -> list[dict]:
    lines = iqtree_report.read_text().splitlines()
    start = next(i for i, line in enumerate(lines) if line.startswith("Tree") and "p-AU" in line)
    header = lines[start].split()
    rows = []
    for line in lines[start + 2 :]:
        if not line.strip():
            break
        values = [v for v in line.split() if v not in ("+", "-")]  # confidence-set marks
        row = dict(zip(header, values, strict=True))
        rows.append({"tree": int(row["Tree"]), "logl": float(row["logL"]),
                     "p_au": float(row["p-AU"])})  # fmt: skip
    return rows
