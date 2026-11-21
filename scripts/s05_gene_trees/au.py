"""AU tests of gene-tree hypotheses (PDR, Steps 4-5 rules). Standard library only.

A hypothesis names a clade by a rule over the tips' datasets: "role=<role>" or
"subfamily=<name>" (download manifest columns, read for each tip's own annotation), or several
values separated by commas; or it lists the copies, "tips=<protein ID>,<protein ID>,...", by
the protein ID that ends each leaf name; or "clade_file=<path>" names a TSV under the repository
root whose protein column lists them (with copy and species columns for the reader). Its
constraint tree makes that clade
monophyletic and leaves everything else free; IQ-TREE then finds the best tree under the
constraint, and the AU test compares it with the unconstrained ML tree.
"""

import csv
from pathlib import Path


def annotation_of(tip: str) -> str:
    """A tip's annotation, "<dataset_id>__<gaga|refseq>" (leaf names: dataset__source__protein)."""
    return "__".join(tip.split("__")[:2])


def annotations(rows: list[dict]) -> dict[str, dict]:
    """Download-manifest rows keyed by annotation. A dataset ID alone is not enough: the 13
    comparison ants have a GAGA row (role ant) and a RefSeq row (role refseq_comparison)."""

    def source(row: dict) -> str:
        return "gaga" if row["source"].startswith("GAGA") else "refseq"

    return {f"{r['dataset_id']}__{source(r)}": r for r in rows}


def expand(rule: str, root: Path) -> str:
    """A clade_file rule as the tips rule it stands for; any other rule unchanged."""
    field, _, value = rule.partition("=")
    if field != "clade_file":
        return rule
    with (root / value).open(newline="") as handle:
        proteins = [row["protein"] for row in csv.DictReader(handle, delimiter="\t")]
    return "tips=" + ",".join(proteins)


def clade_for(rule: str, tips: list[str], datasets: dict[str, dict]) -> set[str]:
    """Tips whose annotation's manifest row has `field` in the rule's values (see annotations),
    or, for a tips rule, the tips with the listed protein IDs (each must be a tip)."""
    field, _, value = rule.partition("=")
    if field not in ("role", "subfamily", "tips") or not value:
        raise ValueError(f"unknown clade rule {rule!r}")
    values = set(value.split(","))  # subfamily=Myrmicinae,Formicinae: either
    if field == "tips":
        chosen = {t for t in tips if t.split("__")[-1] in values}
        missing = values - {t.split("__")[-1] for t in chosen}
        if missing:
            raise ValueError(f"{rule!r}: no tip for {', '.join(sorted(missing))}")
        return chosen
    return {t for t in tips if datasets.get(annotation_of(t), {}).get(field) in values}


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


def subfamily_species(tips: list[str], datasets: dict[str, dict]) -> dict[str, int]:
    """Ant subfamily -> number of species with copies among the tips (outgroups left out)."""
    seen: dict[str, set[str]] = {}
    for t in tips:
        row = datasets[annotation_of(t)]
        if row["role"] == "ant":
            seen.setdefault(row["subfamily"], set()).add(row["species"])
    return {s: len(v) for s, v in sorted(seen.items())}


def well_sampled(tips: list[str], datasets: dict[str, dict], min_species: int) -> list[str]:
    """Subfamilies with copies from at least min_species species: each gets a monophyly test."""
    return [s for s, n in subfamily_species(tips, datasets).items() if n >= min_species]
