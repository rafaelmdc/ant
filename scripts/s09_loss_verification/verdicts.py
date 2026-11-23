"""What the genomes say about each inferred loss (PDR, Step 9 rules).

A locus is a dict with family, status (intact, broken, unresolved), call (family, not_family,
undetermined), annotation (none, member, excluded:<reason>, other) and nearest (its nearest
gene-set copies, ties included). Standard library only.
"""

from collections import Counter


def species_status(loci: list[dict], family: str, lineage: frozenset[str]) -> str:
    """annotation_miss, pseudogene, unresolved or deleted: what the species has of the lineage."""
    found = set()
    for x in loci:
        near = x["nearest"] & lineage
        if x["family"] != family or x["annotation"] == "member" or not near:
            continue
        if x["call"] == "not_family":
            continue
        if x["annotation"] != "none":  # on an annotated gene outside the family
            if x["call"] == "family":
                found.add("unresolved")
        elif x["call"] == "undetermined" or x["status"] == "unresolved":
            found.add("unresolved")
        elif x["nearest"] - lineage:  # tied with copies of another lineage
            found.add("unresolved")
        else:
            found.add("annotation_miss" if x["status"] == "intact" else "pseudogene")
    for status in ("annotation_miss", "pseudogene", "unresolved"):
        if status in found:
            return status
    return "deleted"


def loss_verdict(statuses: dict[str, str]) -> str:
    """refuted, unresolved or verified, from the status of every species below the branch."""
    values = set(statuses.values())
    if "annotation_miss" in values:
        return "refuted"
    return "unresolved" if "unresolved" in values else "verified"


def branch(per_analysis: list[list[str]], robust: int) -> dict:
    """One branch: its verdicts over the analyses (each a list, one verdict per loss)."""
    counts = [Counter(v) for v in per_analysis]
    kinds = {frozenset(v) for v in per_analysis if v}
    return {
        "verified": min(min(c["verified"] for c in counts), robust),
        "refuted_max": max(c["refuted"] for c in counts),
        "unresolved_max": max(c["unresolved"] for c in counts),
        "ambiguous": "yes" if len(kinds) > 1 else "no",
    }
