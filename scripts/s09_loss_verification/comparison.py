"""GAGA against RefSeq at each disagreement, and Step 3's queue (PDR, Step 9 rules).

A locus is a dict with family, status, call, annotation, genes, top (its best-scoring subjects),
scaffold, start, end and strand. Standard library only.
"""

import gzip
from pathlib import Path
from typing import NamedTuple


def _family(x: dict) -> str:
    """What one locus says about a family copy there: intact, not, or unresolved."""
    if x["call"] == "not_family":
        return "not"
    if x["call"] == "undetermined" or x["status"] == "unresolved":
        return "unresolved"
    return "intact" if x["status"] == "intact" else "not"


def locus_verdict(klass: str, loci: list[dict], n_gaga: int, n_refseq: int) -> str:
    """gaga_right, refseq_right, neither or unresolved, from the loci at the disagreement."""
    found = [_family(x) for x in loci]
    intact = found.count("intact")
    if klass in ("gaga_only", "refseq_only"):
        has, lacks = ("gaga_right", "refseq_right")[:: 1 if klass == "gaga_only" else -1]
        if intact:
            return has
        return "unresolved" if "unresolved" in found else lacks
    if klass not in ("merged_in_gaga", "split_in_gaga"):
        raise ValueError(f"no rule for class {klass}")
    if "unresolved" in found:
        return "unresolved"
    if intact == n_gaga:
        return "gaga_right"
    return "refseq_right" if intact == n_refseq else "neither"


def in_span(loci: list[dict], scaffold: str, strand: str, start: int, end: int) -> list[dict]:
    return [x for x in loci if (x["scaffold"], x["strand"]) == (scaffold, strand)
            and x["start"] <= end and x["end"] >= start]  # fmt: skip


def by_member(loci: list[dict], member: str) -> list[dict]:
    """Loci whose best hit is the member (ties included)."""
    return [x for x in loci if member in x["top"]]


def surplus_verdict(loci: list[dict]) -> str:
    """What the GAGA genome has of a member only RefSeq's other assembly counts."""
    if any(x["annotation"] == "member" for x in loci):
        return "annotated"
    if any(x["annotation"] != "none" for x in loci):
        return "unresolved"
    found = [_family(x) for x in loci]
    if "intact" in found:
        return "missed_by_gaga"
    if "unresolved" in found:
        return "unresolved"
    return "broken_in_gaga_genome" if loci else "not_in_gaga_genome"


def absence(loci: list[dict], family: str) -> str:
    """A dataset without a member of the family: the best status of its unannotated loci."""
    statuses = set()
    for x in loci:
        if x["family"] != family or x["call"] == "not_family" or x["annotation"] == "member":
            continue
        if x["annotation"] != "none":
            if x["call"] == "family":
                statuses.add("unresolved")
        else:
            kind = _family(x)
            statuses.add({"intact": "annotation_miss", "not": "pseudogene"}.get(kind, kind))
    for status in ("annotation_miss", "pseudogene", "unresolved"):
        if status in statuses:
            return status
    return "deleted"


class Label(NamedTuple):
    kind: str
    scaffold: str
    strand: str
    start: int
    end: int


def refseq_labels(gff: Path) -> list[Label]:
    out = []
    with gzip.open(gff, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            kind = ""
            if f[2] == "pseudogene":
                kind = "pseudogene"
            elif f[2] == "CDS" and "LOW QUALITY PROTEIN" in f[8]:
                kind = "LOW QUALITY PROTEIN"
            if kind:
                out.append(Label(kind, f[0], f[6], int(f[3]), int(f[4])))
    return out


def labels_on(labels: list[Label], scaffold: str, strand: str, start: int, end: int) -> str:
    return ",".join(sorted({x.kind for x in labels if (x.scaffold, x.strand) == (scaffold, strand)
                            and x.start <= end and x.end >= start}))  # fmt: skip
