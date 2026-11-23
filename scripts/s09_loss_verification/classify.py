"""What a locus is: its annotation, whether it belongs to the family, and its class.

Rules: PDR, Step 9. Standard library only.
"""

import gzip
from collections import defaultdict
from pathlib import Path
from typing import NamedTuple


class Gene(NamedTuple):
    name: str
    scaffold: str
    strand: str
    cds: tuple[tuple[int, int], ...]
    status: str  # member | excluded:<reason> | other


def gene_statuses(candidates: list[dict], dataset_id: str, source: str) -> dict[str, str]:
    """Gene -> member, or excluded:<reason>, from Step 3's candidates of one annotation."""
    out: dict[str, str] = {}
    for r in candidates:
        if (r["dataset_id"], r["source"]) != (dataset_id, source):
            continue
        if r["status"] == "included":
            out[r["gene"]] = "member"
        elif r["status"] != "excluded:other_isoform":
            out.setdefault(r["gene"], r["status"])
    return out


def _attributes(text: str) -> dict[str, str]:
    return dict(p.split("=", 1) for p in text.strip().split(";") if "=" in p)


def gff_genes(gff: Path, source: str, statuses: dict[str, str]) -> list[Gene]:
    """Every gene with a coding sequence; its status, or other when Step 3 did not see it."""
    parent: dict[str, str] = {}
    blocks: dict[str, set[tuple[int, int]]] = defaultdict(set)
    place: dict[str, tuple[str, str]] = {}
    pending = []
    with gzip.open(gff, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("##FASTA"):
                break
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] not in ("mRNA", "CDS"):
                continue
            a = _attributes(f[8])
            if f[2] == "mRNA":
                parent[a.get("ID", "")] = a.get("Parent", "")
            else:
                pending.append((f[0], f[6], int(f[3]), int(f[4]), a))
    for scaffold, strand, start, end, a in pending:
        if source == "gaga":
            gene = parent.get(a.get("Parent", ""), "")
        else:
            ids = [x for x in a.get("Dbxref", "").split(",") if x.startswith("GeneID:")]
            gene = ids[0] if ids else ""
        if gene:
            blocks[gene].add((start, end))
            place.setdefault(gene, (scaffold, strand))
    return [Gene(g, *place[g], tuple(sorted(b)), statuses.get(g, "other"))
            for g, b in blocks.items()]  # fmt: skip


def _shared(a: tuple[tuple[int, int], ...], b: tuple[tuple[int, int], ...]) -> int:
    return sum(max(0, min(x1, y1) - max(x0, y0) + 1) for x0, x1 in a for y0, y1 in b)


def annotation(locus, genes: list[Gene]) -> tuple[str, tuple[str, ...]]:
    """(member | excluded:<reason> | other | none, the genes) sharing coding sequence with it."""
    m = locus.model
    hits = [g for g in genes if (g.scaffold, g.strand) == (m.scaffold, m.strand)
            and _shared(m.cds, g.cds)]  # fmt: skip
    for wanted in ("member", "excluded", "other"):
        found = [g for g in hits if g.status.split(":")[0] == wanted]
        if found:
            return sorted(g.status for g in found)[0], tuple(sorted(g.name for g in found))
    return "none", ()


def family_call(best: list[tuple[str, float]], subjects: dict[str, str]) -> str:
    """The category of the top-scoring subjects: family, not_family or undetermined."""
    kinds = [(subjects[s], score) for s, score in best]
    if not kinds:
        return "undetermined"
    top = max(score for _, score in kinds)
    first = {k for k, score in kinds if score == top}
    if first == {"member"}:
        return "family"
    return "not_family" if first == {"reject"} else "undetermined"


def nearest(best: list[tuple[str, float]], copies: set[str]) -> set[str]:
    """The top-scoring gene-set copies, ties included."""
    mine = [(s, score) for s, score in best if s in copies]
    top = max((score for _, score in mine), default=None)
    return {s for s, score in mine if score == top}


def near_edge(locus, gaps: dict[str, list[tuple[int, int]]], lengths: dict[str, int],
              edge_bp: int) -> bool:  # fmt: skip
    m = locus.model
    if m.start <= edge_bp or lengths[m.scaffold] - m.end < edge_bp:
        return True
    return any(b >= m.start - edge_bp and a <= m.end + edge_bp for a, b in gaps[m.scaffold])


def status(locus, gaps, lengths, p: dict) -> tuple[str, int]:
    """(intact | broken | unresolved, number of frameshifts and in-frame stops)."""
    m = locus.model
    defects = m.frameshifts + m.stops
    whole = (m.qend - m.qstart + 1) / m.qlen >= p["min_coverage"]
    if not whole:
        return ("unresolved" if near_edge(locus, gaps, lengths, p["edge_bp"]) or not defects
                else "broken"), defects  # fmt: skip
    return ("broken" if defects else "intact"), defects
