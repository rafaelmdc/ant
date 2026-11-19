"""GAGA vs RefSeq locus classes for the shared-assembly ants (PDR, Step 3 rules).

GAGA and RefSeq name the same scaffolds differently, so sequences are paired by identical sequence
digest (s01_download/consistency.scan_fasta), using only digests unique on both sides. Two family
members are linked when their genes lie on paired sequences, on the same strand, overlapping by
at least 1 bp. Each connected group is classed by how many genes it has on each side; a gene on a
sequence with no counterpart is not comparable. No count is changed (PDR). Standard library only.
"""

import sys
from collections import defaultdict
from pathlib import Path
from typing import NamedTuple

sys.path.insert(0, str(Path(__file__).resolve().parent))
from genes import Span  # noqa: E402


class LocusGroup(NamedTuple):
    gaga_genes: tuple[str, ...]
    refseq_genes: tuple[str, ...]
    klass: str


def _unique(digests: dict[str, tuple[int, str]]) -> dict[tuple[int, str], str]:
    by_digest = defaultdict(list)
    for seqid, digest in digests.items():
        by_digest[digest].append(seqid)
    return {d: ids[0] for d, ids in by_digest.items() if len(ids) == 1}


def sequence_map(
    gaga: dict[str, tuple[int, str]], refseq: dict[str, tuple[int, str]]
) -> dict[str, str]:
    """GAGA seqid -> RefSeq seqid, where the sequence is identical and unique on both sides."""
    g, r = _unique(gaga), _unique(refseq)
    return {g[d]: r[d] for d in sorted(g.keys() & r.keys(), key=lambda d: g[d])}


def _klass(n_gaga: int, n_refseq: int) -> str:
    if n_gaga and not n_refseq:
        return "gaga_only"
    if n_refseq and not n_gaga:
        return "refseq_only"
    if n_gaga == 1 and n_refseq == 1:
        return "match"
    if n_refseq == 1:
        return "split_in_gaga"
    if n_gaga == 1:
        return "merged_in_gaga"
    return "complex"


def compare_loci(
    gaga: dict[str, Span], refseq: dict[str, Span], seqmap: dict[str, str]
) -> list[LocusGroup]:
    mapped = set(seqmap.values())
    groups = [
        LocusGroup((g,), (), "not_comparable") for g, s in gaga.items() if s.seqid not in seqmap
    ]
    groups += [
        LocusGroup((), (r,), "not_comparable") for r, s in refseq.items() if s.seqid not in mapped
    ]
    parent = {("g", g): ("g", g) for g, s in gaga.items() if s.seqid in seqmap}
    parent |= {("r", r): ("r", r) for r, s in refseq.items() if s.seqid in mapped}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for g, gs in gaga.items():
        if gs.seqid not in seqmap:
            continue
        for r, rs in refseq.items():
            if (
                rs.seqid == seqmap[gs.seqid]
                and rs.strand == gs.strand
                and min(gs.end, rs.end) >= max(gs.start, rs.start)
            ):
                parent[find(("g", g))] = find(("r", r))
    components = defaultdict(list)
    for node in parent:
        components[find(node)].append(node)
    for nodes in components.values():
        g = tuple(sorted(n for side, n in nodes if side == "g"))
        r = tuple(sorted(n for side, n in nodes if side == "r"))
        groups.append(LocusGroup(g, r, _klass(len(g), len(r))))
    return sorted(groups, key=lambda grp: (not grp.gaga_genes, grp.gaga_genes, grp.refseq_genes))
