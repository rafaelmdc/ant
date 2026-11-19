"""Clan-aware Pfam domain calls for s03_homologs (PDR, Step 3 rules). Standard library only.

Reads `hmmscan --cut_ga --domtblout` (HMMER 3.4; target = Pfam family, query = sequence).

- Family-domain hits are grouped into *copies*: walking the hits in sequence order, a hit joins
  the current copy unless its HMM range overlaps some hit already in it by at least
  `copy_overlap` times the shorter range, i.e. covers the same part of the model, or starts no
  further along the model than the copy's pieces do, in which case it starts a new copy. Hits that
  advance along the model are pieces of one domain split by an insertion; a hit that goes back
  along the model is a second, partial copy (two partial copies merged into one gene model).
- `coverage`: the best copy's union of HMM positions over the model length.
- `repeated`: two or more copies, a possible merge of neighbouring gene copies.
- `extra`: other families whose envelope overlaps no family-domain hit and whose clan differs from
  the family's; overlapping or same-clan hits are the same domain seen by related models.
"""

import gzip
from pathlib import Path
from typing import NamedTuple


class DomHit(NamedTuple):
    pfam: str  # accession without version
    hmm_from: int
    hmm_to: int
    hmm_len: int
    env_from: int
    env_to: int


class DomainCall(NamedTuple):
    has_domain: bool
    coverage: float
    repeated: bool
    extra: tuple[str, ...]


def parse_domtbl(path: Path) -> dict[str, list[DomHit]]:
    hits: dict[str, list[DomHit]] = {}
    for line in Path(path).read_text().splitlines():
        if line.startswith("#") or not line.strip():
            continue
        f = line.split()
        hit = DomHit(f[1].split(".")[0], int(f[15]), int(f[16]), int(f[2]), int(f[19]), int(f[20]))
        hits.setdefault(f[3], []).append(hit)
    return hits


def load_clans(path: Path) -> dict[str, str]:
    """Pfam accession -> clan accession ("" for none), from the gzipped Pfam-A.clans.tsv."""
    clans = {}
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            clans[fields[0]] = fields[1] if len(fields) > 1 else ""
    return clans


def _overlap(a: tuple[int, int], b: tuple[int, int]) -> int:
    return max(0, min(a[1], b[1]) - max(a[0], b[0]) + 1)


def _same_part(a: DomHit, b: DomHit, copy_overlap: float) -> bool:
    shorter = min(a.hmm_to - a.hmm_from, b.hmm_to - b.hmm_from) + 1
    return _overlap((a.hmm_from, a.hmm_to), (b.hmm_from, b.hmm_to)) >= copy_overlap * shorter


def domain_call(
    hits: list[DomHit], family_pfam: str, clans: dict[str, str], copy_overlap: float
) -> DomainCall:
    family = sorted((h for h in hits if h.pfam == family_pfam), key=lambda h: h.env_from)
    if not family:
        return DomainCall(False, 0.0, False, ())
    copies: list[list[DomHit]] = [[]]
    for hit in family:
        current = copies[-1]
        backwards = current and hit.hmm_from <= max(h.hmm_from for h in current)
        if backwards or any(_same_part(hit, other, copy_overlap) for other in current):
            copies.append([])
        copies[-1].append(hit)
    model = family[0].hmm_len
    coverage = max(
        len({p for h in copy for p in range(h.hmm_from, h.hmm_to + 1)}) / model for copy in copies
    )
    clan = clans.get(family_pfam, "")
    extra = sorted(
        {
            h.pfam
            for h in hits
            if h.pfam != family_pfam
            and not any(_overlap((h.env_from, h.env_to), (f.env_from, f.env_to)) for f in family)
            and not (clan and clans.get(h.pfam, "") == clan)
        }
    )
    return DomainCall(True, round(coverage, 3), len(copies) > 1, tuple(extra))
