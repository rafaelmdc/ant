"""Pre-tree filters and one protein per gene for s03_homologs (PDR, Step 3 rules).

Before the tree a candidate is excluded only for lacking the family's Pfam domain, or for lacking
a signal peptide when its N-terminus is complete. Extra domains are judged after the tree. Among
a gene's remaining proteins the one kept has, in order: a complete domain, no extra domain, the
highest bitscore to the query, the greatest length, the earliest place in the proteome file.
Standard library only.
"""

import sys
from dataclasses import dataclass
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from domains import DomainCall  # noqa: E402
from search import Hit  # noqa: E402

CRITERIA = ("incomplete domain", "extra domain", "lower bitscore", "shorter", "later in file")


@dataclass
class Candidate:
    dataset_id: str
    source: str
    role: str
    protein: str
    gene: str
    gene_source: str
    length: int
    file_index: int
    hit: Hit
    domain: DomainCall
    signal_peptide: bool
    n_incomplete: bool
    status: str = ""
    rule: str = ""


def prefilter(c: Candidate) -> tuple[str, str] | None:
    if not c.domain.has_domain:
        return "excluded:no_domain", "family Pfam domain absent at GA"
    if not c.signal_peptide and not c.n_incomplete:
        return "excluded:not_secreted", "no signal peptide; N-terminus complete"
    return None


def _rank(c: Candidate, min_coverage: float) -> tuple:
    return (
        c.domain.coverage < min_coverage,
        bool(c.domain.extra),
        -c.hit.bitscore,
        -c.length,
        c.file_index,
    )


def choose(candidates: list[Candidate], min_coverage: float) -> list[Candidate]:
    """Set `status` and `rule` on every candidate: one `selected` per (dataset, source, gene)."""
    genes: dict[tuple[str, str, str], list[Candidate]] = {}
    for c in candidates:
        genes.setdefault((c.dataset_id, c.source, c.gene), []).append(c)
    for (_, _, gene), group in genes.items():
        best = min(group, key=lambda c: _rank(c, min_coverage))
        best.status, best.rule = "selected", f"chosen protein of gene {gene}"
        for c in group:
            if c is best:
                continue
            ours, theirs = _rank(c, min_coverage), _rank(best, min_coverage)
            reason = next(
                CRITERIA[i] for i, (a, b) in enumerate(zip(ours, theirs, strict=True)) if a != b
            )
            c.status = "excluded:other_isoform"
            c.rule = f"other isoform of gene {gene}: {reason} (kept {best.protein})"
    return candidates
