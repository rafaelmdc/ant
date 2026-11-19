"""Gene maps, gene spans and product names for s03_homologs. Standard library only.

GAGA: a protein's ID is its mRNA's ID, and its gene is that mRNA's `Parent`; gene spans come from
the GFF `gene` features by `ID`. RefSeq: a protein's gene is its NCBI GeneID (from the CDS header's
`db_xref`), and gene spans come from `gene` features by the GeneID in `Dbxref`. A protein with no
gene in the annotation is its own gene, and that is recorded.
"""

import gzip
import re
import sys
from pathlib import Path
from typing import NamedTuple

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "s02_busco_qc"))
from isoforms import gaga_gene_map  # noqa: E402

PROTEIN = re.compile(r"\[protein_id=([^\]]+)\]")
DB_XREF = re.compile(r"\[db_xref=([^\]]+)\]")


class Span(NamedTuple):
    seqid: str
    start: int
    end: int
    strand: str


def gaga_genes(gff: Path) -> dict[str, str]:
    """mRNA (protein) ID -> gene ID, from a gzipped GAGA GFF3."""
    return gaga_gene_map(gff)


def _geneid(xrefs: str) -> str | None:
    for xref in xrefs.split(","):
        if xref.startswith("GeneID:"):
            return xref
    return None


def refseq_genes(cds: Path) -> dict[str, str]:
    """protein_id -> "GeneID:<n>", from the headers of a gzipped RefSeq CDS FASTA."""
    genes = {}
    with gzip.open(cds, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith(">"):
                protein, xref = PROTEIN.search(line), DB_XREF.search(line)
                gene = _geneid(xref.group(1)) if xref else None
                if protein and gene:
                    genes[protein.group(1)] = gene
    return genes


def gene_of(protein: str, genes: dict[str, str]) -> tuple[str, str]:
    """(gene, "annotation"), or (protein, "protein") when the annotation has no gene for it."""
    return (genes[protein], "annotation") if protein in genes else (protein, "protein")


def _attributes(column: str) -> dict[str, str]:
    return dict(part.split("=", 1) for part in column.strip().split(";") if "=" in part)


def gene_spans(gff: Path, source: str) -> dict[str, Span]:
    """Gene -> Span from the `gene` features of a gzipped GFF3 (GAGA by ID, RefSeq by GeneID)."""
    spans = {}
    with gzip.open(gff, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("##FASTA"):
                break
            fields = line.split("\t")
            if len(fields) < 9 or fields[2] != "gene":
                continue
            attributes = _attributes(fields[8])
            gene = (
                attributes.get("ID") if source == "gaga" else _geneid(attributes.get("Dbxref", ""))
            )
            if gene:
                spans[gene] = Span(fields[0], int(fields[3]), int(fields[4]), fields[6])
    return spans


def refseq_products(faa: Path) -> dict[str, str]:
    """protein ID -> product name: the header text between the ID and the final " [species]"."""
    names = {}
    with gzip.open(faa, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith(">"):
                protein, _, rest = line[1:].rstrip("\n").partition(" ")
                names[protein] = rest.rsplit(" [", 1)[0] if rest.endswith("]") else rest
    return names
