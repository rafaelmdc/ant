#!/usr/bin/env python3
"""Keep one protein per gene, the longest, for BUSCO (s02_busco_qc).

GAGA: a protein's ID is its mRNA's ID in the GFF, and the gene is that mRNA's Parent.
RefSeq: the gene and protein ID are in each CDS header ([gene=…] [protein_id=…]).
A protein with no gene mapping is treated as its own gene. Ties keep the first in the file.
Standard library only.
"""

import argparse
import csv
import gzip
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "s01_download"))
from consistency import dataset_files  # noqa: E402
from download import dataset_dir, load_manifest  # noqa: E402

ROLES = {"ant", "outgroup", "refseq_comparison"}
GENE = re.compile(r"\[gene=([^\]]+)\]")
PROTEIN = re.compile(r"\[protein_id=([^\]]+)\]")
FIELDS = ["dataset_id", "role", "source", "key", "proteins", "genes", "selected", "unmapped"]


def _attributes(column: str) -> dict[str, str]:
    return dict(part.split("=", 1) for part in column.strip().split(";") if "=" in part)


def gaga_gene_map(gff: Path) -> dict[str, str]:
    """mRNA ID -> Parent gene, from a gzipped GFF3."""
    genes = {}
    with gzip.open(gff, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            fields = line.split("\t")
            if len(fields) > 8 and fields[2] == "mRNA":
                attributes = _attributes(fields[8])
                if "ID" in attributes and "Parent" in attributes:
                    genes[attributes["ID"]] = attributes["Parent"]
    return genes


def refseq_gene_map(cds: Path) -> dict[str, str]:
    """protein_id -> gene, from the headers of a gzipped RefSeq CDS FASTA."""
    genes = {}
    with gzip.open(cds, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith(">"):
                gene, protein = GENE.search(line), PROTEIN.search(line)
                if gene and protein:
                    genes[protein.group(1)] = gene.group(1)
    return genes


def _proteins(path: Path):
    header, lines = None, []
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(lines)
                header, lines = line[1:].split(maxsplit=1)[0], []
            else:
                lines.append(line.strip())
    if header is not None:
        yield header, "".join(lines)


def longest_per_gene(proteins: Path, gene_of: dict[str, str]) -> tuple[list[tuple[str, str]], dict]:
    """Longest protein per gene, in order of each gene's first appearance, and counts."""
    best: dict[str, tuple[str, str]] = {}
    total = unmapped = 0
    for protein_id, sequence in _proteins(proteins):
        total += 1
        gene = gene_of.get(protein_id)
        if gene is None:
            unmapped += 1
            gene = protein_id
        if gene not in best or len(sequence) > len(best[gene][1]):
            best[gene] = (protein_id, sequence)
    selected = list(best.values())
    counts = {
        "proteins": total,
        "genes": len(best),
        "selected": len(selected),
        "unmapped": unmapped,
    }
    return selected, counts


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--interim-dir", type=Path, required=True)
    args = parser.parse_args(argv)
    root = args.root.resolve()
    proteomes = args.interim_dir / "proteomes"
    proteomes.mkdir(parents=True, exist_ok=True)
    rows = []
    for d in load_manifest(root / "data/inventory/download_manifest.tsv"):
        if d.role not in ROLES:
            continue
        files = dataset_files(dataset_dir(root / "data/raw", d), d.source)
        if d.source == "gaga":
            gene_of = gaga_gene_map(files["gff"])
        else:
            gene_of = refseq_gene_map(files["cds"])
        selected, counts = longest_per_gene(files["protein"], gene_of)
        with (proteomes / f"{d.source}_{d.key}.faa").open("w") as handle:
            handle.writelines(f">{pid}\n{seq}\n" for pid, seq in selected)
        rows.append(
            {"dataset_id": d.dataset_id, "role": d.role, "source": d.source, "key": d.key, **counts}
        )
    args.out_dir.mkdir(parents=True, exist_ok=True)
    with (args.out_dir / "isoform_selection.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(f"isoforms: {len(rows)} proteomes written to {proteomes}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
