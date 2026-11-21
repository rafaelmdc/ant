#!/usr/bin/env python3
"""Select BUSCO single-copy genes by taxon occupancy and write one FASTA per gene (Step 7).

    orthologs.py --summary S --busco-root B --min-occupancy F --out DIR
                 [--taxa-selection config/taxa_selection.tsv]

Taxa are the rows of the BUSCO summary S with role `ant` or `outgroup` (never `refseq_comparison`);
the BUSCO files of a taxon are B/<source>_<key>/single_copy_busco_sequences/<gene>.faa. A gene is
selected when it is single-copy in at least F * (number of taxa) taxa. Writes, to DIR,
`genes/<gene>.faa` (one record per present taxon, header `>dataset_id`, sequence unchanged),
`occupancy.tsv` (`gene`, `n_taxa`, then one 0/1 column per dataset_id in summary order),
`selected.txt` (one gene per line) and `taxa.tsv` (`dataset_id`, `species`, `subfamily`, `role`,
`n_genes`; species and subfamily come from the taxa selection table). Standard library only.
"""

import argparse
import csv
import sys
from pathlib import Path

ROLES = ("ant", "outgroup")


def read_tsv(path: Path) -> list[dict]:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def sample_taxa(summary: list[dict]) -> dict[str, str]:
    """dataset_id -> BUSCO folder name `<source>_<key>`, for ants and outgroups."""
    return {r["dataset_id"]: f"{r['source']}_{r['key']}" for r in summary if r["role"] in ROLES}


def gene_dir(busco_root: Path, dataset_id: str, folder: str) -> Path:
    path = busco_root / folder / "single_copy_busco_sequences"
    if not path.is_dir():
        raise FileNotFoundError(f"{dataset_id}: no BUSCO sequence folder {path}")
    return path


def occupancy(busco_root: Path, taxa: dict[str, str]) -> dict[str, set[str]]:
    """Gene file stem -> the dataset_ids that have it as a single-copy BUSCO."""
    occ: dict[str, set[str]] = {}
    for dataset_id, folder in taxa.items():
        for path in gene_dir(busco_root, dataset_id, folder).glob("*.faa"):
            occ.setdefault(path.stem, set()).add(dataset_id)
    return occ


def select(occ: dict[str, set[str]], n_taxa: int, min_occupancy: float) -> list[str]:
    return sorted(g for g, present in occ.items() if len(present) >= min_occupancy * n_taxa)


def gene_fasta(gene: str, busco_root: Path, taxa: dict[str, str]) -> str:
    """One record per taxon that has the gene, headed `>dataset_id`; the sequence is unchanged."""
    out = []
    for dataset_id, folder in taxa.items():
        path = gene_dir(busco_root, dataset_id, folder) / f"{gene}.faa"
        if not path.is_file():
            continue
        lines = path.read_text().splitlines()
        if sum(line.startswith(">") for line in lines) != 1 or not lines[0].startswith(">"):
            raise ValueError(f"{dataset_id}, {gene}: expected exactly one sequence in {path}")
        out.append(f">{dataset_id}\n" + "".join(line + "\n" for line in lines[1:]))
    return "".join(out)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--summary", type=Path, required=True)
    parser.add_argument("--busco-root", type=Path, required=True)
    parser.add_argument("--min-occupancy", type=float, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--taxa-selection", type=Path, default=Path("config/taxa_selection.tsv"))
    args = parser.parse_args(argv)

    taxa = sample_taxa(read_tsv(args.summary))
    occ = occupancy(args.busco_root, taxa)
    selected = select(occ, len(taxa), args.min_occupancy)

    genes = args.out / "genes"
    genes.mkdir(parents=True, exist_ok=True)
    for gene in selected:
        (genes / f"{gene}.faa").write_text(gene_fasta(gene, args.busco_root, taxa))
    (args.out / "selected.txt").write_text("".join(f"{g}\n" for g in selected))

    ids = list(taxa)
    with open(args.out / "occupancy.tsv", "w") as handle:
        handle.write("\t".join(["gene", "n_taxa", *ids]) + "\n")
        for gene in sorted(occ):
            row = [gene, str(len(occ[gene])), *("1" if i in occ[gene] else "0" for i in ids)]
            handle.write("\t".join(row) + "\n")

    info = {r["dataset_id"]: r for r in read_tsv(args.taxa_selection)}
    with open(args.out / "taxa.tsv", "w") as handle:
        handle.write("dataset_id\tspecies\tsubfamily\trole\tn_genes\n")
        for dataset_id in ids:
            r = info[dataset_id]
            n = sum(dataset_id in occ[g] for g in selected)
            handle.write(f"{dataset_id}\t{r['species']}\t{r['subfamily']}\t{r['role']}\t{n}\n")
    print(f"{len(selected)} of {len(occ)} genes selected for {len(taxa)} taxa", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
