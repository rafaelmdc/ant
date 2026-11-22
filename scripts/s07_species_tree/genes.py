#!/usr/bin/env python3
"""Per-gene helpers for the species tree (Step 7): sampling, exclusion, supermatrix, collection.

    genes.py sample LIST N SEED > out.txt          a seeded sample of N genes, sorted
    genes.py check TRIMMED MIN_SITES               exit 0 if usable, else print the reason, exit 3
    genes.py supermatrix ALN_DIR LIST > super.faa  concatenation in LIST order
    genes.py collect --genes LIST --cache-dirs ENTRIES --out DIR

`collect` reads ENTRIES (`gene<TAB>cache entry` per line), whose entries hold `trim.faa` and
either `gene.treefile` or `excluded.txt`, and writes `genetrees.nwk` (one tree per used gene, in
LIST order), `used.txt`, `excluded.tsv` and `alignments/<gene>.faa`. Standard library only.
"""

import argparse
import random
import shutil
import sys
from pathlib import Path

MIN_TAXA = 4
EXCLUDED = 3  # exit status of `check` for an excluded gene


def read_fasta(text: str) -> dict[str, str]:
    records: dict[str, str] = {}
    name = None
    for line in text.splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
            records[name] = ""
        elif name is not None:
            records[name] += line.strip()
    return records


def sample(genes: list[str], n: int, seed: int) -> list[str]:
    """A seeded sample of n genes, independent of the input order, returned sorted."""
    if len(genes) < n:
        raise ValueError(f"asked for {n} genes, only {len(genes)} available")
    return sorted(random.Random(seed).sample(sorted(genes), n))


def exclusion(trimmed_fasta: str, min_sites: int, min_taxa: int = MIN_TAXA) -> str | None:
    """Why a trimmed alignment is unusable, or None."""
    records = read_fasta(trimmed_fasta)
    if len(records) < min_taxa:
        return f"{len(records)} taxa < {min_taxa}"
    sites = len(next(iter(records.values())))
    if sites < min_sites:
        return f"{sites} sites < {min_sites}"
    return None


def supermatrix(alignments: dict[str, dict[str, str]], genes: list[str]) -> dict[str, str]:
    """Taxon -> concatenated sequence in `genes` order; every gene must have every taxon."""
    taxa = sorted({t for g in genes for t in alignments[g]})
    out = {t: [] for t in taxa}
    for gene in genes:
        for t in taxa:
            if t not in alignments[gene]:
                raise ValueError(f"gene {gene} lacks taxon {t}")
            out[t].append(alignments[gene][t])
    return {t: "".join(parts) for t, parts in out.items()}


def _lines(path: Path) -> list[str]:
    return [line for line in path.read_text().splitlines() if line]


def collect(genes: list[str], entries: dict[str, Path], out: Path) -> None:
    (out / "alignments").mkdir(parents=True, exist_ok=True)
    trees, used, excluded = [], [], []
    for gene in genes:
        entry = entries[gene]
        if (entry / "excluded.txt").is_file():
            excluded.append((gene, (entry / "excluded.txt").read_text().strip()))
            continue
        trees.append((entry / "gene.treefile").read_text().strip())
        used.append(gene)
        shutil.copy(entry / "trim.faa", out / "alignments" / f"{gene}.faa")
    (out / "genetrees.nwk").write_text("".join(f"{t}\n" for t in trees))
    (out / "used.txt").write_text("".join(f"{g}\n" for g in used))
    (out / "excluded.tsv").write_text(
        "gene\treason\n" + "".join(f"{g}\t{r}\n" for g, r in excluded)
    )


def main(argv: list[str] | None = None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    command, *args = argv
    if command == "sample":
        listing, n, seed = args
        print("\n".join(sample(_lines(Path(listing)), int(n), int(seed))))
    elif command == "check":
        trimmed, min_sites = args
        reason = exclusion(Path(trimmed).read_text(), int(min_sites))
        if reason:
            print(reason)
            return EXCLUDED
    elif command == "supermatrix":
        aln_dir, listing = args
        genes = _lines(Path(listing))
        alns = {g: read_fasta((Path(aln_dir) / f"{g}.faa").read_text()) for g in genes}
        sys.stdout.write("".join(f">{t}\n{s}\n" for t, s in supermatrix(alns, genes).items()))
    elif command == "collect":
        parser = argparse.ArgumentParser(prog="genes.py collect")
        for flag in ("genes", "cache-dirs", "out"):
            parser.add_argument(f"--{flag}", type=Path, required=True)
        a = parser.parse_args(args)
        entries = dict(line.split("\t") for line in _lines(a.cache_dirs))
        collect(_lines(a.genes), {g: Path(e) for g, e in entries.items()}, a.out)
    else:
        raise SystemExit(f"unknown command {command}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
