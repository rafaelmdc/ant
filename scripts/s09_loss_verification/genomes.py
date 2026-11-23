"""The genomes searched, with their annotation files, sequence lengths and gaps.

The 60 sample datasets, and the RefSeq assembly of each comparison ant whose assembly is not the
GAGA one (Step 3's annotation_comparison.tsv). Standard library only.
"""

import csv
import gzip
import re
from dataclasses import dataclass
from pathlib import Path

SAMPLE = ("ant", "outgroup")


@dataclass(frozen=True)
class Target:
    dataset_id: str
    source: str  # gaga | refseq
    sample: bool  # one of the 60 sample datasets, not a comparison assembly
    genome: Path
    gff: Path

    @property
    def key(self) -> str:
        return f"{self.dataset_id}__{self.source}"


def _tsv(path: Path) -> list[dict]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _one(folder: Path, pattern: str) -> Path:
    hits = [p for p in sorted(folder.rglob(pattern))
            if "representative" not in p.name and "from_genomic" not in p.name]  # fmt: skip
    if len(hits) != 1:
        raise ValueError(f"{folder}: expected one {pattern}, found {len(hits)}")
    return hits[0]


def targets(root: Path) -> list[Target]:
    root = Path(root)
    shared = {r["dataset_id"] for r in _tsv(root / "results/s03_homologs/annotation_comparison.tsv")
              if r["shared_assembly"] == "yes"}  # fmt: skip
    out = []
    for r in _tsv(root / "data/inventory/download_manifest.tsv"):
        sample = r["role"] in SAMPLE
        if not sample and (r["role"] != "refseq_comparison" or r["dataset_id"] in shared):
            continue
        if r["source"].startswith("GAGA"):
            folder = root / f"data/raw/gaga/{r['dataset_id']}"
            source, genome, gff = "gaga", "*softMasked.fasta.gz", "*_addreannot*.gff3.gz"
        else:
            folder = root / f"data/raw/refseq/{r['assembly_accession']}"
            source, genome, gff = "refseq", "*_genomic.fna.gz", "*_genomic.gff.gz"
        out.append(Target(r["dataset_id"], source, sample, _one(folder, genome),
                          _one(folder, gff)))  # fmt: skip
    return out


def proteomes(root: Path) -> list[tuple[str, str, Path]]:
    """(dataset_id, source, protein file) of the 73 annotations, comparison ones included."""
    out = []
    for r in _tsv(Path(root) / "data/inventory/download_manifest.tsv"):
        if r["role"] not in (*SAMPLE, "refseq_comparison"):
            continue
        if r["source"].startswith("GAGA"):
            folder = Path(root) / f"data/raw/gaga/{r['dataset_id']}"
            out.append((r["dataset_id"], "gaga", _one(folder, "*addreannot.pep.fasta.gz")))
        else:
            folder = Path(root) / f"data/raw/refseq/{r['assembly_accession']}"
            out.append((r["dataset_id"], "refseq", _one(folder, "*_protein.faa.gz")))
    return out


def refseq_gff(root: Path, accession: str) -> Path:
    return _one(Path(root) / f"data/raw/refseq/{accession}", "*_genomic.gff.gz")


def sequences(fasta: Path):
    """(name, sequence) of each record, one at a time; plain or gzipped."""
    opener = gzip.open if str(fasta).endswith(".gz") else open
    name, parts = None, []
    with opener(fasta, "rt") as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(parts)
                name, parts = line[1:].split()[0], []
            else:
                parts.append(line.strip())
    if name is not None:
        yield name, "".join(parts)


def gaps(fasta: Path, min_run: int) -> dict[str, list[tuple[int, int]]]:
    """Runs of at least `min_run` N per sequence, 1-based inclusive."""
    run = re.compile(f"[Nn]{{{min_run},}}")
    return {name: [(m.start() + 1, m.end()) for m in run.finditer(seq)]
            for name, seq in sequences(fasta)}  # fmt: skip


def lengths(fasta: Path) -> dict[str, int]:
    return {name: len(seq) for name, seq in sequences(fasta)}
