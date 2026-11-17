#!/usr/bin/env python3
"""ID consistency checks and the GAGA vs RefSeq genome comparison (s01_download).

For every downloaded dataset: each GFF sequence ID must be in the genome FASTA, and each protein
must have a CDS. For the ants with both a GAGA and a RefSeq dataset, the two genomes are
compared sequence by sequence (MD5 of the upper-cased sequence, so soft-masking is ignored).
Standard library only.
"""

import argparse
import csv
import gzip
import hashlib
import re
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from antpipe import params  # noqa: E402
from download import OK, dataset_dir, load_manifest  # noqa: E402

GAGA_SUFFIXES = {
    "protein": "_final_annotation_repfilt_addreannot.pep.fasta.gz",
    "cds": "_final_annotation_repfilt_addreannot.cds.fasta.gz",
    "gff": "_final_annotation_repfilt_addreannot_v3fixed.gff3.gz",
}
REFSEQ_SUFFIXES = {
    "protein": "_protein.faa.gz",
    "cds": "_cds_from_genomic.fna.gz",
    "gff": "_genomic.gff.gz",
    "genome": "_genomic.fna.gz",
}
PROTEIN_ID = re.compile(r"\[protein_id=([^\]]+)\]")
EXAMPLES = 5
CONSISTENCY_FIELDS = [
    "dataset_id", "role", "source", "genome_sequences", "gff_seqids", "gff_seqids_not_in_genome",
    "proteins", "proteins_without_cds", "examples", "ok", "accepted",
]  # fmt: skip
COMPARISON_FIELDS = [
    "dataset_id", "refseq_accession", "status", "gaga_sequences", "refseq_sequences", "gaga_bp",
    "refseq_bp", "identical_sequences", "gaga_bp_in_identical", "pct_gaga_bp_identical",
]  # fmt: skip


def _matches(path: Path, source: str, role: str) -> bool:
    name = path.name
    if source == "gaga":
        if role == "genome":
            return "softMasked" in name and name.endswith(".fasta.gz")
        return name.endswith(GAGA_SUFFIXES[role])
    if role == "genome" and ("_cds_from_" in name or "_rna_from_" in name):
        return False
    return name.endswith(REFSEQ_SUFFIXES[role])


def dataset_files(path: Path, source: str) -> dict[str, Path]:
    """The protein, CDS, GFF and genome files of one dataset (exactly one each)."""
    files = [p for p in Path(path).rglob("*") if p.is_file()]
    found = {}
    for role in ("protein", "cds", "gff", "genome"):
        hits = [p for p in files if _matches(p, source, role)]
        if len(hits) != 1:
            raise ValueError(f"{path}: expected one {role} file, found {len(hits)}")
        found[role] = hits[0]
    return found


def _records(path: Path):
    """Yield (header, sequence lines) for each record of a gzipped FASTA."""
    header, lines = None, []
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith(">"):
                if header is not None:
                    yield header, lines
                header, lines = line[1:].rstrip("\n"), []
            else:
                lines.append(line.strip())
    if header is not None:
        yield header, lines


def fasta_ids(path: Path) -> list[str]:
    ids = []
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith(">"):
                ids.append(line[1:].split(maxsplit=1)[0])
    return ids


def fasta_digests(path: Path) -> dict[str, tuple[int, str]]:
    """First header word -> (length, MD5 of the upper-cased sequence)."""
    digests = {}
    for header, lines in _records(path):
        digest, length = hashlib.md5(), 0
        for line in lines:
            digest.update(line.upper().encode())
            length += len(line)
        digests[header.split(maxsplit=1)[0]] = (length, digest.hexdigest())
    return digests


def gff_seqids(path: Path) -> set[str]:
    seqids = set()
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("##FASTA"):
                break
            if line.strip() and not line.startswith("#"):
                seqids.add(line.split("\t", 1)[0])
    return seqids


def protein_cds_pairs(cds: Path, source: str) -> set[str]:
    """Protein IDs that have a CDS: GAGA CDS FASTA IDs; RefSeq `[protein_id=…]` in CDS headers."""
    if source == "gaga":
        return set(fasta_ids(cds))
    with gzip.open(cds, "rt", encoding="utf-8", errors="replace") as handle:
        return {
            m.group(1)
            for line in handle
            if line.startswith(">")
            for m in [PROTEIN_ID.search(line)]
            if m
        }


def check_dataset(path: Path, source: str) -> dict:
    files = dataset_files(path, source)
    genome = set(fasta_ids(files["genome"]))
    seqids = gff_seqids(files["gff"])
    proteins = fasta_ids(files["protein"])
    with_cds = protein_cds_pairs(files["cds"], source)
    unknown = sorted(seqids - genome)
    orphan = [p for p in proteins if p not in with_cds]
    return {
        "genome_sequences": len(genome),
        "gff_seqids": len(seqids),
        "gff_seqids_not_in_genome": len(unknown),
        "proteins": len(proteins),
        "proteins_without_cds": len(orphan),
        "examples": ";".join(unknown[:EXAMPLES] + orphan[:EXAMPLES]),
        "ok": not unknown and not orphan,
    }


def compare_genomes(gaga: Path, refseq: Path) -> dict:
    g, r = fasta_digests(gaga), fasta_digests(refseq)
    refseq_digests = {v for v in r.values()}
    identical = [length for length, digest in g.values() if (length, digest) in refseq_digests]
    gaga_bp = sum(length for length, _ in g.values())
    return {
        "gaga_sequences": len(g),
        "refseq_sequences": len(r),
        "gaga_bp": gaga_bp,
        "refseq_bp": sum(length for length, _ in r.values()),
        "identical_sequences": len(identical),
        "gaga_bp_in_identical": sum(identical),
        "pct_gaga_bp_identical": round(100 * sum(identical) / gaga_bp, 1) if gaga_bp else 0.0,
    }


def _check(job):
    path, source = job
    try:
        return check_dataset(path, source)
    except ValueError as error:
        return {"examples": str(error), "ok": False}


def _compare(job):
    return compare_genomes(*job)


def _run(function, jobs, workers):
    if workers <= 1:
        return [function(j) for j in jobs]
    with ProcessPoolExecutor(workers) as pool:
        return list(pool.map(function, jobs))


def _write(path: Path, rows: list[dict], fields: list[str]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fields, delimiter="\t", lineterminator="\n", extrasaction="ignore"
        )
        writer.writeheader()
        writer.writerows(rows)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    args = parser.parse_args(argv)
    root = args.root.resolve()
    config = root / "config/params.toml"
    workers = params.get("global.threads", config)
    accepted = set(params.get("s01_download.accepted_id_mismatches", config))
    raw = root / "data/raw"
    datasets = load_manifest(root / "data/inventory/download_manifest.tsv")
    with (args.out_dir / "download_report.tsv").open(newline="") as handle:
        status = {
            (r["source"], r["dataset_id"]): r["status"]
            for r in csv.DictReader(handle, delimiter="\t")
        }
    # Only genome datasets are checked; the BUSCO lineage has no annotation to compare.
    ready = [
        d for d in datasets
        if d.source != "busco" and status.get((d.source, d.dataset_id)) in OK
    ]  # fmt: skip

    results = _run(_check, [(dataset_dir(raw, d), d.source) for d in ready], workers)
    rows = []
    for d, result in zip(ready, results, strict=True):
        rows.append(
            {
                "dataset_id": d.dataset_id,
                "role": d.role,
                "source": d.source,
                **result,
                "accepted": "yes" if d.dataset_id in accepted else "no",
            }  # fmt: skip
        )
    _write(args.out_dir / "consistency.tsv", rows, CONSISTENCY_FIELDS)

    gaga = {d.dataset_id: d for d in ready if d.source == "gaga"}
    ready_keys = {(d.source, d.key) for d in ready}
    pairs, comparison = [], []
    for d in datasets:
        if d.role != "refseq_comparison":
            continue
        row = {"dataset_id": d.dataset_id, "refseq_accession": d.key}
        if d.dataset_id in gaga and ("refseq", d.key) in ready_keys:
            pairs.append(
                (
                    dataset_files(dataset_dir(raw, gaga[d.dataset_id]), "gaga")["genome"],
                    dataset_files(dataset_dir(raw, d), "refseq")["genome"],
                )
            )
            row["status"] = "compared"
        else:
            row["status"] = "missing_dataset"
        comparison.append(row)
    compared = iter(_run(_compare, pairs, workers))
    for row in comparison:
        if row["status"] == "compared":
            row.update(next(compared))
    _write(args.out_dir / "genome_comparison.tsv", comparison, COMPARISON_FIELDS)

    failing = [r for r in rows if not r["ok"] and r["accepted"] == "no"]
    for r in failing:
        print(f"  {r['dataset_id']} ({r['source']}): {r['examples']}", file=sys.stderr)
    print(
        f"consistency: {len(rows) - len(failing)}/{len(rows)} datasets pass or accepted; "
        f"genomes compared: {len(pairs)}/{len(comparison)}"
    )
    return 1 if failing else 0


if __name__ == "__main__":
    sys.exit(main())
