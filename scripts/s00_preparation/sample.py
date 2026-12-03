"""Shared logic for the agreed sample: selection checks, ERDA listing, RefSeq URLs, comparison.

Standard library only. Imported by the s00 builders and the fetch script.
"""

import csv
import html
import re
from pathlib import Path

# The agreed sample (docs/decision-record.md, "Sampling"): 56 ants covering all 12 subfamilies, 4 outgroups.
ANTS = 56
OUTGROUPS = 4
SUBFAMILIES = 12
SOURCES = {"GAGA", "RefSeq"}
REFSEQ_ACCESSION = re.compile(r"GCF_\d{9}\.\d+")
NCBI_FTP = "https://ftp.ncbi.nlm.nih.gov/genomes/all"


def load_selection(path: Path) -> list[dict]:
    with Path(path).open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def validate_selection(rows: list[dict]) -> None:
    """Raise ValueError unless the rows describe the agreed 56 + 4 sample."""
    ids = [r["dataset_id"] for r in rows]
    if len(ids) != len(set(ids)):
        raise ValueError("Dataset IDs must be unique")
    ants = [r for r in rows if r["role"] == "ant"]
    outgroups = [r for r in rows if r["role"] == "outgroup"]
    if len(ants) != ANTS:
        raise ValueError(f"Sample must contain {ANTS} ants, found {len(ants)}")
    if len(outgroups) != OUTGROUPS:
        raise ValueError(f"Sample must contain {OUTGROUPS} outgroups, found {len(outgroups)}")
    if len(ants) + len(outgroups) != len(rows):
        raise ValueError("Every row's role must be 'ant' or 'outgroup'")
    for r in rows:
        if r["annotation_source"] not in SOURCES:
            raise ValueError(f"{r['dataset_id']}: unknown annotation source")
        accession = r["refseq_accession"]
        if accession and not REFSEQ_ACCESSION.fullmatch(accession):
            raise ValueError(f"{r['dataset_id']}: RefSeq accession must look like GCF_000000000.1")
        if r["annotation_source"] == "RefSeq" and accession != r["dataset_id"]:
            raise ValueError(f"{r['dataset_id']}: RefSeq accession must equal the dataset ID")
    if len({r["subfamily"] for r in ants}) != SUBFAMILIES:
        raise ValueError(f"Ants must cover all {SUBFAMILIES} subfamilies")
    if {"GAGA-0521", "GAGA-0522"} <= set(ids):
        raise ValueError("Do not count both Myrmecia croslandi karyotypes as separate species")


_LISTING_ROW = re.compile(
    r"name='path' value='([^']+)'.*?class=\"file_details\"><tt>(.*?)</tt>", re.DOTALL
)


def parse_erda_listing(page: str) -> list[dict]:
    """Return path, size and modification date for each file in an ERDA ls.py page."""
    files = []
    for path, details in _LISTING_ROW.findall(page):
        size, modified = html.unescape(details).replace("\xa0", " ").split(maxsplit=1)
        files.append(
            {"path": path, "size_bytes": int(size), "modified": " ".join(modified.split())}
        )
    return files


def bundle_for(dataset_id: str, files: list[dict]) -> dict:
    """The single `<dataset_id>_*.tar.gz` bundle in the listing."""
    hits = [
        f
        for f in files
        if f["path"].rsplit("/", 1)[-1].startswith(dataset_id + "_")
        and f["path"].endswith(".tar.gz")
    ]
    if len(hits) != 1:
        raise ValueError(
            f"{dataset_id}: expected one bundle in the ERDA listing, found {len(hits)}"
        )
    return hits[0]


def refseq_file_urls(accession: str, assembly_name: str) -> dict:
    """Protein, CDS, GFF and genome URLs in the NCBI FTP layout for one assembly."""
    prefix, digits = accession.split("_")
    number = digits.split(".")[0]
    folder = f"{accession}_{assembly_name.replace(' ', '_')}"
    stem = f"{NCBI_FTP}/{prefix}/{number[:3]}/{number[3:6]}/{number[6:9]}/{folder}/{folder}"
    return {
        "protein_url": stem + "_protein.faa.gz",
        "cds_url": stem + "_cds_from_genomic.fna.gz",
        "gff_url": stem + "_genomic.gff.gz",
        "genome_url": stem + "_genomic.fna.gz",
    }


def compare_assemblies(gaga_size: int, gaga_n50: int, refseq_size: int, refseq_n50: int) -> dict:
    """Compare GAGA's filtered assembly with a RefSeq assembly by size and scaffold N50."""
    return {
        "size_difference_pct": round((refseq_size - gaga_size) / gaga_size * 100, 1),
        "scaffold_n50_ratio": round(refseq_n50 / gaga_n50, 2),
        "assessment": "same scaffold N50" if gaga_n50 == refseq_n50 else "different scaffold N50",
    }


BUSCO_LINEAGES = "https://busco-data.ezlab.org/v5/data/lineages"


def busco_lineage(index_text: str, lineage: str) -> dict:
    """Release, MD5 and URL of one lineage in BUSCO's file_versions.tsv index."""
    hits = [line.split("\t") for line in index_text.splitlines() if line.split("\t")[0] == lineage]
    if len(hits) != 1:
        raise ValueError(f"expected {lineage} once in the BUSCO index, found {len(hits)}")
    _, release, md5, *_ = hits[0]
    return {"release": release, "md5": md5, "url": f"{BUSCO_LINEAGES}/{lineage}.{release}.tar.gz"}


PFAM_RELEASES = "https://ftp.ebi.ac.uk/pub/databases/Pfam/releases"
PFAM_FILES = ("Pfam-A.hmm.gz", "Pfam-A.clans.tsv.gz")  # profile models, then each family's clan


def pfam_release(md5_text: str, release: str) -> dict:
    """URLs and MD5s of the two Pfam files Step 3 needs, from a release's md5_checksums."""
    listed = {}
    for line in md5_text.splitlines():
        parts = line.split()
        if len(parts) == 2:
            listed[parts[1]] = parts[0]
    missing = [name for name in PFAM_FILES if name not in listed]
    if missing:
        raise ValueError(f"Pfam {release} md5_checksums lacks {', '.join(missing)}")
    base = f"{PFAM_RELEASES}/Pfam{release}/"
    return {
        "release": release,
        "urls": [base + name for name in PFAM_FILES],
        "md5s": {name: listed[name] for name in PFAM_FILES},
        "landing_url": base,
    }
