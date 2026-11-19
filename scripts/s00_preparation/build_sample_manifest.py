#!/usr/bin/env python3
"""Build the download manifest and the GAGA vs RefSeq assembly comparison (offline).

Reads config/taxa_selection.tsv, data/inventory/gaga_species_inventory.tsv (written by
build_gaga_inventory.py) and the snapshots in data/sources/sample/ (fetch/*.py, run via make).
Writes data/inventory/download_manifest.tsv and data/inventory/gaga_refseq_comparison.tsv.
"""

import csv
import hashlib
import json
import sys
import tomllib
import urllib.parse
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import sample  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
SOURCES = ROOT / "data/sources/sample"
OUT = ROOT / "data/inventory"
ERDA_FILES = "https://sid.erda.dk/share_redirect/fU0yBp3NH5/"
GAGA_ANNOTATION = "GAGA final reannotation (*_final_annotation_repfilt_addreannot.*)"

MANIFEST_FIELDS = [
    "dataset_id", "species", "subfamily", "role", "source", "assembly_accession",
    "assembly_name", "assembly_level", "annotation", "annotation_release_date",
    "genome_size_bp", "scaffold_n50_bp", "bundle_url", "bundle_size_bytes", "bundle_modified",
    "protein_url", "cds_url", "gff_url", "genome_url", "landing_url", "md5",
]  # fmt: skip
COMPARISON_FIELDS = [
    "dataset_id", "species", "refseq_accession", "refseq_assembly_name",
    "refseq_assembly_level", "refseq_release_date", "refseq_annotation",
    "gaga_genome_size_bp", "refseq_genome_size_bp", "size_difference_pct",
    "gaga_scaffold_n50_bp", "refseq_scaffold_n50_bp", "scaffold_n50_ratio", "assessment",
]  # fmt: skip


def write_tsv(name: str, records: list[dict], fields: list[str]) -> None:
    with (OUT / name).open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def verified_snapshots() -> dict:
    snapshots = {}
    for source in json.loads((SOURCES / "sources.json").read_text()):
        path = ROOT / source["path"]
        if hashlib.sha256(path.read_bytes()).hexdigest() != source["sha256"]:
            raise ValueError(f"Source checksum mismatch: {source['path']}")
        text = path.read_text()
        snapshots[path.name] = json.loads(text) if path.suffix == ".json" else text
    return snapshots


def refseq_record(row: dict, role: str, report: dict) -> dict:
    info, stats = report["assembly_info"], report["assembly_stats"]
    annotation = report.get("annotation_info", {})
    if not annotation:
        raise ValueError(f"{report['accession']}: RefSeq assembly has no annotation")
    return {
        "dataset_id": row["dataset_id"],
        "species": row["species"],
        "subfamily": row["subfamily"],
        "role": role,
        "source": "NCBI RefSeq",
        "assembly_accession": report["accession"],
        "assembly_name": info["assembly_name"],
        "assembly_level": info["assembly_level"],
        "annotation": annotation["name"],
        "annotation_release_date": annotation.get("release_date", ""),
        "genome_size_bp": stats["total_sequence_length"],
        "scaffold_n50_bp": stats["scaffold_n50"],
        **sample.refseq_file_urls(report["accession"], info["assembly_name"]),
        "landing_url": f"https://www.ncbi.nlm.nih.gov/datasets/genome/{report['accession']}/",
    }


def main() -> None:
    rows = sample.load_selection(ROOT / "config/taxa_selection.tsv")
    sample.validate_selection(rows)
    snapshots = verified_snapshots()
    files = snapshots["erda_genome_bundles.json"]["files"]
    reports = {r["accession"]: r for r in snapshots["ncbi_refseq_assemblies.json"]["reports"]}
    lookup = snapshots["ncbi_reference_lookup.json"]
    with (OUT / "gaga_species_inventory.tsv").open(encoding="utf-8") as handle:
        inventory = {r["gaga_id"]: r for r in csv.DictReader(handle, delimiter="\t")}

    manifest, comparison = [], []
    for row in rows:
        accession = row["refseq_accession"]
        if accession and accession not in reports:
            raise ValueError(f"{row['dataset_id']}: no NCBI report for {accession}")
        if row["annotation_source"] == "RefSeq":
            report = reports[accession]
            if report["organism"]["organism_name"] != row["species"]:
                raise ValueError(f"{accession} is {report['organism']['organism_name']}")
            if row["role"] == "ant":
                current = [r["accession"] for r in lookup[row["species"]]["reports"]]
                if accession not in current:
                    raise ValueError(f"{accession} is not NCBI's reference for {row['species']}")
            manifest.append(refseq_record(row, row["role"], report))
            continue

        study = inventory[row["dataset_id"]]
        bundle = sample.bundle_for(row["dataset_id"], files)
        manifest.append(
            {
                "dataset_id": row["dataset_id"],
                "species": row["species"],
                "subfamily": row["subfamily"],
                "role": row["role"],
                "source": "GAGA study annotation (ERDA)",
                "assembly_accession": study["ncbi_project_accessions"],
                "assembly_level": study["ncbi_project_assembly_levels"],
                "annotation": GAGA_ANNOTATION,
                "genome_size_bp": study["study_genome_size_bp"],
                "scaffold_n50_bp": study["study_scaffold_n50_bp"],
                "bundle_url": ERDA_FILES + urllib.parse.quote(bundle["path"]),
                "bundle_size_bytes": bundle["size_bytes"],
                "bundle_modified": bundle["modified"],
                "landing_url": "https://doi.org/10.17894/ucph.79f0417a-4e15-44de-91db-3f150e59a5fc",
            }
        )
        if accession:
            record = refseq_record(row, "refseq_comparison", reports[accession])
            manifest.append(record)
            gaga_size, gaga_n50 = (
                int(study["study_genome_size_bp"]),
                int(study["study_scaffold_n50_bp"]),
            )
            refseq_size, refseq_n50 = int(record["genome_size_bp"]), int(record["scaffold_n50_bp"])
            comparison.append(
                {
                    "dataset_id": row["dataset_id"],
                    "species": row["species"],
                    "refseq_accession": accession,
                    "refseq_assembly_name": record["assembly_name"],
                    "refseq_assembly_level": record["assembly_level"],
                    "refseq_release_date": reports[accession]["assembly_info"]["release_date"],
                    "refseq_annotation": record["annotation"],
                    "gaga_genome_size_bp": gaga_size,
                    "refseq_genome_size_bp": refseq_size,
                    "gaga_scaffold_n50_bp": gaga_n50,
                    "refseq_scaffold_n50_bp": refseq_n50,
                    **sample.compare_assemblies(gaga_size, gaga_n50, refseq_size, refseq_n50),
                }
            )

    lineage = tomllib.loads((ROOT / "config/params.toml").read_text())["s02_busco_qc"]["lineage"]
    busco = sample.busco_lineage(snapshots["busco_file_versions.tsv"], lineage)
    manifest.append(
        {
            "dataset_id": lineage,
            "role": "busco_lineage",
            "source": "BUSCO (ezlab)",
            "annotation": busco["release"],
            "bundle_url": busco["url"],
            "md5": busco["md5"],
            "landing_url": "https://busco-data.ezlab.org/v5/data/",
        }  # fmt: skip
    )
    release = tomllib.loads((ROOT / "config/params.toml").read_text())["s03_homologs"]
    pfam = sample.pfam_release(snapshots["pfam_md5_checksums.txt"], release["pfam_release"])
    manifest.append(
        {
            "dataset_id": "Pfam-A",
            "role": "pfam_library",
            "source": "Pfam (EBI)",
            "annotation": pfam["release"],
            "bundle_url": ";".join(pfam["urls"]),
            "md5": ";".join(f"{name}={md5}" for name, md5 in pfam["md5s"].items()),
            "landing_url": pfam["landing_url"],
        }  # fmt: skip
    )
    write_tsv("download_manifest.tsv", manifest, MANIFEST_FIELDS)
    write_tsv("gaga_refseq_comparison.tsv", comparison, COMPARISON_FIELDS)
    roles = {role: sum(r["role"] == role for r in manifest) for role in
             ("ant", "outgroup", "refseq_comparison")}  # fmt: skip
    gaga_bytes = sum(int(r.get("bundle_size_bytes", 0)) for r in manifest)
    print(
        json.dumps(
            {
                "datasets": len(manifest),
                **roles,
                "gaga_bundles_gb": round(gaga_bytes / 1e9, 2),
                "same_scaffold_n50": sum(
                    c["assessment"] == "same scaffold N50" for c in comparison
                ),
                "different_scaffold_n50": sum(
                    c["assessment"] == "different scaffold N50" for c in comparison
                ),
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
