#!/usr/bin/env python3
"""Build review tables from the recorded GAGA/NCBI metadata snapshots.

Run from any directory with Python 3; no third-party packages or network access
are required. Source hashes are checked before parsing. This inventories metadata,
not sequences, and never treats a reported annotation as a verified download.
"""

import csv
import hashlib
import json
import re
import sys
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import sample  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
SOURCES = ROOT / "data/sources/gaga"
OUT = ROOT / "data/inventory"
NS = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
ARCHIVE = "https://erda.ku.dk/archives/f31d56990b121c4a320b789d33e2810c/published-archive.html"


def write_tsv(name, records, fields):
    with (OUT / name).open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle, fields, delimiter="\t", extrasaction="ignore", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(records)


def spreadsheet_rows(path):
    """Read cached cell values from the authors' single-sheet XLSX file."""
    with zipfile.ZipFile(path) as book:
        strings = [
            "".join(node.itertext())
            for node in ET.fromstring(book.read("xl/sharedStrings.xml")).findall("m:si", NS)
        ]
        sheet = ET.fromstring(book.read("xl/worksheets/sheet1.xml"))
        for row in sheet.findall("m:sheetData/m:row", NS):
            result = {}
            for cell in row.findall("m:c", NS):
                column = re.sub(r"\d+$", "", cell.attrib["r"])
                value = cell.find("m:v", NS)
                text = "" if value is None else value.text or ""
                if cell.get("t") == "s":
                    text = strings[int(text)]
                elif cell.get("t") == "inlineStr":
                    text = "".join(cell.find("m:is", NS).itertext())
                result[column] = text.strip()
            if re.fullmatch(r"(?:GAGA|NCBI|OUT)-\d+", result.get("A", "")):
                yield result


def completeness(text):
    match = re.search(r"C:([\d.]+)%", text)
    return float(match.group(1)) if match else ""


def assembly_url(report):
    accession = report["accession"]
    prefix, digits = accession.split("_")
    number = digits.split(".")[0]
    folder = accession + "_" + report["assembly_info"]["assembly_name"].replace(" ", "_")
    return (
        f"https://ftp.ncbi.nlm.nih.gov/genomes/all/{prefix}/"
        f"{number[:3]}/{number[3:6]}/{number[6:9]}/{folder}/{folder}_genomic.fna.gz"
    )


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    for source in json.loads((SOURCES / "sources.json").read_text()):
        actual = hashlib.sha256((ROOT / source["path"]).read_bytes()).hexdigest()
        if actual != source["sha256"]:
            raise ValueError(f"Source checksum mismatch: {source['path']}")

    names = {
        row["GAGA ID"]: row
        for row in csv.DictReader((SOURCES / "species_names.tsv").open(), delimiter="\t")
    }
    tree_text = (SOURCES / "reference_tree.tre").read_text()
    tips = re.findall(r"(?:\(|,)((?:GAGA|NCBI|OUT)-\d+):", tree_text)
    if len(tips) != len(set(tips)):
        raise ValueError("Duplicate reference-tree tip identifiers")
    orthology_ids = set((SOURCES / "orthology_species.txt").read_text().split())

    reports = []
    for project in ("PRJNA1172379", "PRJNA1159026"):
        payload = json.loads((SOURCES / f"ncbi_{project}.json").read_text())
        if len(payload["reports"]) != payload["total_count"]:
            raise ValueError(f"Incomplete NCBI metadata pagination: {project}")
        reports.extend(payload["reports"])
    by_isolate, by_name = defaultdict(list), defaultdict(list)
    for report in reports:
        info = report["assembly_info"]
        isolate = (
            report["organism"]
            .get("infraspecific_names", {})
            .get("isolate", info.get("biosample", {}).get("isolate", ""))
        )
        if isolate:
            by_isolate[isolate].append(report)
        by_name[report["organism"]["organism_name"]].append(report)

    rows = []
    for source in spreadsheet_rows(SOURCES / "genome_stats.xlsx"):
        identifier = source["A"]
        matches = by_isolate.get(identifier, [])
        match_method = "exact_isolate" if matches else "unresolved"
        if not matches and len(by_name.get(source["B"], [])) == 1:
            matches = by_name[source["B"]]
            match_method = "unique_species_name_only; verify_sample"
        protein_complete = completeness(source.get("V", ""))
        flags = []
        if protein_complete != "" and protein_complete < 90:
            flags.append("protein_BUSCO_below_90_percent")
        elif protein_complete != "" and protein_complete < 95:
            flags.append("protein_BUSCO_below_95_percent")
        if source.get("K") and int(source["K"]) < 500000:
            flags.append("scaffold_N50_below_500kb")
        if "stLFR assembly" in source.get("H", ""):
            flags.append("short_read_stLFR_assembly")
        if any(marker in source["B"] for marker in (" sp.", " cf.", " s1", " s2")):
            flags.append("provisional_or_complex_name")
        rows.append(
            {
                "gaga_id": identifier,
                "species_as_quality_table": source["B"],
                "species_as_name_list": names.get(identifier, {}).get("Final species name", ""),
                "subfamily": source["C"],
                "in_reference_tree": "yes" if identifier in tips else "no",
                "in_orthology_species_list": "yes" if identifier in orthology_ids else "no",
                "study_genome_size_bp": source.get("I", ""),
                "study_scaffolds": source.get("J", ""),
                "study_scaffold_n50_bp": source.get("K", ""),
                "study_contig_n50_bp": source.get("L", ""),
                "study_genome_hymenoptera_busco_complete_pct": completeness(source.get("R", "")),
                "study_protein_busco_complete_pct": protein_complete,
                "study_protein_busco_raw": source.get("V", ""),
                "study_gene_count": source.get("U", ""),
                "study_protein_isoform_count": source.get("W", ""),
                "study_annotation_evidence": "reported gene count and protein BUSCO in authors' quality table",
                "study_protein_cds_gff_download_status": "ERDA bundle listed; see download_manifest.tsv",
                "study_archive_landing_url": ARCHIVE,
                "ncbi_project_accessions": ";".join(r["accession"] for r in matches),
                "ncbi_match_method": match_method,
                "ncbi_project_assembly_levels": ";".join(
                    r["assembly_info"].get("assembly_level", "") for r in matches
                ),
                "ncbi_genome_url_candidates": ";".join(assembly_url(r) for r in matches),
                "quality_flags": ";".join(flags),
                "authors_comments": source.get("H", ""),
            }
        )
    by_id = {r["gaga_id"]: r for r in rows}
    if len(rows) != 163 or len(by_id) != 163 or set(by_id) != set(tips):
        raise ValueError("Quality-table identifiers do not match all 163 reference-tree tips")
    if set(by_id) != orthology_ids:
        raise ValueError("Orthology species list differs from the quality table")
    write_tsv("gaga_species_inventory.tsv", rows, list(rows[0]))

    selection = sample.load_selection(ROOT / "config/taxa_selection.tsv")
    sample.validate_selection(selection)
    study_fields = [f for f in rows[0] if f not in ("gaga_id", "species_as_quality_table")]
    selected = []
    for choice in selection:
        if choice["role"] != "ant":
            continue
        record = {
            "dataset_id": choice["dataset_id"],
            "species": choice["species"],
            "annotation_source": choice["annotation_source"],
            "refseq_accession": choice["refseq_accession"],
            **dict.fromkeys(study_fields, ""),
            "subfamily": choice["subfamily"],
        }
        if choice["annotation_source"] == "GAGA":
            study = by_id[choice["dataset_id"]]
            if study["species_as_quality_table"] != choice["species"]:
                raise ValueError(f"{choice['dataset_id']}: species differs from the quality table")
            record.update({f: study[f] for f in study_fields})
        record.update(
            selection_reason=choice["reason"],
            selection_status="agreed 16 November 2026 (PDR.md)",
            trait_scoring_status="species-specific sting/chemistry scoring pending (#29)",
        )
        selected.append(record)
    write_tsv("proposed_taxa.tsv", selected, list(selected[0]))

    selected_counts = Counter(r["subfamily"] for r in selected)
    counts = Counter(r["subfamily"] for r in rows)
    summary = [
        {
            "subfamily": family,
            "study_datasets": count,
            "proposed_datasets": selected_counts[family],
            "study_protein_busco_min_pct": min(
                r["study_protein_busco_complete_pct"] for r in rows if r["subfamily"] == family
            ),
            "study_protein_busco_max_pct": max(
                r["study_protein_busco_complete_pct"] for r in rows if r["subfamily"] == family
            ),
        }
        for family, count in sorted(counts.items())
    ]
    write_tsv("subfamily_summary.tsv", summary, list(summary[0]))
    print(
        json.dumps(
            {
                "inventory_datasets": len(rows),
                "reference_tree_tips": len(tips),
                "proposed_ants": len(selected),
                "gaga_annotated_ants": sum(r["annotation_source"] == "GAGA" for r in selected),
                "refseq_annotated_ants": sum(r["annotation_source"] == "RefSeq" for r in selected),
                "subfamilies": len(selected_counts),
                "ncbi_metadata_matched_rows": sum(
                    r["ncbi_match_method"] != "unresolved" for r in rows
                ),
                "selected_with_quality_flags": sum(bool(r["quality_flags"]) for r in selected),
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
