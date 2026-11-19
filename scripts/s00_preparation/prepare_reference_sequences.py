#!/usr/bin/env python3
"""Validate saved protein references and export the agreed query sets offline.

This reads existing NCBI/UniProt annotations and checks sequence integrity. It
does not run BLAST, domain searches, predictions, alignments or proteomics.
"""

import csv
import hashlib
import json
import re
import textwrap
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SOURCES = ROOT / "data/sources/references"
OUT = ROOT / "data/references"
AMINO_ACIDS = set("ACDEFGHIKLMNPQRSTVWY")
FAMILIES = ("ag5", "pla1", "hyaluronidase", "dpp_iv")
# Sanity checks against annotated catalytic positions in the reviewed references.
# Their presence is not an independent demonstration of enzymatic activity.
ACTIVE_SITES = {
    "Q68KK0": {167: "S", 195: "D", 258: "H"},
    "P49369": {173: "S", 201: "D", 265: "H"},
    "Q08169": {145: "E"},
    "P49370": {109: "E"},
    "B1A4F7": {638: "S", 717: "D", 749: "H"},
}


def write_tsv(path, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def parse_fasta(path):
    records = []
    for block in path.read_text().split(">"):
        if block.strip():
            lines = block.splitlines()
            records.append((lines[0], "".join(lines[1:]).replace(" ", "").upper()))
    return records


def ncbi_records():
    result = {}
    root = ET.parse(SOURCES / "ncbi_candidates.xml").getroot()
    for entry in root.findall("GBSeq"):
        accession = entry.findtext("GBSeq_accession-version")
        features, domains, gene_ids = [], set(), []
        for feature in entry.findall("GBSeq_feature-table/GBFeature"):
            qualifiers = {}
            for qualifier in feature.findall("GBFeature_quals/GBQualifier"):
                qualifiers.setdefault(qualifier.findtext("GBQualifier_name"), []).append(
                    qualifier.findtext("GBQualifier_value", "")
                )
            kind = feature.findtext("GBFeature_key")
            if kind == "Region":
                domains.update(qualifiers.get("region_name", []))
            if kind == "CDS":
                gene_ids.extend(qualifiers.get("db_xref", []))
            if kind in ("Region", "Site", "sig_peptide", "mat_peptide", "Protein", "CDS"):
                features.append(
                    {
                        "accession": accession,
                        "annotation_source": "NCBI GenPept existing feature",
                        "type": kind,
                        "location": feature.findtext("GBFeature_location", ""),
                        "description": "; ".join(
                            qualifiers.get("region_name", [])
                            + qualifiers.get("product", [])
                            + qualifiers.get("note", [])
                        ),
                        "database_references": ";".join(qualifiers.get("db_xref", [])),
                    }
                )
        comment = entry.findtext("GBSeq_comment", "")
        complete = re.search(r"COMPLETENESS:\s*([^.;]+)", comment)
        result[accession] = {
            "accession": accession,
            "sequence": entry.findtext("GBSeq_sequence", "").upper(),
            "reported_length": int(entry.findtext("GBSeq_length")),
            "species": entry.findtext("GBSeq_organism"),
            "name": entry.findtext("GBSeq_definition"),
            "domains": domains,
            "features": features,
            "database": "NCBI RefSeq",
            "sequence_version": accession.rsplit(".", 1)[-1],
            "entry_version": "",
            "record_updated": entry.findtext("GBSeq_update-date", ""),
            "record_status": "exact accession version retrieved; live/suppressed status not independently asserted",
            "completeness_annotation": complete.group(1)
            if complete
            else "precursor; see existing peptide features",
            "source_path": "data/sources/references/ncbi_candidates.xml",
            "source_url": f"https://www.ncbi.nlm.nih.gov/protein/{accession}",
            "gene_identifiers": ";".join(gene_ids),
            "source_cautions": "predicted genomic model"
            if accession.startswith("XP_")
            else "provisional RefSeq; canonical UniProt identity checked separately",
        }
    return result


def uniprot_record(accession):
    entry = json.loads((SOURCES / f"{accession}.json").read_text())
    if (
        entry["primaryAccession"] != accession
        or entry["entryType"] != "UniProtKB reviewed (Swiss-Prot)"
    ):
        raise ValueError(f"Wrong accession or non-reviewed UniProt record: {accession}")
    sequence = entry["sequence"]["value"]
    fasta = parse_fasta(SOURCES / f"{accession}.fasta")
    if len(fasta) != 1 or accession not in fasta[0][0].split("|") or fasta[0][1] != sequence:
        raise ValueError(f"UniProt JSON/FASTA mismatch: {accession}")
    if hashlib.md5(sequence.encode()).hexdigest().upper() != entry["sequence"]["md5"]:
        raise ValueError(f"UniProt sequence MD5 mismatch: {accession}")
    domains, features = set(), []
    for crossref in entry.get("uniProtKBCrossReferences", []):
        if crossref["database"] in ("Pfam", "InterPro", "PROSITE"):
            domains.add(crossref["id"])
            features.append(
                {
                    "accession": accession,
                    "annotation_source": "UniProt existing cross-reference",
                    "type": crossref["database"],
                    "location": "",
                    "description": "; ".join(
                        p["value"]
                        for p in crossref.get("properties", [])
                        if p["key"] == "EntryName"
                    ),
                    "database_references": crossref["id"],
                }
            )
    for feature in entry.get("features", []):
        if feature["type"] in (
            "Domain",
            "Signal",
            "Propeptide",
            "Chain",
            "Active site",
            "Sequence conflict",
        ):
            location = feature["location"]
            start, end = location["start"]["value"], location["end"]["value"]
            if not 1 <= start <= end <= len(sequence):
                raise ValueError(f"Feature coordinates outside sequence: {accession}")
            features.append(
                {
                    "accession": accession,
                    "annotation_source": "UniProt existing feature",
                    "type": feature["type"],
                    "location": f"{start}..{end}",
                    "description": feature.get("description", ""),
                    "database_references": ";".join(
                        f"{e.get('source', '')}:{e.get('id', '')}:{e['evidenceCode']}"
                        for e in feature.get("evidences", [])
                    ),
                }
            )
    cautions = []
    for comment in entry.get("comments", []):
        if comment["commentType"] in ("CAUTION", "SEQUENCE CAUTION"):
            cautions.append(json.dumps(comment, sort_keys=True))
    conflicts = sum(f["type"] == "Sequence conflict" for f in entry.get("features", []))
    if conflicts:
        cautions.append(
            f"{conflicts} historical sequence-conflict features; canonical sequence retained unchanged"
        )
    return {
        "accession": accession,
        "sequence": sequence,
        "reported_length": entry["sequence"]["length"],
        "species": entry["organism"]["scientificName"],
        "name": entry["proteinDescription"]["recommendedName"]["fullName"]["value"],
        "domains": domains,
        "features": features,
        "database": entry["entryType"],
        "sequence_version": entry["entryAudit"]["sequenceVersion"],
        "entry_version": entry["entryAudit"]["entryVersion"],
        "record_updated": entry["entryAudit"]["lastAnnotationUpdateDate"],
        "record_status": "reviewed entry retrieved; canonical sequence version recorded",
        "completeness_annotation": entry["proteinDescription"].get(
            "flag", "recorded chain; not flagged Fragment"
        ),
        "source_path": f"data/sources/references/{accession}.json",
        "source_url": f"https://www.uniprot.org/uniprotkb/{accession}/entry",
        "gene_identifiers": "",
        "source_cautions": "; ".join(cautions),
    }


def write_fasta(path, rows, records):
    with path.open("w") as handle:
        for row in rows:
            record = records[row["accession"]]
            handle.write(
                f">{row['accession']} family={row['family']} species={record['species'].replace(' ', '_')} "
                f"decision={row['decision']} sequence_version={record['sequence_version']} "
                f"context={row['sequence_context']}\n"
            )
            handle.write(textwrap.fill(record["sequence"], 60) + "\n")


ANCHOR_DECISIONS = {
    "in": {"in_anchor", "approved_primary", "approved_secondary"},
    "out": {"out_anchor"},
}


def anchor_sets(
    families: list[dict], decisions: dict[str, dict], records: dict[str, dict]
) -> dict[str, list[tuple[str, str, str]]]:
    """Step 3 anchors per family, from config/families.tsv: [(role, accession, sequence)].

    In-anchors come first, each group in the order listed. Every anchor must be a validated
    reference of the same family whose decision allows its role: an out-anchor must be decided
    `out_anchor`; an in-anchor `in_anchor` or an approved query. No accession may appear twice.
    """
    sets = {}
    for row in families:
        roles = {
            role: [a for a in row.get(f"{role}_anchors", "").split(";") if a]
            for role in ("in", "out")
        }
        if not roles["in"] and not roles["out"]:
            continue
        listed = roles["in"] + roles["out"]
        repeated = sorted({a for a in listed if listed.count(a) > 1})
        if repeated:
            raise ValueError(f"{row['family']}: anchor listed twice: {', '.join(repeated)}")
        sets[row["family"]] = []
        for role, accessions in roles.items():
            for accession in accessions:
                if accession not in decisions:
                    raise ValueError(f"{row['family']}: anchor {accession} is not a reference")
                if decisions[accession]["family"] != row["family"]:
                    raise ValueError(
                        f"{row['family']}: anchor {accession} is a "
                        f"{decisions[accession]['family']} reference"
                    )
                if decisions[accession]["decision"] not in ANCHOR_DECISIONS[role]:
                    raise ValueError(
                        f"{row['family']}: {accession} is decided "
                        f"{decisions[accession]['decision']}, not allowed as an {role}-anchor"
                    )
                sets[row["family"]].append((role, accession, records[accession]["sequence"]))
    return sets


def write_anchors(directory: Path, sets: dict, records: dict) -> None:
    directory.mkdir(exist_ok=True)
    for family, anchors in sets.items():
        with (directory / f"{family}.faa").open("w") as handle:
            for role, accession, sequence in anchors:
                species = records[accession]["species"].replace(" ", "_")
                handle.write(f">{accession} family={family} role={role} species={species}\n")
                handle.write(textwrap.fill(sequence, 60) + "\n")


def main():
    for source in json.loads((SOURCES / "sources.json").read_text()):
        if hashlib.sha256((ROOT / source["path"]).read_bytes()).hexdigest() != source["sha256"]:
            raise ValueError(f"Source checksum mismatch: {source['path']}")
    decisions = list(csv.DictReader((OUT / "reference_decisions.tsv").open(), delimiter="\t"))
    records = ncbi_records()
    for row in decisions:
        if row["accession"] not in records:
            records[row["accession"]] = uniprot_record(row["accession"])
    catalog, annotations, qc = [], [], []
    for row in decisions:
        accession = row["accession"]
        record = records[accession]
        sequence = record["sequence"]
        if record["species"] != row["expected_species"]:
            raise ValueError(f"Unexpected species: {accession}")
        if (
            len(sequence) != int(row["expected_length_aa"])
            or len(sequence) != record["reported_length"]
        ):
            raise ValueError(f"Unexpected sequence length: {accession}")
        unusual = sorted(set(sequence) - AMINO_ACIDS)
        if unusual:
            raise ValueError(
                f"Nonstandard residues or stop/gap characters in {accession}: {unusual}"
            )
        expected_domains = set(row["required_domains"].split(";"))
        if not expected_domains <= record["domains"]:
            raise ValueError(f"Expected existing domain annotations absent: {accession}")
        for position, residue in ACTIVE_SITES.get(accession, {}).items():
            if sequence[position - 1] != residue:
                raise ValueError(
                    f"Annotated catalytic-position sanity check failed: {accession}:{position}"
                )
        if row["alias_of"] and sequence != records[row["alias_of"]]["sequence"]:
            raise ValueError(f"Expected identical alias differs: {accession}")
        annotations.extend(record["features"])
        catalog.append(
            {
                "accession": accession,
                "family": row["family"],
                "decision": row["decision"],
                "alias_of": row["alias_of"],
                "species": record["species"],
                "protein_name": record["name"],
                "length_aa": len(sequence),
                "sequence_context": row["sequence_context"],
                "database": record["database"],
                "sequence_version": record["sequence_version"],
                "entry_version": record["entry_version"],
                "record_updated": record["record_updated"],
                "record_status": record["record_status"],
                "completeness_annotation": record["completeness_annotation"],
                "required_domain_annotations": row["required_domains"],
                "all_domain_ids_or_names": ";".join(sorted(record["domains"])),
                "gene_identifiers": record["gene_identifiers"],
                "sequence_sha256": hashlib.sha256(sequence.encode()).hexdigest(),
                "source_path": record["source_path"],
                "source_url": record["source_url"],
                "evidence_url": row["evidence_url"],
                "evidence_note": row["evidence_note"],
                "decision_note": row["decision_note"],
                "source_cautions": record["source_cautions"],
            }
        )
        qc.append(
            {
                "accession": accession,
                "family": row["family"],
                "decision": row["decision"],
                "length_matches_record_and_expected": "yes",
                "standard_amino_acids_only": "yes",
                "stop_or_gap_characters": 0,
                "starts_with_methionine": "yes" if sequence.startswith("M") else "no",
                "required_existing_domains_present": "yes",
                "sequence_context": row["sequence_context"],
                "annotated_site_residue_checks": ";".join(
                    f"{aa}{pos}" for pos, aa in ACTIVE_SITES.get(accession, {}).items()
                )
                or "not_assessed",
                "source_annotation_caveats": "yes"
                if record["source_cautions"]
                else "none_recorded",
                "new_similarity_search_or_prediction_run": "no",
            }
        )
    approved = [r for r in decisions if r["decision"].startswith("approved_")]
    if Counter(r["family"] for r in approved) != Counter({f: 2 for f in FAMILIES}):
        raise ValueError("Expected two approved queries for each of four families")
    if len({records[r["accession"]]["sequence"] for r in approved}) != len(approved):
        raise ValueError("Approved queries contain identical duplicate sequences")
    queries = OUT / "queries"
    supporting = OUT / "supporting"
    audit = OUT / "audit"
    queries.mkdir(exist_ok=True)
    supporting.mkdir(exist_ok=True)
    audit.mkdir(exist_ok=True)
    primary = [r for r in approved if r["decision"] == "approved_primary"]
    secondary = [r for r in approved if r["decision"] == "approved_secondary"]
    if Counter(r["family"] for r in primary) != Counter({f: 1 for f in FAMILIES}):
        raise ValueError("Expected one primary query for each family")
    for family in FAMILIES:
        write_fasta(
            queries / f"{family}.faa", [r for r in primary if r["family"] == family], records
        )
        write_fasta(
            supporting / f"{family}.faa", [r for r in secondary if r["family"] == family], records
        )
    write_fasta(queries / "all_queries.faa", primary, records)
    write_fasta(supporting / "all_supporting_queries.faa", secondary, records)
    write_fasta(audit / "validated_references.faa", approved, records)
    write_fasta(audit / "all_retrieved_records.faa", decisions, records)
    write_fasta(
        audit / "flagged_candidates.faa",
        [r for r in decisions if r["decision"] in ("flagged_partial", "held_model_conflict")],
        records,
    )
    write_fasta(
        audit / "duplicate_aliases.faa",
        [r for r in decisions if r["decision"] == "duplicate_alias"],
        records,
    )
    families = list(csv.DictReader((ROOT / "config/families.tsv").open(), delimiter="\t"))
    by_accession = {r["accession"]: r for r in decisions}
    write_anchors(OUT / "anchors", anchor_sets(families, by_accession, records), records)
    write_tsv(OUT / "reference_catalog.tsv", catalog)
    write_tsv(OUT / "existing_domain_annotations.tsv", annotations)
    write_tsv(OUT / "sequence_qc.tsv", qc)
    print(
        json.dumps(
            {
                "retrieved_records": len(decisions),
                "validated_unique_references": len(approved),
                "default_primary_queries": len(primary),
                "optional_supporting_queries": len(secondary),
                "families": dict(Counter(r["family"] for r in approved)),
                "flagged_candidates_excluded_from_default_queries": 2,
                "identical_aliases_excluded_from_default_queries": 1,
                "BLAST_alignment_or_prediction_run": False,
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
