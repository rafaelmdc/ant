"""The numbers of the Step 0 report and the row counts of the data guides, against the tables."""

import re
from collections import Counter

from tests.conftest import ROOT, agrees, md_table, report, says, tsv

TEXT = report("s00_preparation")
GUIDE = (ROOT / "data/inventory/README.md").read_text()
MANIFEST = tsv("data/inventory/download_manifest.tsv")
URLS = tsv("data/inventory/url_checks.tsv")
COMPARED = {r["species"]: r for r in tsv("data/inventory/gaga_refseq_comparison.tsv")}


def test_row_counts_of_the_inventory():
    for link, rows, _ in md_table(GUIDE, "File", "Rows", "Meaning"):
        name = re.match(r"\[([^\]]+)\]", link)[1]
        assert int(rows) == len(tsv(f"data/inventory/{name}")), name
    assert {r["status"] for r in URLS} == {"available"}
    assert {r["checked_at_utc"][:10] for r in URLS} == {"2026-11-19"}


def test_datasets():
    count = Counter(r["role"] for r in MANIFEST)
    gaga = sum(r["source"].startswith("GAGA") for r in MANIFEST)
    added = count["busco_lineage"] + count["pfam_library"]
    datasets = (
        f"{gaga} GAGA bundles, {count['ant'] - gaga} RefSeq ants, "
        f"{count['outgroup']} RefSeq outgroups"
    )
    assert (
        says(
            TEXT,
            f"The manifest lists {len(MANIFEST) - added} datasets: {datasets}, and "
            f"{count['refseq_comparison']} RefSeq annotations",
            f"the tables now list {len(MANIFEST)} datasets and {len(URLS)} endpoints",
        )
        == []
    )
    assert (
        says(
            GUIDE,
            f"{datasets}, {count['refseq_comparison']} RefSeq annotations kept for comparison",
        )
        == []
        and added == 2
    )
    new = sum(r["resource"].split(":")[0] in ("busco_lineage", "pfam_library") for r in URLS)
    assert says(TEXT, f"All {len(URLS) - new} endpoints answered HTTP 200") == []


def test_refseq_ants():
    shown = {r[1]: r for r in md_table(TEXT, "Species", "Accession", "Assembly level")}
    ants = {
        r["assembly_accession"]: r
        for r in MANIFEST
        if r["role"] == "ant" and not r["source"].startswith("GAGA")
    }
    assert set(shown) == set(ants)
    for accession, (species, _, level, annotation, date) in shown.items():
        r = ants[accession]
        assert (species.strip("*"), level) == (r["species"], r["assembly_level"])
        assert annotation in r["annotation"] and date == r["annotation_release_date"], accession


def test_gaga_against_refseq_assemblies():
    shown = md_table(TEXT, "Species", "RefSeq assembly (released)", "Size difference")
    assert len(shown) == len(COMPARED) == 13
    for species, assembly, size, n50, assessment in shown:
        r = COMPARED[species.strip("*")]
        assert assembly == f"{r['refseq_assembly_name']} ({r['refseq_release_date'][:4]})"
        assert agrees(size, r["size_difference_pct"]), species
        for cell, column in zip(n50.split(" → "), ("gaga", "refseq"), strict=True):
            assert agrees(cell, int(r[f"{column}_scaffold_n50_bp"]) / 1e6), (species, column)
        assert r["assessment"] == assessment.replace("N50", "scaffold N50"), species
    same = Counter(r["assessment"] for r in COMPARED.values())["same scaffold N50"]
    assert (
        same == 8
        and says(
            GUIDE,
            "Ten of the 13 comparison ants share the RefSeq assembly "
            "(eight by scaffold N50; two settled by sequence",
        )
        == []
    )


def test_reference_records():
    text = (ROOT / "data/references/README.md").read_text()
    decisions = Counter(r["decision"] for r in tsv("data/references/reference_catalog.tsv"))
    total = sum(decisions.values())
    anchors = decisions["in_anchor"] + decisions["out_anchor"]
    assert (
        says(
            text,
            f"all {total} retrieved accession records ({total - anchors} on 5 November",
            f"all {total} accession records",
            f"All {total} sequences contain standard amino acids only",
        )
        == []
    )
    assert anchors == 5 and decisions["approved_primary"] + decisions["approved_secondary"] == 8
