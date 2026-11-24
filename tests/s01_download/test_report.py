"""The numbers of the Step 1 report, against its committed tables."""

from tests.conftest import ROOT, agrees, md_table, report, says, tsv

TEXT = report("s01_download")
TABLES = "docs/reports/s01_download/tables/"
DATA = [
    r
    for r in tsv(TABLES + "download_report.tsv")
    if r["role"] in ("ant", "outgroup", "refseq_comparison")
]
CONSISTENCY = tsv(TABLES + "consistency.tsv")


def _gb(rows):
    return sum(int(r["bytes"]) for r in rows) / 1e9


def _span(source, column):
    values = [int(r[column]) for r in CONSISTENCY if r["source"] == source]
    return f"{min(values):,}–{max(values):,}"


def test_downloads():
    by = {s: [r for r in DATA if r["source"] == s] for s in ("gaga", "refseq")}
    files = sum(int(r["files"]) for r in DATA)
    busco, pfam = (
        next(r for r in tsv(TABLES + "download_report.tsv") if r["role"] == role)
        for role in ("busco_lineage", "pfam_library")
    )
    assert (
        says(
            TEXT,
            f"All {len(DATA)} datasets ({len(by['gaga'])} GAGA, {len(by['refseq'])} RefSeq; "
            f"{files} files, "
            f"{_gb(DATA):.1f} GB)",
            f"{files} files, {_gb(DATA):.1f} GB on disk "
            f"(GAGA {_gb(by['gaga']):.1f} GB including the "
            f"unpacked bundles, RefSeq {_gb(by['refseq']):.1f} GB)",
            f"{int(busco['files']):,} files with the tarball, {int(busco['bytes']) / 1e9:.2f} GB",
            f"lists all {len(tsv(TABLES + 'download_report.tsv'))} datasets",
        )
        == []
    )
    assert (
        int(pfam["bytes"]) == 658_389_433 + 809_944 and says(TEXT, "658,389,433", "809,944") == []
    )


def test_every_file_is_pinned():
    pinned = (ROOT / "data/checksums/raw.sha256").read_text().splitlines()
    assert len(pinned) == sum(int(r["files"]) for r in tsv(TABLES + "download_report.tsv"))


def test_consistency():
    assert {r["ok"] for r in CONSISTENCY} == {"True"} and len(CONSISTENCY) == 73
    assert (
        says(
            TEXT,
            f"GAGA datasets have {_span('gaga', 'proteins')} protein models (isoforms included) on "
            f"{_span('gaga', 'genome_sequences')} genome sequences",
            f"RefSeq datasets have {_span('refseq', 'proteins')} proteins on "
            f"{_span('refseq', 'genome_sequences')} sequences",
        )
        == []
    )


def test_the_genomes_of_the_comparison_ants():
    rows = {r["dataset_id"]: r for r in tsv(TABLES + "genome_comparison.tsv")}
    species = {r["dataset_id"]: r["species"] for r in tsv("data/inventory/download_manifest.tsv")}
    shown = {r[0].strip("*"): r[1:] for r in md_table(TEXT, "Species", "GAGA sequences")}
    assert len(shown) == len(rows) == 13
    for dataset, r in rows.items():
        cells = shown[species[dataset]]
        for cell, column in zip(
            cells, ("gaga_sequences", "refseq_sequences", "pct_gaga_bp_identical"), strict=True
        ):
            assert agrees(cell, r[column]), (species[dataset], column)
    shared = [
        float(r["pct_gaga_bp_identical"])
        for r in rows.values()
        if float(r["pct_gaga_bp_identical"]) > 0
    ]
    assert len(shared) == 10 and says(TEXT, f"{min(shared)}–{max(shared):.0f}%") == []
