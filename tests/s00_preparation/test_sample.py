"""Unit tests for scripts/s00_preparation/sample.py (sample checks, listing parser, comparison)."""

import importlib.util

import pytest

from tests.conftest import ROOT

_SPEC = importlib.util.spec_from_file_location(
    "s00_sample", ROOT / "scripts" / "s00_preparation" / "sample.py"
)
sample = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(sample)

SUBFAMILIES = [f"Sub{i}" for i in range(12)]


def _row(dataset_id, role="ant", source="GAGA", accession="", subfamily="Sub0", species="X y"):
    return {
        "dataset_id": dataset_id,
        "species": species,
        "subfamily": subfamily,
        "role": role,
        "annotation_source": source,
        "refseq_accession": accession,
        "reason": "test",
    }


def _valid_rows():
    rows = [_row(f"GAGA-{i:04d}", subfamily=SUBFAMILIES[i % 12]) for i in range(50)]
    rows += [
        _row(f"GCF_00000000{i}.1", source="RefSeq", accession=f"GCF_00000000{i}.1")
        for i in range(6)
    ]
    rows += [
        _row(f"GCF_10000000{i}.1", role="outgroup", source="RefSeq", accession=f"GCF_10000000{i}.1")
        for i in range(4)
    ]
    return rows


def test_valid_selection_passes():
    sample.validate_selection(_valid_rows())


def test_committed_selection_is_valid():
    sample.validate_selection(sample.load_selection(ROOT / "config" / "taxa_selection.tsv"))


@pytest.mark.parametrize(
    "mutate, message",
    [
        (lambda rows: rows.pop(0), "56 ants"),
        (lambda rows: rows.pop(), "4 outgroups"),
        (lambda rows: rows.append(dict(rows[0])), "unique"),
        (lambda rows: rows[50].update(refseq_accession=""), "RefSeq accession"),
        (lambda rows: rows[0].update(refseq_accession="GCA_000000001.1"), "RefSeq accession"),
        (lambda rows: rows[0].update(annotation_source="Ensembl"), "annotation source"),
        (lambda rows: [r.update(subfamily="Sub0") for r in rows], "12 subfamilies"),
        (
            lambda rows: (
                rows[0].update(dataset_id="GAGA-0521"),
                rows[1].update(dataset_id="GAGA-0522"),
            ),
            "Myrmecia croslandi",
        ),
    ],
)
def test_invalid_selection_is_rejected(mutate, message):
    rows = _valid_rows()
    mutate(rows)
    with pytest.raises(ValueError, match=message):
        sample.validate_selection(rows)


def _listing_row(path: str, details: str) -> str:
    """One file row as ERDA's ls.py prints it: a checkbox, then size and date in <tt>."""
    return (
        f"<input type='checkbox' name='path' value='{path}' />\n</td>\n"
        f'<td class="file_details"><tt>{details.replace(" ", "&nbsp;")}</tt></td>\n'
    )


LISTING = _listing_row(
    "01_Genome_and_annotations/GAGA-0392_Leptanilla_sp..tar.gz",
    "  123456789  Mon Oct 14 15:26:20 2024",
) + _listing_row("01_Genome_and_annotations/README.txt", "  42  Tue Oct 1 09:00:00 2024")


def test_parse_erda_listing_reads_path_size_and_date():
    assert sample.parse_erda_listing(LISTING) == [
        {
            "path": "01_Genome_and_annotations/GAGA-0392_Leptanilla_sp..tar.gz",
            "size_bytes": 123456789,
            "modified": "Mon Oct 14 15:26:20 2024",
        },
        {
            "path": "01_Genome_and_annotations/README.txt",
            "size_bytes": 42,
            "modified": "Tue Oct 1 09:00:00 2024",
        },
    ]


FILES = [
    {"path": "01_Genome_and_annotations/GAGA-0392_Leptanilla_sp..tar.gz", "size_bytes": 1},
    {"path": "01_Genome_and_annotations/GAGA-0039_Other.tar.gz", "size_bytes": 2},
]


def test_bundle_for_matches_the_id_prefix_exactly():
    assert sample.bundle_for("GAGA-0392", FILES)["size_bytes"] == 1


def test_bundle_for_rejects_missing_bundle():
    with pytest.raises(ValueError, match="GAGA-0003"):
        sample.bundle_for("GAGA-0003", FILES)


def test_bundle_for_rejects_ambiguous_bundle():
    files = FILES + [{"path": "01_Genome_and_annotations/GAGA-0392_copy.tar.gz"}]
    with pytest.raises(ValueError, match="GAGA-0392"):
        sample.bundle_for("GAGA-0392", files)


def test_refseq_file_urls_follow_the_ncbi_ftp_layout():
    urls = sample.refseq_file_urls("GCF_003672135.2", "Obir_v5.4")
    base = (
        "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/003/672/135/"
        "GCF_003672135.2_Obir_v5.4/GCF_003672135.2_Obir_v5.4"
    )
    assert urls == {
        "protein_url": base + "_protein.faa.gz",
        "cds_url": base + "_cds_from_genomic.fna.gz",
        "gff_url": base + "_genomic.gff.gz",
        "genome_url": base + "_genomic.fna.gz",
    }


def test_refseq_file_urls_replace_spaces_in_assembly_names():
    assert (
        "GCF_000001215.4_Release_6_plus_ISO1_MT_"
        in sample.refseq_file_urls("GCF_000001215.4", "Release 6 plus ISO1 MT")["genome_url"]
    )


def test_compare_assemblies_same_n50():
    result = sample.compare_assemblies(296080749, 15111700, 296076762, 15111700)
    assert result == {
        "size_difference_pct": -0.0,
        "scaffold_n50_ratio": 1.0,
        "assessment": "same scaffold N50",
    }


def test_compare_assemblies_different_n50():
    result = sample.compare_assemblies(413956173, 13111170, 378101515, 26227205)
    assert result == {
        "size_difference_pct": -8.7,
        "scaffold_n50_ratio": 2.0,
        "assessment": "different scaffold N50",
    }


BUSCO_INDEX = (
    "hymenoptera_odb10\t2024-01-08\t9d10047e5500f51c48104c9784baf6e5\tEukaryota\tlineages\n"
    "hymenoptera_odb12\t2026-05-22\t6586c18cd70b91da94cc26cb5b9be486\tEukaryota\tlineages\n"
)


def test_busco_lineage_reads_release_md5_and_url():
    assert sample.busco_lineage(BUSCO_INDEX, "hymenoptera_odb10") == {
        "release": "2024-01-08",
        "md5": "9d10047e5500f51c48104c9784baf6e5",
        "url": "https://busco-data.ezlab.org/v5/data/lineages/hymenoptera_odb10.2024-01-08.tar.gz",
    }


def test_busco_lineage_absent_raises():
    with pytest.raises(ValueError, match="insecta_odb10"):
        sample.busco_lineage(BUSCO_INDEX, "insecta_odb10")


def test_busco_lineage_listed_twice_raises():
    with pytest.raises(ValueError, match="hymenoptera_odb10"):
        sample.busco_lineage(BUSCO_INDEX + BUSCO_INDEX.splitlines(True)[0], "hymenoptera_odb10")


def test_manifest_lists_the_busco_gene_set():
    import csv

    with (ROOT / "data/inventory/download_manifest.tsv").open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert len(rows) == 75
    lineage = [r for r in rows if r["role"] == "busco_lineage"]
    assert len(lineage) == 1
    index = (ROOT / "data/sources/sample/busco_file_versions.tsv").read_text()
    assert lineage[0]["md5"] == sample.busco_lineage(index, "hymenoptera_odb10")["md5"]


PFAM_MD5S = (
    "11111111111111111111111111111111  Pfam-A.hmm.gz\n"
    "22222222222222222222222222222222  Pfam-A.clans.tsv.gz\n"
    "33333333333333333333333333333333  Pfam-A.fasta.gz\n"
)
PFAM_BASE = "https://ftp.ebi.ac.uk/pub/databases/Pfam/releases/Pfam39.0/"


def test_pfam_release_reads_both_md5s():
    assert sample.pfam_release(PFAM_MD5S, "39.0") == {
        "release": "39.0",
        "urls": [f"{PFAM_BASE}Pfam-A.hmm.gz", f"{PFAM_BASE}Pfam-A.clans.tsv.gz"],
        "md5s": {
            "Pfam-A.hmm.gz": "11111111111111111111111111111111",
            "Pfam-A.clans.tsv.gz": "22222222222222222222222222222222",
        },
        "landing_url": PFAM_BASE,
    }


def test_pfam_release_missing_file_raises():
    with pytest.raises(ValueError, match="Pfam-A.clans.tsv.gz"):
        sample.pfam_release(PFAM_MD5S.replace("Pfam-A.clans.tsv.gz", "other.gz"), "39.0")


def test_manifest_lists_the_pfam_library():
    import csv

    with (ROOT / "data/inventory/download_manifest.tsv").open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    pfam = [r for r in rows if r["role"] == "pfam_library"]
    assert len(pfam) == 1
    md5s = (ROOT / "data/sources/sample/pfam_md5_checksums.txt").read_text()
    release = sample.pfam_release(md5s, pfam[0]["annotation"])
    assert pfam[0]["bundle_url"] == ";".join(release["urls"])
    assert pfam[0]["md5"] == ";".join(f"{n}={m}" for n, m in release["md5s"].items())
