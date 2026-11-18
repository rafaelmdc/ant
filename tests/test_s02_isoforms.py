"""Unit tests for scripts/s02_busco_qc/isoforms.py (one protein per gene for BUSCO)."""

import csv
import gzip
import importlib.util
import sys

from tests.conftest import ROOT


def _load(name, path):
    sys.path.insert(0, str(path.parent))
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


isoforms = _load("s02_isoforms", ROOT / "scripts/s02_busco_qc/isoforms.py")
MANIFEST_FIELDS = _load(
    "s00_build_sample_manifest", ROOT / "scripts/s00_preparation/build_sample_manifest.py"
).MANIFEST_FIELDS
BASE = "GAGA-0001_final_annotation_repfilt_addreannot"


def gz(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(gzip.compress(text.encode()))
    return path


def test_gaga_gene_map_from_mrna_parents(tmp_path):
    gff = gz(
        tmp_path / "a.gff3.gz",
        "##gff-version 3\n"
        "s1\tx\tgene\t1\t9\t.\t+\t.\tID=a;hmmer;-\n"
        "s1\tx\tmRNA\t1\t9\t.\t+\t.\tID=a_i1;Parent=a;hmmer;-;Pos:1-9\n"
        "s1\tx\tmRNA\t1\t9\t.\t+\t.\tID=a_i2;Parent=a\n"
        "s1\tx\tCDS\t1\t9\t.\t+\t0\tID=a_i1.CDS1;Parent=a_i1\n",
    )
    assert isoforms.gaga_gene_map(gff) == {"a_i1": "a", "a_i2": "a"}


def test_refseq_gene_map_from_cds_headers(tmp_path):
    cds = gz(
        tmp_path / "c.fna.gz",
        ">lcl|NC_1_cds_XP_1.1_1 [gene=LOC1] [protein_id=XP_1.1]\nATG\n"
        ">lcl|NC_1_cds_XP_2.1_2 [gene=LOC1] [protein_id=XP_2.1]\nATG\n"
        ">lcl|NC_1_cds_XP_3.1_3 [protein_id=XP_3.1]\nATG\n",
    )
    assert isoforms.refseq_gene_map(cds) == {"XP_1.1": "LOC1", "XP_2.1": "LOC1"}


def test_longest_isoform_is_kept(tmp_path):
    faa = gz(tmp_path / "p.faa.gz", ">a_i1\nMKV\n>a_i2\nMKVLL\n>b_i1\nMQ\n")
    selected, counts = isoforms.longest_per_gene(faa, {"a_i1": "a", "a_i2": "a", "b_i1": "b"})
    assert selected == [("a_i2", "MKVLL"), ("b_i1", "MQ")]
    assert counts == {"proteins": 3, "genes": 2, "selected": 2, "unmapped": 0}


def test_equal_lengths_keep_the_first_in_file(tmp_path):
    faa = gz(tmp_path / "p.faa.gz", ">XP_2.1 x\nMKV\n>XP_1.1 y\nMKQ\n")
    selected, _ = isoforms.longest_per_gene(faa, {"XP_1.1": "g", "XP_2.1": "g"})
    assert selected == [("XP_2.1", "MKV")]


def test_unmapped_protein_is_its_own_gene(tmp_path):
    faa = gz(tmp_path / "p.faa.gz", ">a_i1\nMKV\n>SinvCSP1\nMKVQ\n")
    selected, counts = isoforms.longest_per_gene(faa, {"a_i1": "a"})
    assert [s[0] for s in selected] == ["a_i1", "SinvCSP1"]
    assert counts["unmapped"] == 1 and counts["genes"] == 2


def test_multiline_sequences_are_joined(tmp_path):
    faa = gz(tmp_path / "p.faa.gz", ">a_i1\nMK\nVL\n")
    assert isoforms.longest_per_gene(faa, {})[0] == [("a_i1", "MKVL")]


def _root(tmp_path):
    root = tmp_path / "root"
    gaga = root / "data/raw/gaga/GAGA-0001/GAGA-0001"
    gz(gaga / f"{BASE}.pep.fasta.gz", ">g1_i1\nMKV\n>g1_i2\nMKVLL\n")
    gz(gaga / f"{BASE}.cds.fasta.gz", ">g1_i1\nATG\n>g1_i2\nATG\n")
    gz(
        gaga / f"{BASE}_v3fixed.gff3.gz",
        "s1\tx\tmRNA\t1\t9\t.\t+\t.\tID=g1_i1;Parent=g1\n"
        "s1\tx\tmRNA\t1\t9\t.\t+\t.\tID=g1_i2;Parent=g1\n",
    )
    gz(gaga / "GAGA-0001_asm.softMasked.fasta.gz", ">s1\nACGT\n")
    refseq = root / "data/raw/refseq/GCF_000000001.1"
    stem = "GCF_000000001.1_T"
    gz(refseq / f"{stem}_protein.faa.gz", ">XP_1.1 p\nMKV\n")
    gz(refseq / f"{stem}_cds_from_genomic.fna.gz", ">lcl|x [gene=L1] [protein_id=XP_1.1]\nATG\n")
    gz(refseq / f"{stem}_genomic.gff.gz", "##gff-version 3\n")
    gz(refseq / f"{stem}_genomic.fna.gz", ">NC_1\nACGT\n")
    manifest = root / "data/inventory/download_manifest.tsv"
    manifest.parent.mkdir(parents=True)
    ftp = f"http://x/{stem}"
    with manifest.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, MANIFEST_FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(
            [
                {
                    "dataset_id": "GAGA-0001", "role": "ant",
                    "source": "GAGA study annotation (ERDA)",
                    "annotation": "GAGA", "bundle_url": "http://x/GAGA-0001_T.tar.gz",
                    "bundle_size_bytes": 1,
                },
                {
                    "dataset_id": "GAGA-0001", "role": "refseq_comparison", "source": "NCBI RefSeq",
                    "assembly_accession": "GCF_000000001.1", "annotation": "RS",
                    "protein_url": f"{ftp}_protein.faa.gz",
                    "cds_url": f"{ftp}_cds_from_genomic.fna.gz",
                    "gff_url": f"{ftp}_genomic.gff.gz", "genome_url": f"{ftp}_genomic.fna.gz",
                },
                {
                    "dataset_id": "hymenoptera_odb10", "role": "busco_lineage",
                    "source": "BUSCO (ezlab)", "annotation": "2024-01-08",
                    "bundle_url": "http://x/l.tar.gz", "md5": "0" * 32,
                },
            ]
        )  # fmt: skip
    return root


def test_main_writes_one_proteome_per_dataset(tmp_path):
    root = _root(tmp_path)
    out, interim = root / "results/s02_busco_qc", root / "data/interim/s02_busco_qc"
    assert (
        isoforms.main(["--root", str(root), "--out-dir", str(out), "--interim-dir", str(interim)])
        == 0
    )
    assert sorted(p.name for p in (interim / "proteomes").iterdir()) == [
        "gaga_GAGA-0001.faa",
        "refseq_GCF_000000001.1.faa",
    ]
    assert (interim / "proteomes/gaga_GAGA-0001.faa").read_text() == ">g1_i2\nMKVLL\n"
    with (out / "isoform_selection.tsv").open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert [(r["dataset_id"], r["source"]) for r in rows] == [
        ("GAGA-0001", "gaga"),
        ("GAGA-0001", "refseq"),
    ]
    assert rows[0]["proteins"] == "2" and rows[0]["selected"] == "1"
