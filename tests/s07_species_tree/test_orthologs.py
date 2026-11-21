"""Tests for the BUSCO gene selection of s07_species_tree (orthologs.py)."""

import importlib.util
import sys

import pytest

from tests.conftest import ROOT

STEP = ROOT / "scripts/s07_species_tree"
sys.path.insert(0, str(STEP))
_spec = importlib.util.spec_from_file_location("orthologs", STEP / "orthologs.py")
orthologs = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(orthologs)

SUMMARY = [
    {"dataset_id": "GAGA-0001", "role": "ant", "source": "gaga", "key": "GAGA-0001"},
    {"dataset_id": "GAGA-0002", "role": "ant", "source": "gaga", "key": "GAGA-0002"},
    {"dataset_id": "GCF_9", "role": "outgroup", "source": "refseq", "key": "GCF_9"},
    {"dataset_id": "GCF_8", "role": "refseq_comparison", "source": "refseq", "key": "GCF_8"},
]
TAXA = {"GAGA-0001": "gaga_GAGA-0001", "GAGA-0002": "gaga_GAGA-0002", "GCF_9": "refseq_GCF_9"}


def write_gene(root, folder, gene, text):
    d = root / folder / "single_copy_busco_sequences"
    d.mkdir(parents=True, exist_ok=True)
    (d / f"{gene}.faa").write_text(text)


@pytest.fixture
def busco(tmp_path):
    write_gene(tmp_path, "gaga_GAGA-0001", "g1", ">Aech_g1_i1\nMKV\nLL\n")
    write_gene(tmp_path, "gaga_GAGA-0002", "g1", ">other\nMKA\n")
    write_gene(tmp_path, "refseq_GCF_9", "g1", ">XP_1\nMKT\n")
    write_gene(tmp_path, "gaga_GAGA-0001", "g2", ">a\nAAA\n")
    write_gene(tmp_path, "gaga_GAGA-0002", "g2", ">b\nCCC\n")
    write_gene(tmp_path, "refseq_GCF_9", "g3", ">c\nGGG\n")
    return tmp_path


def test_sample_taxa_keeps_ants_and_outgroups_only():
    assert orthologs.sample_taxa(SUMMARY) == TAXA


def test_occupancy_maps_genes_to_taxa(busco):
    occ = orthologs.occupancy(busco, TAXA)
    assert occ == {
        "g1": {"GAGA-0001", "GAGA-0002", "GCF_9"},
        "g2": {"GAGA-0001", "GAGA-0002"},
        "g3": {"GCF_9"},
    }


def test_select_applies_the_occupancy_threshold():
    occ = {"g1": {"A", "B", "C"}, "g2": {"A", "B"}, "g3": {"A"}}
    assert orthologs.select(occ, 3, 0.6) == ["g1", "g2"]


def test_gene_fasta_renames_headers_to_dataset_ids(busco):
    text = orthologs.gene_fasta("g2", busco, TAXA)
    assert text == ">GAGA-0001\nAAA\n>GAGA-0002\nCCC\n"
    assert ">GAGA-0001\nMKV\nLL\n>GAGA-0002\nMKA\n" in orthologs.gene_fasta("g1", busco, TAXA)


def test_a_multi_sequence_busco_file_is_an_error(tmp_path):
    write_gene(tmp_path, "gaga_GAGA-0001", "g1", ">a\nAAA\n>b\nCCC\n")
    with pytest.raises(ValueError, match="GAGA-0001.*g1|g1.*GAGA-0001"):
        orthologs.gene_fasta("g1", tmp_path, TAXA)


def test_a_missing_busco_folder_is_an_error(tmp_path):
    with pytest.raises((FileNotFoundError, ValueError), match="GAGA-0001"):
        orthologs.occupancy(tmp_path, {"GAGA-0001": "gaga_GAGA-0001"})


def test_cli_writes_genes_and_tables(busco, tmp_path):
    summary = tmp_path / "summary.tsv"
    cols = ["dataset_id", "role", "source", "key"]
    summary.write_text(
        "\n".join("\t".join(r[c] for c in cols) for r in [{c: c for c in cols}] + SUMMARY) + "\n"
    )
    sel = tmp_path / "sel.tsv"
    sel.write_text(
        "dataset_id\tspecies\tsubfamily\trole\n"
        "GAGA-0001\tA a\tFormicinae\tant\nGAGA-0002\tB b\tMyrmicinae\tant\n"
        "GCF_9\tV v\tVespinae\toutgroup\n"
    )
    out = tmp_path / "out"
    rc = orthologs.main([
        "--summary", str(summary), "--busco-root", str(busco), "--min-occupancy", "0.6",
        "--out", str(out), "--taxa-selection", str(sel),
    ])  # fmt: skip
    assert rc == 0
    assert (out / "selected.txt").read_text() == "g1\ng2\n"
    assert sorted(p.name for p in (out / "genes").iterdir()) == ["g1.faa", "g2.faa"]
    lines = (out / "occupancy.tsv").read_text().splitlines()
    assert lines[0] == "gene\tn_taxa\tGAGA-0001\tGAGA-0002\tGCF_9"
    assert lines[1] == "g1\t3\t1\t1\t1"
    taxa = (out / "taxa.tsv").read_text().splitlines()
    assert taxa[0] == "dataset_id\tspecies\tsubfamily\trole\tn_genes"
    assert taxa[1] == "GAGA-0001\tA a\tFormicinae\tant\t2"
