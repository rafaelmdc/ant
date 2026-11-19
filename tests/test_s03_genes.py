"""Unit tests for scripts/s03_homologs/genes.py (gene maps, gene spans, product names)."""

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


genes = _load("s03_genes", ROOT / "scripts/s03_homologs/genes.py")


def gz(path, text):
    path.write_bytes(gzip.compress(text.encode()))
    return path


def test_gaga_genes_from_mrna_parents(tmp_path):
    gff = gz(
        tmp_path / "a.gff3.gz",
        "s1\tx\tgene\t1\t9\t.\t-\t.\tID=g1;hmmer;-;Pos:1-94\n"
        "s1\tx\tmRNA\t1\t9\t.\t-\t.\tID=g1_i1;Parent=g1;hmmer\n",
    )
    assert genes.gaga_genes(gff) == {"g1_i1": "g1"}


def test_refseq_genes_use_geneid(tmp_path):
    cds = gz(
        tmp_path / "c.fna.gz",
        ">lcl|NC_1_cds_XP_1.1_1 [gene=LOC1] [db_xref=GeneID:11] [protein_id=XP_1.1]\nATG\n"
        ">lcl|NC_1_cds_XP_2.1_2 [gene=LOC1] [db_xref=BEEBASE:GB9,GeneID:12] [protein_id=XP_2.1]\n"
        "ATG\n",
    )
    assert genes.refseq_genes(cds) == {"XP_1.1": "GeneID:11", "XP_2.1": "GeneID:12"}


def test_unmapped_protein_is_its_own_gene():
    assert genes.gene_of("XP_1.1", {"XP_1.1": "GeneID:11"}) == ("GeneID:11", "annotation")
    assert genes.gene_of("SinvCSP1", {}) == ("SinvCSP1", "protein")


def test_gene_spans_gaga_and_refseq(tmp_path):
    gaga = gz(
        tmp_path / "g.gff3.gz",
        "JAADKU010000341.1\tGenomicGFF\tgene\t25772\t28018\t.\t-\t.\tID=Sinv_1SS_Gp2g004;hmmer;-\n"
        "JAADKU010000341.1\tGenomicGFF\tmRNA\t25772\t28018\t.\t-\t.\tID=x_i1;Parent=x\n",
    )
    assert genes.gene_spans(gaga, "gaga") == {
        "Sinv_1SS_Gp2g004": genes.Span("JAADKU010000341.1", 25772, 28018, "-")
    }
    refseq = gz(
        tmp_path / "r.gff.gz",
        "##gff-version 3\n"
        "NC_052664.1\tGnomon\tgene\t26781\t28479\t.\t+\t.\t"
        "ID=gene-LOC105205108;Dbxref=GeneID:105205108;Name=LOC105205108\n"
        "##FASTA\n>x\nACGT\n",
    )
    assert genes.gene_spans(refseq, "refseq") == {
        "GeneID:105205108": genes.Span("NC_052664.1", 26781, 28479, "+")
    }


def test_refseq_products_strip_species(tmp_path):
    faa = gz(
        tmp_path / "p.faa.gz",
        ">XP_011165202.1 venom allergen 3 [Solenopsis invicta]\nMK\n"
        ">XP_2.1 protein [x] binding-like [Solenopsis invicta]\nMK\n",
    )
    assert genes.refseq_products(faa) == {
        "XP_011165202.1": "venom allergen 3",
        "XP_2.1": "protein [x] binding-like",
    }
