"""Tests for the codon-alignment helpers of s06_codon_signal (codons.py)."""

import gzip
import importlib.util
import subprocess

import pytest

from tests.conftest import ROOT, has_env

_spec = importlib.util.spec_from_file_location(
    "s06_codons", ROOT / "scripts/s06_codon_signal/codons.py"
)
codons = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(codons)


def test_gaga_cds_path_skips_the_representative_file(tmp_path):
    d = tmp_path / "gaga/NCBI-0009/NCBI-0009"
    d.mkdir(parents=True)
    for f in (
        "NCBI-0009_final_annotation_repfilt_addreannot.cds.fasta.gz",
        "NCBI-0009_final_annotation_repfilt_addreannot_noparpse_representative.cds.fasta.gz",
    ):
        (d / f).write_bytes(b"")  # fmt: skip
    assert codons.cds_path(tmp_path, "NCBI-0009", "gaga").name == (
        "NCBI-0009_final_annotation_repfilt_addreannot.cds.fasta.gz")  # fmt: skip


def test_refseq_cds_path_is_the_cds_from_genomic_file(tmp_path):
    d = tmp_path / "refseq/GCF_1.1"
    d.mkdir(parents=True)
    for f in ("GCF_1.1_x_cds_from_genomic.fna.gz", "GCF_1.1_x_protein.faa.gz"):
        (d / f).write_bytes(b"")
    assert (
        codons.cds_path(tmp_path, "GCF_1.1", "refseq").name == "GCF_1.1_x_cds_from_genomic.fna.gz"
    )


def test_gaga_records_are_keyed_by_the_first_header_word(tmp_path):
    f = tmp_path / "x.cds.fasta.gz"
    f.write_bytes(gzip.compress(b">Aech_g1_i1 extra words\nATG\nAAA\n>Aech_g2_i1\nATGCCC\n"))
    assert codons.read_cds(f, "gaga") == {"Aech_g1_i1": ["ATGAAA"], "Aech_g2_i1": ["ATGCCC"]}


def test_refseq_records_are_keyed_by_protein_id(tmp_path):
    f = tmp_path / "x_cds_from_genomic.fna.gz"
    f.write_bytes(gzip.compress(b">lcl|NC_1_cds_XP_1.1_1 [gene=a] [protein_id=XP_1.1]\nATGAAA\n"
                                b">lcl|NC_2_cds_XP_1.1_2 [gene=a] [protein_id=XP_1.1]\nATGCCC\n"
                                b">lcl|NC_3_cds_2 [gene=b] [pseudo=true]\nATG\n"))  # fmt: skip
    assert codons.read_cds(f, "refseq") == {"XP_1.1": ["ATGAAA", "ATGCCC"]}


def test_only_the_wanted_records_are_kept(tmp_path):
    f = tmp_path / "x.cds.fasta.gz"
    f.write_bytes(gzip.compress(b">a\nATG\n>b\nATGAAA\n>c\nCCC\n"))
    assert codons.read_cds(f, "gaga", wanted={"b"}) == {"b": ["ATGAAA"]}


def test_translate_uses_the_standard_code():
    assert codons.translate("ATGAAATAA---NNN") == "MK*-X"


def test_exact_cds_loses_its_stop():
    assert codons.match("MK", ["ATGAAATAA"]) == {
        "status": "exact",
        "cds": "ATGAAA",
        "mismatched": 0,
    }
    assert codons.match("MK*", ["ATGAAATAA"])["status"] == "exact"  # a protein with its stop


def test_mismatch_counts_codons_and_picks_the_matching_record():
    assert codons.match("MK", ["ATGCCCTAA", "ATGAAATAA"])["status"] == "exact"
    assert codons.match("MK", ["ATGCCCTAA"]) == {"status": "mismatch", "cds": "ATGCCC",
                                                 "mismatched": 1}  # fmt: skip
    assert codons.match("MKL", ["ATGCCCGGGTAA", "ATGCCCCTGTAA"])["mismatched"] == 1  # the closer


def test_frameshift_is_a_length_difference():
    assert codons.match("MKL", ["ATGAAATAA"])["status"] == "frameshift"


def test_gappyout_columns_select_whole_codons_and_positions_1_2():
    recs = [("t1", "ATGAAACTG")]
    assert codons.codon_columns([0, 2]) == [0, 1, 2, 6, 7, 8]
    assert codons.select_columns(recs, codons.codon_columns([0, 2])) == [("t1", "ATGCTG")]
    assert codons.positions([("t1", "ATGCTG")], (1, 2)) == [("t1", "ATCT")]
    assert codons.positions([("t1", "ATGCTG")], (3,)) == [("t1", "GG")]


def test_masked_codons_counts_gaps_and_rejects_a_wrong_codon():
    assert codons.masked_codons(">t1\nMK\n>t2\nM-\n", ">t1\nATG---\n>t2\nATG---\n") == 1
    with pytest.raises(ValueError):
        codons.masked_codons(">t1\nMK\n", ">t1\nATGCCC\n")
    with pytest.raises(ValueError):  # a codon alignment of the wrong length
        codons.masked_codons(">t1\nMK\n", ">t1\nATG\n")


def test_mismatched_residues_become_x_in_the_alignment_pal2nal_reads():
    assert codons.x_mismatches("M-KL", "ATGCCCCTG") == "M-XL"  # CCC is P, not K


def test_codons_that_do_not_encode_their_residue_become_gaps():
    protein = [("t1", "MK-L"), ("t2", "MKAL")]
    codon = [("t1", "ATGCCC---CTG"), ("t2", "ATGAAAGCTCTG")]
    assert codons.mask_mismatches(protein, codon) == [("t1", "ATG------CTG"), codon[1]]


def test_a_missing_or_empty_pal2nal_output_is_an_error():
    with pytest.raises(ValueError, match="t2"):
        codons.mask_mismatches([("t1", "MK"), ("t2", "MK")], [("t1", "ATGAAA")])


@pytest.mark.skipif(not has_env("ant-phylo"), reason="needs the ant-phylo environment")
def test_pal2nal_with_x_over_a_mismatch_keeps_the_codon_columns(tmp_path):
    protein = [("t1", "MK-L"), ("t2", "MKAL")]
    cds = {"t1": "ATGCCCCTG", "t2": "ATGAAAGCTCTG"}  # t1: CCC is P, not K
    (tmp_path / "p.aln").write_text(
        "".join(f">{n}\n{codons.x_mismatches(s, cds[n])}\n" for n, s in protein)
    )
    (tmp_path / "c.fna").write_text("".join(f">{n}\n{s}\n" for n, s in cds.items()))
    run = subprocess.run(
        ["bash", "-c", 'source scripts/lib/common.sh && in_env ant-phylo pal2nal.pl "$@"', "_",
         str(tmp_path / "p.aln"), str(tmp_path / "c.fna"), "-output", "fasta", "-codontable", "1"],
        cwd=ROOT, capture_output=True, text=True)  # fmt: skip
    assert run.returncode == 0, run.stderr
    masked = codons.mask_mismatches(protein, codons.parse_fasta(run.stdout))
    out = "".join(f">{n}\n{s}\n" for n, s in masked)
    assert codons.masked_codons(">t1\nMK-L\n>t2\nMKAL\n", out) == 1


def _prepared(tmp_path, extra=None):
    d = tmp_path / "raw/gaga/A/A"
    d.mkdir(parents=True)
    with gzip.open(d / "A_final_annotation_repfilt_addreannot.cds.fasta.gz", "wt") as h:
        h.write(">g1\nATGAAATAA\n")
    proteins = [("A__gaga__g1", "MK")] + ([("A__genome__s_5", "MR")] if extra else [])
    (tmp_path / "f.faa").write_text("".join(f">{n}\n{s}\n" for n, s in proteins))
    (tmp_path / "names.tsv").write_text("safe\tname\n" + "".join(
        f"t{i}\t{n}\n" for i, (n, _) in enumerate(proteins, 1)))  # fmt: skip
    (tmp_path / "a.aln").write_text("".join(f">t{i}\n{s}\n" for i, (_, s) in
                                            enumerate(proteins, 1)))  # fmt: skip
    if extra:
        (tmp_path / "extra.fna").write_text(extra)
    return codons.prepare(tmp_path / "f.faa", tmp_path / "a.aln", tmp_path / "names.tsv",
                          tmp_path / "raw", tmp_path / "out",
                          *([tmp_path / "extra.fna"] if extra else []))  # fmt: skip


def test_prepare_without_extra_sequences_reads_the_annotation(tmp_path):
    [row] = _prepared(tmp_path)
    assert (row["name"], row["status"]) == ("A__gaga__g1", "exact")


def test_prepare_takes_the_cds_of_extra_copies_from_their_own_file(tmp_path):
    rows = {r["name"]: r["status"] for r in _prepared(tmp_path, ">A__genome__s_5\nATGCGTTAA\n")}
    assert rows == {"A__gaga__g1": "exact", "A__genome__s_5": "exact"}
    assert ">t2\nATGCGT\n" in (tmp_path / "out/cds.fna").read_text()
