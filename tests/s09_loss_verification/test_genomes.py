"""The genomes searched, and their lengths and gaps (s09 genomes.py)."""

import gzip
import importlib.util

import pytest

from tests.conftest import ROOT

_spec = importlib.util.spec_from_file_location(
    "s09_genomes", ROOT / "scripts/s09_loss_verification/genomes.py"
)
genomes = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(genomes)

ROWS = [("GAGA-0001", "ant", "GAGA study annotation (ERDA)", ""),
        ("NCBI-0002", "ant", "GAGA study annotation (ERDA)", ""),
        ("GCF_000000009.1", "ant", "NCBI RefSeq", "GCF_000000009.1"),
        ("GCF_000000008.1", "outgroup", "NCBI RefSeq", "GCF_000000008.1"),
        ("GAGA-0001", "refseq_comparison", "NCBI RefSeq", "GCF_000000001.1"),
        ("NCBI-0002", "refseq_comparison", "NCBI RefSeq", "GCF_000000002.1")]  # fmt: skip


@pytest.fixture
def repo(tmp_path):
    fields = ["dataset_id", "species", "subfamily", "role", "source", "assembly_accession"]
    manifest = tmp_path / "data/inventory/download_manifest.tsv"
    manifest.parent.mkdir(parents=True)
    manifest.write_text("\t".join(fields) + "\n" + "".join(
        "\t".join([d, "X x", "Xinae", role, source, acc]) + "\n"
        for d, role, source, acc in ROWS))  # fmt: skip
    table = tmp_path / "results/s03_homologs/annotation_comparison.tsv"
    table.parent.mkdir(parents=True)
    table.write_text("dataset_id\tfamily\tshared_assembly\nGAGA-0001\tag5\tyes\n"
                     "NCBI-0002\tag5\tno\n")  # fmt: skip
    for d, _role, source, acc in ROWS:
        if source.startswith("GAGA"):
            folder = tmp_path / f"data/raw/gaga/{d}/{d}"
            names = [f"{d}_x.softMasked.fasta.gz", f"{d}_x_addreannot_v3fixed.gff3.gz",
                     f"{d}_x_addreannot_noparpse_representative_v3fixed.gff3.gz"]  # fmt: skip
        else:
            folder = tmp_path / f"data/raw/refseq/{acc}"
            names = [f"{acc}_T_genomic.fna.gz", f"{acc}_T_genomic.gff.gz",
                     f"{acc}_T_cds_from_genomic.fna.gz"]  # fmt: skip
        folder.mkdir(parents=True, exist_ok=True)
        for n in names:
            (folder / n).write_bytes(gzip.compress(b">s\nA\n"))
    return tmp_path


def test_shared_assemblies_are_searched_once(repo):
    found = genomes.targets(repo)
    assert [(t.dataset_id, t.source, t.sample) for t in found] == [
        ("GAGA-0001", "gaga", True), ("NCBI-0002", "gaga", True),
        ("GCF_000000009.1", "refseq", True), ("GCF_000000008.1", "refseq", True),
        ("NCBI-0002", "refseq", False)]  # fmt: skip


def test_each_target_has_its_genome_and_full_gff(repo):
    by_key = {t.key: t for t in genomes.targets(repo)}
    assert by_key["NCBI-0002__refseq"].genome.name == "GCF_000000002.1_T_genomic.fna.gz"
    assert by_key["GAGA-0001__gaga"].gff.name == "GAGA-0001_x_addreannot_v3fixed.gff3.gz"


def test_a_missing_genome_is_named(repo):
    (repo / "data/raw/refseq/GCF_000000008.1/GCF_000000008.1_T_genomic.fna.gz").unlink()
    with pytest.raises(ValueError, match="GCF_000000008.1"):
        genomes.targets(repo)


def test_gaps_are_runs_of_at_least_the_minimum(tmp_path):
    f = tmp_path / "g.fa"
    f.write_text(">s1 x\nACNNNNNN\nNNNNGT\n>s2\nACGT\n")
    assert genomes.gaps(f, 10) == {"s1": [(3, 12)], "s2": []}
    assert genomes.gaps(f, 11) == {"s1": [], "s2": []}


def test_soft_masked_n_is_a_gap_too(tmp_path):
    f = tmp_path / "g.fa"
    f.write_text(">s\nAnnnnnnnnnnnnA\n")
    assert genomes.gaps(f, 10) == {"s": [(2, 13)]}


def test_lengths_read_gzipped_genomes(tmp_path):
    f = tmp_path / "g.fa.gz"
    f.write_bytes(gzip.compress(b">s1\nACGT\nAC\n>s2\nA\n"))
    assert genomes.lengths(f) == {"s1": 6, "s2": 1}
