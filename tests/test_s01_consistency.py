"""Unit tests for scripts/s01_download/consistency.py (ID checks, GAGA vs RefSeq genomes)."""

import csv
import gzip
import hashlib
import importlib.util
import sys

import pytest

from tests.conftest import ROOT


def _load(name, path):
    sys.path.insert(0, str(path.parent))
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


consistency = _load("s01_consistency", ROOT / "scripts/s01_download/consistency.py")
MANIFEST_FIELDS = _load(
    "s00_build_sample_manifest", ROOT / "scripts/s00_preparation/build_sample_manifest.py"
).MANIFEST_FIELDS
BASE = "GAGA-0001_final_annotation_repfilt_addreannot"


def gz(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(gzip.compress(text.encode()))
    return path


def gaga_dataset(directory, gff_seqid="scf1", cds_ids=("g1",)):
    gz(directory / f"{BASE}.pep.fasta.gz", ">g1 x\nMKV\n")
    gz(directory / f"{BASE}.cds.fasta.gz", "".join(f">{i}\nATG\n" for i in cds_ids))
    gz(
        directory / f"{BASE}_v3fixed.gff3.gz",
        f"##gff-version 3\n{gff_seqid}\tx\tgene\t1\t3\t.\t+\t.\tID=g1\n",
    )
    gz(directory / "GAGA-0001_asm.softMasked.fasta.gz", ">scf1\nacgtACGT\n")
    return directory


def test_fasta_digests_ignore_soft_masking(tmp_path):
    fa = gz(tmp_path / "g.fa.gz", ">s1 desc\nACgt\nNN\n>s2\nacgt\n")
    digests = consistency.fasta_digests(fa)
    assert digests["s1"][0] == 6
    assert digests["s2"] == (4, hashlib.md5(b"ACGT").hexdigest())


def test_fasta_ids_use_the_first_header_word(tmp_path):
    fa = gz(tmp_path / "p.fa.gz", ">XP_1.1 a protein\nMK\n>XP_2.1\nMV\n")
    assert consistency.fasta_ids(fa) == ["XP_1.1", "XP_2.1"]


def test_gff_seqids_stop_at_fasta_section(tmp_path):
    gff = gz(
        tmp_path / "a.gff.gz",
        "##gff-version 3\nchr1\tx\tgene\t1\t3\t.\t+\t.\tID=g\n##FASTA\n>chrX\nACGT\n",
    )
    assert consistency.gff_seqids(gff) == {"chr1"}


def test_refseq_protein_ids_from_cds_headers(tmp_path):
    cds = gz(tmp_path / "c.fna.gz", ">lcl|NW_1_cds_XP_1.1_1 [gene=a] [protein_id=XP_1.1]\nATG\n")
    assert consistency.protein_cds_pairs(cds, "refseq") == {"XP_1.1"}


def test_gaga_protein_ids_are_cds_ids(tmp_path):
    cds = gz(tmp_path / "c.fa.gz", ">g1\nATG\n>g2 x\nATG\n")
    assert consistency.protein_cds_pairs(cds, "gaga") == {"g1", "g2"}


def test_dataset_files_prefers_full_gene_set(tmp_path):
    d = gaga_dataset(tmp_path / "GAGA-0001" / "GAGA-0001")
    gz(d / f"{BASE}_noparpse_representative.pep.fasta.gz", ">g1\nMKV\n")
    files = consistency.dataset_files(tmp_path / "GAGA-0001", "gaga")
    assert "noparpse" not in files["protein"].name
    assert set(files) == {"protein", "cds", "gff", "genome"}


def test_dataset_files_refseq_genome_is_not_cds(tmp_path):
    for name in ("protein.faa", "cds_from_genomic.fna", "rna_from_genomic.fna", "genomic.fna"):
        gz(tmp_path / f"GCF_1_x_{name}.gz", ">a\nA\n")
    gz(tmp_path / "GCF_1_x_genomic.gff.gz", "##gff-version 3\n")
    assert consistency.dataset_files(tmp_path, "refseq")["genome"].name == "GCF_1_x_genomic.fna.gz"


def test_dataset_files_missing_role_raises(tmp_path):
    d = gaga_dataset(tmp_path)
    (d / "GAGA-0001_asm.softMasked.fasta.gz").unlink()
    with pytest.raises(ValueError, match="genome"):
        consistency.dataset_files(d, "gaga")


def test_check_dataset_passes_consistent_data(tmp_path):
    result = consistency.check_dataset(gaga_dataset(tmp_path), "gaga")
    assert result["ok"] and result["proteins"] == 1 and result["genome_sequences"] == 1


def test_check_dataset_flags_unknown_seqid(tmp_path):
    result = consistency.check_dataset(gaga_dataset(tmp_path, gff_seqid="chrZ"), "gaga")
    assert not result["ok"]
    assert result["gff_seqids_not_in_genome"] == 1 and "chrZ" in result["examples"]


def test_check_dataset_flags_protein_without_cds(tmp_path):
    result = consistency.check_dataset(gaga_dataset(tmp_path, cds_ids=("g9",)), "gaga")
    assert not result["ok"]
    assert result["proteins_without_cds"] == 1 and "g1" in result["examples"]


def test_compare_genomes_counts_identical_bp(tmp_path):
    gaga = gz(tmp_path / "g.fa.gz", ">s1\nACGT\n>s2\nAAAA\n")
    refseq = gz(tmp_path / "r.fa.gz", ">x\nacgt\n>y\nCCCC\n")
    result = consistency.compare_genomes(gaga, refseq)
    assert result["identical_sequences"] == 1
    assert result["gaga_bp_in_identical"] == 4
    assert result["pct_gaga_bp_identical"] == 50.0


def _root(tmp_path, accepted):
    root = tmp_path / "root"
    gaga_dataset(root / "data/raw/gaga/GAGA-0001", gff_seqid="chrZ")
    (root / "config").mkdir(parents=True)
    (root / "config/params.toml").write_text(
        f"[global]\nseed = 1\nthreads = 1\n\n[s01_download]\nparallel = 1\nretries = 1\n"
        f"timeout_s = 5\naccepted_id_mismatches = {accepted!r}\n".replace("'", '"')
    )
    manifest = root / "data/inventory/download_manifest.tsv"
    manifest.parent.mkdir(parents=True)
    with manifest.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, MANIFEST_FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerow(
            {
                "dataset_id": "GAGA-0001",
                "role": "ant",
                "source": "GAGA study annotation (ERDA)",
                "annotation": "GAGA",
                "bundle_url": "http://x/GAGA-0001_T.tar.gz",
                "bundle_size_bytes": 1,
            }  # fmt: skip
        )
    out = root / "results/s01_download"
    out.mkdir(parents=True)
    (out / "download_report.tsv").write_text(
        "dataset_id\tsource\tstatus\nGAGA-0001\tgaga\tdownloaded\n"
    )
    return root, out


def test_mismatch_fails_the_step(tmp_path):
    root, out = _root(tmp_path, [])
    assert consistency.main(["--root", str(root), "--out-dir", str(out)]) == 1
    assert (out / "consistency.tsv").is_file()


def test_accepted_mismatch_does_not_fail(tmp_path):
    root, out = _root(tmp_path, ["GAGA-0001"])
    assert consistency.main(["--root", str(root), "--out-dir", str(out)]) == 0


def test_accepted_column_is_explicit(tmp_path):
    root, out = _root(tmp_path, [])
    consistency.main(["--root", str(root), "--out-dir", str(out)])
    with (out / "consistency.tsv").open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert rows[0]["accepted"] == "no"


def test_busco_lineage_is_not_checked(tmp_path):
    root, out = _root(tmp_path, ["GAGA-0001"])
    manifest = root / "data/inventory/download_manifest.tsv"
    with manifest.open("a", newline="") as handle:
        csv.DictWriter(handle, MANIFEST_FIELDS, delimiter="\t", lineterminator="\n").writerow(
            {
                "dataset_id": "hymenoptera_odb10",
                "role": "busco_lineage",
                "source": "BUSCO (ezlab)",
                "annotation": "2024-01-08",
                "bundle_url": "http://x/hymenoptera_odb10.2024-01-08.tar.gz",
                "md5": "0" * 32,
            }  # fmt: skip
        )
    with (out / "download_report.tsv").open("a") as handle:
        handle.write("hymenoptera_odb10\tbusco\tdownloaded\n")
    assert consistency.main(["--root", str(root), "--out-dir", str(out)]) == 0
    with (out / "consistency.tsv").open() as handle:
        assert [r["dataset_id"] for r in csv.DictReader(handle, delimiter="\t")] == ["GAGA-0001"]


def test_scan_fasta_ids_and_digests_in_one_read(tmp_path):
    fa = gz(tmp_path / "g.fa.gz", ">s1 x\nac\ngt\n>s2\nAAAA\n")
    ids, digests = consistency.scan_fasta(fa, digests=True)
    assert ids == ["s1", "s2"]
    assert digests["s1"] == (4, hashlib.md5(b"ACGT").hexdigest())
    assert consistency.scan_fasta(fa, digests=False) == (ids, {})


def test_main_compares_gaga_and_refseq_genomes(tmp_path):
    root, out = _root(tmp_path, ["GAGA-0001"])
    stem = "GCF_000000001.1_T"
    refseq = root / "data/raw/refseq/GCF_000000001.1"
    gz(refseq / f"{stem}_protein.faa.gz", ">XP_1.1\nMKV\n")
    gz(refseq / f"{stem}_cds_from_genomic.fna.gz", ">c [protein_id=XP_1.1]\nATG\n")
    gz(refseq / f"{stem}_genomic.gff.gz", "NC_1\tx\tgene\t1\t3\t.\t+\t.\tID=g1\n")
    gz(refseq / f"{stem}_genomic.fna.gz", ">NC_1\nACGTACGT\n")
    manifest = root / "data/inventory/download_manifest.tsv"
    with manifest.open("a", newline="") as handle:
        writer = csv.DictWriter(handle, MANIFEST_FIELDS, delimiter="\t", lineterminator="\n")
        writer.writerow(
            {
                "dataset_id": "GAGA-0001",
                "role": "refseq_comparison",
                "source": "NCBI RefSeq",
                "assembly_accession": "GCF_000000001.1",
                "annotation": "x",
                "protein_url": "u",
                "cds_url": "u",
                "gff_url": "u",
                "genome_url": "http://x/g.gz",
            }  # fmt: skip
        )
    with (out / "download_report.tsv").open("a") as handle:
        handle.write("GAGA-0001\trefseq\tdownloaded\n")  # keyed by (source, dataset_id)
    consistency.main(["--root", str(root), "--out-dir", str(out)])
    with (out / "genome_comparison.tsv").open() as handle:
        (row,) = list(csv.DictReader(handle, delimiter="\t"))
    assert row["status"] == "compared"
    assert row["identical_sequences"] == "1"
    assert row["pct_gaga_bp_identical"] == "100.0"


def _reference_scan(text):
    """Line-by-line reading of a FASTA: the behaviour the block scanner must reproduce."""
    ids, digests, name = [], {}, None
    for line in text.splitlines():
        if line.startswith(">"):
            name = line[1:].split(maxsplit=1)[0]
            ids.append(name)
            digests[name] = [0, hashlib.md5()]
        elif name is not None:
            line = line.strip().upper()
            digests[name][0] += len(line)
            digests[name][1].update(line.encode())
    return ids, {k: (n, d.hexdigest()) for k, (n, d) in digests.items()}


@pytest.mark.parametrize("block_size", [1, 2, 3, 7, 64, 1 << 22])
@pytest.mark.parametrize("seed", range(5))
def test_scan_fasta_matches_line_reading_at_any_block_boundary(tmp_path, block_size, seed):
    import random

    rng = random.Random(seed)
    records = []
    for i in range(rng.randint(1, 6)):
        sequence = "".join(rng.choice("acgtnACGTN") for _ in range(rng.randint(0, 300)))
        width = rng.choice([7, 60, 80, 10_000])  # 10_000: one unwrapped line
        lines = [sequence[j : j + width] for j in range(0, len(sequence), width)]
        records.append(f">seq{i} desc{i} x>y\n" + "".join(f"{x}\n" for x in lines))
    text = "".join(records)
    if seed % 2:
        text = text.replace("\n", "\r\n")
    if seed == 4:
        text = text.rstrip("\n")  # no final newline
    fa = gz(tmp_path / "g.fa.gz", text)
    assert consistency.scan_fasta(fa, True, block_size) == _reference_scan(text)
    assert consistency.scan_fasta(fa, False, block_size)[0] == _reference_scan(text)[0]


def test_pfam_library_is_not_checked(tmp_path):
    root, out = _root(tmp_path, ["GAGA-0001"])
    manifest = root / "data/inventory/download_manifest.tsv"
    with manifest.open("a", newline="") as handle:
        csv.DictWriter(handle, MANIFEST_FIELDS, delimiter="\t", lineterminator="\n").writerow(
            {
                "dataset_id": "Pfam-A",
                "role": "pfam_library",
                "source": "Pfam (EBI)",
                "annotation": "39.0",
                "bundle_url": "http://x/Pfam-A.hmm.gz;http://x/Pfam-A.clans.tsv.gz",
                "md5": "Pfam-A.hmm.gz=" + "0" * 32 + ";Pfam-A.clans.tsv.gz=" + "1" * 32,
            }  # fmt: skip
        )
    with (out / "download_report.tsv").open("a") as handle:
        handle.write("Pfam-A\tpfam\tdownloaded\n")
    assert consistency.main(["--root", str(root), "--out-dir", str(out)]) == 0
    with (out / "consistency.tsv").open() as handle:
        assert [r["dataset_id"] for r in csv.DictReader(handle, delimiter="\t")] == ["GAGA-0001"]
