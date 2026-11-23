"""End-to-end tests of scripts/s06_codon_signal/run.sh with stand-in PAL2NAL, trimAl, IQ-TREE, R."""

import gzip
import os
import shutil
import subprocess
import sys

import pytest

from tests.conftest import ROOT

COPIES = ["GAGA-0001__gaga__g1_i1", "GAGA-0002__gaga__g2_i1", "GCF_9.1__refseq__XP_1.1"]
CDS = "ATGAAACTG"  # MKL
FAKES = {
    # The toy alignment has no gaps, so the codon alignment is the CDS itself.
    "ant-phylo/bin/pal2nal.pl": r"""#!/usr/bin/env bash
echo "pal2nal.pl $*" >> "$FAKE_CALLS"
cat "$2"
""",
    "ant-phylo/bin/trimal": r"""#!/usr/bin/env bash
echo "trimal $*" >> "$FAKE_CALLS"
while [[ $# -gt 0 ]]; do
  case "$1" in -in) in="$2" ;; -out) out="$2" ;; esac
  shift
done
cp "$in" "$out"
printf '#ColumnsMap\t0, 2\n'
""",
    # A star tree of the alignment's own labels, so a label left unrestored would show.
    "ant-phylo/bin/iqtree2": r"""#!/usr/bin/env bash
echo "iqtree2 $*" >> "$FAKE_CALLS"
while [[ $# -gt 0 ]]; do
  case "$1" in -s) aln="$2" ;; --prefix) prefix="$2" ;; esac
  shift
done
names=$(grep '>' "$aln" | sed 's/>//' | paste -sd, -)
echo "($names);" > "$prefix.treefile"
echo "IQ-TREE report" > "$prefix.iqtree"
""",
    "ant-r/bin/Rscript": r"""#!/usr/bin/env bash
echo "Rscript $*" >> "$FAKE_CALLS"
printf 'a\tb\tpositions\tp\ttn93\n' > "$3"
""",
}


@pytest.fixture
def repo(tmp_path):
    root = tmp_path / "repo"
    ignore = shutil.ignore_patterns("__pycache__")
    for part in (
        "scripts/lib",
        "scripts/s03_homologs",
        "scripts/s04_alignment",
        "scripts/s05_gene_trees",
        "scripts/s06_codon_signal",
        "scripts/s07_species_tree",
    ):
        shutil.copytree(ROOT / part, root / part, ignore=ignore)  # fmt: skip
    for part in (
        "config/params.toml",
        "envs/ant-phylo.linux-64.lock.txt",
        "envs/ant-r.linux-64.lock.txt",
    ):
        (root / part).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy(ROOT / part, root / part)
    for part in ("data/checksums/raw.sha256", "data/inventory/download_manifest.tsv"):
        (root / part).parent.mkdir(parents=True, exist_ok=True)
        (root / part).write_text("stand-in\n")
    raw = root / "data/raw"
    for name in COPIES:
        dataset, source, protein = name.split("__")
        if source == "gaga":
            d = raw / "gaga" / dataset / dataset
            d.mkdir(parents=True)
            f = d / f"{dataset}_final_annotation_repfilt_addreannot.cds.fasta.gz"
            f.write_bytes(gzip.compress(f">{protein} x\n{CDS}TAA\n".encode()))
        else:
            d = raw / "refseq" / dataset
            d.mkdir(parents=True)
            f = d / f"{dataset}_x_cds_from_genomic.fna.gz"
            f.write_bytes(gzip.compress(f">lcl|c1 [protein_id={protein}]\n{CDS}TAA\n".encode()))
    names = "safe\tname\n" + "".join(f"t{i:04d}\t{n}\n" for i, n in enumerate(COPIES, 1))
    safe = "".join(f">t{i:04d}\nMKL\n" for i in range(1, len(COPIES) + 1))
    for family in ("ag5", "pla1"):
        h = root / f"results/s03_homologs/{family}"
        h.mkdir(parents=True)
        (h / f"{family}.faa").write_text("".join(f">{n}\nMKL\n" for n in COPIES))
        a = root / f"results/s04_alignment/{family}"
        a.mkdir(parents=True)
        (a / "names.tsv").write_text(names)
        (a / "untrimmed.aln").write_text(safe)
        (a / "gappyout.aln").write_text(safe.replace("MKL", "ML"))
    star = "(" + ",".join(COPIES) + ");\n"
    for family in ("ag5", "pla1"):
        t = root / f"results/s05_gene_trees/{family}"
        t.mkdir(parents=True)
        (t / "ml_gappyout.treefile").write_text(star)
    s07 = root / "results/s07_species_tree"
    (s07 / "rooted").mkdir(parents=True)
    for name in ("concat", "astral"):
        (s07 / "rooted" / f"{name}.tre").write_text("((GAGA-0001,GAGA-0002),GCF_9.1);\n")
    (s07 / "taxa.tsv").write_text("dataset_id\tspecies\tsubfamily\trole\n"
                                  "GAGA-0001\tA a\tMyrmicinae\tant\n"
                                  "GAGA-0002\tB b\tPonerinae\tant\n"
                                  "GCF_9.1\tW w\tVespinae\toutgroup\n")  # fmt: skip
    envs = tmp_path / "envs"
    (envs / "ant-py/bin").mkdir(parents=True)
    os.symlink(sys.executable, envs / "ant-py/bin/python")
    for path, text in FAKES.items():
        fake = envs / path
        fake.parent.mkdir(parents=True, exist_ok=True)
        fake.write_text(text)
        fake.chmod(0o755)
    return root


def run(repo, tmp_path):
    out, interim = repo / "results/s06_codon_signal", repo / "data/interim/s06_codon_signal"
    for path in (out, interim):
        shutil.rmtree(path, ignore_errors=True)
        path.mkdir(parents=True)
    run_dir = tmp_path / "run0"
    run_dir.mkdir(exist_ok=True)
    env = dict(os.environ, ANT_ROOT=str(repo), ANT_CONDA_ENVS=str(tmp_path / "envs"),
               STEP="s06_codon_signal", OUT_DIR=str(out), INTERIM_DIR=str(interim),
               RUN_DIR=str(run_dir), FAKE_CALLS=str(tmp_path / "calls.txt"))  # fmt: skip
    return subprocess.run(["bash", str(repo / "scripts/s06_codon_signal/run.sh")], cwd=repo,
                          env=env, capture_output=True, text=True)  # fmt: skip


def calls(tmp_path, tool):
    return [c for c in (tmp_path / "calls.txt").read_text().splitlines() if c.split()[0] == tool]


def test_each_family_gets_codon_alignments_and_two_nucleotide_trees(repo, tmp_path):
    result = run(repo, tmp_path)
    assert result.returncode == 0, result.stderr
    for family in ("ag5", "pla1"):
        d = repo / "results/s06_codon_signal" / family
        for f in (
            "cds_match.tsv",
            "codon_gappyout.fna",
            "nt12_gappyout.fna",
            "ml_nt.treefile",
            "ml_nt.iqtree",
            "ml_nt12.treefile",
            "ml_nt12.iqtree",
            "saturation.tsv",
        ):
            assert (d / f).exists(), (family, f)  # fmt: skip
        assert (d / "codon_gappyout.fna").read_text().count("ATGCTG") == 3  # columns 0 and 2
        assert (d / "nt12_gappyout.fna").read_text().count("ATCT") == 3
        for f in d.iterdir():
            assert "t0001" not in f.read_text(), f  # real names in every result
    out = repo / "results/s06_codon_signal"
    comparison = (out / "comparison.tsv").read_text().splitlines()
    assert len(comparison) == 1 + 2 * 3 * 2  # families x data types x species trees
    assert (out / "decision.tsv").read_text().splitlines()[1:] == [
        "ag5\taa\tno nucleotide tree has fewer duplications per supported node under every "
        "species tree",
        "pla1\taa\tno nucleotide tree has fewer duplications per supported node under every "
        "species tree",
    ]
    iqtree = calls(tmp_path, "iqtree2")
    assert len(iqtree) == 4
    for c in iqtree:
        assert all(o in c for o in ("-p ", "-m MFP", "-B 1000", "-alrt 1000", "-T 1",
                                    "-seed 20261117"))  # fmt: skip
    assert sum("pos12.nex" in c for c in iqtree) == 2


def test_raw_data_are_declared_by_their_manifests(repo, tmp_path):
    assert run(repo, tmp_path).returncode == 0
    declared = (tmp_path / "run0" / "inputs.txt").read_text().split()
    assert "data/checksums/raw.sha256" in declared
    assert not any(d.startswith("data/raw") for d in declared)
