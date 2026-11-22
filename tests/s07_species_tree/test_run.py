"""End-to-end tests of scripts/s07_species_tree/run.sh with stand-in MAFFT, trimAl and IQ-TREE."""

import os
import shutil
import subprocess
import sys

import pytest

from tests.conftest import ROOT

TAXA = ["GAGA-0001", "GAGA-0002", "NCBI-0003", "GCF_003070985.1", "GCF_9.1"]
SELECTION = ("dataset_id\tspecies\tsubfamily\trole\n"
             "GAGA-0001\tA a\tMyrmicinae\tant\nGAGA-0002\tB b\tPonerinae\tant\n"
             "NCBI-0003\tC c\tPseudomyrmecinae\tant\nGCF_003070985.1\tD d\tMyrmicinae\tant\n"
             "GCF_9.1\tW w\tVespinae\toutgroup\n")  # fmt: skip
FAKES = {
    "ant-phylo/bin/mafft": r"""#!/usr/bin/env bash
echo "mafft $*" >> "$FAKE_CALLS"
cat "${@: -1}"
""",
    "ant-phylo/bin/trimal": r"""#!/usr/bin/env bash
echo "trimal $*" >> "$FAKE_CALLS"
while [[ $# -gt 0 ]]; do
  case "$1" in -in) in="$2" ;; -out) out="$2" ;; esac
  shift
done
cp "$in" "$out"
""",
    # A star tree of the alignment's own labels, so a renamed label would show; with -te, the
    # given tree back with stand-in concordance tables.
    "ant-phylo/bin/iqtree2": r"""#!/usr/bin/env bash
echo "iqtree2 $*" >> "$FAKE_CALLS"
while [[ $# -gt 0 ]]; do
  case "$1" in -s) aln="$2" ;; --prefix) prefix="$2" ;; -te) te="$2" ;; esac
  shift
done
if [[ -n "${te:-}" ]]; then
  cp "$te" "$prefix.cf.tree"
  cp "$te" "$prefix.cf.branch"
  printf 'ID\tgCF\tsCF\tLabel\n' > "$prefix.cf.stat"
else
  names=$(grep '>' "$aln" | sed 's/>//' | paste -sd, -)
  echo "($names);" > "$prefix.treefile"
  echo "IQ-TREE report" > "$prefix.iqtree"
fi
""",
    "ant-phylo/bin/astral": r"""#!/usr/bin/env bash
echo "astral $*" >> "$FAKE_CALLS"
while [[ $# -gt 0 ]]; do
  case "$1" in -i) in="$2" ;; -o) out="$2" ;; esac
  shift
done
head -1 "$in" > "$out"
""",
}


@pytest.fixture
def repo(tmp_path):
    root = tmp_path / "repo"
    ignore = shutil.ignore_patterns("__pycache__")
    for part in ("scripts/lib", "scripts/s05_gene_trees", "scripts/s07_species_tree"):
        shutil.copytree(ROOT / part, root / part, ignore=ignore)
    for part in ("config/params.toml", "envs/ant-phylo.linux-64.lock.txt", "scripts/s03_homologs"):
        (root / part).parent.mkdir(parents=True, exist_ok=True)
        if (ROOT / part).is_dir():
            shutil.copytree(ROOT / part, root / part, ignore=ignore)
        else:
            shutil.copy(ROOT / part, root / part)
    params = root / "config/params.toml"
    params.write_text(params.read_text().replace("concat_genes = 200", "concat_genes = 2"))
    gaga = root / "data/sources/gaga/reference_tree.tre"
    gaga.parent.mkdir(parents=True)
    gaga.write_text("((GAGA-0001:1,GAGA-0002:1):1,(NCBI-0003:1,GAGA-0999:1):1);\n")
    (root / "config/taxa_selection.tsv").write_text(SELECTION)
    qc = root / "results/s02_busco_qc"
    lines = ["dataset_id\trole\tsource\tkey"]
    for t in TAXA:
        source = "gaga" if t.startswith("GAGA") else "refseq"
        role = "outgroup" if t == "GCF_9.1" else "ant"
        lines.append(f"{t}\t{role}\t{source}\t{t}")
        d = qc / "busco" / f"{source}_{t}" / "single_copy_busco_sequences"
        d.mkdir(parents=True)
        for gene, length in (("g1", 60), ("g2", 60), ("g3", 10)):  # g3 is too short to keep
            (d / f"{gene}.faa").write_text(f">prot_{t}\n{'M' * length}\n")
    (qc / "busco_summary.tsv").write_text("\n".join(lines) + "\n")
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
    n = len(list(tmp_path.glob("run*")))
    out, interim = repo / "results/s07_species_tree", repo / "data/interim/s07_species_tree"
    for path in (out, interim):
        shutil.rmtree(path, ignore_errors=True)
        path.mkdir(parents=True)
    run_dir = tmp_path / f"run{n}"
    run_dir.mkdir()
    env = dict(os.environ, ANT_ROOT=str(repo), ANT_CONDA_ENVS=str(tmp_path / "envs"),
               STEP="s07_species_tree", OUT_DIR=str(out), INTERIM_DIR=str(interim),
               RUN_DIR=str(run_dir), FAKE_CALLS=str(tmp_path / "calls.txt"))  # fmt: skip
    return subprocess.run(["bash", str(repo / "scripts/s07_species_tree/run.sh")], cwd=repo,
                          env=env, capture_output=True, text=True)  # fmt: skip


def calls(tmp_path, tool):
    path = tmp_path / "calls.txt"
    return (
        [c for c in path.read_text().splitlines() if c.split()[0] == tool] if path.exists() else []
    )


def test_gene_stage_keeps_usable_genes_and_lists_the_rest(repo, tmp_path):
    result = run(repo, tmp_path)
    assert result.returncode == 0, result.stderr
    out = repo / "results/s07_species_tree"
    assert (out / "used.txt").read_text() == "g1\ng2\n"
    assert (out / "excluded.tsv").read_text() == "gene\treason\ng3\t10 sites < 50\n"
    assert len((out / "genetrees.nwk").read_text().splitlines()) == 2
    iqtree = [c for c in calls(tmp_path, "iqtree2") if "trim.faa" in c]  # the gene trees
    assert len(iqtree) == 2  # no tree for the excluded gene
    assert all("-m LG+G4 -fast -T 1 -seed 20261117" in c for c in iqtree)


def test_busco_inputs_are_declared_by_their_checksum_manifest(repo, tmp_path):
    # Declaring results/s02_busco_qc itself hashes its ~420,000 files into an 83 MB provenance
    # record; Step 2 writes busco.sha256 so that later steps declare it instead.
    assert run(repo, tmp_path).returncode == 0
    declared = (tmp_path / "run0" / "inputs.txt").read_text().split()
    assert "results/s02_busco_qc/busco.sha256" in declared
    assert "results/s02_busco_qc/busco_summary.tsv" in declared
    assert not any(d.rstrip("/").endswith("s02_busco_qc") or "/busco/" in d for d in declared)


def test_dataset_ids_with_dots_survive_the_pipeline(repo, tmp_path):
    assert run(repo, tmp_path).returncode == 0
    trees = (repo / "results/s07_species_tree/genetrees.nwk").read_text()
    assert "GCF_003070985.1" in trees and "GCF_9.1" in trees


def test_second_run_reuses_every_gene_job(repo, tmp_path):
    assert run(repo, tmp_path).returncode == 0
    (tmp_path / "calls.txt").unlink()
    result = run(repo, tmp_path)
    assert result.returncode == 0, result.stderr
    assert calls(tmp_path, "iqtree2") == [] and calls(tmp_path, "mafft") == []


def test_species_trees_concordance_and_comparison(repo, tmp_path):
    result = run(repo, tmp_path)
    assert result.returncode == 0, result.stderr
    out = repo / "results/s07_species_tree"
    for name in ("concat.treefile", "astral.tre", "cf_concat.cf.tree", "cf_astral.cf.tree",
                 "comparison.tsv", "conflicts.tsv", "decision.tsv", "pseudomyrmecinae.tsv",
                 "rooting.tsv", "rooted/concat.tre", "rooted/astral.tre"):  # fmt: skip
        assert (out / name).is_file(), name
    assert (out / "concat_genes.txt").read_text() == "g1\ng2\n"
    [concat] = [c for c in calls(tmp_path, "iqtree2") if "super.faa" in c and "-te" not in c]
    assert "-m LG+F+G4 -fast -alrt 1000 -T 4 -seed 20261117" in concat
    cf = [c for c in calls(tmp_path, "iqtree2") if "-te" in c]
    assert len(cf) == 2 and all("--scf 100" in c and "--gcf" in c for c in cf)
    assert len(calls(tmp_path, "astral")) == 1
    assert "GCF_003070985.1" in (out / "rooted/astral.tre").read_text()
