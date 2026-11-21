"""End-to-end tests of scripts/s05_gene_trees/run.sh with stand-in IQ-TREE, R and MrBayes."""

import csv
import os
import re
import shutil
import subprocess
import sys

import pytest

from tests.conftest import ROOT

# Safe names t0001-t0004 are ants, t0005-t0006 outgroup copies.
TREE = "((t0001:1,t0002:1)99/100:0.2,(t0003:1,t0004:1)90/99:0.2,(t0005:3,t0006:3)95/99:3);"
FAKES = {
    "ant-phylo/bin/iqtree2": r"""#!/usr/bin/env bash
echo "iqtree2 $*" >> "$FAKE_CALLS"
args="$*"
while [[ $# -gt 0 ]]; do [[ "$1" == --prefix ]] && prefix="$2"; shift; done
if [[ "$args" == *" -z "* ]]; then
  cat > "$prefix.iqtree" <<'EOF'
Tree      logL    deltaL  bp-RELL    p-KH     p-SH       c-ELW       p-AU
-------------------------------------------------------------------------
  1 -2688.1       0       1 +      1 +      1 +         1 +        1 +
  2 -2815.6   127.5       0 -      0 -      0 -  2.01e-32 - 9.36e-06 -

EOF
else
  cat "$FAKE_TREE" > "$prefix.treefile"
  echo "Best-fit model according to BIC: WAG+I+G4" > "$prefix.iqtree"
fi
""",
    "ant-r/bin/Rscript": r"""#!/usr/bin/env bash
echo "Rscript $*" >> "$FAKE_CALLS"
echo "((t0001:1,t0002:1)100:0.2,(t0003:1,t0004:1)80:0.2,(t0005:3,t0006:3)100:3);" > "${@: -1}"
""",
    "ant-phylo/bin/mpirun": r"""#!/usr/bin/env bash
echo "mpirun $*" >> "$FAKE_CALLS"
printf '[ID: 1]\nGen\tAvgStdDev(s)\n5000\t0.2\n10000\t0.008\n' > mb.nex.mcmc
printf 'Parameter\tminESS\tPSRF\nTL\t300\t1.001\n' > mb.nex.pstat
cat > mb.nex.con.tre <<'EOF'
#NEXUS
begin trees;
	translate
		1	t0001,
		2	t0002,
		3	t0003,
		4	t0004,
		5	t0005,
		6	t0006
		;
   tree con_all_compat = ((1:1,2:1)1.000:0.2,(3:1,4:1)0.950:0.2,(5:3,6:3)1.000:3);
end;
EOF
echo "MrBayes log"
""",
}
ORIGINAL = [
    "GAGA-0001__gaga__a1_i1", "GAGA-0001__gaga__a2_i1", "GAGA-0002__gaga__b1_i1",
    "GAGA-0002__gaga__b2_i1", "GCF_9.1__refseq__XP_1.1", "GCF_9.1__refseq__XP_2.1",
]  # fmt: skip
GAGA, REFSEQ = "GAGA study annotation (ERDA)", "NCBI RefSeq"
MANIFEST = ("dataset_id\tspecies\tsubfamily\trole\tsource\n"
            f"GAGA-0001\tA\tMyrmicinae\tant\t{GAGA}\nGAGA-0002\tB\tPonerinae\tant\t{GAGA}\n"
            f"GCF_9.1\tW\tVespinae\toutgroup\t{REFSEQ}\n")  # fmt: skip


@pytest.fixture
def repo(tmp_path):
    root = tmp_path / "repo"
    ignore = shutil.ignore_patterns("__pycache__", "pilot")
    for part in ("scripts/lib", "scripts/s03_homologs", "scripts/s04_alignment",
                 "scripts/s05_gene_trees"):  # fmt: skip
        shutil.copytree(ROOT / part, root / part, ignore=ignore)
    for part in ("config/params.toml", "config/au_hypotheses.tsv",
                 "envs/ant-phylo.linux-64.lock.txt", "envs/ant-r.linux-64.lock.txt"):  # fmt: skip
        (root / part).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy(ROOT / part, root / part)
    params = root / "config/params.toml"
    text = re.sub(
        r"mrbayes_ngen = \{[^}]*\}",
        "mrbayes_ngen = { ag5 = 20000, pla1 = 20000 }",
        params.read_text(),
    )  # the real caps, whatever they are, replaced by small ones
    params.write_text(text)
    # tips= and clade_file= rules name copies of the real gene set, which the fixture lacks.
    hypotheses = root / "config/au_hypotheses.tsv"
    lines = hypotheses.read_text().splitlines(keepends=True)
    hypotheses.write_text("".join(line for line in lines if "\ttips=" not in line
                                  and "\tclade_file=" not in line))  # fmt: skip
    (root / "data/inventory").mkdir(parents=True)
    (root / "data/inventory/download_manifest.tsv").write_text(MANIFEST)
    for family in ("ag5", "pla1"):
        a = root / f"results/s04_alignment/{family}"
        a.mkdir(parents=True)
        (a / "names.tsv").write_text("safe\tname\n" + "".join(
            f"t{i:04d}\t{n}\n" for i, n in enumerate(ORIGINAL, 1)))  # fmt: skip
        for version in ("untrimmed", "gappyout", "automated1"):
            seq = "MKCA" if family == "ag5" else "MRCS"  # different inputs, different cache keys
            (a / f"{version}.aln").write_text(
                "".join(f">t{i:04d}\n{seq}\n" for i in range(1, 7)))  # fmt: skip
    envs = tmp_path / "envs"
    (envs / "ant-py/bin").mkdir(parents=True)
    os.symlink(sys.executable, envs / "ant-py/bin/python")
    for path, text in FAKES.items():
        fake = envs / path
        fake.parent.mkdir(parents=True, exist_ok=True)
        fake.write_text(text)
        fake.chmod(0o755)
    (tmp_path / "tree.nwk").write_text(TREE + "\n")
    return root


def run(repo, tmp_path):
    n = len(list(tmp_path.glob("run*")))
    out, interim = repo / "results/s05_gene_trees", repo / "data/interim/s05_gene_trees"
    for path in (out, interim):
        shutil.rmtree(path, ignore_errors=True)
        path.mkdir(parents=True)
    run_dir = tmp_path / f"run{n}"
    run_dir.mkdir()
    env = dict(os.environ, ANT_ROOT=str(repo), ANT_CONDA_ENVS=str(tmp_path / "envs"),
               STEP="s05_gene_trees", OUT_DIR=str(out), INTERIM_DIR=str(interim),
               RUN_DIR=str(run_dir), FAKE_CALLS=str(tmp_path / "calls.txt"),
               FAKE_TREE=str(tmp_path / "tree.nwk"))  # fmt: skip
    return subprocess.run(["bash", str(repo / "scripts/s05_gene_trees/run.sh")], cwd=repo,
                          env=env, capture_output=True, text=True)  # fmt: skip


def calls(tmp_path, tool):
    path = tmp_path / "calls.txt"
    return (
        [c for c in path.read_text().splitlines() if c.split()[0] == tool] if path.exists() else []
    )


def rows(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def test_run_builds_every_output(repo, tmp_path):
    result = run(repo, tmp_path)
    assert result.returncode == 0, result.stderr
    d = repo / "results/s05_gene_trees/ag5"
    for name in ("ml_untrimmed.treefile", "ml_gappyout.treefile", "ml_automated1.treefile",
                 "nj.treefile", "bayes.con.tre", "rf.tsv", "sensitive_splits.tsv",
                 "robust_nodes.tsv", "mrbayes_diagnostics.tsv", "au.tsv", "rooting.tsv",
                 "rooted_outgroup.treefile"):  # fmt: skip
        assert (d / name).is_file(), name
    assert "GCF_9.1__refseq__XP_1.1" in (d / "ml_gappyout.treefile").read_text()
    [diag] = rows(d / "mrbayes_diagnostics.tsv")
    assert diag["stopped_by"] == "stoprule" and diag["converged"] == "True"
    robust = {r["split"]: r["robust"] for r in rows(d / "robust_nodes.tsv")}
    assert robust["GCF_9.1__refseq__XP_1.1,GCF_9.1__refseq__XP_2.1"] == "yes"
    [root] = rows(d / "rooting.tsv")
    assert root["roots"] == "outgroup" and root["outgroup_copies"] == "2"
    au = {r["hypothesis"]: r for r in rows(d / "au.tsv")}
    assert au["ant_copies_monophyletic"]["rejected"] == "yes"
    [placed] = rows(d / "outgroup_placement.tsv")
    assert (placed["species"], placed["copies"], placed["own_clade"]) == ("W", "2", "yes")


def test_mrbayes_runs_on_gappyout_with_eight_mpi_processes(repo, tmp_path):
    assert run(repo, tmp_path).returncode == 0
    mpirun = calls(tmp_path, "mpirun")
    assert len(mpirun) == 2
    assert all("-np 8 --use-hwthread-cpus --bind-to none mb-mpi mb.nex" in c for c in mpirun)
    nex = (repo / "data/interim/s05_gene_trees/ag5/mb.nex").read_text()
    assert "aamodelpr=fixed(wag)" in nex and "rates=invgamma" in nex and "ngen=20000" in nex


def test_run_refuses_without_generation_caps(repo, tmp_path):
    params = repo / "config/params.toml"
    params.write_text(params.read_text().replace("pla1 = 20000", "pla1 = 0"))
    result = run(repo, tmp_path)
    assert result.returncode == 1 and "pilot" in result.stderr
    assert calls(tmp_path, "iqtree2") == []


def test_second_run_reuses_every_long_job(repo, tmp_path):
    assert run(repo, tmp_path).returncode == 0
    first = {tool: len(calls(tmp_path, tool)) for tool in ("iqtree2", "Rscript", "mpirun")}
    assert run(repo, tmp_path).returncode == 0
    assert {tool: len(calls(tmp_path, tool)) for tool in first} == first
