"""End-to-end tests of scripts/s03_homologs/run.sh with stand-in tools in a throwaway repository."""

import csv
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

from tests.conftest import ROOT
from tests.s03_homologs import fixture as fx

# Stand-ins: each logs its call, then writes what the real tool would, from files the test sets.
FAKES = {
    "ant-phylo/bin/makeblastdb": r"""#!/usr/bin/env bash
echo "makeblastdb $*" >> "$FAKE_CALLS"
while [[ $# -gt 0 ]]; do [[ "$1" == -out ]] && out="$2"; shift; done
touch "$out.pin"
""",
    "ant-phylo/bin/blastp": r"""#!/usr/bin/env bash
echo "blastp $*" >> "$FAKE_CALLS"
while [[ $# -gt 0 ]]; do [[ "$1" == -db ]] && db="$2"; shift; done
grep '^>' "$db.faa" | cut -c2- | cut -d' ' -f1 | while read -r p; do
  awk -F'\t' -v p="$p" '$1 == p' "$FAKE_BLAST"
done
""",
    "ant-phylo/bin/hmmpress": r"""#!/usr/bin/env bash
echo "hmmpress $*" >> "$FAKE_CALLS"
for ext in h3m h3i h3f h3p; do touch "${@: -1}.$ext"; done
""",
    "ant-phylo/bin/hmmscan": r"""#!/usr/bin/env bash
echo "hmmscan $*" >> "$FAKE_CALLS"
query="${@: -1}"
while [[ $# -gt 0 ]]; do [[ "$1" == --domtblout ]] && out="$2"; shift; done
table="$FAKE_DOMTBL"
grep -q 'role=in' "$query" && table="$FAKE_ANCHOR_DOMTBL"
cp "$table" "$out"
""",
    "ant-signalp/bin/signalp6": r"""#!/usr/bin/env bash
[[ "$1" == --help ]] && exit 0
echo "signalp6 $*" >> "$FAKE_CALLS"
while [[ $# -gt 0 ]]; do [[ "$1" == --output_dir ]] && out="$2"; shift; done
cp "$FAKE_SIGNALP" "$out/prediction_results.txt"
""",
    "ant-phylo/bin/mafft": r"""#!/usr/bin/env bash
echo "mafft $*" >> "$FAKE_CALLS"
cat "${@: -1}"
""",
    "ant-phylo/bin/trimal": r"""#!/usr/bin/env bash
echo "trimal $*" >> "$FAKE_CALLS"
while [[ $# -gt 0 ]]; do
  [[ "$1" == -in ]] && in="$2"
  [[ "$1" == -out ]] && out="$2"
  shift
done
cp "$in" "$out"
""",
    "ant-phylo/bin/iqtree2": r"""#!/usr/bin/env bash
echo "iqtree2 $*" >> "$FAKE_CALLS"
while [[ $# -gt 0 ]]; do [[ "$1" == --prefix ]] && prefix="$2"; shift; done
cat "$FAKE_TREE" > "$prefix.treefile"
echo "IQ-TREE report" > "$prefix.iqtree"
echo "IQ-TREE log" > "$prefix.log"
""",
    "ant-busco/bin/fasttree": r"""#!/usr/bin/env bash
echo "fasttree $*" >> "$FAKE_CALLS"
while [[ $# -gt 0 ]]; do [[ "$1" == -log ]] && log="$2"; shift; done
echo "FastTree log" > "$log"
cat "$FAKE_TREE"
""",
}


@pytest.fixture
def repo(tmp_path):
    root = fx.repo(tmp_path)
    ignore = shutil.ignore_patterns("__pycache__")
    for part in (
        "scripts/lib",
        "scripts/s01_download",
        "scripts/s02_busco_qc",
        "scripts/s03_homologs",
    ):
        shutil.copytree(ROOT / part, root / part, ignore=ignore)
    (root / "envs").mkdir()
    for lock in ("ant-phylo.linux-64.lock.txt", "ant-signalp.linux-64.lock.txt",
                 "ant-busco.linux-64.lock.txt"):  # fmt: skip
        shutil.copy(ROOT / "envs" / lock, root / "envs" / lock)
    fx.gz(root / "data/raw/pfam/Pfam-A.39.0/Pfam-A.hmm.gz", "HMMER3/f fake models\n")
    sys.path.insert(0, str(ROOT / "scripts/lib"))
    from antpipe.checksums import write_manifest

    (root / "data/checksums").mkdir(parents=True)
    write_manifest([root / "data/raw"], root / "data/checksums/raw.sha256", root)
    envs = tmp_path / "envs"
    (envs / "ant-py/bin").mkdir(parents=True)
    os.symlink(sys.executable, envs / "ant-py/bin/python")
    for path, text in FAKES.items():
        fake = envs / path
        fake.parent.mkdir(parents=True, exist_ok=True)
        fake.write_text(text)
        fake.chmod(0o755)
    data = tmp_path / "fake"
    data.mkdir()
    (data / "blast.tsv").write_text("".join(fx.blast_table(hits) for hits in fx.BLAST.values()))
    leaves = sorted(fx.DOMAINS) + ["GAGA-0001__gaga__g3_i1"]
    (data / "domtbl").write_text(fx.domtbl(leaves))
    (data / "anchors.domtbl").write_text(fx.anchor_domtbl())
    (data / "signalp.txt").write_text(fx.signalp(leaves))
    (data / "tree.nwk").write_text(fx.TREE + "\n")
    return root


def run(repo: Path, tmp_path: Path, tree: str | None = None) -> subprocess.CompletedProcess:
    run_dir = tmp_path / f"run{len(list(tmp_path.glob('run*')))}"
    run_dir.mkdir()
    out, interim = repo / "results/s03_homologs", repo / "data/interim/s03_homologs"
    for path in (out, interim):  # run_step.sh empties these before each run
        shutil.rmtree(path, ignore_errors=True)
        path.mkdir(parents=True)
    data = tmp_path / "fake"
    if tree:
        (data / "tree.nwk").write_text(tree + "\n")
    env = dict(
        os.environ, ANT_ROOT=str(repo), ANT_CONDA_ENVS=str(tmp_path / "envs"),
        STEP="s03_homologs", OUT_DIR=str(out), INTERIM_DIR=str(interim), RUN_DIR=str(run_dir),
        FAKE_CALLS=str(tmp_path / "calls.txt"), FAKE_BLAST=str(data / "blast.tsv"),
        FAKE_DOMTBL=str(data / "domtbl"), FAKE_ANCHOR_DOMTBL=str(data / "anchors.domtbl"),
        FAKE_SIGNALP=str(data / "signalp.txt"),
        FAKE_TREE=str(data / "tree.nwk"),
    )  # fmt: skip
    result = subprocess.run(
        ["bash", str(repo / "scripts/s03_homologs/run.sh")], cwd=repo, env=env,
        capture_output=True, text=True,
    )  # fmt: skip
    result.run_dir = run_dir
    return result


def calls(tmp_path: Path, tool: str) -> list[str]:
    path = tmp_path / "calls.txt"
    lines = path.read_text().splitlines() if path.exists() else []
    return [line for line in lines if line.split()[0] == tool]


def rows(path: Path) -> list[dict]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def test_run_writes_all_tables(repo, tmp_path):
    result = run(repo, tmp_path)
    assert result.returncode == 0, result.stderr
    out = repo / "results/s03_homologs"
    for name in ("copy_number", "names_vs_homology", "annotation_comparison",
                 "locus_comparison", "step9_queue"):  # fmt: skip
        assert (out / f"{name}.tsv").is_file(), name
    status = {r["protein"]: r["status"] for r in rows(out / "ag5/candidates.tsv")}
    assert status["g1_i1"] == "included" and status["g5_i1"] == "excluded:outside_clade"
    assert (out / "ag5/ag5.faa").read_text().startswith(">GAGA-0001__gaga__g1_i1\n")


def test_blast_is_single_threaded_and_unfiltered(repo, tmp_path):
    assert run(repo, tmp_path).returncode == 0
    blast = calls(tmp_path, "blastp")
    assert len(blast) == 3  # one per proteome
    assert all("-num_threads 1" in c and "-seg no" in c and "-evalue 1e-05" in c for c in blast)


def test_missing_signalp_stops_before_search(repo, tmp_path):
    (tmp_path / "envs/ant-signalp/bin/signalp6").unlink()
    result = run(repo, tmp_path)
    assert result.returncode != 0
    assert "docs/environments.md" in result.stderr
    assert calls(tmp_path, "blastp") == []


def test_second_run_uses_cache(repo, tmp_path):
    assert run(repo, tmp_path).returncode == 0
    second = run(repo, tmp_path)
    assert second.returncode == 0, second.stderr
    for tool in ("blastp", "hmmpress", "hmmscan", "signalp6", "trimal", "fasttree"):
        expected = {"blastp": 3, "hmmscan": 2}.get(tool, 1)  # hmmscan: candidates and anchors
        assert len(calls(tmp_path, tool)) == expected, tool
    hits = (second.run_dir / "cache_hits.tsv").read_text().splitlines()
    assert len(hits) == 1 + 3 + 5  # header, three BLAST jobs, press + two scans + SignalP + tree


def test_anchor_error_stops_with_log(repo, tmp_path):
    result = run(repo, tmp_path, tree=fx.BAD_TREE)
    assert result.returncode != 0
    assert "ANCHOR__H2" in result.stderr
    assert (repo / "results/s03_homologs/ag5/candidates.tsv").is_file()


def test_every_input_is_declared(repo, tmp_path):
    result = run(repo, tmp_path)
    assert result.returncode == 0, result.stderr
    declared = (result.run_dir / "inputs.txt").read_text().split()
    for path in (
        "config/params.toml", "config/families.tsv", "data/checksums/raw.sha256",
        "data/inventory/download_manifest.tsv", "data/references/anchors",
        "data/references/queries", "results/s02_busco_qc/busco_summary.tsv",
        "results/s01_download/genome_comparison.tsv", "envs/ant-phylo.linux-64.lock.txt",
        "envs/ant-signalp.linux-64.lock.txt", "envs/ant-busco.linux-64.lock.txt",
    ):  # fmt: skip
        assert path in declared, path


def test_tree_is_seeded_fasttree_lg_gamma_on_the_trimmed_alignment(repo, tmp_path):
    assert run(repo, tmp_path).returncode == 0
    [trim] = calls(tmp_path, "trimal")
    [tree] = calls(tmp_path, "fasttree")
    assert calls(tmp_path, "iqtree2") == []
    assert "-gt 0.1" in trim and "-fasta" in trim
    trimmed = trim.split("-out ")[1].split()[0]
    assert trimmed.endswith("tree_input.trimmed.aln") and tree.split()[-1] == trimmed
    for flag in ("-lg", "-gamma", "-seed 20261117"):
        assert flag in tree.split() or flag in tree, flag
    out = repo / "results/s03_homologs/ag5"
    for name in ("tree_input.aln", "tree_input.trimmed.aln", "exploratory.treefile",
                 "exploratory.log"):  # fmt: skip
        assert (out / name).is_file(), name


def test_changed_tree_settings_rebuild_the_tree(repo, tmp_path):
    assert run(repo, tmp_path).returncode == 0
    params = repo / "config/params.toml"
    text = params.read_text()
    assert "exploratory_trim_gap = 0.1" in text
    params.write_text(text.replace("exploratory_trim_gap = 0.1", "exploratory_trim_gap = 0.2"))
    second = run(repo, tmp_path)
    assert second.returncode == 0, second.stderr
    assert len(calls(tmp_path, "fasttree")) == 2 and "-gt 0.2" in calls(tmp_path, "trimal")[1]


def test_signalp_writes_no_per_sequence_plots(repo, tmp_path):
    assert run(repo, tmp_path).returncode == 0
    [signalp] = calls(tmp_path, "signalp6")
    assert "--format none" in signalp and "--organism eukarya" in signalp


def test_iqtree_family_runs_the_first_run_search_on_the_untrimmed_alignment(repo, tmp_path):
    fx.set_method(repo, "iqtree")
    result = run(repo, tmp_path)
    assert result.returncode == 0, result.stderr
    assert calls(tmp_path, "trimal") == [] and calls(tmp_path, "fasttree") == []
    [tree] = calls(tmp_path, "iqtree2")
    assert tree.split("-s ")[1].split()[0].endswith("tree_input.aln")
    for flag in ("-m MFP", "--mset LG,WAG,JTT", "--mrate G", "-B 1000", "-seed 20261117",
                 "-T 8", "--mem 8G"):  # fmt: skip
        assert flag in tree, flag
    assert "-nm" not in tree.split()
    out = repo / "results/s03_homologs/ag5"
    for name in ("exploratory.treefile", "exploratory.log", "exploratory.iqtree", "tree_input.aln"):
        assert (out / name).is_file(), name


def test_iqtree_tree_keeps_the_first_runs_cache_key(repo, tmp_path):
    # The 12-hour Ag5 tree of 2026-11-19 is reused only if this key is unchanged.
    from antpipe.cache import key

    fx.set_method(repo, "iqtree")
    assert run(repo, tmp_path).returncode == 0
    second = run(repo, tmp_path)
    assert second.returncode == 0, second.stderr
    hits = {r["name"]: r["cache_key"] for r in rows(second.run_dir / "cache_hits.tsv")}
    expected = key(
        repo / "data/interim/s03_homologs/ag5/tree_input.faa",
        repo / "envs/ant-phylo.linux-64.lock.txt",
        "str:mafft --auto --thread 1; iqtree2 -m MFP --mset LG,WAG,JTT --mrate G -B 1000 "
        "-seed 20261117 -T 8",
    )
    assert hits["tree:ag5"] == expected
    assert len(calls(tmp_path, "iqtree2")) == 1


def test_anchors_are_scanned_with_the_candidates_settings(repo, tmp_path):
    result = run(repo, tmp_path)
    assert result.returncode == 0, result.stderr
    scans = calls(tmp_path, "hmmscan")
    [anchors] = [c for c in scans if c.endswith("data/references/anchors/ag5.faa")]
    assert "--cut_ga" in anchors.split()
    assert (repo / "data/interim/s03_homologs/ag5/anchors.domtbl").is_file()
