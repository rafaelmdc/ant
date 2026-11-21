"""End-to-end test of scripts/s04_alignment/run.sh with stand-in MAFFT and trimAl."""

import csv
import os
import shutil
import subprocess
import sys

import pytest

from tests.conftest import ROOT

FAKES = {
    "ant-phylo/bin/mafft": r"""#!/usr/bin/env bash
echo "mafft $*" >> "$FAKE_CALLS"
cat "${@: -1}"
""",
    # gappyout empties the first sequence, as trimming can do to a fragment.
    "ant-phylo/bin/trimal": r"""#!/usr/bin/env bash
echo "trimal $*" >> "$FAKE_CALLS"
while [[ $# -gt 0 ]]; do
  [[ "$1" == -in ]] && in="$2"
  [[ "$1" == -out ]] && out="$2"
  [[ "$1" == -gappyout ]] && blank=1
  shift
done
if [[ -n "${blank:-}" ]]; then
  awk 'NR == 2 { gsub(/./, "-") } 1' "$in" > "$out"
else
  cp "$in" "$out"
fi
""",
}
FAMILIES = {
    "ag5": ">GAGA-0001__gaga__g1_i1\nMKC-A\n>GCF_1.1__refseq__XP_1.1\nMKCSA\n",
    "pla1": ">GAGA-0001__gaga__p1_i1\nMCCA\n>GAGA-0002__gaga__p2_i1\nMCSA\n",
}


@pytest.fixture
def repo(tmp_path):
    root = tmp_path / "repo"
    ignore = shutil.ignore_patterns("__pycache__")
    for part in ("scripts/lib", "scripts/s03_homologs", "scripts/s04_alignment"):
        shutil.copytree(ROOT / part, root / part, ignore=ignore)
    for part in ("config/params.toml", "envs/ant-phylo.linux-64.lock.txt"):
        (root / part).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy(ROOT / part, root / part)
    for family, text in FAMILIES.items():
        path = root / f"results/s03_homologs/{family}/{family}.faa"
        path.parent.mkdir(parents=True)
        path.write_text(text)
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
    out, interim, run_dir = (repo / "results/s04_alignment", repo / "data/interim/s04_alignment",
                             tmp_path / "run")  # fmt: skip
    for path in (out, interim, run_dir):
        path.mkdir(parents=True)
    env = dict(os.environ, ANT_ROOT=str(repo), ANT_CONDA_ENVS=str(tmp_path / "envs"),
               STEP="s04_alignment", OUT_DIR=str(out), INTERIM_DIR=str(interim),
               RUN_DIR=str(run_dir), FAKE_CALLS=str(tmp_path / "calls.txt"))  # fmt: skip
    return subprocess.run(["bash", str(repo / "scripts/s04_alignment/run.sh")], cwd=repo,
                          env=env, capture_output=True, text=True)  # fmt: skip


def rows(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def test_run_writes_three_versions_per_family_and_the_tables(repo, tmp_path):
    result = run(repo, tmp_path)
    assert result.returncode == 0, result.stderr
    out = repo / "results/s04_alignment"
    summary = rows(out / "alignment_summary.tsv")
    assert [(r["family"], r["version"]) for r in summary] == [
        (f, v) for f in ("ag5", "pla1") for v in ("untrimmed", "gappyout", "automated1")
    ]
    empty = {(r["family"], r["version"]): r["empty_sequences"] for r in summary}
    assert empty[("ag5", "gappyout")] == "1" and empty[("ag5", "untrimmed")] == "0"
    # Tools saw safe names only; the named copies carry the originals.
    assert (out / "ag5/untrimmed.aln").read_text().startswith(">t0001\n")
    assert ">GCF_1.1__refseq__XP_1.1\n" in (out / "ag5/untrimmed.named.aln").read_text()
    columns = [(r["family"], r["column"]) for r in rows(out / "cysteine_columns.tsv")]
    assert columns == [("ag5", "3"), ("pla1", "2")]  # C in every residue of the column
    assert {r["name"] for r in rows(out / "cysteines.tsv")} >= {"GAGA-0002__gaga__p2_i1"}


def test_mafft_is_l_ins_i_single_threaded(repo, tmp_path):
    assert run(repo, tmp_path).returncode == 0
    mafft = [c for c in (tmp_path / "calls.txt").read_text().splitlines() if c.startswith("mafft")]
    assert len(mafft) == 2
    assert all("--localpair --maxiterate 1000 --thread 1" in c for c in mafft)


def test_missing_gene_set_stops_the_step(repo, tmp_path):
    (repo / "results/s03_homologs/pla1/pla1.faa").unlink()
    result = run(repo, tmp_path)
    assert result.returncode != 0 and "make s03" in result.stderr
