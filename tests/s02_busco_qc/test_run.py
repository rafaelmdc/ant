"""End-to-end tests of scripts/s02_busco_qc/run.sh with a fake BUSCO in a throwaway repository."""

import csv
import gzip
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

from tests.conftest import ROOT

sys.path.insert(0, str(ROOT / "scripts/s00_preparation"))
from build_sample_manifest import MANIFEST_FIELDS  # noqa: E402

BASE = "GAGA-0001_final_annotation_repfilt_addreannot"
LINEAGE = "hymenoptera_odb10.2024-01-08"
FAKE_BUSCO = r"""#!/usr/bin/env bash
if [[ "$1" == "--version" ]]; then echo "BUSCO 6.1.0"; exit 0; fi
echo "$*" >> "$FAKE_BUSCO_ARGS"
echo log > "busco_$$.log"
while [[ $# -gt 0 ]]; do
  case "$1" in -o) name="$2"; shift;; --out_path) out="$2"; shift;; esac; shift
done
mkdir -p "$out/$name/run_hymenoptera_odb10/busco_sequences/single_copy_busco_sequences"
[[ -n "${FAKE_BUSCO_FAIL:-}" ]] && exit 1
cp "$FAKE_FIXTURE" "$out/$name/short_summary.specific.hymenoptera_odb10.$name.json"
echo "# table" > "$out/$name/run_hymenoptera_odb10/full_table.tsv"
seqs="$out/$name/run_hymenoptera_odb10/busco_sequences/single_copy_busco_sequences"
echo ">g" > "$seqs/1at7399.faa"
rm -f "busco_$$.log"
"""


def gz(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(gzip.compress(text.encode()))


@pytest.fixture
def repo(tmp_path):
    root = tmp_path / "repo"
    ignore = shutil.ignore_patterns("__pycache__")
    for part in ("scripts/lib", "scripts/s01_download", "scripts/s02_busco_qc"):
        shutil.copytree(ROOT / part, root / part, ignore=ignore)
    (root / "config").mkdir()
    shutil.copy(ROOT / "config/params.toml", root / "config/params.toml")
    (root / "envs").mkdir()
    shutil.copy(
        ROOT / "envs/ant-busco.linux-64.lock.txt", root / "envs/ant-busco.linux-64.lock.txt"
    )
    gaga = root / "data/raw/gaga/GAGA-0001/GAGA-0001"
    gz(gaga / f"{BASE}.pep.fasta.gz", ">g1_i1\nMKV\n")
    gz(gaga / f"{BASE}.cds.fasta.gz", ">g1_i1\nATG\n")
    gz(gaga / f"{BASE}_v3fixed.gff3.gz", "s1\tx\tmRNA\t1\t9\t.\t+\t.\tID=g1_i1;Parent=g1\n")
    gz(gaga / "GAGA-0001_asm.softMasked.fasta.gz", ">s1\nACGT\n")
    lineage = root / "data/raw/busco" / LINEAGE / "hymenoptera_odb10"
    lineage.mkdir(parents=True)
    (lineage / "dataset.cfg").write_text("name=hymenoptera_odb10\n")
    inventory = root / "data/inventory"
    inventory.mkdir(parents=True)
    with (inventory / "download_manifest.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, MANIFEST_FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerow(
            {
                "dataset_id": "GAGA-0001",
                "species": "Test ant",
                "role": "ant",
                "source": "GAGA study annotation (ERDA)",
                "annotation": "GAGA",
                "bundle_url": "http://x/GAGA-0001_T.tar.gz",
                "bundle_size_bytes": 1,
            }  # fmt: skip
        )
    (inventory / "gaga_species_inventory.tsv").write_text(
        "gaga_id\tstudy_protein_busco_complete_pct\nGAGA-0001\t95.0\n"
    )
    (root / "data/sources/sample").mkdir(parents=True)
    (root / "data/sources/sample/ncbi_refseq_assemblies.json").write_text(
        json.dumps({"reports": []})
    )
    (root / "data/checksums").mkdir(parents=True)
    sys.path.insert(0, str(ROOT / "scripts/lib"))
    from antpipe.checksums import write_manifest

    write_manifest([root / "data/raw"], root / "data/checksums/raw.sha256", root)
    envs = tmp_path / "envs"
    (envs / "ant-py/bin").mkdir(parents=True)
    os.symlink(sys.executable, envs / "ant-py/bin/python")
    busco = envs / "ant-busco/bin/busco"
    busco.parent.mkdir(parents=True)
    busco.write_text(FAKE_BUSCO)
    busco.chmod(0o755)
    return root


def run(repo: Path, tmp_path: Path, **extra: str) -> subprocess.CompletedProcess:
    run_dir = tmp_path / f"run{len(list(tmp_path.glob('run*')))}"
    run_dir.mkdir()
    out = repo / "results/s02_busco_qc"
    interim = repo / "data/interim/s02_busco_qc"
    for path in (out, interim):  # run_step.sh empties these before each run
        shutil.rmtree(path, ignore_errors=True)
        path.mkdir(parents=True)
    env = dict(
        os.environ, ANT_ROOT=str(repo), ANT_CONDA_ENVS=str(tmp_path / "envs"), STEP="s02_busco_qc",
        OUT_DIR=str(out), INTERIM_DIR=str(interim), RUN_DIR=str(run_dir),
        FAKE_BUSCO_ARGS=str(tmp_path / "busco_args.txt"),
        FAKE_FIXTURE=str(ROOT / "tests/s02_busco_qc/fixtures/short_summary.json"), **extra,
    )  # fmt: skip
    result = subprocess.run(
        ["bash", str(repo / "scripts/s02_busco_qc/run.sh")], cwd=repo, env=env,
        capture_output=True, text=True,
    )  # fmt: skip
    result.run_dir = run_dir
    return result


def calls(tmp_path: Path) -> list[str]:
    path = tmp_path / "busco_args.txt"
    return path.read_text().splitlines() if path.exists() else []


def test_busco_runs_without_sending_run_statistics(repo, tmp_path):
    result = run(repo, tmp_path)
    assert result.returncode == 0, result.stderr
    assert all("--opt-out-run-stats" in c for c in calls(tmp_path)) and calls(tmp_path)


def test_failed_busco_job_is_not_cached_and_runs_again(repo, tmp_path):
    assert run(repo, tmp_path, FAKE_BUSCO_FAIL="1").returncode != 0
    cache = repo / "data/cache/s02_busco_qc"
    assert [p.name for p in cache.iterdir() if not p.name.startswith("tmp.")] == []
    result = run(repo, tmp_path)
    assert result.returncode == 0, result.stderr
    assert len(calls(tmp_path)) == 2
    assert (repo / "results/s02_busco_qc/busco_summary.tsv").is_file()


def test_finished_job_is_reused(repo, tmp_path):
    assert run(repo, tmp_path).returncode == 0
    second = run(repo, tmp_path)
    assert second.returncode == 0, second.stderr
    assert len(calls(tmp_path)) == 1
    assert len((second.run_dir / "cache_hits.tsv").read_text().splitlines()) == 2  # header + 1


def test_comparison_tables_are_written(repo, tmp_path):
    result = run(repo, tmp_path)
    assert result.returncode == 0, result.stderr
    out = repo / "results/s02_busco_qc"
    assert (out / "annotation_comparison.tsv").is_file()
    assert (out / "published_agreement.tsv").is_file()


def test_kept_busco_files_are_declared_through_a_checksum_manifest(repo, tmp_path):
    result = run(repo, tmp_path)
    assert result.returncode == 0, result.stderr
    declared = (result.run_dir / "outputs.txt").read_text().split()
    out = "results/s02_busco_qc"
    assert f"{out}/busco.sha256" in declared and f"{out}/busco_summary.tsv" in declared
    assert out not in declared and f"{out}/busco" not in declared  # not file by file
    manifest = (repo / out / "busco.sha256").read_text()
    assert f"{out}/busco/gaga_GAGA-0001/single_copy_busco_sequences/1at7399.faa" in manifest
    inputs = (result.run_dir / "inputs.txt").read_text().split()
    assert "data/raw/busco" not in inputs  # pinned through raw.sha256


def test_busco_log_is_not_left_in_the_repository(repo, tmp_path):
    run(repo, tmp_path, FAKE_BUSCO_FAIL="1")
    assert not list(repo.glob("busco_*.log"))


def test_every_input_is_declared(repo, tmp_path):
    result = run(repo, tmp_path)
    assert result.returncode == 0, result.stderr
    declared = (result.run_dir / "inputs.txt").read_text().split()
    for path in (
        "config/params.toml", "data/checksums/raw.sha256", "data/inventory/download_manifest.tsv",
        "data/inventory/gaga_species_inventory.tsv",
        "data/sources/sample/ncbi_refseq_assemblies.json", "envs/ant-busco.linux-64.lock.txt",
    ):  # fmt: skip
        assert path in declared, path
