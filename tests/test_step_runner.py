"""Tests for scripts/lib/common.sh and scripts/lib/run_step.sh in a throwaway repository copy."""

import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

from tests.conftest import ROOT


@pytest.fixture
def repo(tmp_path: Path) -> Path:
    """Minimal repository: scripts/lib, real params, a fake step and fake conda envs."""
    root = tmp_path / "repo"
    shutil.copytree(
        ROOT / "scripts" / "lib",
        root / "scripts" / "lib",
        ignore=shutil.ignore_patterns("__pycache__"),
    )
    (root / "config").mkdir()
    shutil.copy(ROOT / "config" / "params.toml", root / "config" / "params.toml")
    step = root / "scripts" / "s98_fake"
    step.mkdir()
    (step / "run.sh").write_text(
        '#!/usr/bin/env bash\nsource "$ANT_ROOT/scripts/lib/common.sh"\n'
        'mkdir -p "$OUT_DIR"\necho done > "$OUT_DIR/out.txt"\nstep_output "$OUT_DIR"\n'
        'exit "${FAKE_EXIT:-0}"\n'
    )
    envs = tmp_path / "envs"
    (envs / "ant-py" / "bin").mkdir(parents=True)
    for name in ("python", "python3"):
        os.symlink(sys.executable, envs / "ant-py" / "bin" / name)
    hello = envs / "fake-env" / "bin" / "hello"
    hello.parent.mkdir(parents=True)
    hello.write_text('#!/usr/bin/env bash\necho "$CONDA_PREFIX"\n')
    hello.chmod(0o755)
    subprocess.run(["git", "init", "-q"], cwd=root, check=True)
    return root


def _env(repo: Path, **extra: str) -> dict:
    return dict(os.environ, ANT_CONDA_ENVS=str(repo.parent / "envs"), **extra)


def bash(repo: Path, script: str, **extra: str) -> subprocess.CompletedProcess:
    return subprocess.run(
        ["bash", "-c", f'source "{repo}/scripts/lib/common.sh"; {script}'],
        cwd=repo,
        env=_env(repo, **extra),
        capture_output=True,
        text=True,
    )


def run_step(repo: Path, step: str, **extra: str) -> subprocess.CompletedProcess:
    return subprocess.run(
        ["bash", str(repo / "scripts" / "lib" / "run_step.sh"), step],
        cwd=repo,
        env=_env(repo, **extra),
        capture_output=True,
        text=True,
    )


def records(repo: Path) -> list[dict]:
    return [json.loads(p.read_text()) for p in sorted(repo.glob("logs/s98_fake/*/provenance.json"))]


def test_in_env_puts_prefix_first_on_path(repo, tmp_path):
    run_dir = tmp_path / "run"
    run_dir.mkdir()
    result = bash(repo, "in_env fake-env hello", RUN_DIR=str(run_dir))
    assert result.returncode == 0, result.stderr
    assert result.stdout.strip() == str(repo.parent / "envs" / "fake-env")
    assert (run_dir / "envs_used.txt").read_text().split() == ["fake-env"]


def test_param_unknown_key_fails(repo):
    result = bash(repo, "param s05_gene_trees.nope")
    assert result.returncode != 0
    assert "s05_gene_trees.nope" in result.stderr


def test_run_step_resolves_and_marks_done(repo):
    result = run_step(repo, "s98")
    assert result.returncode == 0, result.stdout + result.stderr
    assert (repo / "results" / "s98_fake" / ".done").exists()
    [record] = records(repo)
    assert record["status"] == "success"
    assert [o["path"] for o in record["outputs"]] == ["results/s98_fake/out.txt"]
    assert [e["name"] for e in record["environments"]] == ["ant-py"]


def test_run_step_skips_when_done(repo):
    run_step(repo, "s98")
    result = run_step(repo, "s98")
    assert result.returncode == 0
    assert result.stdout.startswith("skip:")
    assert len(records(repo)) == 1


def test_run_step_force_reruns(repo):
    run_step(repo, "s98")
    result = run_step(repo, "s98", FORCE="1")
    assert result.returncode == 0, result.stderr
    assert len(records(repo)) == 2


def test_failed_step_records_failure_and_no_marker(repo):
    result = run_step(repo, "s98", FAKE_EXIT="3")
    assert result.returncode == 3
    [record] = records(repo)
    assert record["status"] == "failed"
    assert record["exit_code"] == 3
    assert not (repo / "results" / "s98_fake" / ".done").exists()


def test_unknown_step_exits_2(repo):
    assert run_step(repo, "s97").returncode == 2


def test_run_step_ignores_inherited_ant_root(repo, tmp_path):
    result = run_step(repo, "s98", ANT_ROOT=str(tmp_path / "elsewhere"))
    assert result.returncode == 0, result.stderr
    assert (repo / "results" / "s98_fake" / ".done").exists()
