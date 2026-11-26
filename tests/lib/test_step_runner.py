"""Tests for scripts/lib/common.sh and scripts/lib/run_step.sh in a throwaway repository copy."""

import json
import os
import shutil
import signal
import subprocess
import sys
import time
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
    shutil.copy(ROOT / ".gitignore", root / ".gitignore")
    (root / "config").mkdir()
    shutil.copy(ROOT / "config" / "params.toml", root / "config" / "params.toml")
    step = root / "scripts" / "s98_fake"
    step.mkdir()
    (step / "run.sh").write_text(
        """#!/usr/bin/env bash
source "$ANT_ROOT/scripts/lib/common.sh"
[[ -n "${FAKE_MISSING_INPUT:-}" ]] && step_input data/raw/nothere.fa
mkdir -p "$OUT_DIR"
echo done > "$OUT_DIR/out.txt"
[[ -n "${FAKE_STALE:-}" ]] && echo old > "$OUT_DIR/stale.txt"
[[ -n "${FAKE_PARAM_TYPO:-}" ]] && echo "tool got [$(param s05_gene_trees.nope)]"
[[ -n "${FAKE_SLEEP:-}" ]] && sleep "$FAKE_SLEEP"
step_output "$OUT_DIR"
[[ -n "${FAKE_MISSING_OUTPUT:-}" ]] && step_output "$OUT_DIR/never_written.tsv"
exit "${FAKE_EXIT:-0}"
"""
    )
    envs = tmp_path / "envs"
    (envs / "ant-py" / "bin").mkdir(parents=True)
    for name in ("python", "python3"):
        os.symlink(sys.executable, envs / "ant-py" / "bin" / name)
    hello = envs / "fake-env" / "bin" / "hello"
    hello.parent.mkdir(parents=True)
    hello.write_text('#!/usr/bin/env bash\necho "$CONDA_PREFIX"\n')
    hello.chmod(0o755)
    activate = envs / "fake-env" / "etc" / "conda" / "activate.d"
    activate.mkdir(parents=True)
    (activate / "tool.sh").write_text('export FAKE_TOOL_HOME="$CONDA_PREFIX/share/tool"\n')
    show = envs / "fake-env" / "bin" / "show-tool-home"
    show.write_text('#!/usr/bin/env bash\necho "${FAKE_TOOL_HOME:-unset}"\n')
    show.chmod(0o755)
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


def _commit_all(repo: Path) -> None:
    git = ["git", "-c", "user.email=t@t", "-c", "user.name=t"]
    subprocess.run([*git, "add", "-A"], cwd=repo, check=True)
    subprocess.run([*git, "commit", "-q", "-m", "snapshot"], cwd=repo, check=True)


def test_missing_declared_input_still_records_failure(repo):
    result = run_step(repo, "s98", FAKE_MISSING_INPUT="1", FAKE_EXIT="3")
    assert result.returncode == 3, result.stderr
    [record] = records(repo)
    assert record["status"] == "failed"
    assert record["exit_code"] == 3
    assert {"path": "data/raw/nothere.fa", "sha256": None} in record["inputs"]
    assert not (repo / "results" / "s98_fake" / ".done").exists()


def test_missing_declared_output_fails_successful_step(repo):
    result = run_step(repo, "s98", FAKE_MISSING_OUTPUT="1")
    assert result.returncode != 0
    [record] = records(repo)
    assert record["status"] == "failed"
    assert "results/s98_fake/never_written.tsv" in record["missing_outputs"]
    assert not (repo / "results" / "s98_fake" / ".done").exists()


def test_inline_param_typo_fails_step(repo):
    result = run_step(repo, "s98", FAKE_PARAM_TYPO="1")
    assert result.returncode != 0
    assert "s05_gene_trees.nope" in result.stdout + result.stderr
    [record] = records(repo)
    assert record["status"] == "failed"
    assert not (repo / "results" / "s98_fake" / ".done").exists()


def test_earlier_run_records_do_not_make_tree_dirty(repo):
    _commit_all(repo)
    run_step(repo, "s98")
    run_step(repo, "s98", FORCE="1")
    assert [r["git_dirty"] for r in records(repo)] == [False, False]


def test_interrupted_step_records_failure(repo):
    proc = subprocess.Popen(
        ["bash", str(repo / "scripts" / "lib" / "run_step.sh"), "s98"],
        cwd=repo,
        env=_env(repo, FAKE_SLEEP="30"),
        start_new_session=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
    )
    deadline = time.time() + 10
    while not list(repo.glob("logs/s98_fake/*/run.log")) and time.time() < deadline:
        time.sleep(0.1)
    time.sleep(0.5)
    os.killpg(proc.pid, signal.SIGTERM)
    proc.wait(timeout=20)
    [record] = records(repo)
    assert record["status"] == "failed"
    assert record["exit_code"] == 143
    assert not (repo / "results" / "s98_fake" / ".done").exists()


def test_rerun_clears_previous_outputs(repo):
    run_step(repo, "s98", FAKE_STALE="1")
    run_step(repo, "s98", FORCE="1")
    latest = records(repo)[-1]
    assert [o["path"] for o in latest["outputs"]] == ["results/s98_fake/out.txt"]


def test_in_env_runs_activation_scripts(repo):
    result = bash(repo, "in_env fake-env show-tool-home")
    assert result.returncode == 0, result.stderr
    assert result.stdout.strip() == str(repo.parent / "envs" / "fake-env" / "share" / "tool")


def test_missing_env_error_names_override_variable(repo):
    result = bash(repo, "in_env no-such-env true")
    assert result.returncode != 0
    assert "ANT_CONDA_ENVS" in result.stderr


def test_lettered_step_name_is_accepted(repo):
    lettered = repo / "scripts" / "s98b_fake"
    lettered.mkdir()
    (lettered / "run.sh").write_text((repo / "scripts" / "s98_fake" / "run.sh").read_text())
    result = run_step(repo, "s98b")
    assert result.returncode == 0, result.stdout + result.stderr
    assert (repo / "results" / "s98b_fake" / ".done").exists()
    assert not (repo / "results" / "s98_fake").exists()


@pytest.mark.parametrize("name", ["s1b", "s98bb", "s98B"])
def test_bad_step_name_is_rejected(repo, name):
    result = run_step(repo, name)
    assert result.returncode == 2
    assert "usage" in result.stderr
