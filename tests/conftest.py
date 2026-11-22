"""Shared pytest fixtures for the repository tests."""

import os
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
LIB = ROOT / "scripts" / "lib"


def run_module(module: str, *args: str, cwd: Path | None = None) -> subprocess.CompletedProcess:
    """Run `python -m <module> <args>` with scripts/lib on PYTHONPATH."""
    env = dict(os.environ, PYTHONPATH=str(LIB))
    return subprocess.run(
        [sys.executable, "-m", module, *args],
        cwd=cwd or ROOT,
        env=env,
        capture_output=True,
        text=True,
    )


def has_env(name: str) -> bool:
    """Whether the conda environment `name` is installed (CI has none: tests that need one skip)."""
    found = subprocess.run(["bash", "-c", f"source scripts/lib/common.sh && env_prefix {name}"],
                           cwd=ROOT, capture_output=True)  # fmt: skip
    return found.returncode == 0


@pytest.fixture
def git_repo(tmp_path: Path) -> Path:
    """A temporary git repository with one commit and a minimal params file."""
    (tmp_path / "config").mkdir()
    (tmp_path / "config" / "params.toml").write_text(
        "[global]\nseed = 1\nthreads = 2\n\n[s98_fake]\nalpha = 0.5\n"
    )
    for cmd in (
        ["git", "init", "-q"],
        ["git", "-c", "user.email=t@t", "-c", "user.name=t", "add", "."],
        ["git", "-c", "user.email=t@t", "-c", "user.name=t", "commit", "-q", "-m", "init"],
    ):
        subprocess.run(cmd, cwd=tmp_path, check=True)
    return tmp_path
