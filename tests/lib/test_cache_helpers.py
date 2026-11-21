"""Tests for the cache helpers in scripts/lib/common.sh (cache_init, cache_key, cached)."""

import os
import subprocess
import sys

from tests.conftest import ROOT

SCRIPT = r"""
source "{root}/scripts/lib/common.sh"
STEP=s99_test RUN_DIR="{run}"
mkdir -p "$RUN_DIR"
cache_init "{cache}"
job() {{ echo ran >>"{log}"; echo result >"$tmp/out.txt"; {fail} }}
k="$(cache_key str:one)"
cached first "$k" job
cached second "$k" job
cat "$entry/out.txt"
"""


def _run(tmp_path, fail=""):
    script = SCRIPT.format(root=ROOT, run=tmp_path / "run", cache=tmp_path / "cache",
                           log=tmp_path / "calls.log", fail=fail)  # fmt: skip
    # cached calls ant_py; a fake ant-py environment runs this interpreter, so no conda is needed.
    (tmp_path / "envs/ant-py/bin").mkdir(parents=True)
    os.symlink(sys.executable, tmp_path / "envs/ant-py/bin/python")
    env = dict(os.environ, ANT_CONDA_ENVS=str(tmp_path / "envs"))
    return subprocess.run(["bash", "-c", script], capture_output=True, text=True, env=env)


def test_cached_runs_a_job_once_then_lists_the_hit(tmp_path):
    result = _run(tmp_path)
    assert result.returncode == 0, result.stderr
    assert result.stdout.strip() == "result"
    assert (tmp_path / "calls.log").read_text() == "ran\n"
    hits = (tmp_path / "run/cache_hits.tsv").read_text().splitlines()
    assert hits[0] == "name\tcache_key" and hits[1].startswith("second\t")


def test_a_failed_job_leaves_no_cache_entry(tmp_path):
    result = _run(tmp_path, fail="return 1;")
    assert result.returncode != 0
    assert [p.name for p in (tmp_path / "cache").iterdir() if not p.name.startswith("tmp.")] == []
