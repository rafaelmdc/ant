"""scripts/lib/common.sh asks conda for its base folder once per run, not once per tool call.

`conda info --base` costs about 2 s of CPU; Step 7 calls in_env and ant_py several times for each
of 1,202 genes, in child processes.
"""

import os
import subprocess

from tests.conftest import ROOT

SCRIPT = r"""
source "{root}/scripts/lib/common.sh"
env_prefix ant-py >/dev/null
env_prefix ant-py >/dev/null
bash -c 'source "{root}/scripts/lib/common.sh"; env_prefix ant-py >/dev/null'
"""


def test_conda_base_is_looked_up_once_and_inherited(tmp_path):
    (tmp_path / "base/envs/ant-py").mkdir(parents=True)
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    conda = bin_dir / "conda"
    conda.write_text(
        f'#!/usr/bin/env bash\necho call >> "{tmp_path}/calls"\necho "{tmp_path}/base"\n'
    )
    conda.chmod(0o755)
    env = {k: v for k, v in os.environ.items() if k != "ANT_CONDA_ENVS"}
    env["PATH"] = f"{bin_dir}:{env['PATH']}"
    result = subprocess.run(["bash", "-c", SCRIPT.format(root=ROOT)], capture_output=True,
                            text=True, env=env)  # fmt: skip
    assert result.returncode == 0, result.stderr
    assert (tmp_path / "calls").read_text().splitlines() == ["call"]


def test_a_set_ant_conda_envs_is_never_overridden(tmp_path):
    (tmp_path / "envs/ant-py").mkdir(parents=True)
    env = dict(os.environ, ANT_CONDA_ENVS=str(tmp_path / "envs"), PATH="/usr/bin:/bin")
    script = f'source "{ROOT}/scripts/lib/common.sh"; env_prefix ant-py'
    result = subprocess.run(["bash", "-c", script], capture_output=True, text=True, env=env)
    assert result.returncode == 0, result.stderr
    assert result.stdout.strip() == str(tmp_path / "envs/ant-py")
