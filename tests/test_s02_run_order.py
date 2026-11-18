"""s02 run.sh stops on a raw.sha256 mismatch before any BUSCO job starts."""

import os
import shutil
import subprocess
import sys

from tests.conftest import ROOT


def test_raw_checksum_mismatch_stops_before_busco(tmp_path):
    root = tmp_path / "repo"
    shutil.copytree(
        ROOT / "scripts/lib", root / "scripts/lib", ignore=shutil.ignore_patterns("__pycache__")
    )
    shutil.copytree(ROOT / "scripts/s02_busco_qc", root / "scripts/s02_busco_qc",
                    ignore=shutil.ignore_patterns("__pycache__"))  # fmt: skip
    (root / "config").mkdir()
    shutil.copy(ROOT / "config/params.toml", root / "config/params.toml")
    (root / "data/checksums").mkdir(parents=True)
    (root / "data/raw").mkdir()
    (root / "data/raw/x.fa").write_text(">x\nA\n")
    (root / "data/checksums/raw.sha256").write_text("0" * 64 + "  data/raw/x.fa\n")
    envs = tmp_path / "envs"
    (envs / "ant-py/bin").mkdir(parents=True)
    os.symlink(sys.executable, envs / "ant-py/bin/python")
    marker = tmp_path / "busco_ran"
    busco = envs / "ant-busco/bin/busco"
    busco.parent.mkdir(parents=True)
    busco.write_text(f'#!/usr/bin/env bash\ntouch "{marker}"\necho "BUSCO 6.1.0"\n')
    busco.chmod(0o755)
    out = tmp_path / "out"
    out.mkdir()
    env = dict(os.environ, ANT_CONDA_ENVS=str(envs), STEP="s02_busco_qc", OUT_DIR=str(out),
               INTERIM_DIR=str(tmp_path / "interim"), RUN_DIR=str(tmp_path / "run"))  # fmt: skip
    (tmp_path / "run").mkdir()
    result = subprocess.run(
        ["bash", str(root / "scripts/s02_busco_qc/run.sh")],
        cwd=root, env=dict(env, ANT_ROOT=str(root)), capture_output=True, text=True,
    )  # fmt: skip
    assert result.returncode != 0
    assert "data/raw/x.fa" in result.stdout + result.stderr
    assert not marker.exists()
    assert not (out / "isoform_selection.tsv").exists()
