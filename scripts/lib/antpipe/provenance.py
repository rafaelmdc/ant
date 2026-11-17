"""Provenance records for step runs: logs/<step>/<run_id>/provenance.json.

CLI: python -m antpipe.provenance start <step> -- <command...>   (prints the run directory)
     python -m antpipe.provenance finish <run_dir> <exit_status>
"""

import argparse
import hashlib
import json
import os
import subprocess
import sys
from datetime import UTC, datetime
from pathlib import Path

from antpipe import ROOT
from antpipe.checksums import expand, sha256
from antpipe.params import load

RECORD = "provenance.json"


def _now() -> datetime:
    return datetime.now(UTC)


def _git(root: Path, *args: str) -> str | None:
    result = subprocess.run(["git", *args], cwd=root, capture_output=True, text=True)
    return result.stdout.strip() if result.returncode == 0 else None


def start(step: str, command: list[str], root: Path = ROOT) -> Path:
    root = Path(root)
    started = _now()
    run_id = started.strftime("%Y%m%dT%H%M%SZ")
    run_dir = root / "logs" / step / run_id
    suffix = 1
    while run_dir.exists():
        run_dir = root / "logs" / step / f"{run_id}-{suffix}"
        suffix += 1
    run_dir.mkdir(parents=True)
    params_path = root / "config" / "params.toml"
    params = load(params_path)
    commit = _git(root, "rev-parse", "HEAD")
    status = _git(root, "status", "--porcelain")
    record = {
        "step": step,
        "run_id": run_dir.name,
        "started_utc": started.isoformat(),
        "command": command,
        "git_commit": commit,
        "git_dirty": bool(status) if status is not None else None,
        "params_sha256": hashlib.sha256(params_path.read_bytes()).hexdigest(),
        "params": {k: params[k] for k in ("global", step) if k in params},
    }
    (run_dir / RECORD).write_text(json.dumps(record, indent=2) + "\n")
    return run_dir


def _declared(run_dir: Path, name: str) -> list[str]:
    path = run_dir / name
    if not path.exists():
        return []
    lines = (line.strip() for line in path.read_text().splitlines())
    return list(dict.fromkeys(line for line in lines if line))


def _hashed(root: Path, paths: list[str]) -> list[dict]:
    files = expand([root / p for p in paths])
    base = root.resolve()
    return [{"path": str(f.resolve().relative_to(base)), "sha256": sha256(f)} for f in files]


def installed_matches_lock(env_prefix: Path, lock: Path) -> bool:
    installed = {
        json.loads(meta.read_text()).get("url")
        for meta in (Path(env_prefix) / "conda-meta").glob("*.json")
    }
    locked = {
        line.split("#", 1)[0].strip()
        for line in Path(lock).read_text().splitlines()
        if line.startswith("http")
    }
    return installed == locked


def _environments(run_dir: Path, root: Path) -> list[dict]:
    envs = []
    for name in _declared(run_dir, "envs_used.txt"):
        lock = root / "envs" / f"{name}.linux-64.lock.txt"
        entry = {"name": name, "lock_sha256": sha256(lock) if lock.exists() else None}
        prefix = _env_prefix(name)
        entry["matches_lock"] = (
            installed_matches_lock(prefix, lock) if lock.exists() and prefix else None
        )
        envs.append(entry)
    return envs


def _env_prefix(name: str) -> Path | None:
    base = os.environ.get("ANT_CONDA_ENVS")
    if not base:
        conda = subprocess.run(["conda", "info", "--base"], capture_output=True, text=True)
        if conda.returncode != 0:
            return None
        base = str(Path(conda.stdout.strip()) / "envs")
    prefix = Path(base) / name
    return prefix if prefix.is_dir() else None


def finish(run_dir: Path, status: int, root: Path = ROOT) -> None:
    run_dir, root = Path(run_dir), Path(root)
    record = json.loads((run_dir / RECORD).read_text())
    record.update(
        finished_utc=_now().isoformat(),
        status="success" if status == 0 else "failed",
        exit_code=status,
        inputs=_hashed(root, _declared(run_dir, "inputs.txt")),
        outputs=_hashed(root, _declared(run_dir, "outputs.txt")),
        environments=_environments(run_dir, root),
    )
    (run_dir / RECORD).write_text(json.dumps(record, indent=2) + "\n")


def main(argv: list[str] | None = None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    if argv[:1] == ["start"]:
        if len(argv) < 2:
            print("usage: start <step> -- <command...>", file=sys.stderr)
            return 2
        command = argv[3:] if argv[2:3] == ["--"] else argv[2:]
        print(start(argv[1], command))
        return 0
    parser = argparse.ArgumentParser(prog="antpipe.provenance")
    sub = parser.add_subparsers(dest="command", required=True)
    finish_cmd = sub.add_parser("finish")
    finish_cmd.add_argument("run_dir")
    finish_cmd.add_argument("status", type=int)
    args = parser.parse_args(argv)
    finish(Path(args.run_dir), args.status)
    return 0


if __name__ == "__main__":
    sys.exit(main())
