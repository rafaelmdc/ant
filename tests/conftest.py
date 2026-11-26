"""Shared pytest fixtures for the repository tests."""

import csv
import os
import re
import subprocess
import sys
from collections import Counter
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
LIB = ROOT / "scripts" / "lib"
STEP_NAME = re.compile(r"s\d{2}[a-z]?_[a-z0-9_]+")


def step_dirs(base: Path) -> list[Path]:
    """Step folders under base: sNN_<name>, or a lettered sNNx_<name> such as s10b."""
    return sorted(
        p for p in base.glob("s[0-9][0-9]*_*") if p.is_dir() and STEP_NAME.fullmatch(p.name)
    )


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


# Checking a report's numbers against its committed tables (tests/<step>/test_report.py).
NUMBER = re.compile(r"[+−-]?\d[\d,]*(?:\.\d+)?")


def tsv(path: Path) -> list[dict]:
    """A committed table; `path` relative to the repository root."""
    with (ROOT / path).open(newline="") as handle:
        lines = (line for line in handle if not line.startswith("# "))
        return list(csv.DictReader(lines, delimiter="\t"))


def report(step: str, name: str = "README.md") -> str:
    return (ROOT / "docs/reports" / step / name).read_text()


def md_table(text: str, *header: str, nth: int = 0) -> list[list[str]]:
    """The rows (cells) of the nth Markdown table whose header starts with these cells."""
    found, inside, left = [], False, nth
    for line in text.splitlines():
        cells = [c.strip() for c in re.split(r"(?<!\\)\|", line.strip().strip("|"))]
        if not line.lstrip().startswith("|"):
            if inside:
                break
        elif inside:
            if not set("".join(cells)) <= set("-: "):
                found.append(cells)
        elif cells[: len(header)] == list(header):
            inside, left = left == 0, left - 1
    assert found, f"no table with the header {header}"
    return found


def number(cell: str) -> float:
    """The first number of a cell, as written: thousands separators, a typographic minus."""
    return float(NUMBER.search(cell)[0].replace(",", "").replace("−", "-"))


def agrees(cell: str, value: float) -> bool:
    """Whether `value`, rounded to the decimals the cell shows, is the number in the cell."""
    shown = NUMBER.search(cell)[0]
    decimals = len(shown.partition(".")[2])
    return abs(number(cell) - float(value)) <= 0.5 * 10**-decimals + 1e-9


def says(text: str, *phrases: str) -> list[str]:
    """The phrases a report lacks. Links count as their text; emphasis and line breaks do not."""

    def flat(s: str) -> str:
        s = re.sub(r"\[([^\]]*)\]\([^)]*\)", r"\1", s)
        return re.sub(r"\s+", " ", re.sub(r"[*`]", "", s))

    def found(p: str) -> bool:  # "3 of 40" is not in "33 of 40"
        return re.search(rf"(?<![\d.,]){re.escape(p)}(?!\d|[.,]\d)", whole) is not None

    whole = flat(text)
    return [p for p in phrases if not found(flat(p))]


def leptanilla_loci() -> tuple[dict, set, int, int]:
    """Step 9's loci of the annotated Leptanilla Ag5 copies: how many of each status, the
    (frameshifts, stops) of the broken ones, and the clustered copies and clusters."""
    tables = "docs/reports/s09_loss_verification/tables/"
    mine = [r for r in tsv(tables + "positions.tsv")
            if (r["dataset_id"], r["family"]) == ("GAGA-0392", "ag5")]  # fmt: skip
    loci = {r["genes"]: r for r in tsv(tables + "loci.tsv")
            if (r["dataset_id"], r["family"]) == ("GAGA-0392", "ag5")
            and r["annotation"] == "member"}  # fmt: skip
    assert {r["gene"] for r in mine} == set(loci)  # one locus per copy, one copy per locus
    broken = {(r["frameshifts"], r["stops"]) for r in loci.values() if r["status"] == "broken"}
    clustered = [r["cluster"] for r in mine if r["cluster"]]
    return Counter(r["status"] for r in loci.values()), broken, len(clustered), len(set(clustered))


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
