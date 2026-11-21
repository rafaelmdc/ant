"""Enforce docs/design_system.md §1 "One way to run": every script a person runs has a Make target.

A step's entry points beyond `make sNN` are its post-run `checks.py` (target `checks-sNN`) and
every shell script other than `run.sh` (figures, pilots, checks whose findings are reported),
which a Makefile recipe must call. The READMEs then name the target, not the script.
"""

import re

import pytest

from tests.conftest import ROOT

MAKEFILE = (ROOT / "Makefile").read_text()
STEP_DIRS = sorted(p for p in (ROOT / "scripts").glob("s[0-9][0-9]_*") if p.is_dir())
CHECKS_PY = sorted(p for d in STEP_DIRS for p in d.glob("checks.py"))
SHELL_ENTRIES = sorted(p for d in STEP_DIRS for p in d.rglob("*.sh") if p.name != "run.sh")
READMES = [ROOT / "README.md"] + [d / "README.md" for d in STEP_DIRS]


def _targets(makefile: str) -> set[str]:
    """Every explicit target name (rule lines `a b c: ...`, not variable assignments)."""
    names: set[str] = set()
    for line in makefile.splitlines():
        m = re.match(r"^([A-Za-z0-9_.$() -]+?):(?!=)", line)
        if m and not line.startswith("\t"):
            names.update(m.group(1).split())
    return names


def _variable(makefile: str, name: str) -> list[str]:
    m = re.search(rf"^{name} := (.*)$", makefile, re.M)
    assert m, f"{name} is not defined in the Makefile"
    return m.group(1).split()


def _step(path) -> str:
    return path.relative_to(ROOT / "scripts").parts[0].split("_")[0]


def test_targets_parser_reads_multi_target_rules():
    assert _targets("a b: ## x\n\tcmd\nc := 1\nd:\n") == {"a", "b", "d"}


@pytest.mark.parametrize("checks", CHECKS_PY, ids=lambda p: _step(p))
def test_every_checks_py_has_its_target(checks):
    target = f"checks-{_step(checks)}"
    assert target in _targets(MAKEFILE), f"{checks.relative_to(ROOT)} needs `make {target}`"
    assert target in _variable(MAKEFILE, "CHECKS"), f"`make checks` must run {target}"


def test_every_checks_target_has_its_checks_py():
    stale = [
        t
        for t in _variable(MAKEFILE, "CHECKS")
        if not list((ROOT / "scripts").glob(f"{t.removeprefix('checks-')}_*/checks.py"))
    ]
    assert stale == []


@pytest.mark.parametrize("script", SHELL_ENTRIES, ids=lambda p: str(p.relative_to(ROOT)))
def test_every_step_shell_script_is_called_by_a_make_recipe(script):
    path = str(script.relative_to(ROOT))
    recipes = [line for line in MAKEFILE.splitlines() if line.startswith("\t")]
    assert any(path in line for line in recipes), f"{path} needs a Make target"


@pytest.mark.parametrize("readme", READMES, ids=lambda p: str(p.relative_to(ROOT)))
def test_readmes_name_the_make_target_not_the_script(readme):
    hand_run = re.compile(r"(bash|ant_py) scripts/s\d\d_")
    lines = [line for line in readme.read_text().splitlines() if hand_run.search(line)]
    assert lines == [], f"{readme.relative_to(ROOT)}: use the make target"
