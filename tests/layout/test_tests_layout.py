"""Enforce the layout of the test suite (docs/design_system.md §10): it mirrors scripts/."""

from tests.conftest import ROOT
from tests.layout.test_step_layout import STEP_NAMES

TESTS = ROOT / "tests"
SHARED = {"lib", "layout"}  # scripts/lib, and repository-wide layout and link tests


def _folders() -> list[str]:
    return sorted(p.name for p in TESTS.iterdir() if p.is_dir() and p.name != "__pycache__")


def test_no_test_file_sits_directly_in_tests():
    loose = sorted(
        p.name for p in TESTS.glob("*.py") if p.name not in ("__init__.py", "conftest.py")
    )
    assert loose == [], "tests go in tests/<step>/, tests/lib/ or tests/layout/"


def test_every_test_folder_is_a_step_or_shared():
    assert [f for f in _folders() if f not in STEP_NAMES | SHARED] == []


def test_every_step_with_scripts_has_its_test_folder():
    steps = {p.name for p in (ROOT / "scripts").glob("s[0-9][0-9]_*") if p.is_dir()}
    assert sorted(steps - set(_folders())) == []


def test_every_test_folder_is_a_package():
    # Packages keep same-named test files (test_checks.py, test_run.py) apart.
    assert [f for f in _folders() if not (TESTS / f / "__init__.py").exists()] == []
