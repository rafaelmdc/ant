"""Enforce the step-report layout in docs/design_system.md (section 4, Step reports)."""

import pytest

from tests.conftest import ROOT
from tests.layout.test_step_layout import STEP_NAMES

HEADINGS = ["## Summary", "## Methods", "## Results", "## Interpretation", "## Files"]
OPTIONAL_LAST = ["## Sources"]
REPORT_DIRS = sorted(p for p in (ROOT / "docs/reports").glob("s[0-9][0-9]_*") if p.is_dir())


def test_at_least_one_report_exists():
    assert REPORT_DIRS


@pytest.mark.parametrize("report", REPORT_DIRS, ids=lambda p: p.name)
def test_report_folder_is_a_step_with_a_readme_and_only_folders_beside_it(report):
    assert report.name in STEP_NAMES
    assert (report / "README.md").is_file()
    loose = sorted(p.name for p in report.iterdir() if p.is_file() and p.name != "README.md")
    assert loose == [], "tables, figures and checks go in their folders"


@pytest.mark.parametrize("report", REPORT_DIRS, ids=lambda p: p.name)
def test_report_readme_has_the_fixed_headings(report):
    lines = (report / "README.md").read_text().splitlines()
    headings = [line for line in lines if line.startswith("## ")]
    assert headings[: len(HEADINGS)] == HEADINGS
    assert headings[len(HEADINGS) :] in ([], OPTIONAL_LAST)


@pytest.mark.parametrize("report", REPORT_DIRS, ids=lambda p: p.name)
def test_every_check_folder_has_its_write_up(report):
    checks = report / "checks"
    if not checks.is_dir():
        return
    orphans = sorted(
        p.name for p in checks.iterdir() if p.is_dir() and not (checks / f"{p.name}.md").is_file()
    )
    assert orphans == [], "checks/<name>/ holds the data of checks/<name>.md"
