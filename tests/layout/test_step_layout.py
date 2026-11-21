"""Enforce the step-folder contract in docs/design_system.md."""

import re

import pytest

from tests.conftest import ROOT

STEP_NAMES = {
    "s00_preparation",
    "s01_download",
    "s02_busco_qc",
    "s03_homologs",
    "s04_alignment",
    "s05_gene_trees",
    "s06_codon_signal",
    "s07_species_tree",
    "s08_reconciliation",
    "s09_loss_verification",
    "s10_trait_evolution",
    "s11_synthesis",
}
HEADINGS = ["## Purpose", "## Inputs", "## Method", "## Decisions", "## Outputs", "## Run"]
STEP_DIRS = sorted(p for p in (ROOT / "scripts").glob("s[0-9][0-9]_*") if p.is_dir())


def test_at_least_one_step_exists():
    assert STEP_DIRS, "no scripts/sNN_* step folders found"


@pytest.mark.parametrize("step", STEP_DIRS, ids=lambda p: p.name)
def test_every_step_folder_has_run_and_readme(step):
    assert step.name in STEP_NAMES, f"{step.name} is not one of the fixed step names"
    assert (step / "run.sh").is_file()
    assert (step / "README.md").is_file()


@pytest.mark.parametrize(
    "readme",
    [p / "README.md" for p in STEP_DIRS] + [ROOT / "scripts" / "_template" / "README.md"],
    ids=lambda p: p.parent.name,
)
def test_step_readme_has_required_headings_in_order(readme):
    found = [line.strip() for line in readme.read_text().splitlines() if re.match(r"^## ", line)]
    assert found == HEADINGS


def test_no_scripts_outside_step_lib_or_template():
    allowed = re.compile(r"^(lib|_template|s\d{2}_[a-z0-9_]+)$")
    strays = [p.name for p in (ROOT / "scripts").iterdir() if not allowed.match(p.name)]
    assert strays == []
