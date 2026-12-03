"""The hub (docs/README.md) maps the paper's twelve Methods steps to the reports, code and runs."""

import re
import shutil
import subprocess

import pytest

from tests.conftest import ROOT

HUB = ROOT / "docs/README.md"
PAPER_PDF = ROOT / "paper/build/main.pdf"
STEPS = [
    "1 Sample", "2 Annotation quality", "3 Homologue search", "4 Family delimitation",
    "5 Species trees", "6 Gene trees", "7 Protein or nucleotides", "8 Reconciliation",
    "9 Genome checks", "10 Sting and venom", "11 Ancestral states", "12 Synthesis",
]  # fmt: skip
MOVED = ("docs/superpowers/", "docs/gaga_inventory.md")


def _step_rows():
    rows = []
    for line in HUB.read_text().splitlines():
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        if line.startswith("|") and cells and re.fullmatch(r"\*\*\d+ [^*]+\*\*", cells[0]):
            rows.append(cells)
    return rows


def test_hub_lists_the_twelve_paper_steps_in_order():
    rows = _step_rows()
    assert [r[0].strip("*") for r in rows] == STEPS
    for row in rows:
        text = " ".join(row)
        reports = re.findall(r"\]\((reports/s[0-9a-z_]+/README\.md)\)", text)
        code = re.findall(r"\]\(\.\./(scripts/s[0-9a-z_]+)/?\)", text)
        assert reports and code, row[0]
        assert all((ROOT / "docs" / r).is_file() for r in reports), row[0]
        assert all((ROOT / c).is_dir() for c in code), row[0]


@pytest.mark.skipif(not PAPER_PDF.exists() or not shutil.which("pdftotext"),
                    reason="needs the submitted PDF and pdftotext")  # fmt: skip
def test_hub_figure_and_table_numbers_exist_in_the_submitted_pdf():
    pdf = subprocess.run(["pdftotext", str(PAPER_PDF), "-"], capture_output=True, text=True).stdout
    captions = set(re.findall(r"^(?:Figure|Table) (S?\d+[ab]?|A\d+)\b", pdf, flags=re.M))
    named = set()
    num = r"(?:S?\d+[ab]?|A\d+)"
    for _kind, nums in re.findall(rf"\b(Figs?\.|Tables?) ({num}(?:[–,] ?{num})*)", HUB.read_text()):
        for part in re.split(r", ?", nums):
            lo, _, hi = part.partition("–")
            if hi and lo[0] == "A":
                named.update(f"A{i}" for i in range(int(lo[1:]), int(hi[1:]) + 1))
            elif hi and lo[0] == "S":
                named.update(f"S{i}" for i in range(int(lo[1:]), int(hi[1:]) + 1))
            else:
                named.add(lo)
    assert named, "the hub names no figure or table"
    # A range such as "S1–S13" names S11, which the report splits into S11a and S11b.
    missing = {n for n in named - captions if not any(c.startswith(n) for c in captions)}
    assert sorted(missing) == []


def test_no_bare_path_to_moved_docs():
    tracked = subprocess.run(["git", "ls-files", "*.md"], cwd=ROOT, capture_output=True,
                             text=True).stdout.split()  # fmt: skip
    hits = [p for p in tracked
            if not p.startswith(("docs/development/", "data/sources/"))
            and any(m in (ROOT / p).read_text() for m in MOVED)]  # fmt: skip
    assert hits == []
