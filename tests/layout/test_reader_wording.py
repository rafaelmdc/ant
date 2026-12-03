"""Reader-facing documents use the report's step names and figure numbers, without leftovers of the
pipeline's numbering or of the scripted rewording."""

import re
import subprocess

from tests.conftest import ROOT

HUB = ROOT / "docs/README.md"


def _tracked(*patterns):
    out = subprocess.run(["git", "ls-files", *patterns], cwd=ROOT, capture_output=True, text=True)
    return [ROOT / p for p in out.stdout.split()]


READER = [
    p
    for p in _tracked(
        "docs/*.md",
        "docs/**/*.md",
        "scripts/*/README.md",
        "config/README.md",
        "data/README.md",
    )  # fmt: skip
    if "docs/development/" not in str(p)
    # Historical records keep the proposal's numbering; the decision record's opening decodes it.
    and p.name not in ("changelog.md", "decision-record.md")
]

# Leftovers of replacing "Step N" by a step name, and figure labels that read as report numbers.
ARTEFACTS = [
    r"\((?:The|Reconciliation) [a-z]",  # capitalised step name inside parentheses
    r"check genome",
    r"check BUSCO",
    r"genome check's genome check",
    r"\bThe gene trees compares\b",
    r"\bThe species trees now declares\b",
    r"proposal the ",
    r"Figs\. A\d+–A\d+ \(pipeline Figs?\. S\d\) and S\d",
    r"Figs\. A\d+–A\d+ and S\d",
    r"\((?:Ag5|PLA1)?\s*\(?S\d[ab]\)",
    r"\(S\d[ab]\)",
    r"not in the report",
    r"\(redrawn as Fig\. \d+\) \(`make",
    r"Supplementary Figs?\. A\d",
    r"Figs\. A3–A4\]\(figures/fig_1/fig_1_concat",
    r"Figs\. A3–A4 and Fig\. A4",
    r"part [12] of (?:proposal )?the trait coding",
]


def test_no_rewording_artefacts():
    hits = []
    for path in READER:
        for n, line in enumerate(path.read_text().splitlines(), 1):
            for pat in ARTEFACTS:
                if re.search(pat, line):
                    hits.append(f"{path.relative_to(ROOT)}:{n}: {pat}")
    assert hits == []


def test_no_bare_pipeline_numbers_in_reader_docs():
    """'Step 7' or 'Fig. 1' in a reader-facing doc would be read as the report's step or figure."""
    # The report has no S-series figures, so "Fig. S1" is always a pipeline label. The glossary line
    # that decodes the old numbering, and the s11 table that mirrors its data file, are exempt.
    label = re.compile(r"(?<![Pp]ipeline )(?<![Pp]ipeline Figs\. )\b(?:Steps? \d+b?|Figs?\. S\d)")
    hits = []
    for path in READER:
        text = re.sub(r"`[^`]*`|\]\([^)]*\)", "", path.read_text())
        for n, line in enumerate(text.splitlines(), 1):
            exempt = "proposal's numbering" in line or (
                path.parent.name == "s11_synthesis" and re.match(r"\| C\d", line)
            )
            if label.search(line) and not exempt:
                hits.append(f"{path.relative_to(ROOT)}:{n}: {line.strip()[:80]}")
    assert hits == []


def test_glossary_decodes_the_older_numbering():
    hub = HUB.read_text()
    assert "Step 10b" in hub and "pipeline Table 2" in hub
    pdr = (ROOT / "docs/decision-record.md").read_text().split("\n## ", 1)[0]
    assert "(README.md#glossary)" in pdr


def test_each_report_names_the_same_report_items_as_its_hub_row():
    hub = HUB.read_text()
    for report in sorted((ROOT / "docs/reports").glob("s*/README.md")):
        line = next(ln for ln in report.read_text().splitlines() if ln.startswith("Pipeline step"))
        items = re.search(r"In the report: (.*?) ·", line).group(1)
        nums = set(re.findall(r"\b(?:S?\d+[ab]?|A\d+)\b", items))
        rows = [r for r in hub.splitlines() if f"(reports/{report.parent.name}/README.md)" in r]
        assert rows, report.parent.name
        in_hub = set().union(
            *(re.findall(r"\b(?:S?\d+[ab]?|A\d+)\b", r.split("|")[3]) for r in rows)
        )
        assert nums <= in_hub | _ranges(in_hub, rows), (report.parent.name, sorted(nums - in_hub))


def _ranges(found, rows):
    out = set()
    for r in rows:
        for lo, hi in re.findall(r"A(\d+)–A(\d+)", r.split("|")[3]):
            out |= {f"A{i}" for i in range(int(lo), int(hi) + 1)}
    return out
