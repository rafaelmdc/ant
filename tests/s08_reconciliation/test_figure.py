"""Fig. S3: its inputs (figure_data.py) and drawing (figure.R)."""

import csv
import importlib.util
import re
import subprocess

import pytest

from tests.conftest import ROOT, has_env
from tests.s07_species_tree.test_figure import _box, _overlap

_spec = importlib.util.spec_from_file_location(
    "s08_figure_data", ROOT / "scripts/s08_reconciliation/figure_data.py"
)
figure_data = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(figure_data)

SP = "(((A,B),C),O);"
BRANCHES = {frozenset(m): f"B{i}" for i, m in enumerate(["A", "B", "C", "O", "AB", "ABC", "ABCO"])}
COPIES = {("ag5", b): (1, 1) for b in BRANCHES.values()}
EVENTS = {
    ("ag5", "B4", "duplications"): (1, 2),
    ("ag5", "B4", "losses"): (0, 1),
    ("ag5", "B0", "losses"): (1, 1),
}


def rows(events=EVENTS, copies=None, tips=None):
    found = figure_data.branch_rows(SP, "ag5", BRANCHES, copies or COPIES, events,
                                    tips or {"A": 1, "B": 1, "C": 1, "O": 1})  # fmt: skip
    return {r["branch"]: r for r in found}


def test_a_branch_has_its_robust_events_and_its_copies():
    r = rows(copies={**COPIES, ("ag5", "B4"): (1, 3)})
    assert (r["B4"]["duplications"], r["B4"]["inferred"], r["B4"]["copies"]) == (1, 0, "1-3")
    assert (r["B0"]["inferred"], r["B0"]["copies"]) == (1, "1")
    assert (r["B1"]["duplications"], r["B1"]["inferred"]) == (0, 0)


def test_lineages_without_copies_are_marked_below_the_losing_branch():
    r = rows({("ag5", "B4", "losses"): (1, 1)}, tips={"C": 1, "O": 1})
    assert [b for b in sorted(r) if r[b]["absent"] == "yes"] == ["B0", "B1"]


def test_a_family_without_rows_is_an_error():
    with pytest.raises(KeyError):
        figure_data.branch_rows(SP, "pla1", BRANCHES, COPIES, EVENTS, {})


def test_a_robust_event_off_the_tree_is_an_error():
    with pytest.raises(SystemExit, match="B9"):
        rows({("ag5", "B9", "losses"): (1, 1)})


def test_the_title_gives_the_counts_and_says_unchecked():
    found = figure_data.title("a", "ag5", {**EVENTS, ("ag5", "B1", "duplications"): (4, 4)})
    assert found == "Fig. S3a. Ag5: 5 duplications and 1 loss inferred, before the genome check"


def test_no_figure_text_names_a_pipeline_step():
    drawn = (ROOT / "scripts/lib/event_tree.R").read_text()
    for text in (figure_data.SUBTITLE, figure_data.title("a", "ag5", EVENTS), drawn):
        assert not re.search(r"\b[Ss]teps? ?\d", text)


@pytest.mark.skipif(not has_env("ant-r"), reason="needs the ant-r environment")
def test_every_event_is_drawn_and_nothing_overlaps(tmp_path):
    figure_data.write_tsv(tmp_path / "b.tsv", list(rows().values()))
    (tmp_path / "t.tre").write_text(figure_data.labelled(SP, BRANCHES) + "\n")
    (tmp_path / "tips.tsv").write_text(
        "dataset_id\tspecies\tsubfamily\trole\tcopies\nA\tAus a\tMyrmicinae\tant\t1\n"
        "B\tBus b\tMyrmicinae\tant\t1\nC\tCus c\tFormicinae\tant\t1\n"
        "O\tOus o\tVespinae\toutgroup\t1\n"
    )
    (tmp_path / "panels.tsv").write_text(
        "file\ttitle\tsubtitle\ttree\tbranches\ttips\n"
        f"fig_s3_x_y\tT\tS\t{tmp_path}/t.tre\t{tmp_path}/b.tsv\t{tmp_path}/tips.tsv\n"
    )
    _draw(tmp_path)
    assert (tmp_path / "fig_s3_x_y.png").stat().st_size > 5000
    assert (tmp_path / "fig_s3_events.pdf").is_file()
    layout = _layout(tmp_path / "fig_s3_x_y_layout.tsv")
    marks = sorted((r["kind"], r["text"]) for r in layout if r["kind"] in KINDS)
    assert marks == [("duplications", "B4"), ("inferred", "B0")]
    _clear(layout)
    _on_their_branch(layout)


KINDS = ("duplications", "inferred")
FIG = ROOT / "docs/reports/s08_reconciliation/figures/fig_s3"


def _draw(folder):
    run = subprocess.run(
        ["bash", "-c", 'source scripts/lib/common.sh && in_env ant-r Rscript "$@"', "_",
         "scripts/s08_reconciliation/figure.R", str(folder), str(folder / "panels.tsv")],
        cwd=ROOT, capture_output=True, text=True)  # fmt: skip
    assert run.returncode == 0, run.stderr


def _layout(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _on_their_branch(layout):
    """Every duplication mark is centred on a horizontal branch, not between two."""
    lines = [float(r["y0"]) for r in layout if r["kind"] == "branch" and r["y0"] == r["y1"]]
    for r in (r for r in layout if r["kind"] == "duplications"):
        middle = (float(r["y0"]) + float(r["y1"])) / 2
        assert min(abs(middle - y) for y in lines) < 0.05, r


def _clear(layout):
    """No legend touches a branch, mark or label; no copy number touches anything else."""
    legends = [r for r in layout if r["kind"] == "legend"]
    labels = [r for r in layout if r["kind"] == "label"]
    marks = [r for r in layout if r["kind"] in KINDS]
    branches = [r for r in layout if r["kind"] == "branch"]
    pairs = [(a, b) for a in legends for b in branches + marks + labels]
    pairs += [(a, b) for i, a in enumerate(labels) for b in labels[i + 1 :] + marks + branches]
    assert legends and labels and not [(a, b) for a, b in pairs if _overlap(_box(a), _box(b))]


@pytest.mark.skipif(not has_env("ant-r"), reason="needs the ant-r environment")
def test_nothing_overlaps_in_the_reported_panels():
    for path in sorted(FIG.glob("fig_s3_*_layout.tsv")):
        _clear(_layout(path))
        _on_their_branch(_layout(path))
    assert len(list(FIG.glob("fig_s3_*_layout.tsv"))) == 4
