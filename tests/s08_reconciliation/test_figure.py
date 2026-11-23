"""Fig. S3: its inputs (figure_data.py) and drawing (figure.R)."""

import csv
import importlib.util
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


def test_a_branch_shows_copies_and_robust_over_highest_events():
    copies = {**COPIES, ("ag5", "B4"): (1, 3)}
    assert figure_data.text("ag5", "B4", copies, EVENTS) == "1-3_+1/2_-0/1"
    assert figure_data.text("ag5", "B0", copies, EVENTS) == "1_-1/1"
    assert figure_data.text("ag5", "B1", copies, EVENTS) == "1"


def test_the_tree_carries_the_text_at_internal_nodes_only():
    tree = figure_data.labelled(SP, "ag5", BRANCHES, COPIES, EVENTS)
    assert tree == "(((A,B)1_+1/2_-0/1,C)1,O)1;"


def test_a_family_without_rows_is_an_error():
    with pytest.raises(KeyError):
        figure_data.text("pla1", "B4", COPIES, EVENTS)


@pytest.mark.skipif(not has_env("ant-r"), reason="needs the ant-r environment")
def test_panels_are_drawn_unverified_and_without_overlaps(tmp_path):
    tree = figure_data.labelled(SP, "ag5", BRANCHES, COPIES, EVENTS)
    (tmp_path / "t.tre").write_text(tree + "\n")
    (tmp_path / "tips.tsv").write_text(
        "dataset_id\tspecies\tsubfamily\trole\tevents\nA\tAus a\tMyrmicinae\tant\t1 -1/1\n"
        "B\tBus b\tMyrmicinae\tant\t1\nC\tCus c\tFormicinae\tant\t1\n"
        "O\tOus o\tVespinae\toutgroup\t1\n"
    )
    panels = tmp_path / "panels.tsv"
    subtitle = figure_data.SUBTITLE.format(tree="concatenated")
    panels.write_text("file\ttitle\tsubtitle\ttree\ttips\n"
                      f"p\tT\t{subtitle}\t{tmp_path}/t.tre\t{tmp_path}/tips.tsv\n")  # fmt: skip
    assert "unverified" in subtitle
    run = subprocess.run(
        ["bash", "-c", 'source scripts/lib/common.sh && in_env ant-r Rscript "$@"', "_",
         "scripts/s08_reconciliation/figure.R", str(tmp_path), str(panels)],
        cwd=ROOT, capture_output=True, text=True)  # fmt: skip
    assert run.returncode == 0, run.stderr
    assert (tmp_path / "p.png").stat().st_size > 5000
    assert (tmp_path / "fig_s3_events.pdf").is_file()
    with (tmp_path / "p_layout.tsv").open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    labels = [r for r in rows if r["kind"] == "label"]
    assert {r["text"] for r in labels} == {"1 +1/2 -0/1", "1"}
    for i, a in enumerate(labels):
        for b in labels[i + 1 :] + [r for r in rows if r["kind"] != "label"]:
            assert not _overlap(_box(a), _box(b)), (a, b)


FIG = ROOT / "docs/reports/s08_reconciliation/figures/fig_s3"


@pytest.mark.skipif(not has_env("ant-r"), reason="needs the ant-r environment")
def test_legends_touch_no_branch_in_the_reported_panels(tmp_path):
    panels = ["file\ttitle\tsubtitle\ttree\ttips"]
    for name in ("ag5_concat", "pla1_astral"):
        panels.append(f"{name}\tT\tS\t{FIG}/{name}.tre\t{FIG}/{name}_tips.tsv")
    (tmp_path / "panels.tsv").write_text("\n".join(panels) + "\n")
    subprocess.run(
        ["bash", "-c", 'source scripts/lib/common.sh && in_env ant-r Rscript "$@"', "_",
         "scripts/s08_reconciliation/figure.R", str(tmp_path), str(tmp_path / "panels.tsv")],
        cwd=ROOT, check=True, capture_output=True)  # fmt: skip
    for name in ("ag5_concat", "pla1_astral"):
        with (tmp_path / f"{name}_layout.tsv").open(newline="") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        clear = [r for r in rows if r["kind"] in ("branch", "label")]
        for legend in (r for r in rows if r["kind"] == "legend"):
            for r in clear:
                assert not _overlap(_box(legend), _box(r)), (name, legend["text"], r)
