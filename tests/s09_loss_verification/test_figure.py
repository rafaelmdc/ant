"""Fig. S4: its inputs (figure_data.py) and drawing (figure.R)."""

import csv
import re
import subprocess

import pytest

from tests.conftest import ROOT, has_env
from tests.s07_species_tree.test_figure import _box, _overlap
from tests.s09_loss_verification.test_loci9 import load

figure_data = load("figure_data")

# ((A,B)B5,(C,D)B6,O): B6 loses two copies and nothing is left below it.
IDS = {frozenset("A"): "B1", frozenset("B"): "B2", frozenset("C"): "B3", frozenset("D"): "B4",
       frozenset("AB"): "B5", frozenset("CD"): "B6", frozenset("O"): "B7",
       frozenset("ABCD"): "B8"}  # fmt: skip
TREE = "(((A,B),(C,D)),O);"


def verdict(branch, robust, verified, refuted=0, unresolved=0):
    return {"family": "ag5", "branch": branch, "robust": str(robust), "verified": str(verified),
            "refuted_max": str(refuted), "unresolved_max": str(unresolved)}  # fmt: skip


def rows(verdicts, copies):
    found = figure_data.branch_rows(TREE, IDS, verdicts, copies)
    return {r["branch"]: r for r in found}


COPIES = {"A": 2, "B": 1, "O": 1}


def test_each_branch_has_its_supported_and_unresolved_losses():
    r = rows([verdict("B6", 3, 2, unresolved=1), verdict("B2", 1, 1)], COPIES)
    assert (r["B6"]["supported"], r["B6"]["unresolved"], r["B6"]["refuted"]) == (2, 1, 0)
    assert (r["B2"]["supported"], r["B2"]["unresolved"]) == (1, 0)
    assert r["B1"]["supported"] == 0


def test_a_refuted_loss_is_not_shown_as_unresolved():
    r = rows([verdict("B6", 3, 1, refuted=1, unresolved=1)], COPIES)
    assert (r["B6"]["supported"], r["B6"]["unresolved"], r["B6"]["refuted"]) == (1, 1, 1)


def test_losses_that_are_not_robust_are_not_drawn():
    r = rows([verdict("B6", 0, 0, unresolved=2)], COPIES)
    assert (r["B6"]["supported"], r["B6"]["unresolved"]) == (0, 0)


def test_lineages_without_copies_are_marked_below_the_losing_branch():
    r = rows([verdict("B6", 2, 2)], COPIES)
    assert [b for b in sorted(r) if r[b]["absent"] == "yes"] == ["B3", "B4"]
    assert rows([], COPIES)["B6"]["absent"] == "yes"


def test_a_robust_loss_off_the_tree_is_an_error():
    with pytest.raises(SystemExit, match="B99"):
        figure_data.branch_rows(TREE, IDS, [verdict("B99", 1, 1)], COPIES)


def test_the_title_gives_the_familys_result():
    found = figure_data.title("a", "ag5", [verdict("B6", 3, 2), verdict("B2", 1, 1)])
    assert found == "Fig. S4a. Ag5: 3 of 4 losses supported by the genomes"


def test_no_figure_text_names_a_pipeline_step():
    texts = [
        figure_data.title("a", "ag5", [verdict("B6", 3, 2)]),
        figure_data.SUBTITLE,
        (ROOT / "scripts/s09_loss_verification/figure.R").read_text().split("\n", 20)[-1],
    ]
    assert not [t for t in texts if re.search(r"\b[Ss]teps? ?\d", t)]


@pytest.mark.skipif(not has_env("ant-r"), reason="needs the ant-r environment")
def test_a_dot_is_drawn_for_every_loss_and_nothing_overlaps(tmp_path):
    found = figure_data.branch_rows(TREE, IDS, [verdict("B6", 3, 2, unresolved=1),
                                                verdict("B2", 1, 1)], COPIES)  # fmt: skip
    (tmp_path / "t.tre").write_text(figure_data.labelled(TREE, IDS) + "\n")
    figure_data.write_tsv(tmp_path / "b.tsv", found)
    (tmp_path / "tips.tsv").write_text(
        "dataset_id\tspecies\tsubfamily\trole\tcopies\nA\tAus a\tMyrmicinae\tant\t2\n"
        "B\tBus b\tMyrmicinae\tant\t1\nC\tCus c\tFormicinae\tant\t0\n"
        "D\tDus d\tFormicinae\tant\t0\nO\tOus o\tVespinae\toutgroup\t1\n"
    )
    (tmp_path / "panels.tsv").write_text(
        "file\ttitle\tsubtitle\ttree\tbranches\ttips\n"
        f"fig_s4_x_y\tT\tS\t{tmp_path}/t.tre\t{tmp_path}/b.tsv\t{tmp_path}/tips.tsv\n"
    )
    run = subprocess.run(
        ["bash", "-c", 'source scripts/lib/common.sh && in_env ant-r Rscript "$@"', "_",
         "scripts/s09_loss_verification/figure.R", str(tmp_path), str(tmp_path / "panels.tsv")],
        cwd=ROOT, capture_output=True, text=True)  # fmt: skip
    assert run.returncode == 0, run.stderr
    assert (tmp_path / "fig_s4_x_y.png").stat().st_size > 5000
    assert (tmp_path / "fig_s4_losses.pdf").is_file()
    with (tmp_path / "fig_s4_x_y_layout.tsv").open(newline="") as handle:
        layout = list(csv.DictReader(handle, delimiter="\t"))
    dots = [(r["kind"], r["text"]) for r in layout if r["kind"] in ("supported", "unresolved")]
    assert sorted(dots) == [("supported", "B2")] + [("supported", "B6")] * 2 + [
        ("unresolved", "B6")]  # fmt: skip
    for legend in (r for r in layout if r["kind"] == "legend"):
        for r in layout:
            if r["kind"] in ("branch", "supported", "unresolved"):
                assert not _overlap(_box(legend), _box(r)), (legend["text"], r)
