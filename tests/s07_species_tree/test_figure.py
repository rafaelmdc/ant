"""Tests for Fig. 1 of s07_species_tree: its inputs (figure_labels.py) and drawing (figure.R)."""

import csv
import importlib.util
import re
import subprocess
from pathlib import Path

import pytest

from tests.conftest import ROOT

_spec = importlib.util.spec_from_file_location(
    "figure_labels", ROOT / "scripts/s07_species_tree/figure_labels.py"
)
figure_labels = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(figure_labels)

ROOTED = "((A:1,B:1)99:1,((C:1,D:1)95:1,O:1):1);"


def test_internal_nodes_carry_support_gcf_and_scf():
    cf = {frozenset({"A", "B"}): {"support": "99", "gCF": "61.5", "sCF": "40.24"}}
    out = figure_labels.label(ROOTED, cf)
    assert "(A:1,B:1)99/62/40:" in out
    assert "(C:1,D:1):" in out  # no concordance row: no label


def test_tips_have_species_subfamily_and_sting():
    taxa = [
        {"dataset_id": "A", "species": "Aa", "subfamily": "Myrmicinae", "role": "ant"},
        {"dataset_id": "O", "species": "Oo", "subfamily": "Vespinae", "role": "outgroup"},
    ]
    traits = [{"dataset_id": "A", "sting": "reduced|lost"}]
    rows = figure_labels.tips(taxa, traits)
    assert rows == [
        {"dataset_id": "A", "species": "Aa", "subfamily": "Myrmicinae", "role": "ant",
         "sting": "reduced|lost"},
        {"dataset_id": "O", "species": "Oo", "subfamily": "Vespinae", "role": "outgroup",
         "sting": "outgroup"},
    ]  # fmt: skip


def test_cladogram_drops_branch_lengths():
    # ASTRAL's lengths are coalescent units with none on the terminals, and the concordance run
    # does not re-estimate them: its panel is drawn as a cladogram.
    cf = {frozenset({"A", "B"}): {"support": "1", "gCF": "61.5", "sCF": "40.24"}}
    out = figure_labels.label(ROOTED, cf, lengths=False)
    assert ":" not in out
    assert "(A,B)1/62/40" in out


FIG = ROOT / "docs/reports/s07_species_tree/figures/fig_1"


def _ant_r() -> bool:
    found = subprocess.run(["bash", "-c", "source scripts/lib/common.sh && env_prefix ant-r"],
                           cwd=ROOT, capture_output=True)  # fmt: skip
    return found.returncode == 0


def _draw(tmp_path: Path) -> dict[str, list[dict]]:
    """Draw both Fig. 1 panels from the committed trees; each panel's layout rows by kind."""
    panels = tmp_path / "panels.tsv"
    panels.write_text(
        "file\ttitle\tsubtitle\ttree\ttips\n"
        + "".join(
            f"fig_1_{n}\tT\tS\t{FIG / f'{n}.tre'}\t{FIG / 'tips.tsv'}\n"
            for n in ("concat", "astral")
        )
    )
    run = subprocess.run(
        ["bash", "-c", 'source scripts/lib/common.sh && in_env ant-r Rscript "$@"', "_",
         "scripts/s07_species_tree/figure.R", str(tmp_path), str(panels)],
        cwd=ROOT, capture_output=True, text=True)  # fmt: skip
    assert run.returncode == 0, run.stderr
    layouts = {}
    for n in ("concat", "astral"):
        with (tmp_path / f"fig_1_{n}_layout.tsv").open(newline="") as handle:
            layouts[n] = list(csv.DictReader(handle, delimiter="\t"))
    return layouts


def _box(r: dict) -> tuple[float, float, float, float]:
    return tuple(float(r[k]) for k in ("x0", "y0", "x1", "y1"))


def _overlap(a, b) -> bool:
    """Whether two boxes (x0, y0, x1, y1) share interior; a segment is a box of zero width."""
    return a[0] < b[2] and b[0] < a[2] and a[1] < b[3] and b[1] < a[3] or (
        (a[0] == a[2] and b[0] < a[0] < b[2] and a[1] < b[3] and b[1] < a[3])
        or (a[1] == a[3] and b[1] < a[1] < b[3] and a[0] < b[2] and b[0] < a[2]))  # fmt: skip


@pytest.mark.skipif(not _ant_r(), reason="needs the ant-r environment")
def test_labels_and_legends_touch_no_branch_and_labels_no_label(tmp_path):
    for name, rows in _draw(tmp_path).items():
        labels = [r for r in rows if r["kind"] == "label"]
        n_labelled = len(
            re.findall(r"\)[0-9.]+/[0-9.]+/[0-9.]+", (FIG / f"{name}.tre").read_text())
        )
        assert len(labels) == n_labelled, name  # every node label drawn
        others = [r for r in rows if r["kind"] in ("branch", "legend")]
        for i, lab in enumerate(labels):
            hits = [o["kind"] for o in others + labels[i + 1 :] if _overlap(_box(o), _box(lab))]
            assert not hits, (name, lab["text"], hits)
        branches = [r for r in rows if r["kind"] == "branch"]
        for legend in (r for r in rows if r["kind"] == "legend"):
            assert not any(_overlap(_box(b), _box(legend)) for b in branches), (name, legend)


@pytest.mark.skipif(not _ant_r(), reason="needs the ant-r environment")
def test_sting_legend_names_its_source_not_a_pipeline_step(tmp_path):
    for name, rows in _draw(tmp_path).items():
        legends = " ".join(r["text"] for r in rows if r["kind"] == "legend")
        assert "Step" not in legends, name
        assert "literature" in legends and "ancestral-state reconstruction" in legends, name
