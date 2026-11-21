"""Tests for scripts/s03_homologs/figure_tips.py (tip classes for Fig. S1)."""

import importlib.util
import sys

from tests.conftest import ROOT
from tests.s03_homologs import fixture as fx

sys.path.insert(0, str(ROOT / "scripts/s03_homologs"))
spec = importlib.util.spec_from_file_location(
    "figure_tips", ROOT / "scripts/s03_homologs/figure_tips.py"
)
figure_tips = importlib.util.module_from_spec(spec)
spec.loader.exec_module(figure_tips)


def test_tips_are_classed_by_the_anchored_family(tmp_path):
    ctx = figure_tips.context.load(fx.repo(tmp_path))
    rows = {r["tip"]: r for r in figure_tips.tips(ctx, fx.TREE, "ag5")}
    assert rows["ANCHOR__P1"]["class"] == "in_anchor" and rows["ANCHOR__P1"]["label"] == "P1 (P1)"
    assert rows["ANCHOR__H2"]["class"] == "out_anchor"
    assert rows["GAGA-0001__gaga__g5_i1"]["class"] == "other"  # outside the clade
    members = [t for t, r in rows.items() if r["class"] == "member"]
    assert sorted(members) == sorted(fx.FAMILY_LEAVES)


def test_anchor_labels_say_what_each_reference_is():
    assert figure_tips.anchor_label("P35778") == "Sol i 3, fire ant venom (P35778)"
    assert figure_tips.anchor_label("Q9H4G4") == "GAPR-1, human, not venom (Q9H4G4)"
    assert figure_tips.anchor_label("X1") == "X1 (X1)"  # unknown accessions keep the bare form


def test_tips_carry_their_species_subfamily_and_dataset_role(tmp_path):
    ctx = figure_tips.context.load(fx.repo(tmp_path))
    roles = {"GAGA-0001__gaga__g1_i1": "ant", "GAGA-0001__refseq__XP_1.1": "refseq_comparison"}
    rows = {
        r["tip"]: r
        for r in figure_tips.tips(
            ctx, fx.TREE, "ag5", subfamilies={"GAGA-0001": "Myrmicinae"}, roles=roles
        )
    }
    assert rows["GAGA-0001__gaga__g1_i1"]["subfamily"] == "Myrmicinae"
    assert rows["GAGA-0001__gaga__g1_i1"]["role"] == "ant"
    assert rows["GAGA-0001__refseq__XP_1.1"]["role"] == "refseq_comparison"
    assert (rows["ANCHOR__P1"]["subfamily"], rows["ANCHOR__P1"]["role"]) == ("", "anchor")


def test_dataset_roles_come_from_the_decision_log(tmp_path):
    log = tmp_path / "candidates.tsv"
    log.write_text(
        "dataset_id\tsource\trole\tprotein\nGAGA-0001\trefseq\trefseq_comparison\tXP_1.1\n"
    )
    assert figure_tips.dataset_roles(log) == {"GAGA-0001__refseq__XP_1.1": "refseq_comparison"}
