"""The tables Fig. 3, Fig. S5 and Fig. S6 are drawn from (s10b figure_data.py)."""

import csv
import importlib.util
import sys

import pytest

from tests.conftest import ROOT

STEP = ROOT / "scripts/s10b_ancestral_states"
_spec = importlib.util.spec_from_file_location("s10b_figure_data", STEP / "figure_data.py")
figure_data = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(figure_data)
sys.path.insert(0, str(ROOT / "scripts/s03_homologs"))
from tree import leaf_names, parse_newick  # noqa: E402

DONE = (ROOT / "results/s10b_ancestral_states/.done").exists()
STING = ["functional", "reduced", "lost"]
CHEM = ["protein", "alkaloid", "formic_acid", "non_venom_defence"]


def tsv(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def test_coded_state():
    row = {"dataset_id": "A", "functional": "0", "reduced": "0.5", "lost": "0.5"}
    assert figure_data.coded_state(row, STING) == "reduced|lost"
    row |= {"functional": "0.3333", "reduced": "0.3333", "lost": "0.3333"}
    assert figure_data.coded_state(row, STING) == "unknown"
    row |= {"functional": "1", "reduced": "0", "lost": "0"}
    assert figure_data.coded_state(row, STING) == "functional"


@pytest.fixture(scope="module")
def drawn(tmp_path_factory):
    if not DONE:
        pytest.skip("needs make s10b")
    out = tmp_path_factory.mktemp("fig")
    assert figure_data.main(["--root", str(ROOT), "--out", str(out)]) == 0
    return out


def test_panels(drawn):
    panels = tsv(drawn / "fig_s6/panels.tsv")
    assert [p["file"] for p in panels] == ["fig_s6_ag5", "fig_s6_pla1"]
    assert [p["title"][:3] for p in panels] == ["a. ", "b. "]
    assert all(p["pies"] and p["states"] for p in panels)


def test_figure_tips_are_coded_not_sampled(drawn):
    states = {r["dataset_id"]: r["state"] for r in tsv(drawn / "fig_s6/sting_states.tsv")}
    assert states["NCBI-0010"] == "reduced|lost"
    assert len(states) == 56
    chem = {r["dataset_id"]: r["state"] for r in tsv(drawn / "fig_s5/fig_s5_states.tsv")}
    assert len(chem) == 56 and list(chem.values()).count("unknown") == 31


def test_pies_are_ant_nodes_of_the_tree(drawn):
    newick = (drawn / "fig_s6/ag5_concat.tre").read_text()
    labels = set()

    def walk(n):
        if n.children:
            labels.add(n.label or n.name)
            for c in n.children:
                walk(c)

    walk(parse_newick(newick))
    pies = tsv(drawn / "fig_s6/sting_pies.tsv")
    assert len(pies) == 55
    assert {p["branch"] for p in pies} <= labels
    for p in pies:
        assert abs(sum(float(p[s]) for s in STING) - 1) < 1e-6


def test_duplications_match_step8(drawn):
    robust = {
        r["branch"]: int(r["robust"])
        for r in tsv(ROOT / "results/s08_reconciliation/robust.tsv")
        if r["family"] == "ag5" and r["event"] == "duplications" and int(r["robust"])
    }
    rows = tsv(drawn / "fig_s6/ag5_concat_branches.tsv")
    drawn_dups = {r["branch"]: int(r["duplications"]) for r in rows if int(r["duplications"])}
    assert drawn_dups == robust


def test_copies_match_step8(drawn):
    branches = {r["branch"]: r for r in tsv(ROOT / "results/s08_reconciliation/branches.tsv")}
    lowest = {
        branches[r["branch"]]["members"]: int(r["lowest"])
        for r in tsv(ROOT / "results/s08_reconciliation/copy_numbers.tsv")
        if r["family"] == "pla1" and branches[r["branch"]]["n_taxa"] == "1"
    }
    tips = {r["dataset_id"]: int(r["copies"]) for r in tsv(drawn / "fig_s6/pla1_concat_tips.tsv")}
    assert {k: tips[k] for k in lowest} == lowest


def test_chemistry_tree_is_the_ant_tree(drawn):
    tree = parse_newick((drawn / "fig_s5/fig_s5.tre").read_text())
    assert len(leaf_names(tree)) == 56
    pies = tsv(drawn / "fig_s5/fig_s5_pies.tsv")
    assert len(pies) == 55


@pytest.mark.parametrize("name, run, states, title", [
    ("fig_3", "sting_main", STING, "The sting: ancestral states"),
    ("fig_s5", "chem_main", CHEM, "Venom chemistry: ancestral states"),
])  # fmt: skip
def test_species_tree_figures_are_gene_agnostic(drawn, name, run, states, title):
    folder = drawn / name
    tree = parse_newick((folder / f"{name}.tre").read_text())
    assert len(leaf_names(tree)) == 56
    pies = tsv(folder / f"{name}_pies.tsv")
    assert len(pies) == 55
    assert all(abs(sum(float(p[s]) for s in states) - 1) < 1e-6 for p in pies)
    [panel] = tsv(folder / f"{name}_panel.tsv")
    assert panel["title"].startswith(title) and "branches" not in panel
    assert len(tsv(folder / f"{name}_states.tsv")) == 56
    coded = {r["dataset_id"]: r["state"] for r in tsv(drawn / "fig_3/fig_3_states.tsv")}
    assert coded["NCBI-0010"] == "reduced|lost"


def test_chemistry_with_gene_events(drawn):
    panels = tsv(drawn / "fig_s7/panels.tsv")
    assert [p["file"] for p in panels] == ["fig_s7_ag5", "fig_s7_pla1"]
    assert [p["title"][:3] for p in panels] == ["a. ", "b. "]
    assert all(p["state_title"].startswith("Venom chemistry") for p in panels)
    pies = tsv(drawn / "fig_s7/chem_pies.tsv")
    assert len(pies) == 55
    assert all(abs(sum(float(p[s]) for s in CHEM) - 1) < 1e-6 for p in pies)
    s6 = {p["branch"] for p in tsv(drawn / "fig_s6/sting_pies.tsv")}
    assert {p["branch"] for p in pies} == s6
    coded = {r["dataset_id"]: r["state"] for r in tsv(drawn / "fig_s7/chem_states.tsv")}
    assert list(coded.values()).count("unknown") == 31
    same = tsv(drawn / "fig_s6/ag5_concat_branches.tsv")
    assert tsv(drawn / "fig_s7/ag5_concat_branches.tsv") == same
