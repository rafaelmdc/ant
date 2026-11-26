"""Tests for the Ag5/PLA1 comparison and the conclusions of s11_synthesis (synthesis.py)."""

import importlib.util

import pytest

from tests.conftest import ROOT

STEP = ROOT / "scripts/s11_synthesis"
_spec = importlib.util.spec_from_file_location("synthesis", STEP / "synthesis.py")
synthesis = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(synthesis)

DONE = all(
    (ROOT / f"results/{s}/.done").exists()
    for s in ("s08_reconciliation", "s09_loss_verification", "s10b_ancestral_states")
)


def verdict(family, branch, robust, verified, refuted=0, label="x"):
    return {"family": family, "branch": branch, "label": label, "robust": str(robust),
            "verified": str(verified), "refuted_max": str(refuted)}  # fmt: skip


def dup(family, branch, n):
    return {"family": family, "event": "duplications", "branch": branch, "robust": str(n)}


def test_totals():
    verdicts = [verdict("ag5", "B1", 3, 2, refuted=5), verdict("ag5", "B2", 1, 1)]
    robust = [dup("ag5", "B1", 4), dup("ag5", "B3", 2), {**dup("ag5", "B1", 9), "event": "losses"}]
    [row] = synthesis.totals(robust, verdicts)
    assert row == {"family": "ag5", "duplications": 6, "losses": 4, "verified": 3,
                   "refuted": 1, "unresolved": 0}  # fmt: skip


def test_shared_losses_needs_both_verified():
    verdicts = [
        verdict("ag5", "B1", 1, 1, label="a"), verdict("pla1", "B1", 1, 1, label="a"),
        verdict("ag5", "B2", 1, 1), verdict("pla1", "B2", 1, 0),
    ]  # fmt: skip
    assert synthesis.shared_losses(verdicts) == [
        {"branch": "B1", "label": "a", "ag5_verified": 1, "pla1_verified": 1}
    ]


NODES = [
    {"key": "A,B,C,D", "top_state": "functional", "tier": "called"},
    {"key": "A,B,C", "top_state": "functional", "tier": "called"},
    {"key": "A,B", "top_state": "lost", "tier": "unresolved"},
]


def test_change_branches_parent_is_smallest_superset():
    tips = {"A": "lost", "B": "lost", "C": "reduced", "D": "functional"}
    changes = synthesis.change_branches(NODES, tips)
    assert changes == [
        {"members": "A,B", "from": "functional", "to": "lost", "tier": "unresolved"},
        {"members": "C", "from": "functional", "to": "reduced", "tier": "coded"},
    ]


def test_uncertain_tip_not_a_change():
    tips = {"A": "lost", "B": None, "C": None, "D": "functional"}
    assert synthesis.change_branches(NODES, tips) == [
        {"members": "A,B", "from": "functional", "to": "lost", "tier": "unresolved"}
    ]


def test_trait_branches_zero_when_absent():
    branches = [{"branch": "B9", "label": "AB", "members": "A,B"}]
    changes = {"sting": [{"members": "A,B", "from": "functional", "to": "lost", "tier": "called"}]}
    [row] = synthesis.trait_branches(changes, [], [], branches)
    assert row == {"character": "sting", "branch": "B9", "label": "AB", "from": "functional",
                   "to": "lost", "tier": "called", "ag5_duplications": 0, "ag5_verified_losses": 0,
                   "pla1_duplications": 0, "pla1_verified_losses": 0}  # fmt: skip


def test_formicine_copies():
    branches = [{"branch": "B1", "members": "F1", "n_taxa": "1"},
                {"branch": "B2", "members": "M1", "n_taxa": "1"}]  # fmt: skip
    copies = [{"family": "ag5", "branch": "B1", "lowest": "0"},
              {"family": "pla1", "branch": "B1", "lowest": "2"},
              {"family": "ag5", "branch": "B2", "lowest": "3"}]  # fmt: skip
    taxa = [{"dataset_id": "F1", "species": "Formica", "subfamily": "Formicinae"},
            {"dataset_id": "M1", "species": "Myrmica", "subfamily": "Myrmicinae"}]  # fmt: skip
    assert synthesis.formicine_copies(copies, branches, taxa) == [
        {"dataset_id": "F1", "species": "Formica", "ag5": 0, "pla1": 2}
    ]


def test_conclusion_rules():
    assert synthesis.verdict_of(True) == ("yes", "")
    assert synthesis.verdict_of(False, "the evidence level") == ("depends", "the evidence level")


@pytest.fixture(scope="module")
def real(tmp_path_factory):
    if not DONE:
        pytest.skip("needs make s08 s09 s10b")
    out = tmp_path_factory.mktemp("s11")
    assert synthesis.main(["--root", str(ROOT), "--out", str(out)]) == 0
    return out


def read(path):
    import csv

    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def test_cli_on_real_results(real):
    c = {r["id"]: r for r in read(real / "conclusions.tsv")}
    assert [c[i]["holds"] for i in ("C1", "C2", "C3", "C4", "C6")] == ["yes"] * 5
    assert c["C5"]["holds"] == "depends" and "evidence level" in c["C5"]["depends_on"]
    assert c["C7"]["holds"] == "depends"
    shared = [r["branch"] for r in read(real / "shared_losses.tsv")]
    assert shared == ["B008", "B026", "B049", "B058", "B097"]
    trait = {(r["character"], r["branch"]): r for r in read(real / "trait_branches.tsv")}
    assert trait[("sting", "B113")]["ag5_verified_losses"] == "2"
    assert trait[("chemistry", "B113")]["to"] == "formic_acid"
    assert trait[("chemistry", "B093")]["tier"] == "unresolved"
    form = read(real / "formicine_copies.tsv")
    assert len(form) == 11 and {r["ag5"] for r in form} == {"0"}
