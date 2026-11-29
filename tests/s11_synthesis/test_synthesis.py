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
    {"key": "A,B,C,D", "top_state": "functional", "tier": "strongly supported"},
    {"key": "A,B,C", "top_state": "functional", "tier": "strongly supported"},
    {"key": "A,B", "top_state": "lost", "tier": "equivocal"},
]


def test_change_branches_parent_is_smallest_superset():
    tips = {"A": "lost", "B": "lost", "C": "reduced", "D": "functional"}
    changes = synthesis.change_branches(NODES, tips)
    assert changes == [
        {"members": "A,B", "from": "functional", "to": "lost", "tier": "equivocal"},
        {"members": "C", "from": "functional", "to": "reduced", "tier": "strongly supported"},
    ]


def test_uncertain_tip_not_a_change():
    tips = {"A": "lost", "B": None, "C": None, "D": "functional"}
    assert synthesis.change_branches(NODES, tips) == [
        {"members": "A,B", "from": "functional", "to": "lost", "tier": "equivocal"}
    ]


def test_change_tier_is_the_weaker_end():
    nodes = [{"key": "A,B,C", "top_state": "functional", "tier": "most likely"},
             {"key": "A,B", "top_state": "lost", "tier": "strongly supported"}]  # fmt: skip
    [row] = synthesis.change_branches(nodes, {"A": None, "B": None, "C": None})
    assert row["tier"] == "most likely"


def test_branch_baseline():
    nodes = [{"key": "A,B,C"}, {"key": "A,B"}]
    branches = [{"branch": "B1", "members": "A,B"}, {"branch": "B2", "members": "C"},
                {"branch": "B3", "members": "A"}, {"branch": "B4", "members": "B"},
                {"branch": "B9", "members": "A,B,C"}]  # fmt: skip
    verdicts = [verdict("ag5", "B1", 1, 1), verdict("ag5", "B3", 1, 1), verdict("ag5", "B9", 1, 1),
                verdict("ag5", "B2", 1, 0)]  # fmt: skip
    rows = synthesis.branch_baseline(nodes, ["A", "B", "C"], verdicts, branches)
    ag5 = {r["branches"]: r for r in rows if r["family"] == "ag5"}
    assert (ag5["inner"]["total"], ag5["inner"]["with_verified_loss"]) == (1, 1)
    assert (ag5["tip"]["total"], ag5["tip"]["with_verified_loss"]) == (3, 1)


def test_undetermined_formicines():
    losses = [{"family": "ag5", "branch": "B113", "statuses": "X=deleted,Y=unresolved"},
              {"family": "ag5", "branch": "B113", "statuses": "X=unresolved,Y=deleted"},
              {"family": "pla1", "branch": "B113", "statuses": "Z=unresolved"}]  # fmt: skip
    names = {"X": "Xus", "Y": "Yus", "Z": "Zus"}
    assert synthesis.undetermined(losses, "ag5", "B113", names) == ["Xus", "Yus"]


def test_formicine_copies_missing_row_raises():
    branches = [{"branch": "B1", "members": "F1", "n_taxa": "1"}]
    taxa = [{"dataset_id": "F1", "species": "Formica", "subfamily": "Formicinae"}]
    with pytest.raises(KeyError):
        synthesis.formicine_copies(
            [{"family": "ag5", "branch": "B1", "lowest": "0"}], branches, taxa
        )


def test_trait_branches_zero_when_absent():
    branches = [{"branch": "B9", "label": "AB", "members": "A,B"}]
    changes = {
        "sting": [
            {"members": "A,B", "from": "functional", "to": "lost", "tier": "strongly supported"}
        ]
    }
    [row] = synthesis.trait_branches(changes, [], [], branches)
    assert row == {"character": "sting", "branch": "B9", "label": "AB", "from": "functional",
                   "to": "lost", "tier": "strongly supported", "ag5_duplications": 0,
                   "ag5_robust_losses": 0, "ag5_verified_losses": 0, "pla1_duplications": 0,
                   "pla1_robust_losses": 0, "pla1_verified_losses": 0}  # fmt: skip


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


def inputs():
    """A small, consistent set of tables for conclusions()."""
    v = [
        verdict("ag5", "B113", 3, 2) | {"max": "4", "depends_on": "root"},
        verdict("ag5", "S1", 2, 2, label="Attus a"),
        verdict("pla1", "S1", 1, 1, label="Attus a"),
        verdict("ag5", "S2", 1, 1, label="Other b"),
        verdict("pla1", "S2", 1, 1, label="Other b"),
    ]
    agreement = [
        {"check": "sting_root", "kind": "count", "item": "losses", "main": "1 (1–2)",
         "in_check": "1 (1–2)", "agrees": "yes"},
        {"check": "sting_species", "kind": "count", "item": "losses", "main": "1 (1–2)",
         "in_check": "2 (1–3)", "agrees": "yes"},
        {"check": "sting_species", "kind": "count", "item": "reductions", "main": "4 (3–5)",
         "in_check": "2 (1–3)", "agrees": "no"},
        {"check": "sting_species", "kind": "node", "item": "F1,F2", "agrees": "yes"},
        {"check": "sting_species", "kind": "node", "item": "AT1,AT2", "agrees": "no"},
    ]  # fmt: skip
    return {
        "totals": [
            {"family": "ag5", "duplications": 48, "losses": 31, "verified": 25, "refuted": 0},
            {"family": "pla1", "duplications": 24, "losses": 19, "verified": 10, "refuted": 0},
        ],
        "verdicts": v,
        "formicine_copies": [{"ag5": 0, "pla1": 1}, {"ag5": 0, "pla1": 3}],
        "undetermined": ["Nylanderia fulva"],
        "agreement": agreement,
        "trait_branches": [{"character": "sting", "branch": "B113", "to": "lost"},
                           {"character": "chemistry", "branch": "B113", "to": "formic_acid"}],
        "shared_losses": synthesis.shared_losses(v),
        "members": {"S1": "AT1", "S2": "O1", "B113": "F1,F2"},
        "attine_members": {"AT1", "AT2"},
        "b113_key": "F1,F2",
        "rerun": [{"family": "ag5", "item": "robust losses", "main": "31", "rerun": "38"},
                  {"family": "pla1", "item": "robust losses", "main": "19", "rerun": "21"}],
    }  # fmt: skip


def test_conclusions_from_small_tables():
    c = {r["id"]: r for r in synthesis.conclusions(inputs())}
    assert list(c) == ["C1", "C2", "C3", "C4", "C5", "C6", "C7a", "C7b"]
    assert c["C2"]["holds"] == "yes" and "annotated" in c["C2"]["statement"]
    assert "Nylanderia fulva" in c["C2"]["evidence"]
    assert c["C4"]["holds"] == "depends" and "supported by the genomes" in c["C4"]["statement"]
    assert "10 of 19" in c["C4"]["evidence"] and "PLA1 19 → 21" in c["C4"]["evidence"]
    assert c["C5"]["holds"] == "depends" and "2 (1–3)" in c["C5"]["evidence"]
    assert c["C6"]["holds"] == "yes"
    assert c["C7a"]["holds"] == "yes" and c["C7b"]["holds"] == "depends"
    assert "1 of them" in c["C7b"]["statement"]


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
    assert [c[i]["holds"] for i in ("C1", "C2", "C3", "C6")] == ["yes"] * 4
    assert c["C4"]["holds"] == "depends"
    assert c["C5"]["holds"] == "depends" and "evidence level" in c["C5"]["depends_on"]
    assert (c["C7a"]["holds"], c["C7b"]["holds"]) == ("yes", "depends")
    base = {(r["family"], r["branches"]): r for r in read(real / "baseline.tsv")}
    assert (base[("ag5", "inner")]["total"], base[("ag5", "tip")]["total"]) == ("54", "56")
    shared = [r["branch"] for r in read(real / "shared_losses.tsv")]
    assert shared == ["B008", "B026", "B049", "B058", "B097"]
    trait = {(r["character"], r["branch"]): r for r in read(real / "trait_branches.tsv")}
    assert trait[("sting", "B113")]["ag5_verified_losses"] == "2"
    assert trait[("chemistry", "B113")]["to"] == "formic_acid"
    assert trait[("chemistry", "B093")]["tier"] == "equivocal"
    assert trait[("sting", "B030")]["tier"] == "strongly supported"
    assert (
        trait[("sting", "B010")]["ag5_robust_losses"],
        trait[("sting", "B010")]["ag5_verified_losses"],
    ) == ("1", "0")
    form = read(real / "formicine_copies.tsv")
    assert len(form) == 11 and {r["ag5"] for r in form} == {"0"}
