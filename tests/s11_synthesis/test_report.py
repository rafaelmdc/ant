"""The numbers of the Step 11 report, against its committed tables."""

from collections import Counter

from tests.conftest import md_table, report, says, tsv

TEXT = report("s11_synthesis")
TABLES = "docs/reports/s11_synthesis/tables/"
TOTALS = {r["family"]: r for r in tsv(TABLES + "totals.tsv")}
TRAIT = tsv(TABLES + "trait_branches.tsv")
CONCLUSIONS = tsv(TABLES + "conclusions.tsv")
METHODS = tsv(TABLES + "table2_methods.tsv")


def test_totals_table():
    for cells in md_table(TEXT, "Family", "Robust duplications"):
        t = TOTALS[cells[0].lower()]
        cols = ["duplications", "losses", "verified", "refuted", "unresolved"]
        assert [int(c) for c in cells[1:]] == [int(t[k]) for k in cols]


def test_formicines():
    form = tsv(TABLES + "formicine_copies.tsv")
    pla1 = [int(r["pla1"]) for r in form]
    assert {r["ag5"] for r in form} == {"0"} and len(form) == 11
    phrase = f"All {len(form)} formicines have no annotated Ag5 copy and {min(pla1)}–{max(pla1)}"
    assert says(TEXT, phrase + " PLA1 copies") == []


def test_trait_table():
    rows = md_table(TEXT, "Character", "Branch")
    assert len(rows) == len(TRAIT)
    for cells, r in zip(rows, TRAIT, strict=True):
        assert cells[0].lower() == r["character"] and cells[3] == r["tier"]
        assert cells[2].replace("-", " ") == f"{r['from']} → {r['to']}".replace("_", " ")
        ag5 = f"{r['ag5_robust_losses']}/{r['ag5_verified_losses']}"
        pla1 = f"{r['pla1_robust_losses']}/{r['pla1_verified_losses']}"
        events = [r["ag5_duplications"], ag5, r["pla1_duplications"], pla1]
        assert cells[4:] == events


def test_three_of_five_sting_changes_carry_ag5_loss():
    sting = [r for r in TRAIT if r["character"] == "sting"]
    with_ag5 = [r for r in sting if int(r["ag5_verified_losses"])]
    tips = {"Monomorium pharaonis", "Dorylus orientalis"}
    inner = [r for r in sting if r["label"] not in tips]
    assert (len(sting), len(with_ag5)) == (5, 3) and with_ag5 == inner
    pla1 = [r["label"] for r in sting if int(r["pla1_verified_losses"])]
    assert pla1 == ["Dorylus orientalis"]


def test_shared_losses():
    shared = tsv(TABLES + "shared_losses.tsv")
    assert len(shared) == 5 and says(TEXT, "Five branches carry a verified loss in both") == []
    assert {r["pla1_verified"] for r in shared} == {"1"}
    assert {r["ag5_verified"] for r in shared} == {"1", "2"}
    assert says(TEXT, "one verified PLA1 loss and one or two verified Ag5 losses") == []
    assert says(TEXT, "Each has one verified loss in each family") != []


def test_baseline():
    base = {(r["family"], r["branches"]): r for r in tsv(TABLES + "baseline.tsv")}
    a_in, a_tip = base[("ag5", "inner")], base[("ag5", "tip")]
    p_in, p_tip = base[("pla1", "inner")], base[("pla1", "tip")]
    total = int(a_in["total"]) + int(a_tip["total"])
    ag5 = int(a_in["with_verified_loss"]) + int(a_tip["with_verified_loss"])
    pla1 = int(p_in["with_verified_loss"]) + int(p_tip["with_verified_loss"])
    assert says(TEXT, f"Of the {total} ant branches of the tree ({a_in['total']} inner, "
                      f"{a_tip['total']} tips), Ag5 has a verified loss on {ag5}: "
                      f"{a_in['with_verified_loss']} inner and {a_tip['with_verified_loss']} tips. "
                      f"PLA1 has one on {pla1}: {p_in['with_verified_loss']} inner and "
                      f"{p_tip['with_verified_loss']} tips") == []  # fmt: skip
    assert (
        says(TEXT, f"{a_in['with_verified_loss']} of the {a_in['total']} inner ant branches") == []
    )


def test_conclusions_table():
    rows = md_table(TEXT, "", "Question", "Conclusion")
    assert [c[0] for c in rows] == [r["id"] for r in CONCLUSIONS]
    for cells, r in zip(rows, CONCLUSIONS, strict=True):
        assert cells[1:6] == [r["question"], r["statement"], r["holds"], r["depends_on"],
                              r["evidence"]]  # fmt: skip
    holds = Counter(r["holds"] for r in CONCLUSIONS)
    assert (
        says(TEXT, f"Five of the {len(CONCLUSIONS)} conclusions hold".replace("8", "eight")) == []
    )
    assert holds["yes"] == 5 and len(CONCLUSIONS) == 8
    c4 = next(r for r in CONCLUSIONS if r["id"] == "C4")
    assert c4["holds"] == "depends" and "10 of 19" in c4["evidence"]


def test_methods_table():
    rows = md_table(TEXT, "Step", "Comparison", "Decision rule")
    assert [c[:4] for c in rows] == [
        [r["step"], r["comparison"], r["decision_rule"], r["finding"]] for r in METHODS
    ]
