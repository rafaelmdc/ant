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
    assert says(TEXT, f"All {len(form)} formicines have no Ag5 copy and {min(pla1)}–{max(pla1)} "
                      "PLA1 copies") == []  # fmt: skip


def test_trait_table():
    rows = md_table(TEXT, "Character", "Branch")
    assert len(rows) == len(TRAIT)
    for cells, r in zip(rows, TRAIT, strict=True):
        assert cells[0].lower() == r["character"] and cells[3] == r["tier"]
        assert cells[2].replace("-", " ") == f"{r['from']} → {r['to']}".replace("_", " ")
        events = [r[k] for k in ("ag5_duplications", "ag5_verified_losses",
                                 "pla1_duplications", "pla1_verified_losses")]  # fmt: skip
        assert cells[4:] == events


def test_three_of_five_sting_changes_carry_ag5_loss():
    sting = [r for r in TRAIT if r["character"] == "sting"]
    with_ag5 = [r for r in sting if int(r["ag5_verified_losses"])]
    inner = [r for r in sting if r["tier"] != "coded"]
    assert (len(sting), len(with_ag5)) == (5, 3) and with_ag5 == inner
    pla1 = [r["label"] for r in sting if int(r["pla1_verified_losses"])]
    assert pla1 == ["Dorylus orientalis"]


def test_shared_losses():
    shared = tsv(TABLES + "shared_losses.tsv")
    assert len(shared) == 5 and says(TEXT, "Five branches carry a verified loss in both") == []


def test_conclusions_table():
    rows = md_table(TEXT, "", "Question", "Conclusion")
    assert [c[0] for c in rows] == [r["id"] for r in CONCLUSIONS]
    for cells, r in zip(rows, CONCLUSIONS, strict=True):
        assert cells[1:6] == [r["question"], r["statement"], r["holds"], r["depends_on"],
                              r["evidence"]]  # fmt: skip
    holds = Counter(r["holds"] for r in CONCLUSIONS)
    assert says(TEXT, "Five of the seven conclusions hold") == [] and holds["yes"] == 5


def test_methods_table():
    rows = md_table(TEXT, "Step", "Comparison", "Decision rule")
    assert [c[:4] for c in rows] == [
        [r["step"], r["comparison"], r["decision_rule"], r["finding"]] for r in METHODS
    ]
