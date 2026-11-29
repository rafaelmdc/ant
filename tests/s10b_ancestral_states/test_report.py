"""The numbers of the Step 10b report, against its committed tables."""

from collections import Counter

import pytest

from tests.conftest import ROOT, agrees, md_table, report, says, tsv

TEXT = report("s10b_ancestral_states")
TABLES = "docs/reports/s10b_ancestral_states/tables/"
FITS = tsv(TABLES + "fits.tsv")
COUNTS = {(r["run"], r["count"]): r for r in tsv(TABLES + "counts.tsv")}
AGREEMENT = tsv(TABLES + "agreement.tsv")
RUNS = {
    "Sting, main": "sting_main",
    "Sting, root `functional`": "sting_root",
    "Sting, species-level tips": "sting_species",
    "Sting, ASTRAL tree": "sting_astral",
    "Chemistry, main": "chem_main",
    "Chemistry, species-level tips": "chem_species",
    "Chemistry, ASTRAL tree": "chem_astral",
}
COUNT_RUNS = {
    "Main": "sting_main",
    "Root `functional`": "sting_root",
    "Species-level tips": "sting_species",
    "ASTRAL tree": "sting_astral",
}


def nodes(run):
    return {r["branch"]: r for r in tsv(TABLES + f"nodes_{run}.tsv")}


def fit(run, model):
    [row] = [r for r in FITS if (r["run"], r["model"]) == (run, model)]
    return row


def interval(run, count):
    r = COUNTS[(run, count)]
    return f"{r['median']} ({r['low']}–{r['high']})"


def test_model_table():
    for cells in md_table(TEXT, "Run", "ER (AIC)"):
        run = RUNS[cells[0]]
        for model, cell in zip(["ER", "ordered", "ARD"], cells[1:4], strict=True):
            if cell:
                assert agrees(cell, float(fit(run, model)["AIC"])), (run, model)
        [selected] = [r["model"] for r in FITS if r["run"] == run and r["selected"] == "yes"]
        assert cells[4] == selected
    assert {r["model"] for r in FITS if r["selected"] == "yes"} == {"ER"}


def test_er_against_ordered_in_summary():
    er, ordered = (float(fit("sting_main", m)["AIC"]) for m in ("ER", "ordered"))
    assert (
        says(TEXT, f"AIC {er:.2f} against {ordered:.2f}", f"a difference of {ordered - er:.2f}")
        == []
    )
    assert says(TEXT, f"(ΔAIC {ordered - er:.2f})") == []


def test_ard_warnings():
    assert all("rate at lower bound" in r["warning"] for r in FITS if r["model"] == "ARD")
    assert "upper bound" in fit("sting_species", "ARD")["warning"]


@pytest.mark.parametrize(
    "label, branch",
    [
        ("Formicidae (all ants)", "B122"),
        ("Formicinae", "B113"),
        ("Dolichoderinae", "B093"),
        ("*Iridomyrmex* + *Linepithema*", "B072"),
        ("*Cyphomyrmex* + *Acromyrmex* (attines)", "B105"),
        ("Dorylinae", "B087"),
        ("*Monomorium* + *Solenopsis*", "B066"),
        ("Myrmicinae", "B116"),
    ],
)
def test_node_table(label, branch):
    [cells] = [c for c in md_table(TEXT, "Node", "Main run") if c[0] == label]
    for cell, run in zip(cells[1:], ["sting_main", "sting_species"], strict=True):
        n = nodes(run)[branch]
        state, p, tier = (x.strip() for x in cell.split(","))
        assert (state, tier) == (n["top_state"], n["tier"])
        assert agrees(p, float(n["probability"]))


def test_all_strongly_supported_in_main():
    tiers = Counter(n["tier"] for n in nodes("sting_main").values())
    assert tiers == {"strongly supported": 55}
    assert says(TEXT, "55 of 55 inner nodes") == []


def test_summary_states():
    main, chem = nodes("sting_main"), nodes("chem_main")
    assert (
        says(TEXT, f"probability {float(main['B122']['probability']):.3f}, with the root left open")
        == []
    )
    assert says(TEXT, f"is `lost`, probability {float(main['B113']['probability']):.3f}") == []
    assert says(TEXT, f"`reduced`, probability {float(main['B093']['probability']):.3f}") == []
    assert says(TEXT, f"`reduced`, probability {float(main['B105']['probability']):.3f}") == []
    p = float(chem["B122"]["probability"])
    assert says(TEXT, f"protein venom (strongly supported, probability {p:.3f})") == []
    p = float(chem["B113"]["probability"])
    assert says(TEXT, f"formicine stem (strongly supported, probability {p:.3f})") == []
    assert chem["B066"]["top_state"] == "alkaloid" and chem["B066"]["tier"] == "most likely"
    assert (
        says(TEXT, f"`alkaloid` venom (probability {float(chem['B066']['probability']):.3f})") == []
    )
    assert chem["B093"]["tier"] == "equivocal"
    assert (
        says(TEXT, f"`non_venom_defence`, probability {float(chem['B093']['probability']):.3f}")
        == []
    )
    tiers = Counter(n["tier"] for n in nodes("chem_main").values())
    assert says(TEXT, f"{tiers['strongly supported']} nodes are strongly supported, "
                      f"{tiers['most likely']} most likely and {tiers['equivocal']} equivocal"
                ) == []  # fmt: skip


def test_counts_table():
    for cells in md_table(TEXT, "Run", "Losses"):
        run = COUNT_RUNS[cells[0]]
        for count, cell in zip(["losses", "reductions", "stepping_stones", "excluded"], cells[1:],
                               strict=True):  # fmt: skip
            assert cell == interval(run, count), (run, count)
    assert (
        says(TEXT, f"median number of losses is {COUNTS[('sting_main', 'losses')]['median']}") == []
    )
    reverse = [
        r for (run, count), r in COUNTS.items()
        if run.startswith("sting") and (count.startswith("lost>") or count == "reduced>functional")
    ]  # fmt: skip
    assert {r["median"] for r in reverse} == {"0"}


def test_chemistry_changes():
    for state, shown in [("alkaloid", "1–3"), ("formic_acid", "0–3"), ("non_venom_defence", "0–3")]:
        r = COUNTS[("chem_main", f"protein>{state}")]
        assert r["median"] == "1" and f"{r['low']}–{r['high']}" == shown
    assert says(TEXT, "intervals of 1–3, 0–3 and 0–3 in the main run") == []


def test_agreement_table():
    names = {
        "Sting, root `functional`": "sting_root",
        "Sting, species-level tips": "sting_species",
        "Sting, ASTRAL tree": "sting_astral",
        "Chemistry, species-level tips": "chem_species",
        "Chemistry, ASTRAL tree": "chem_astral",
    }
    for cells in md_table(TEXT, "Check", "Nodes agree"):
        check = names[cells[0]]
        n = Counter(r["agrees"] for r in AGREEMENT if (r["check"], r["kind"]) == (check, "node"))
        c = Counter(r["agrees"] for r in AGREEMENT if (r["check"], r["kind"]) == (check, "count"))
        expected = [n["yes"], n["no"], n["not in this tree"], n["not tested"]]
        assert [int(x) for x in cells[1:5]] == expected, check
        assert cells[5] == f"{c['yes']} of {c['yes'] + c['no']}"
        assert c["not tested"] == 1  # the excluded line


def test_species_check_disagreements():
    bad = [r for r in AGREEMENT if r["check"] == "sting_species" and r["agrees"] == "no"]
    labels = {n["key"]: n["label"] for n in nodes("sting_main").values()}
    dolicho_marks = ("Iridomyrmex", "Tapinoma", "Dolichoderinae")
    dolicho = [r for r in bad if any(m in labels.get(r["item"], "") for m in dolicho_marks)]
    assert len([r for r in bad if r["kind"] == "node"]) == 9 and len(dolicho) == 3
    assert {r["item"] for r in bad if r["kind"] == "count"} == {"functional>reduced", "reductions"}
    assert all(
        r["main"].startswith("strongly supported reduced") for r in bad if r["kind"] == "node"
    )
    reductions = interval("sting_species", "reductions")
    assert says(TEXT, f"reductions fall to {reductions}") == []


def test_parsimony_steps():
    def steps(run):
        return (ROOT / TABLES / f"parsimony_{run}.tsv").read_text().splitlines()[0]

    assert [steps(r) for r in ["sting_main", "sting_root", "sting_astral"]] == ["# steps=6"] * 3
    assert steps("sting_species") == "# steps=4" and steps("chem_main") == "# steps=3"
    assert says(TEXT, "Parsimony needs 6 steps", "Chemistry needs 3 steps") == []


def test_stepping_stones_are_rare_not_absent():
    stones = COUNTS[("sting_main", "stepping_stones")]
    assert interval("sting_main", "stepping_stones") == "0 (0–0)"
    assert int(stones["maps_with_any"]) > 0
    assert says(TEXT, f"{stones['maps_with_any']} of 500 maps pass through `reduced`") == []
    assert says(TEXT, "No map passes") != []


def test_selected_rates():
    for run in ["sting_main", "chem_main"]:
        rates = {float(x.split("=")[1]) for x in fit(run, "ER")["rates"].split(";")}
        assert len(rates) == 1
        assert says(TEXT, f"{rates.pop():.3f}") == []
    assert says(TEXT, "The selected ER rate for the sting is") == []


def test_no_p_notation():
    assert "p = " not in TEXT and "p ≥" not in TEXT
    assert says(TEXT, "they are not p-values") == []


def test_tapinoma_is_two_state():
    assert says(TEXT, "*Tapinoma* (`reduced|lost`)") == []


def test_hemiplasy_changes_avoid_disputed_branches():
    """No strongly supported change of state sits on a clade the ASTRAL tree lacks."""
    missing = {r["item"] for r in AGREEMENT
               if r["check"] == "sting_astral" and r["agrees"] == "not in this tree"}  # fmt: skip
    rows = {r["key"]: r for r in nodes("sting_main").values()}
    keys = sorted(rows, key=lambda k: len(k.split(",")))
    for k in keys:
        parents = [p for p in keys if set(k.split(",")) < set(p.split(","))]
        if not parents:
            continue
        parent = min(parents, key=lambda p: len(p.split(",")))
        if rows[k]["top_state"] != rows[parent]["top_state"]:
            assert k not in missing and parent not in missing
    assert len(missing) == 4
    assert says(TEXT, "no sting change falls on them") == []


def test_earlier_run_named():
    assert says(TEXT, "20261126T195252Z", "1 (1–3) in the earlier run and 2 (1–3) here") == []


def test_gene_events_where_traits_changed():
    s09 = "docs/reports/s09_loss_verification/tables/branch_verdicts.tsv"
    verdicts = {(r["family"], r["branch"]): r for r in tsv(s09)}
    ag5 = verdicts[("ag5", "B113")]
    unresolved = int(ag5["robust"]) - int(ag5["verified"]) - int(ag5["refuted_max"])
    assert says(TEXT, f"Ag5 has {ag5['robust']} robust losses there: {ag5['verified']} supported "
                      f"by the genomes, {unresolved} unresolved") == []  # fmt: skip
    assert ("pla1", "B113") not in verdicts or verdicts[("pla1", "B113")]["robust"] == "0"
    assert all(verdicts.get((f, "B066"), {"robust": "0"})["robust"] == "0" for f in ("ag5", "pla1"))
    mph = verdicts[("ag5", "B010")]
    assert (
        mph["label"] == "Monomorium pharaonis" and mph["robust"] == "1" and mph["verified"] == "0"
    )
    tips = tsv("docs/reports/s10b_ancestral_states/figures/fig_s7/pla1_concat_tips.tsv")
    form = [int(t["copies"]) for t in tips if t["subfamily"] == "Formicinae"]
    assert (min(form), max(form)) == (1, 3) and says(TEXT, "keeps 1–3 copies") == []
    ag5_tips = tsv("docs/reports/s10b_ancestral_states/figures/fig_s7/ag5_concat_tips.tsv")
    assert {t["copies"] for t in ag5_tips if t["subfamily"] == "Formicinae"} == {"0"}
