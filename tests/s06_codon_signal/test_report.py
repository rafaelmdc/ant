"""The numbers of the Step 6 report, against its committed tables."""

import re
from collections import Counter

from tests.conftest import ROOT, agrees, md_table, number, report, says, tsv

TEXT = report("s06_codon_signal")
TABLES = "docs/reports/s06_codon_signal/tables/"
FAMILIES = {"Ag5": "ag5", "PLA1": "pla1"}
MATCH = {f: tsv(f"{TABLES}cds_match_{f}.tsv") for f in FAMILIES.values()}
COMPARISON = tsv(TABLES + "comparison.tsv")
DATA = {"amino acids": "aa", "all nucleotides": "nt", "positions 1+2": "nt12"}


def test_coding_sequences():
    shown = {r[0]: r[1:] for r in md_table(TEXT, "", "Ag5", "PLA1")}
    for i, f in enumerate(FAMILIES.values()):
        count = Counter(r["status"] for r in MATCH[f])
        assert number(shown["Gene-set copies"][i]) == len(MATCH[f])
        assert number(shown["CDS encodes the protein exactly"][i]) == count["exact"]
        assert (
            number(shown["CDS differs at a few codons (RefSeq models corrected by NCBI)"][i])
            == (count["mismatch"])
        )
        assert (
            number(shown["CDS frameshifted against the protein (left out)"][i])
            == (count["frameshift"])
        )
    every = [r for rows in MATCH.values() for r in rows]
    exact = sum(r["status"] == "exact" for r in every)
    encoded = sum(r["status"] != "frameshift" for r in every)
    codons = sum(int(r["mismatched_codons"]) for r in every)
    assert (
        says(
            TEXT,
            f"{encoded} of the {len(every)} gene-set proteins have a coding sequence that "
            f"encodes them, and {exact} encode them exactly",
            f"Of the {codons} codons that encode another residue",
        )
        == []
    )
    text = report("s06_codon_signal", "checks/cds_match.md")
    assert says(text, f"{exact} CDS encode their protein exactly", f"7 of the {codons} lie") == []


def test_saturation():
    rows = {
        (r["family"], r["positions"], r["pairs_of"]): r
        for r in tsv(TABLES + "saturation_summary.tsv")
    }
    kinds = sorted({k[2] for k in rows})
    within, between, out = (
        next(k for k in kinds if w in k) for w in ("within", "between", "outgroup")
    )
    for family, positions, _, p, tn93, undefined in md_table(TEXT, "Family", "Positions", "Pairs"):
        mine = [
            rows[(FAMILIES[family], positions.replace("+", ""), k)] for k in (within, between, out)
        ]
        for cell, r in zip(p.split(" / "), mine, strict=True):
            assert agrees(cell, r["median_p"]), (family, positions)
        for cell, r in zip(tn93.split(" / "), mine, strict=True):
            assert agrees(cell, r["median_corrected"]), (family, positions)
        for cell, r in zip(undefined.split(" / "), mine, strict=True):
            assert agrees(cell, 100 * int(r["undefined"]) / int(r["pairs"])), (family, positions)


def test_tree_distances():
    rows = {(r["family"], r["a"], r["b"]): r for r in tsv(TABLES + "tree_distances.tsv")}
    for family, trees, rf, resolved, both in md_table(TEXT, "Family", "Trees compared"):
        a, b = (DATA[x] for x in trees.split(" / "))
        r = rows[(FAMILIES[family], a, b)]
        assert agrees(rf, r["rf_normalised"]) and int(both) == int(r["resolved_in_both"])
        assert resolved == f"{r['resolved_a']} / {r['resolved_b']}"


def test_agreement_with_the_species_tree():
    columns = ("duplications", "losses", "supported_nodes", "supported_duplications", "share")
    for family, data, *cells, deep, shallow in md_table(
        TEXT, "Family", "Data", "Duplications (all nodes)"
    ):
        both = [r for r in COMPARISON if (r["family"], r["data"]) == (FAMILIES[family], DATA[data])]
        [r] = [x for x in both if x["species_tree"] == "concat"]
        for cell, column in zip(cells, columns, strict=True):
            assert agrees(cell, r[column]), (family, data, column)
        assert deep == f"{r['deep_nodes']} / {r['deep_duplications']}"
        assert shallow == f"{r['shallow_nodes']} / {r['shallow_duplications']}"
        assert len({x["share"] for x in both}) == 1, "the ASTRAL tree gives the same shares"
    tied = {(r["family"], r["data"]): r for r in COMPARISON if int(r["tied_roots"]) > 1}
    assert set(tied) == {("ag5", "aa"), ("ag5", "nt12")}
    assert {int(r["tied_roots"]) for r in tied.values()} == {11}
    for key in (("ag5", "aa"), ("ag5", "nt12")):
        low, high = (float(tied[key][c]) for c in ("share_min", "share_max"))
        assert says(TEXT, f"{low:.3f} to {high:.3f}") == [], key


def test_decision():
    assert {(r["family"], r["data"]) for r in tsv(TABLES + "decision.tsv")} == {
        ("ag5", "nt"),
        ("pla1", "nt"),
    }
    share = {
        (r["family"], r["data"]): float(r["share"])
        for r in COMPARISON
        if r["species_tree"] == "concat"
    }
    for f, shown in (("ag5", "0.005"), ("pla1", "0.024")):
        assert agrees(shown, round(share[(f, "aa")], 4) - round(share[(f, "nt")], 4)), f
    assert says(TEXT, "the margin is 0.005", "For PLA1 it is 0.024") == []


def test_tree_times_and_models():
    minutes = []
    for path in sorted((ROOT / "docs/reports/s06_codon_signal/trees").glob("*.iqtree")):
        text = path.read_text()
        minutes.append(float(re.search(r"Total wall-clock time used: ([\d.]+)", text)[1]) / 60)
        models = re.search(r"Best-fit model according to BIC: (\S+)", text)[1].split(",")
        family = {
            "GTR",
            "TVM",
            "TIM",
            "TIM2",
            "TIM3",
            "TN",
            "TPM2u",
            "TPM3u",
            "K3Pu",
            "HKY",
            "SYM",
            "TVMe",
            "TIMe",
            "TNe",
        }
        for m in models:
            name, *rates = m.split(":")[0].split("+")
            assert name in family and {"I", "G4", "R2", "R3", "R4", "R5", "R6"} & set(rates), m
    assert says(TEXT, f"Each tree took {min(minutes):.1f}–{max(minutes):.1f} minutes") == []


def test_run_checks():
    rows = tsv("docs/reports/s06_codon_signal/checks/run_checks.tsv")
    info = sum(r["pass"] == "info" for r in rows)
    assert "no" not in {r["pass"] for r in rows}
    assert (
        says(TEXT, f"All {len(rows) - info} run checks pass, and {info} further rows report") == []
    )
