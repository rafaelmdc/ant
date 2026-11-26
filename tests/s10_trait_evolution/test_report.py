"""The numbers of the Step 10 report, against its committed tables and the coding table."""

import re
from collections import Counter

import pytest

from tests.conftest import md_table, number, report, says, tsv

TEXT = report("s10_trait_evolution")
TABLES = "docs/reports/s10_trait_evolution/tables/"
TRAITS = tsv("config/sting_traits.tsv")
SOURCES = tsv("config/trait_sources.tsv")
KNOWN = {c: [r for r in TRAITS if r[c] != "unknown"] for c in ("sting", "chemistry")}


def levels(character):
    return Counter(r[f"{character}_level"] or "unknown" for r in TRAITS)


def test_coverage_and_levels():
    s, c = levels("sting"), levels("chemistry")
    status = Counter(r["status"] for r in TRAITS)
    assert len(TRAITS) == 56 and set(status) <= {"draft", "reviewed"}
    assert says(TEXT, f"Status: {status['reviewed']} rows reviewed, {status['draft']} draft") == []
    if status["draft"]:
        assert says(TEXT, f"Still open (the {status['draft']} draft rows)") == []
    assert (
        says(
            TEXT,
            f"from {len(SOURCES)} sources. The sting is known for {len(KNOWN['sting'])} ants and "
            f"venom chemistry for {len(KNOWN['chemistry'])}",
            f"Sting: {s['species']} species-level, {s['genus']} genus-level, {s['subfamily']} "
            f"subfamily-level, {s['unknown']} unknown",
            f"Chemistry: {c['species']} species-level, {c['genus']} genus-level, "
            f"{c['unknown']} unknown",
            f"{s['genus']} sting and {c['genus']} chemistry tips are genus-level",
            f"of the {s['genus'] + c['genus']} genus-level states",
        )
        == []
    )
    two = [r["species"] for r in TRAITS if "|" in r["sting"]]
    assert sorted(two) == ["Acromyrmex echinatior", "Linepithema humile", "Tapinoma melanocephalum"]
    assert not [r for r in TRAITS if "|" in r["chemistry"]]


@pytest.mark.parametrize(
    "character,header",
    [
        ("sting", ("Subfamily", "Ants", "`functional`")),
        ("chemistry", ("Subfamily", "Ants", "`protein`")),
    ],
)
def test_states_by_subfamily(character, header):
    states = {
        "sting": ["functional", "reduced", "lost", "functional|reduced", "reduced|lost", "unknown"],
        "chemistry": ["protein", "alkaloid", "formic_acid", "non_venom_defence", "unknown"],
    }[character]
    shown = md_table(TEXT, *header)
    assert len(shown) == 13
    for subfamily, ants, *cells in shown:
        subfamily = subfamily.strip("*")
        mine = [r for r in TRAITS if subfamily in ("All", r["subfamily"])]
        assert int(ants.strip("*")) == len(mine), subfamily
        for cell, state in zip(cells, states, strict=True):
            these = [r for r in mine if r[character] == state]
            cell = cell.replace("*", "")
            assert (number(cell) if cell else 0) == len(these), (subfamily, state)
            for level in ("genus", "subfamily"):
                n = sum(r[f"{character}_level"] == level for r in these)
                found = re.search(rf"(\d+) {level}", cell)
                assert (int(found[1]) if found else 0) == n, (subfamily, state, level)


def test_the_56_ants():
    shown = {r[0]: r[1:] for r in md_table(TEXT, "Dataset", "Species", "Subfamily", "Sting")}
    assert list(shown) == [r["dataset_id"] for r in TRAITS]
    for r in TRAITS:
        species, subfamily, sting, sting_level, chemistry, chemistry_level, sources = shown[
            r["dataset_id"]
        ]
        assert (species.strip("*"), subfamily) == (r["species"], r["subfamily"])
        assert sting.strip("`").replace("\\|", "|") == r["sting"]
        assert chemistry.strip("`").replace("\\|", "|") == r["chemistry"]
        assert (sting_level, chemistry_level) == (
            r["sting_level"] or "–",
            r["chemistry_level"] or "–",
        )
        cited = [re.findall(r"`([^`]+)`", part) for part in sources.split(";")]
        for found, column in zip(cited, ("sting_sources", "chemistry_sources"), strict=True):
            expected = [x.strip() for x in re.split(r"[;,]", r[column]) if x.strip()]
            assert sorted(found) == sorted(expected), (r["dataset_id"], column)


def test_matrices():
    for link, rows, uniform, two, one in md_table(TEXT, "Matrix", "Rows"):
        name = re.search(r"\[([^\]]+)\]", link)[1]
        table = tsv(TABLES + name)
        kinds = Counter()
        for r in table:
            p = [float(v) for k, v in r.items() if k != "dataset_id"]
            kinds["one" if max(p) == 1 else "two" if max(p) == 0.5 else "uniform"] += 1
        assert [int(x) for x in (rows, uniform, two, one)] == [
            len(table),
            kinds["uniform"],
            kinds["two"],
            kinds["one"],
        ], name


def test_every_source_is_listed():
    listed = re.findall(r"\(`([a-z0-9_]+)`\)\s*$", TEXT.split("## Sources")[1], re.M)
    assert sorted(listed) == sorted(r["key"] for r in SOURCES)


def test_the_review():
    rows = tsv("docs/reports/s10_trait_evolution/tables/review.tsv")
    traits = {r["dataset_id"]: r for r in TRAITS}
    assert len(rows) == 2 * len(TRAITS)
    for r in rows:
        now = traits[r["dataset_id"]]
        assert r["after_state"] == now[r["character"]], (r["dataset_id"], r["character"])
        assert r["after_level"] == (now[r["character"] + "_level"] or "-")
        assert r["row_status"] == now["status"]
    n = Counter(r["decision"] for r in rows)
    assert (
        says(
            TEXT,
            f"a character of one ant ({len(rows)} in all)",
            f"either agreed ({n['agree']}), asked for a fix ({n['fix']}) or was unsure "
            f"({n['unsure']})",
        )
        == []
    )
