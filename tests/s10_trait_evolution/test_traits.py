"""Tests for the sting and venom coding tables of s10_trait_evolution (traits.py)."""

import importlib.util
import sys

import pytest

from tests.conftest import ROOT

STEP = ROOT / "scripts/s10_trait_evolution"
sys.path.insert(0, str(STEP))
_spec = importlib.util.spec_from_file_location("traits", STEP / "traits.py")
traits = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(traits)

SAMPLE = [
    {"dataset_id": "GAGA-0001", "species": "Formica exsecta", "subfamily": "Formicinae",
     "role": "ant"},
    {"dataset_id": "GAGA-0002", "species": "Leptanilla sp.", "subfamily": "Leptanillinae",
     "role": "ant"},
    {"dataset_id": "GCF_9", "species": "Vespula vulgaris", "subfamily": "Vespinae",
     "role": "outgroup"},
]  # fmt: skip
SOURCES = [{"key": "a", "doi": "10.1/x", "url": "", "citation": "A (2000)"}]


def formica(**changes):
    row = {
        "dataset_id": "GAGA-0001", "species": "Formica exsecta", "subfamily": "Formicinae",
        "sting": "lost", "sting_level": "species", "sting_sources": "a",
        "sting_evidence": "acidopore, no sting",
        "chemistry": "formic_acid", "chemistry_level": "species", "chemistry_sources": "a",
        "chemistry_evidence": "formic acid", "status": "draft",
    }  # fmt: skip
    return {**row, **changes}


def leptanilla_unknown(**changes):
    row = {
        "dataset_id": "GAGA-0002", "species": "Leptanilla sp.", "subfamily": "Leptanillinae",
        "sting": "unknown", "sting_level": "", "sting_sources": "", "sting_evidence": "",
        "chemistry": "unknown", "chemistry_level": "", "chemistry_sources": "",
        "chemistry_evidence": "", "status": "draft",
    }  # fmt: skip
    return {**row, **changes}


def test_parse_state_reads_one_two_and_unknown():
    assert traits.parse_state("unknown", traits.STING) == ()
    assert traits.parse_state("lost", traits.STING) == ("lost",)
    assert traits.parse_state("functional|reduced", traits.STING) == ("functional", "reduced")


@pytest.mark.parametrize(
    "code",
    ["stinging", "functional|", "unknown|lost", "lost|lost",
     "functional|reduced|lost", "functional | reduced"],
)  # fmt: skip
def test_parse_state_rejects_malformed_codes(code):
    with pytest.raises(ValueError):
        traits.parse_state(code, traits.STING)


def test_two_state_code_must_be_in_list_order():
    with pytest.raises(ValueError, match="order"):
        traits.parse_state("reduced|functional", traits.STING)


def test_a_valid_table_has_no_errors():
    assert traits.validate([formica(), leptanilla_unknown()], SOURCES, SAMPLE) == []


def test_every_sample_ant_needs_exactly_one_row():
    errors = traits.validate([formica()], SOURCES, SAMPLE)
    assert any(e.startswith("GAGA-0002") and "missing" in e for e in errors)
    errors = traits.validate([formica(), formica(), leptanilla_unknown()], SOURCES, SAMPLE)
    assert any(e.startswith("GAGA-0001") and "duplicate" in e for e in errors)


def test_species_must_match_the_sample_verbatim():
    errors = traits.validate(
        [formica(), leptanilla_unknown(species="Leptanilla sp")], SOURCES, SAMPLE
    )
    assert any(e.startswith("GAGA-0002") and "species" in e for e in errors)


def test_unknown_carries_no_level_or_sources():
    bad = leptanilla_unknown(sting_level="genus")
    assert any("GAGA-0002" in e for e in traits.validate([formica(), bad], SOURCES, SAMPLE))
    bad = formica(sting_sources="")
    errors = traits.validate([bad, leptanilla_unknown()], SOURCES, SAMPLE)
    assert any("GAGA-0001" in e and "sting" in e for e in errors)


def test_known_state_needs_level_and_evidence():
    for change in (
        {"chemistry_level": ""},
        {"chemistry_level": "subfamily"},
        {"chemistry_evidence": ""},
    ):
        errors = traits.validate([formica(**change), leptanilla_unknown()], SOURCES, SAMPLE)
        assert any(e.startswith("GAGA-0001") and "chemistry" in e for e in errors)


def test_missing_and_orphan_sources_are_errors():
    errors = traits.validate([formica(sting_sources="a;zz"), leptanilla_unknown()], SOURCES, SAMPLE)
    assert any("zz" in e for e in errors)
    extra = SOURCES + [{"key": "b", "doi": "10.1/y", "url": "", "citation": "B (2001)"}]
    errors = traits.validate([formica(), leptanilla_unknown()], extra, SAMPLE)
    assert any(e.startswith("b") and "not cited" in e for e in errors)


def test_a_source_needs_a_doi_or_url_and_a_citation():
    bad = [{"key": "a", "doi": "", "url": "", "citation": "A (2000)"}]
    assert any(
        e.startswith("a") for e in traits.validate([formica(), leptanilla_unknown()], bad, SAMPLE)
    )


def test_status_must_be_draft_or_reviewed():
    errors = traits.validate([formica(status="done"), leptanilla_unknown()], SOURCES, SAMPLE)
    assert any(e.startswith("GAGA-0001") and "status" in e for e in errors)


def test_committed_tables_are_valid():
    root = ROOT / "config"
    assert traits.validate(
        traits.read_tsv(root / "sting_traits.tsv"),
        traits.read_tsv(root / "trait_sources.tsv"),
        traits.read_tsv(root / "taxa_selection.tsv"),
    ) == []  # fmt: skip
