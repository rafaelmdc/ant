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


def test_read_tsv_keeps_a_leading_double_quote(tmp_path):
    path = tmp_path / "t.tsv"
    path.write_text('key\tevidence\nk\t"quoted" start, with "more"\n')
    assert traits.read_tsv(path) == [{"key": "k", "evidence": '"quoted" start, with "more"'}]


def test_a_traits_table_missing_a_column_is_one_clear_error():
    row = formica()
    del row["status"]
    errors = traits.validate([row, leptanilla_unknown()], SOURCES, SAMPLE)
    assert len([e for e in errors if "status" in e and "header" in e]) == 1
    assert not any(e.startswith("GAGA-0001") for e in errors)


def test_a_short_traits_row_is_one_clear_error_not_an_exception():
    short = {k: v for k, v in formica().items() if k != "status"} | {"status": None}
    errors = traits.validate([short, leptanilla_unknown()], SOURCES, SAMPLE)
    n = len(traits.TRAIT_FIELDS)
    assert [e for e in errors if e.startswith("GAGA-0001")] == [
        f"GAGA-0001: row has {n - 1} fields, expected {n}"
    ]


def test_a_long_sources_row_is_one_clear_error_not_an_exception():
    long = {"key": "a", "doi": "10.1/x", "url": "", "citation": "A (2000)", None: ["extra"]}
    errors = traits.validate([formica(), leptanilla_unknown()], [long], SAMPLE)
    assert "a: row has 5 fields, expected 4" in errors


def test_a_sources_table_with_a_wrong_header_is_one_clear_error():
    bad = [{"key": "a", "doi": "10.1/x", "citation": "A (2000)"}]
    errors = traits.validate([formica(), leptanilla_unknown()], bad, SAMPLE)
    assert len([e for e in errors if "header" in e and "url" in e]) == 1


def test_matrix_rows_are_probabilities():
    rows = traits.matrix([formica(sting="functional|reduced"), leptanilla_unknown()], "sting")
    assert rows[0] == {
        "dataset_id": "GAGA-0001",
        "functional": "0.5",
        "reduced": "0.5",
        "lost": "0",
    }
    assert rows[1] == {
        "dataset_id": "GAGA-0002", "functional": "0.3333", "reduced": "0.3333", "lost": "0.3333"
    }  # fmt: skip


def test_species_only_matrix_keeps_every_row_and_drops_genus_states():
    rows = traits.matrix(
        [formica(chemistry_level="genus"), leptanilla_unknown()], "chemistry", species_only=True
    )
    assert [r["dataset_id"] for r in rows] == ["GAGA-0001", "GAGA-0002"]
    assert rows[0]["formic_acid"] == "0.25" and rows[0]["protein"] == "0.25"
    rows = traits.matrix([formica()], "chemistry", species_only=True)
    assert rows[0]["formic_acid"] == "1" and rows[0]["protein"] == "0"


def test_subfamily_level_is_allowed_only_for_the_dolichoderine_sting():
    sample = SAMPLE + [{"dataset_id": "GAGA-0003", "species": "Tapinoma sp.",
                        "subfamily": "Dolichoderinae", "role": "ant"}]  # fmt: skip
    tapinoma = leptanilla_unknown(
        dataset_id="GAGA-0003", species="Tapinoma sp.", subfamily="Dolichoderinae",
        sting="reduced", sting_level="subfamily", sting_sources="a", sting_evidence="vestigial",
    )  # fmt: skip
    assert traits.validate([formica(), leptanilla_unknown(), tapinoma], SOURCES, sample) == []
    chemistry = {"chemistry": "non_venom_defence", "chemistry_level": "subfamily",
                 "chemistry_sources": "a", "chemistry_evidence": "iridoids"}  # fmt: skip
    errors = traits.validate(
        [formica(), leptanilla_unknown(), {**tapinoma, **chemistry}], SOURCES, sample
    )
    assert any(e.startswith("GAGA-0003") and "chemistry" in e for e in errors)
    errors = traits.validate(
        [formica(sting_level="subfamily"), leptanilla_unknown()], SOURCES, SAMPLE
    )
    assert any(e.startswith("GAGA-0001") and "subfamily" in e for e in errors)


def test_species_only_matrix_drops_subfamily_states():
    rows = traits.matrix([formica(sting_level="subfamily")], "sting", species_only=True)
    assert rows[0] == {"dataset_id": "GAGA-0001", "functional": "0.3333",
                       "reduced": "0.3333", "lost": "0.3333"}  # fmt: skip


def test_summary_counts_states_by_subfamily_and_level():
    rows = traits.summary([formica(), leptanilla_unknown()])
    assert {
        "character": "sting",
        "subfamily": "Formicinae",
        "state": "lost",
        "level": "species",
        "n": 1,
    } in rows  # noqa: E501
    assert {
        "character": "sting",
        "subfamily": "Leptanillinae",
        "state": "unknown",
        "level": "",
        "n": 1,
    } in rows  # noqa: E501
    two = traits.summary([formica(sting="functional|reduced")])
    assert any(r["state"] == "functional|reduced" and r["n"] == 1 for r in two)


def _write(path, fields, rows):
    path.write_text(
        "\n".join("\t".join(r[f] for f in fields) for r in [{f: f for f in fields}] + rows) + "\n"
    )


def _tables(tmp_path, trait_rows):
    _write(tmp_path / "traits.tsv", traits.TRAIT_FIELDS, trait_rows)
    _write(tmp_path / "sources.tsv", traits.SOURCE_FIELDS, SOURCES)
    _write(tmp_path / "sample.tsv", ["dataset_id", "species", "subfamily", "role"], SAMPLE)
    return [
        "--traits", str(tmp_path / "traits.tsv"), "--sources", str(tmp_path / "sources.tsv"),
        "--sample", str(tmp_path / "sample.tsv"), "--out", str(tmp_path / "out"),
    ]  # fmt: skip


def test_main_refuses_an_invalid_table(tmp_path, capsys):
    argv = _tables(tmp_path, [formica()])
    assert traits.main(argv) == 1
    assert "GAGA-0002" in capsys.readouterr().err
    assert not (tmp_path / "out/sting_matrix.tsv").exists()


def test_main_writes_the_five_files_for_a_valid_table(tmp_path):
    argv = _tables(tmp_path, [formica(), leptanilla_unknown()])
    assert traits.main(argv) == 0
    for name in (
        "sting_matrix", "sting_matrix_species_only", "chemistry_matrix",
        "chemistry_matrix_species_only", "summary",
    ):  # fmt: skip
        assert (tmp_path / f"out/{name}.tsv").exists()
    first = (tmp_path / "out/sting_matrix.tsv").read_text().splitlines()
    assert first[0] == "dataset_id\tfunctional\treduced\tlost"
    assert first[1] == "GAGA-0001\t0\t0\t1"
