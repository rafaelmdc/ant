"""Unit tests for scripts/s03_homologs/domains.py (clan-aware Pfam domain calls)."""

import gzip
import importlib.util
import sys

from tests.conftest import ROOT


def _load(name, path):
    sys.path.insert(0, str(path.parent))
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


domains = _load("s03_domains", ROOT / "scripts/s03_homologs/domains.py")
D = domains.DomHit
CLANS = {"PF00188": "CL0659", "PF00151": "CL0028", "PF07859": "CL0028", "PF08562": ""}


def call(hits, family="PF00188"):
    return domains.domain_call(hits, family, CLANS, 0.5)


def test_parse_domtbl_hmmscan_columns(tmp_path):
    row = [
        "CAP", "PF00188.31", "126", "NCBI-0002__refseq__XP_1.1", "-", "234", "1e-30", "100.0",
        "0.1", "1", "1", "1e-32", "1e-31", "99.0", "0.1", "2", "125", "60", "190", "55", "195",
        "0.95", "Cysteine-rich", "secretory", "protein",
    ]  # fmt: skip
    path = tmp_path / "d.domtbl"
    path.write_text("# comment\n" + " ".join(row) + "\n")
    assert domains.parse_domtbl(path) == {
        "NCBI-0002__refseq__XP_1.1": [D("PF00188", 2, 125, 126, 55, 195)]
    }


def test_load_clans(tmp_path):
    path = tmp_path / "c.tsv.gz"
    path.write_bytes(
        gzip.compress(b"PF00188\tCL0659\tCAP\tCAP\tCAP domain\nPF08562\t\t\tCrisp\tx\n")
    )
    assert domains.load_clans(path) == {"PF00188": "CL0659", "PF08562": ""}


def test_no_family_hit():
    assert call([D("PF08562", 1, 40, 50, 200, 240)]) == domains.DomainCall(False, 0.0, False, ())


def test_split_pieces_join_into_one_copy():
    result = call([D("PF00188", 1, 60, 150, 10, 70), D("PF00188", 70, 140, 150, 90, 160)])
    assert result == domains.DomainCall(True, 0.873, False, ())


def test_two_copies_are_repeated():
    result = call([D("PF00188", 5, 140, 150, 10, 150), D("PF00188", 5, 140, 150, 200, 340)])
    assert result.repeated and result.coverage == 0.907


def test_overlapping_other_family_is_not_extra():
    result = call([D("PF00188", 1, 150, 150, 10, 160), D("PF08562", 1, 30, 50, 150, 180)])
    assert result.extra == ()


def test_same_clan_family_is_not_extra():
    hits = [D("PF00151", 1, 300, 330, 20, 320), D("PF07859", 1, 60, 220, 330, 390)]
    assert call(hits, "PF00151").extra == ()


def test_separate_other_clan_domain_is_extra():
    result = call([D("PF00188", 1, 150, 150, 10, 160), D("PF08562", 1, 40, 50, 200, 240)])
    assert result.extra == ("PF08562",)


def test_sequence_absent_from_domtbl_has_no_domain():
    assert call([]) == domains.DomainCall(False, 0.0, False, ())


def test_partial_copies_in_reverse_model_order_are_repeated():
    # Two partial copies merged into one model: the second starts earlier in the HMM than the
    # first, so it cannot be a later piece of the same domain.
    result = call([D("PF00188", 70, 150, 150, 10, 90), D("PF00188", 1, 60, 150, 100, 160)])
    assert result.repeated
