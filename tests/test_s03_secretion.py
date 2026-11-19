"""Unit tests for scripts/s03_homologs/secretion.py (SignalP 6.0 results, N-terminal rule)."""

import importlib.util
import sys

from tests.conftest import ROOT


def _load(name, path):
    sys.path.insert(0, str(path.parent))
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


secretion = _load("s03_secretion", ROOT / "scripts/s03_homologs/secretion.py")


def test_parse_signalp_sp_and_other(tmp_path):
    path = tmp_path / "prediction_results.txt"
    path.write_text(
        "# SignalP-6.0\tOrganism: Eukarya\tTimestamp: 20261119\n"
        "# ID\tPrediction\tOTHER\tSP(Sec/SPI)\tCS Position\n"
        "A__gaga__g1_i1 some description\tSP\t0.001\t0.999\tCS pos: 19-20. Pr: 0.98\n"
        "A__gaga__g2_i1\tOTHER\t0.998\t0.002\t\n"
    )
    assert secretion.parse_signalp(path) == {"A__gaga__g1_i1": True, "A__gaga__g2_i1": False}


def test_incomplete_without_methionine():
    assert secretion.n_terminus_incomplete("KVLLA", qstart=1, sstart=1, window=30)
    assert not secretion.n_terminus_incomplete("MKVLL", qstart=1, sstart=1, window=30)


def test_full_length_homolog_matching_only_its_domain_is_complete():
    # Signal peptides are poorly conserved: the match starts late in the query (60), but the
    # protein has 49 residues before it, so SignalP can judge it.
    assert not secretion.n_terminus_incomplete("M" * 300, qstart=60, sstart=50, window=30)


def test_model_starting_inside_the_domain_is_incomplete():
    # The match starts late in the query, and the protein has almost nothing before it.
    assert secretion.n_terminus_incomplete("M" * 200, qstart=60, sstart=3, window=30)
    assert not secretion.n_terminus_incomplete("M" * 200, qstart=30, sstart=3, window=30)
