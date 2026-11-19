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
    assert secretion.n_terminus_incomplete("KVLLA", qstart=1, window=30)
    assert not secretion.n_terminus_incomplete("MKVLL", qstart=1, window=30)


def test_incomplete_when_alignment_starts_late():
    assert secretion.n_terminus_incomplete("MKVLL", qstart=31, window=30)
    assert not secretion.n_terminus_incomplete("MKVLL", qstart=30, window=30)
