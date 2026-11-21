"""Tests for scripts/s03_homologs/domain_coverage.py (complete proteins vs the fragment rule)."""

import importlib.util
import sys

from tests.conftest import ROOT
from tests.s03_homologs import fixture as fx

sys.path.insert(0, str(ROOT / "scripts/s03_homologs"))
spec = importlib.util.spec_from_file_location(
    "domain_coverage", ROOT / "scripts/s03_homologs/domain_coverage.py"
)
domain_coverage = importlib.util.module_from_spec(spec)
spec.loader.exec_module(domain_coverage)


def test_anchor_below_the_coverage_rule_is_reported(tmp_path):
    path = tmp_path / "anchors.domtbl"
    fx.DOMAINS["A1"] = [("PF00188", 1, 120, 126, 20, 150)]
    fx.DOMAINS["A2"] = [("PF00188", 1, 60, 126, 20, 90)]
    try:
        path.write_text(fx.domtbl(["A1", "A2"]))
    finally:
        del fx.DOMAINS["A1"], fx.DOMAINS["A2"]
    rows = domain_coverage.anchor_rows(path, "PF00188", 0.8)
    assert rows == [
        {"anchor": "A1", "coverage": 0.952, "fragment_by_rule": "no"},
        {"anchor": "A2", "coverage": 0.476, "fragment_by_rule": "yes"},
    ]


def test_members_are_counted_by_length_band(tmp_path):
    path = tmp_path / "candidates.tsv"
    path.write_text(
        "protein\tlength\tdomain_coverage\tstatus\n"
        "a\t150\t0.5\tincluded\nb\t340\t0.6\tincluded\nc\t345\t0.9\tincluded\n"
        "d\t340\t0.1\texcluded:other_isoform\n"
    )
    rows = {r["length_aa"]: r for r in domain_coverage.member_rows(path, 0.8)}
    assert rows["0-199"] == {"length_aa": "0-199", "members": 1, "fragment_by_rule": 1,
                             "median_coverage": 0.5}  # fmt: skip
    assert (rows["300-399"]["members"], rows["300-399"]["fragment_by_rule"]) == (2, 1)
    assert rows["200-299"]["median_coverage"] == ""
