"""Tests for scripts/s05_gene_trees/agreement.py (between-run agreement of the robust nodes)."""

import sys

import pytest

from tests.conftest import ROOT

sys.path.insert(0, str(ROOT / "scripts/s05_gene_trees"))
import agreement  # noqa: E402

# Copied from a MrBayes 3.2.9 run (sumt conformat=simple), including the double tab in .tstat.
PARTS = """[ID: 0734922630]
ID\tPartition
1\t.*****
2\t.*....
7\t....**
8\t...***
9\t..****
"""
TSTAT = """[ID: 0734922630]
ID\t#obs\tProbability(=s)\tStddev(s)\tMin(s)\tMax(s)\tNruns
7\t\t62\t1.000000e+00\t0.000000e+00\t1.000000e+00\t1.000000e+00\t2
8\t\t61\t9.838710e-01\t2.280990e-02\t9.677419e-01\t1.000000e+00\t2
9\t\t60\t9.677419e-01\t4.561979e-02\t9.354839e-01\t1.000000e+00\t2
"""
NEXUS = """#NEXUS
begin data;
  dimensions ntax=6 nchar=3;
  format datatype=protein gap=- missing=?;
  matrix
  t0001 ACD
  t0002 ACD
  t0003 ACD
  t0004 ACD
  t0005 ACD
  t0006 ACD
  ;
end;
"""
NAMES = {f"t000{i}": n for i, n in enumerate("abcdef", 1)}


def test_parts_become_taxon_sets_in_matrix_order():
    parts = agreement.read_parts(PARTS, agreement.matrix_taxa(NEXUS))
    assert parts[7] == frozenset({"t0005", "t0006"})
    assert parts[9] == frozenset({"t0003", "t0004", "t0005", "t0006"})


def test_tstat_reads_probability_and_between_run_sd():
    stats = agreement.read_tstat(TSTAT)
    assert stats[8] == {"pp": pytest.approx(0.983871), "sd": pytest.approx(0.0228099),
                        "min": pytest.approx(0.9677419), "max": 1.0, "nruns": 2}  # fmt: skip


def test_a_robust_split_is_matched_on_either_side():
    # e,f is split 7 as written; a,b is the other side of split 9 (c,d,e,f).
    robust = [{"split": "e,f", "robust": "yes"}, {"split": "a,b", "robust": "yes"},
              {"split": "a,c", "robust": "no"}]  # fmt: skip
    rows = agreement.robust_agreement(robust, PARTS, TSTAT, NEXUS, NAMES)
    assert [(r["split"], r["sd"]) for r in rows] == [
        ("e,f", 0.0),
        ("a,b", pytest.approx(0.0456198)),
    ]


def test_a_robust_split_missing_from_the_table_is_reported_not_dropped():
    rows = agreement.robust_agreement([{"split": "a,c", "robust": "yes"}], PARTS, TSTAT, NEXUS,
                                      NAMES)  # fmt: skip
    assert rows == [{"split": "a,c", "pp": None, "sd": None, "min": None, "max": None}]


def test_summary_gives_the_worst_robust_node():
    rows = [{"split": "e,f", "pp": 1.0, "sd": 0.0, "min": 1.0, "max": 1.0},
            {"split": "a,b", "pp": 0.97, "sd": 0.046, "min": 0.94, "max": 1.0}]  # fmt: skip
    assert agreement.summary(rows, max_sd=0.01) == {
        "robust": 2,
        "missing": 0,
        "max_sd": 0.046,
        "min_pp": 0.97,
        "over": 1,
    }


def test_a_parts_table_written_twice_is_read_once():
    # MrBayes 3.2.9 repeats the partition table, header included, in a long run's .parts.
    twice = PARTS + "ID\tPartition\n" + PARTS.split("Partition\n", 1)[1]
    taxa = agreement.matrix_taxa(NEXUS)
    assert agreement.read_parts(twice, taxa) == agreement.read_parts(PARTS, taxa)


def test_sd_by_support_averages_each_posterior_class():
    rows = agreement.sd_by_support(TSTAT, bins=(0.95, 0.5, 0.1))
    assert rows == [
        {"pp_from": 0.95, "pp_to": 1.0, "splits": 3, "mean_sd": pytest.approx(0.0228099),
         "max_sd": pytest.approx(0.0456198)},
        {"pp_from": 0.5, "pp_to": 0.95, "splits": 0, "mean_sd": None, "max_sd": None},
        {"pp_from": 0.1, "pp_to": 0.5, "splits": 0, "mean_sd": None, "max_sd": None},
    ]  # fmt: skip
