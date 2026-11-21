"""Tests for scripts/s05_gene_trees/checks.py (checks on a finished s05 run)."""

import importlib.util
import sys

from tests.conftest import ROOT

sys.path.insert(0, str(ROOT / "scripts/s05_gene_trees"))
PATH = ROOT / "scripts/s05_gene_trees/checks.py"
spec = importlib.util.spec_from_file_location("s05_checks", PATH)
checks = importlib.util.module_from_spec(spec)
spec.loader.exec_module(checks)

TREE = "((a:1,b:1)99/100:1,(c:1,d:1)90/99:1,e:1);"
ROBUST = ("split\tsize\talrt\tufboot\tpp\tnj_bootstrap\tresolved\tin_bayes\tin_nj\trobust\n"
          "c,d\t2\t90\t99\t1.0\t100\tyes\tyes\tyes\tyes\n"
          "c,d,e\t3\t99\t100\t1.0\t100\tyes\tyes\tyes\tyes\n")  # fmt: skip


def _setup(tmp_path, robust=ROBUST, roots="outgroup"):
    s04 = tmp_path / "s04/ag5"
    s04.mkdir(parents=True)
    (s04 / "names.tsv").write_text("safe\tname\n" + "".join(
        f"t000{i}\t{n}\n" for i, n in enumerate("abcde", 1)))  # fmt: skip
    d = tmp_path / "s05/ag5"
    d.mkdir(parents=True)
    for name in ("ml_untrimmed", "ml_gappyout", "ml_automated1", "nj", "rooted_outgroup"):
        (d / f"{name}.treefile").write_text(TREE + "\n")
    (d / "bayes.con.tre").write_text(TREE + "\n")
    (d / "robust_nodes.tsv").write_text(robust)
    (d / "mrbayes_diagnostics.tsv").write_text(
        "family\tgenerations\tstopped_by\tasdsf\tmin_ess\tmax_psrf\tconverged\n"
        "ag5\t700000\tcap\t0.03\t250\t1.01\tFalse\n")  # fmt: skip
    (d / "rooting.tsv").write_text(f"family\troots\nag5\t{roots}\n")
    (d / "au.tsv").write_text("hypothesis\ttree\tlogl\tp_au\trejected\nml\t1\t-1\t1\t\n")
    return tmp_path / "s04", tmp_path / "s05"


def test_a_consistent_run_passes(tmp_path):
    rows = checks.family_checks(*_setup(tmp_path), "ag5", cap=700000)
    assert [r["check"] for r in rows if r["pass"] == "no"] == []
    assert any(r["pass"] == "info" and "ASDSF" in r["check"] for r in rows)


def test_robust_without_resolution_fails(tmp_path):
    bad = ROBUST.replace("c,d\t2\t90\t99\t1.0\t100\tyes", "c,d\t2\t70\t99\t1.0\t100\tno")
    rows = checks.family_checks(*_setup(tmp_path, robust=bad), "ag5", cap=700000)
    assert [r["check"] for r in rows if r["pass"] == "no"] == [
        "robust nodes are resolved and in all three trees"
    ]


def test_a_listed_root_without_its_tree_fails(tmp_path):
    rows = checks.family_checks(*_setup(tmp_path, roots="outgroup,midpoint"), "ag5", cap=700000)
    assert [r["check"] for r in rows if r["pass"] == "no"] == ["a rooted tree for every root"]


PARTS = "[ID: 1]\nID\tPartition\n1\t..**.\n2\t..***\n"
NEXUS = (
    "#NEXUS\nbegin data;\n  matrix\n"
    + "".join(f"  t000{i} A\n" for i in range(1, 6))
    + "  ;\nend;\n"
)


def _mrbayes(tmp_path, sd_cd=0.0, sd_cde=0.0):
    entry = tmp_path / "cache/abc"
    entry.mkdir(parents=True)
    (entry / "mb.nex").write_text(NEXUS)
    (entry / "mb.nex.parts").write_text(PARTS)
    (entry / "mb.nex.tstat").write_text(
        "[ID: 1]\nID\t#obs\tProbability(=s)\tStddev(s)\tMin(s)\tMax(s)\tNruns\n"
        f"1\t\t10\t1.0\t{sd_cd}\t1.0\t1.0\t2\n2\t\t10\t0.99\t{sd_cde}\t0.98\t1.0\t2\n")  # fmt: skip
    return entry


def test_the_mrbayes_entry_is_found_by_its_nexus(tmp_path):
    entry = _mrbayes(tmp_path)
    (tmp_path / "cache/other").mkdir()
    (tmp_path / "cache/other/mb.nex").write_text("#NEXUS\n")
    (tmp_path / "w.nex").write_text(NEXUS)
    assert checks.mrbayes_entry(tmp_path / "cache", tmp_path / "w.nex") == entry


def test_robust_nodes_that_agree_between_runs_pass(tmp_path):
    entry = _mrbayes(tmp_path, sd_cde=0.005)
    rows = checks.family_checks(*_setup(tmp_path), "ag5", cap=700000, mrbayes=entry, max_sd=0.01)
    assert [r["check"] for r in rows if r["pass"] == "no"] == []
    [row] = [r for r in rows if "agree between" in r["check"]]
    assert row["observed"] == "max SD 0.005, 0 over, min PP 0.99"


def test_a_robust_node_the_runs_disagree_on_fails(tmp_path):
    entry = _mrbayes(tmp_path, sd_cd=0.05)
    rows = checks.family_checks(*_setup(tmp_path), "ag5", cap=700000, mrbayes=entry, max_sd=0.01)
    assert [r["check"] for r in rows if r["pass"] == "no"] == [
        "robust nodes agree between the MrBayes runs"
    ]


def test_the_per_node_table_is_written(tmp_path):
    entry = _mrbayes(tmp_path)
    out = tmp_path / "agreement/ag5.tsv"
    checks.family_checks(*_setup(tmp_path), "ag5", cap=700000, mrbayes=entry, max_sd=0.01,
                         agreement_out=out)  # fmt: skip
    assert out.read_text().splitlines() == [
        "split\tpp\tsd\tmin\tmax",
        "c,d\t1.0\t0.0\t1.0\t1.0",
        "c,d,e\t0.99\t0.0\t0.98\t1.0",
    ]


def test_the_sd_by_support_table_is_written_beside_it(tmp_path):
    entry = _mrbayes(tmp_path, sd_cde=0.02)
    out = tmp_path / "agreement/ag5.tsv"
    checks.family_checks(*_setup(tmp_path), "ag5", cap=700000, mrbayes=entry, max_sd=0.01,
                         agreement_out=out)  # fmt: skip
    lines = (tmp_path / "agreement/ag5_by_support.tsv").read_text().splitlines()
    assert lines[:2] == ["pp_from\tpp_to\tsplits\tmean_sd\tmax_sd", "0.95\t1.0\t2\t0.01\t0.02"]
