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
