"""Roots of the nucleotide gene trees (s08 gene_roots.py)."""

import importlib.util
import subprocess
import sys

import pytest

from tests.conftest import ROOT, has_env

_spec = importlib.util.spec_from_file_location(
    "s08_gene_roots", ROOT / "scripts/s08_reconciliation/gene_roots.py"
)
gene_roots = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(gene_roots)
roots, scheme = gene_roots.roots, gene_roots.scheme

OUT = {"o1", "o2"}
SPLIT = "((o1:1,a:1)99/100:1,(o2:1,b:1)99/100:1,c:9);"
CONSTRAINED = "((o1:1,o2:1)99/100:1,(a:1,b:1)99/100:1,c:1);"
ONE_SIDE = "((o1:1,o2:1)99/100:1,(a:1,b:1)99/100:1,c:9);"
LINE = "Best-fit model according to BIC: TVM+F+I+G4:pos1,TIM3+F+G4:pos2,TN+F+ASC+R4:pos3\n"


def sides(newick):
    tree = gene_roots.parse_newick(newick)
    return {frozenset(gene_roots.leaf_names(c)) for c in tree.children}


def test_scheme_reads_the_models_step_6_chose():
    text = scheme(LINE, 360)
    assert "charset pos3 = 3-360\\3;" in text and "TN+F+ASC+R4:pos3" in text
    assert text.startswith("#nexus") and "charpartition" in text


def test_scheme_stops_without_the_line():
    with pytest.raises(ValueError):
        scheme("no models here", 360)


def test_split_outgroup_gives_midpoint_and_the_constrained_tree():
    found = roots(SPLIT, OUT, CONSTRAINED)
    assert set(found) == {"midpoint", "outgroup_constrained"}
    assert frozenset(OUT) in sides(found["outgroup_constrained"])
    assert set(roots(SPLIT, OUT, None)) == {"midpoint"}


def test_outgroup_on_one_side_gives_no_constrained_root():
    found = roots(ONE_SIDE, OUT, CONSTRAINED)
    assert set(found) == {"outgroup", "midpoint"}
    assert frozenset(OUT) in sides(found["outgroup"])


def test_agreeing_roots_are_kept_once():
    same = "((o1:1,o2:1)99/100:9,(a:1,b:1)99/100:1,c:1);"
    assert set(roots(same, OUT, None)) == {"outgroup"}


def test_labels_survive_rooting():
    assert "99/100" in roots(ONE_SIDE, OUT, None)["outgroup"]


@pytest.mark.skipif(not has_env("ant-phylo"), reason="needs ant-phylo")
def test_iqtree_reads_the_scheme(tmp_path):
    toy = ROOT / "scripts/s08_reconciliation/generax_toy.py"
    subprocess.run([sys.executable, toy, tmp_path], check=True)
    line = "Best-fit model according to BIC: TVM+F+I+G4:pos1,TIM3+F+G4:pos2,TN+F+R4:pos3\n"
    (tmp_path / "s.nex").write_text(scheme(line, 900))
    subprocess.run(
        ["bash", "-c", 'source scripts/lib/common.sh && in_env ant-phylo iqtree2 "$@"', "x", "-s",
         tmp_path / "full.fna", "-p", tmp_path / "s.nex", "-t", tmp_path / "full.nwk", "-T", "1",
         "--prefix", tmp_path / "o", "-quiet"],
        cwd=ROOT, check=True, capture_output=True,
    )  # fmt: skip
    report = (tmp_path / "o.iqtree").read_text()
    for model in ("TVM+F+I+G4", "TIM3+F+G4", "TN+F+R4"):
        assert model in report
