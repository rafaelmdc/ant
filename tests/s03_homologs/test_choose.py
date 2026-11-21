"""Unit tests for scripts/s03_homologs/choose.py (pre-tree filters, one protein per gene)."""

import importlib.util
import sys

from tests.conftest import ROOT


def _load(name, path):
    sys.path.insert(0, str(path.parent))
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


choose = _load("s03_choose", ROOT / "scripts/s03_homologs/choose.py")
Hit = choose.Hit
DomainCall = choose.DomainCall


def cand(protein, gene="g", bitscore=100.0, coverage=0.95, extra=(), length=200, index=0, **kw):
    fields = dict(
        dataset_id="GAGA-0001", source="gaga", role="ant", protein=protein, gene=gene,
        gene_source="annotation", length=length, file_index=index,
        hit=Hit(1e-20, bitscore, 1, 0.9, 1), domain=DomainCall(True, coverage, False, extra),
        signal_peptide=True, n_incomplete=False,
    )  # fmt: skip
    fields.update(kw)
    return choose.Candidate(**fields)


def test_no_domain_excluded_first():
    c = cand("p", domain=DomainCall(False, 0.0, False, ()), signal_peptide=False)
    assert choose.prefilter(c) == ("excluded:no_domain", "family Pfam domain absent at GA")


def test_not_secreted_only_when_n_terminus_complete():
    assert choose.prefilter(cand("p", signal_peptide=False))[0] == "excluded:not_secreted"
    assert choose.prefilter(cand("p", signal_peptide=False, n_incomplete=True)) is None
    assert choose.prefilter(cand("p")) is None


def test_complete_domain_beats_bitscore():
    picked = choose.choose([cand("a", bitscore=300, coverage=0.5), cand("b", bitscore=100)], 0.8)
    assert [(c.protein, c.status) for c in picked] == [
        ("a", "excluded:other_isoform"),
        ("b", "selected"),
    ]


def test_clean_isoform_beats_fused():
    picked = choose.choose([cand("a", bitscore=300, extra=("PF08562",)), cand("b")], 0.8)
    assert {c.protein: c.status for c in picked}["b"] == "selected"


def test_ties_go_to_longest_then_first_in_file():
    picked = choose.choose([cand("a", length=200, index=0), cand("b", length=210, index=1)], 0.8)
    assert {c.protein: c.status for c in picked}["b"] == "selected"
    picked = choose.choose([cand("a", index=1), cand("b", index=0)], 0.8)
    assert {c.protein: c.status for c in picked}["b"] == "selected"


def test_rule_names_the_deciding_criterion():
    picked = choose.choose([cand("a", bitscore=90), cand("b", bitscore=100)], 0.8)
    a = next(c for c in picked if c.protein == "a")
    assert a.rule == "other isoform of gene g: lower bitscore (kept b)"


def test_genes_are_separate_per_dataset_and_source():
    picked = choose.choose([cand("a"), cand("b", source="refseq"), cand("c", gene="h")], 0.8)
    assert all(c.status == "selected" for c in picked)
