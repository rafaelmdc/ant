"""Tests for scripts/s03_homologs/candidates.py and tables.py on the tiny s03 repository."""

import csv
import hashlib
import importlib.util
import sys

import pytest

from tests.conftest import ROOT
from tests.s03_homologs import fixture as fx


def _load(name, path):
    sys.path.insert(0, str(path.parent))
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


candidates = _load("s03_candidates", ROOT / "scripts/s03_homologs/candidates.py")
tables = _load("s03_tables", ROOT / "scripts/s03_homologs/tables.py")


def rows(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def pipeline(tmp_path, tree=fx.TREE, method="fasttree", anchor_domains=None):
    root = fx.repo(tmp_path, method)
    interim, out = root / "data/interim/s03_homologs", root / "results/s03_homologs"
    common = ["--root", str(root), "--interim-dir", str(interim), "--family", "ag5"]
    fx.tool_outputs(root, interim, tree, anchor_domains)
    assert candidates.main(["extract", *common]) == 0
    assert candidates.main(["filter", *common]) == 0
    code = candidates.main(["finish", *common, "--out-dir", str(out)])
    return root, out, code


def test_every_hit_gets_a_status_and_rule(tmp_path):
    _, out, code = pipeline(tmp_path)
    assert code == 0
    log = rows(out / "ag5/candidates.tsv")
    assert len(log) == 8 and all(r["status"] and r["rule"] for r in log)
    status = {r["protein"]: r["status"] for r in log}
    assert status == {
        "g1_i1": "included", "g1_i2": "excluded:other_isoform",
        "g2_i1": "excluded:extra_domain_in_family", "g3_i1": "excluded:no_domain",
        "g4_i1": "excluded:not_secreted", "g5_i1": "excluded:outside_clade",
        "XP_1.1": "included", "XP_2.1": "included",
    }  # fmt: skip


def test_extract_writes_candidates_with_safe_names(tmp_path):
    root = fx.repo(tmp_path)
    interim = root / "data/interim/s03_homologs"
    fx.tool_outputs(root, interim)
    common = ["--root", str(root), "--interim-dir", str(interim), "--family", "ag5"]
    assert candidates.main(["extract", *common]) == 0
    names = [line[1:].strip() for line in (interim / "ag5/candidates.faa").read_text().splitlines()
             if line.startswith(">")]  # fmt: skip
    assert names == sorted(names) and "GAGA-0001__refseq__XP_1.1" in names and len(names) == 8


def test_comparison_rows_kept_out_of_family_fasta(tmp_path):
    _, out, _ = pipeline(tmp_path)
    headers = [line for line in (out / "ag5/ag5.faa").read_text().splitlines() if line[0] == ">"]
    assert headers == [">GAGA-0001__gaga__g1_i1"]


def test_tree_input_has_selected_then_anchors(tmp_path):
    root, _, _ = pipeline(tmp_path)
    text = (root / "data/interim/s03_homologs/ag5/tree_input.faa").read_text()
    names = [line[1:] for line in text.splitlines() if line.startswith(">")]
    assert names[-4:] == ["ANCHOR__P1", "ANCHOR__P2", "ANCHOR__H1", "ANCHOR__H2"]
    assert "GAGA-0001__gaga__g1_i2" not in names and "GAGA-0001__gaga__g3_i1" not in names


def test_anchor_error_writes_log_and_exits_2(tmp_path):
    _, out, code = pipeline(tmp_path, fx.BAD_TREE)
    assert code == 2
    status = {r["protein"]: r["status"] for r in rows(out / "ag5/candidates.tsv")}
    assert status["g3_i1"] == "excluded:no_domain" and status["g1_i1"] == "selected"


def test_extra_domain_member_not_in_fasta_but_counted(tmp_path):
    root, out, _ = pipeline(tmp_path)
    assert tables.main(["--root", str(root), "--out-dir", str(out)]) == 0
    counts = {(r["dataset_id"], r["source"]): r for r in rows(out / "copy_number.tsv")}
    assert counts[("GAGA-0001", "gaga")]["members"] == "1"
    assert counts[("GAGA-0001", "gaga")]["extra_domain_members"] == "1"
    assert counts[("GAGA-0001", "refseq")]["members"] == "2"
    queue = {(r["dataset_id"], r["reason"], r["item"]) for r in rows(out / "step9_queue.tsv")}
    assert ("GAGA-0001", "extra_domain_in_family", "g2_i1") in queue


def test_dataset_without_hits_is_absent(tmp_path):
    root, out, _ = pipeline(tmp_path)
    tables.main(["--root", str(root), "--out-dir", str(out)])
    counts = {(r["dataset_id"], r["source"]): r for r in rows(out / "copy_number.tsv")}
    assert counts[("GAGA-0002", "gaga")]["members"] == "0"
    assert counts[("GAGA-0002", "gaga")]["busco_below_threshold"] == "yes"
    queue = {(r["dataset_id"], r["reason"]) for r in rows(out / "step9_queue.tsv")}
    assert ("GAGA-0002", "absent") in queue


def test_annotation_and_locus_comparison(tmp_path):
    root, out, _ = pipeline(tmp_path)
    tables.main(["--root", str(root), "--out-dir", str(out)])
    [pair] = rows(out / "annotation_comparison.tsv")
    assert (pair["gaga_members"], pair["refseq_members"], pair["shared_assembly"]) == (
        "1",
        "2",
        "yes",
    )
    loci = {
        (r["gaga_genes"], r["refseq_genes"], r["class"]) for r in rows(out / "locus_comparison.tsv")
    }
    assert loci == {("g1;g2", "GeneID:11", "split_in_gaga"), ("", "GeneID:12", "refseq_only")}
    queue = {(r["reason"], r["item"]) for r in rows(out / "step9_queue.tsv")}
    assert ("refseq_only_locus", "GeneID:12") in queue


def test_names_vs_homology_lists_refseq_names(tmp_path):
    root, out, _ = pipeline(tmp_path)
    tables.main(["--root", str(root), "--out-dir", str(out)])
    names = {r["protein"]: (r["product"], r["status"]) for r in rows(out / "names_vs_homology.tsv")}
    assert names == {
        "XP_1.1": ("venom allergen 3", "included"),
        "XP_2.1": ("venom allergen 5-like", "included"),
    }


def test_outputs_byte_identical_on_rerun(tmp_path):
    def digest(out):
        return {
            str(p.relative_to(out)): hashlib.sha256(p.read_bytes()).hexdigest()
            for p in sorted(out.rglob("*"))
            if p.is_file()
        }

    root, out, _ = pipeline(tmp_path / "a")
    tables.main(["--root", str(root), "--out-dir", str(out)])
    root2, out2, _ = pipeline(tmp_path / "b")
    tables.main(["--root", str(root2), "--out-dir", str(out2)])
    assert digest(out) == digest(out2)


def _queue_with(tmp_path, monkeypatch, shared: bool, fragment: bool):
    if fragment:  # g1_i1 (and its shorter isoform) cover under 80% of the CAP model
        domains = dict(fx.DOMAINS)
        domains["GAGA-0001__gaga__g1_i1"] = [("PF00188", 1, 60, 126, 20, 90)]
        monkeypatch.setattr(fx, "DOMAINS", domains)
    root, out, _ = pipeline(tmp_path)
    if not shared:
        fx.tsv(
            root / "results/s01_download/genome_comparison.tsv",
            [{"dataset_id": "GAGA-0001", "refseq_accession": "GCF_000000001.1",
              "status": "compared", "pct_gaga_bp_identical": "0.0"}],
        )  # fmt: skip
    assert tables.main(["--root", str(root), "--out-dir", str(out)]) == 0
    return {(r["reason"], r["item"]) for r in rows(out / "step9_queue.tsv")}


def test_refseq_surplus_in_a_different_assembly_goes_to_step9(tmp_path, monkeypatch):
    queue = _queue_with(tmp_path, monkeypatch, shared=False, fragment=False)
    assert {("refseq_surplus", "XP_1.1"), ("refseq_surplus", "XP_2.1")} <= queue
    assert not any(reason == "refseq_only_locus" for reason, _ in queue)


def test_gaga_fragment_beside_complete_refseq_goes_to_step9(tmp_path, monkeypatch):
    assert ("fragment_in_gaga", "g1_i1") in _queue_with(tmp_path, monkeypatch, False, True)


def test_gaga_fragment_in_a_shared_locus_goes_to_step9(tmp_path, monkeypatch):
    assert ("fragment_in_gaga", "g1_i1") in _queue_with(tmp_path, monkeypatch, True, True)


def test_family_edge_without_support_label_does_not_crash(tmp_path):
    unlabelled = fx.TREE[: -len(")0.980);")] + "));"
    root, out, code = pipeline(tmp_path, unlabelled)
    assert code == 0
    [summary] = rows(out / "ag5/family.tsv")
    assert summary["defining_support"] == "" and summary["weakly_supported"] == "yes"
    rules = {r["protein"]: r["rule"] for r in rows(out / "ag5/candidates.tsv")}
    assert "no support label" in rules["g1_i1"]


def test_family_summary_names_the_support_measure(tmp_path):
    _, out, code = pipeline(tmp_path)
    assert code == 0
    [summary] = rows(out / "ag5/family.tsv")
    assert summary["support_measure"] == "SH-like (FastTree)"
    assert (summary["defining_support"], summary["min_support"]) == ("0.98", "0.95")
    assert summary["weakly_supported"] == "no"
    rules = {r["protein"]: r["rule"] for r in rows(out / "ag5/candidates.tsv")}
    assert rules["g1_i1"] == "in the anchored clade (defining SH-like support 0.98)"


def test_iqtree_family_is_judged_by_ufboot(tmp_path):
    ufboot = fx.TREE.replace("1.000", "100").replace("0.990", "99").replace("0.980", "97")
    _, out, code = pipeline(tmp_path, ufboot, method="iqtree")
    assert code == 0
    [summary] = rows(out / "ag5/family.tsv")
    assert summary["support_measure"] == "UFBoot (IQ-TREE)"
    assert (summary["defining_support"], summary["min_support"]) == ("97.0", "95.0")
    assert summary["weakly_supported"] == "no"
    rules = {r["protein"]: r["rule"] for r in rows(out / "ag5/candidates.tsv")}
    assert rules["g1_i1"] == "in the anchored clade (defining UFBoot support 97)"
    for name in ("exploratory.treefile", "exploratory.log", "exploratory.iqtree", "tree_input.aln"):
        assert (out / "ag5" / name).is_file(), name
    assert not (out / "ag5/tree_input.trimmed.aln").exists()


def test_unknown_tree_method_stops(tmp_path):
    with pytest.raises(ValueError, match="exploratory_method"):
        pipeline(tmp_path, method="raxml")


HALF_DOMAIN = [("PF00188", 1, 60, 126, 20, 90)]  # 60 of 126 model positions: coverage 0.476


def test_member_below_the_bar_is_a_fragment(tmp_path, monkeypatch):
    monkeypatch.setitem(fx.DOMAINS, "GAGA-0001__refseq__XP_2.1", HALF_DOMAIN)
    _, out, code = pipeline(tmp_path)
    assert code == 0
    [summary] = rows(out / "ag5/family.tsv")
    assert summary["complete_domain_coverage"] == "0.8"  # 0.8 x the in-anchors' 1.0
    flags = {r["protein"]: r["flags"] for r in rows(out / "ag5/candidates.tsv")}
    assert flags["XP_2.1"] == "fragment"


def test_complete_domain_bar_follows_the_weakest_in_anchor(tmp_path, monkeypatch):
    # P1, a complete protein, covers 63 of 126 positions; an out-anchor's coverage is ignored.
    monkeypatch.setitem(fx.DOMAINS, "GAGA-0001__refseq__XP_2.1", HALF_DOMAIN)
    weak = {"P1": [("PF00188", 1, 63, 126, 20, 90)], "H1": [("PF00188", 1, 10, 126, 20, 30)]}
    _, out, code = pipeline(tmp_path, anchor_domains=weak)
    assert code == 0
    [summary] = rows(out / "ag5/family.tsv")
    assert summary["complete_domain_coverage"] == "0.4"
    flags = {r["protein"]: r["flags"] for r in rows(out / "ag5/candidates.tsv")}
    assert flags["XP_2.1"] == ""


def test_in_anchor_without_the_family_domain_stops(tmp_path):
    with pytest.raises(ValueError, match="in-anchor P2"):
        pipeline(tmp_path, anchor_domains={"P2": [("PF08562", 1, 40, 50, 200, 240)]})
