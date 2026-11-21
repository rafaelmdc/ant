"""Tests for scripts/s03_homologs/checks.py on the tiny s03 repository."""

import importlib.util
import json
import sys

from tests.conftest import ROOT
from tests.s03_homologs import fixture as fx
from tests.s03_homologs.test_candidates import pipeline, tables

sys.path.insert(0, str(ROOT / "scripts/s03_homologs"))
spec = importlib.util.spec_from_file_location("s03_checks", ROOT / "scripts/s03_homologs/checks.py")
checks = importlib.util.module_from_spec(spec)
spec.loader.exec_module(checks)


def finished_run(tmp_path, status="success", dirty=False):
    root, out, code = pipeline(tmp_path)
    assert code == 0
    assert tables.main(["--root", str(root), "--out-dir", str(out)]) == 0
    run = tmp_path / "run"
    run.mkdir()
    (run / "provenance.json").write_text(json.dumps({"status": status, "git_dirty": dirty}))
    return root, out, run


def by_check(rows):
    return {(r["family"], r["check"]): r for r in rows}


def test_checks_pass_on_a_good_run(tmp_path):
    root, _, run = finished_run(tmp_path)
    report = tmp_path / "checks.tsv"
    assert checks.main(["--root", str(root), "--run", str(run), "--out", str(report)]) == 0
    rows = by_check(checks.context.read_tsv(report))
    assert rows[("ag5", "in-anchors inside the family")]["pass"] == "yes"
    assert rows[("ag5", "family FASTA = included members of analysed datasets")]["pass"] == "yes"
    assert rows[("ag5", "hits with status included")]["pass"] == "info"


def test_known_model_must_be_included(tmp_path):
    root, out, _ = finished_run(tmp_path)
    ctx = checks.context.load(root)
    known = {"ag5": ("ref", "GAGA-0001", "XP_1.1")}
    rows = by_check(checks.family_checks(ctx, out, "ag5", known))
    assert rows[("ag5", "S. invicta RefSeq model of ref (XP_1.1)")]["pass"] == "yes"
    known = {"ag5": ("ref", "GAGA-0001", "g5_i1")}  # a GAGA protein, so not a RefSeq hit
    rows = by_check(checks.family_checks(ctx, out, "ag5", known))
    assert rows[("ag5", "S. invicta RefSeq model of ref (g5_i1)")]["pass"] == "no"


def test_out_anchor_inside_the_family_fails(tmp_path):
    root, out, run = finished_run(tmp_path)
    (out / "ag5/exploratory.treefile").write_text(fx.BAD_TREE + "\n")
    report = tmp_path / "checks.tsv"
    assert checks.main(["--root", str(root), "--run", str(run), "--out", str(report)]) == 1
    rows = by_check(checks.context.read_tsv(report))
    assert rows[("ag5", "out-anchors outside the family")]["pass"] == "no"
    assert "H2" in rows[("ag5", "out-anchors outside the family")]["observed"]


def test_dirty_run_fails(tmp_path):
    _, _, run = finished_run(tmp_path, dirty=True)
    [row] = checks.run_checks(run)
    assert row["pass"] == "no"
