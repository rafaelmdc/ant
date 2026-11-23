"""Tests for the run checks of s06_codon_signal (checks.py)."""

import importlib.util
import json

import pytest

from tests.conftest import ROOT

_spec = importlib.util.spec_from_file_location(
    "s06_checks", ROOT / "scripts/s06_codon_signal/checks.py"
)
checks = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(checks)

COPIES = ["GAGA-0001__gaga__g1_i1", "GAGA-0002__gaga__g2_i1", "GCF_9.1__refseq__XP_1.1"]


@pytest.fixture
def run(tmp_path):
    """A finished toy run: ag5 is consistent, pla1's codon alignment is 3 nt short."""
    out, s04 = tmp_path / "results/s06_codon_signal", tmp_path / "results/s04_alignment"
    star = "(" + ",".join(COPIES) + ");\n"
    for family, codon in (("ag5", "ATGCTG"), ("pla1", "ATG")):
        d, a = out / family, s04 / family
        d.mkdir(parents=True)
        a.mkdir(parents=True)
        (d / "cds_match.tsv").write_text(
            "name\tstatus\tmismatched_codons\tkept\n"
            + "".join(f"{n}\texact\t0\tyes\n" for n in COPIES)
        )
        (d / "codon_gappyout.fna").write_text("".join(f">{n}\n{codon}\n" for n in COPIES))
        for tree in ("ml_nt", "ml_nt12"):
            (d / f"{tree}.treefile").write_text(star)
        (a / "names.tsv").write_text(
            "safe\tname\n" + "".join(f"t{i}\t{n}\n" for i, n in enumerate(COPIES, 1))
        )
        (a / "gappyout.aln").write_text("".join(f">t{i}\nML\n" for i in range(1, 4)))
    header = "family\tdata\tspecies_tree\tshare\tshare_min\tshare_max\n"
    shares = {"aa": "0.3\t0.3\t0.3", "nt": "0.2\t0.2\t0.2", "nt12": "0.25\t0.2\t0.4"}
    (out / "comparison.tsv").write_text(header + "".join(
        f"{f}\t{d}\t{t}\t{shares[d]}\n" for f in ("ag5", "pla1") for d in ("aa", "nt", "nt12")
        for t in ("concat", "astral")))  # fmt: skip
    (out / "decision.tsv").write_text("family\tdata\treason\nag5\taa\tr\npla1\taa\tr\n")
    taxa = tmp_path / "taxa.tsv"
    taxa.write_text("dataset_id\tspecies\tsubfamily\trole\n" + "".join(
        f"{n.split('__')[0]}\tx\tMyrmicinae\tant\n" for n in COPIES))  # fmt: skip
    run_dir = tmp_path / "run"
    run_dir.mkdir()
    (run_dir / "provenance.json").write_text(json.dumps({"status": "success", "git_dirty": False}))
    return out, s04, taxa, run_dir


def _by_check(rows):
    return {r["check"]: r for r in rows}


def test_a_consistent_family_passes_and_a_short_codon_alignment_fails(run):
    out, s04, taxa, run_dir = run
    rows = _by_check(checks.run_checks(out, s04, taxa, run_dir))
    assert rows["run succeeded from a clean tree"]["pass"] == "yes"
    assert rows["ag5: codon alignment = 3 x gappyout columns"]["pass"] == "yes"
    assert rows["pla1: codon alignment = 3 x gappyout columns"]["pass"] == "no"
    assert rows["ag5: copies in the codon alignment = kept copies"]["pass"] == "yes"
    assert rows["ag5: nucleotide trees hold the codon alignment's copies"]["pass"] == "yes"
    assert rows["ag5: every copy's species is in the species trees"]["pass"] == "yes"
    assert rows["comparison rows = families x 3 data types x 2 species trees"]["pass"] == "yes"
    assert rows["decision: one row per family"]["pass"] == "yes"
    assert rows["ag5: decision the same at every tied root"]["observed"] == "yes"


def test_a_copy_missing_from_a_nucleotide_tree_fails(run):
    out, s04, taxa, run_dir = run
    (out / "ag5/ml_nt12.treefile").write_text("(" + ",".join(COPIES[:2]) + ");\n")
    rows = _by_check(checks.run_checks(out, s04, taxa, run_dir))
    assert rows["ag5: nucleotide trees hold the codon alignment's copies"]["pass"] == "no"
