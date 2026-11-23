"""Tests for Fig. 4 of s06_codon_signal (figure.R)."""

import subprocess

import pytest

from tests.conftest import ROOT, has_env


@pytest.mark.skipif(not has_env("ant-r"), reason="needs the ant-r environment")
def test_figure_draws_saturation_and_comparison(tmp_path):
    fig = tmp_path / "fig"
    fig.mkdir()
    pairs = [("GAGA-0001__gaga__g1_i1", "GAGA-0002__gaga__g2_i1"),
             ("GAGA-0001__gaga__g1_i1", "GCF_9.1__refseq__XP_1.1")]  # fmt: skip
    for family in ("ag5", "pla1"):
        (fig / f"saturation_{family}.tsv").write_text(
            "a\tb\tpositions\tp\tcorrected\n"
            + "".join(f"{a}\t{b}\t{k}\t0.2\t0.25\n" for a, b in pairs for k in ("12", "3"))
            + f"{pairs[0][0]}\t{pairs[1][1]}\t3\t0.7\tNA\n"
        )
    (fig / "taxa.tsv").write_text(
        "dataset_id\tspecies\tsubfamily\trole\nGAGA-0001\ta\tMyrmicinae\tant\n"
        "GAGA-0002\tb\tPonerinae\tant\nGCF_9.1\tw\tVespinae\toutgroup\n")  # fmt: skip
    fields = "family\tdata\tspecies_tree\tdeep_nodes\tdeep_duplications\tshallow_nodes\t"
    (fig / "comparison.tsv").write_text(fields + "shallow_duplications\tshare\n" + "".join(
        f"{f}\t{d}\t{t}\t4\t1\t60\t30\t0.4\n" for f in ("ag5", "pla1")
        for d in ("aa", "nt", "nt12") for t in ("concat", "astral")))  # fmt: skip
    run = subprocess.run(
        ["bash", "-c", 'source scripts/lib/common.sh && in_env ant-r Rscript "$@"', "_",
         "scripts/s06_codon_signal/figure.R", str(fig)],
        cwd=ROOT, capture_output=True, text=True)  # fmt: skip
    assert run.returncode == 0, run.stderr
    for f in ("fig_4_saturation.png", "fig_4_comparison.png", "fig_4.pdf"):
        assert (fig / f).stat().st_size > 0, f
