"""Tests for the run checks of s07_species_tree (checks.py)."""

import importlib.util
import json

from tests.conftest import ROOT

_spec = importlib.util.spec_from_file_location(
    "s07_checks", ROOT / "scripts/s07_species_tree/checks.py"
)
checks = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(checks)

TREE = "(O,((A,B),(C,D)));"


def results(tmp_path, *, concat=TREE, root_ok="True", n_concat=2):
    out = tmp_path / "results"
    (out / "rooted").mkdir(parents=True)
    (out / "taxa.tsv").write_text("dataset_id\trole\n" + "".join(
        f"{t}\t{'outgroup' if t == 'O' else 'ant'}\n" for t in "ABCDO"))  # fmt: skip
    for name in ("astral.tre", "rooted/concat.tre", "rooted/astral.tre"):
        (out / name).write_text(TREE + "\n")
    (out / "concat.treefile").write_text(concat + "\n")
    (out / "selected.txt").write_text("g1\ng2\ng3\n")
    (out / "used.txt").write_text("g1\ng2\n")
    (out / "excluded.tsv").write_text("gene\treason\ng3\t10 sites < 50\n")
    (out / "concat_genes.txt").write_text("".join(f"g{i}\n" for i in range(1, n_concat + 1)))
    (out / "rooting.tsv").write_text(
        f"tree\toutgroups\toutgroup_is_one_side\nconcat\t1\t{root_ok}\nastral\t1\tTrue\n"
    )
    (out / "comparison.tsv").write_text("a\tb\tshared_taxa\trf\trf_normalised\n"
                                        "concat\tastral\t5\t0\t0.0\nconcat\tgaga\t4\t0\t0.0\n"
                                        "astral\tgaga\t4\t0\t0.0\n")  # fmt: skip
    (out / "decision.tsv").write_text("trees\treason\nconcat\tsame\n")
    run = tmp_path / "run"
    run.mkdir()
    (run / "provenance.json").write_text(json.dumps({"status": "success", "git_dirty": False}))
    return out, run


def failed(rows):
    return [r["check"] for r in rows if r["pass"] == "no"]


def test_checks_pass_on_a_consistent_run(tmp_path):
    out, run = results(tmp_path)
    assert failed(checks.run_checks(out, run, concat_genes=2)) == []


def test_checks_catch_a_missing_taxon_a_bad_root_and_a_wrong_gene_count(tmp_path):
    out, run = results(tmp_path, concat="(O,((A,B),C));", root_ok="False", n_concat=1)
    bad = failed(checks.run_checks(out, run, concat_genes=2))
    assert any("concat.treefile" in c for c in bad)
    assert any("root" in c for c in bad)
    assert any("concatenation" in c for c in bad)
