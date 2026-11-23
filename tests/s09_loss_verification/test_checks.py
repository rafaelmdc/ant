"""Run checks, summary and figure data of s09."""

import csv
import json

import pytest

from tests.s09_loss_verification.test_loci9 import load

checks, summary = load("checks"), load("summary")


def write(path, fields, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        out = csv.writer(handle, delimiter="\t", lineterminator="\n")
        out.writerow(fields)
        out.writerows(rows)


@pytest.fixture
def root(tmp_path):
    out = tmp_path / "results/s09_loss_verification"
    r8 = tmp_path / "docs/reports/s08_reconciliation/tables"
    write(r8 / "events.tsv", ["family", "method", "mode", "species_tree", "root", "branch",
                              "losses"],
          [["ag5", "notung", "rearranged", "concat", "midpoint", "B1", 1],
           ["ag5", "notung", "raw", "concat", "midpoint", "B1", 9]])  # fmt: skip
    write(r8 / "robust.tsv", ["family", "event", "branch", "robust", "max"],
          [["ag5", "losses", "B1", 1, 1], ["ag5", "duplications", "B1", 1, 1]])  # fmt: skip
    write(out / "losses.tsv", ["family", "method", "species_tree", "root", "branch", "verdict"],
          [["ag5", "notung", "concat", "midpoint", "B1", "verified"]])  # fmt: skip
    write(out / "branch_verdicts.tsv", ["family", "branch", "robust", "verified", "ambiguous",
                                        "unresolved_max", "refuted_max"],
          [["ag5", "B1", 1, 1, "no", 0, 0]])  # fmt: skip
    write(out / "positions.tsv", ["family", "cluster"], [["ag5", "c1"], ["ag5", "c1"], ["ag5", ""]])
    write(out / "clusters.tsv", ["family", "size", "neighbour_pairs", "sister_pairs"],
          [["ag5", 2, 1, 1]])  # fmt: skip
    write(out / "sensitivity.tsv", ["dataset_id", "family", "copies", "recovered"],
          [["A", "ag5", 2, 2]])  # fmt: skip
    write(out / "sensitivity_rates.tsv", ["family", "rate", "passes"], [["ag5", 1.0, "yes"]])
    write(out / "loci.tsv", ["locus", "dataset_id", "source", "annotation", "genes", "status",
                             "defects", "family", "call", "sample"],
          [["L1", "A", "gaga", "member", "g1", "intact", 0, "ag5", "family", "yes"],
           ["L2", "A", "gaga", "none", "", "broken", 1, "ag5", "family", "yes"],
           ["L3", "A", "gaga", "none", "", "broken", 3, "ag5", "family", "yes"]])  # fmt: skip
    write(out / "queue.tsv", ["reason", "verdict"], [["absent", "deleted"]])
    write(out / "comparison.tsv", ["class", "verdict"], [["gaga_only", "gaga_right"]])
    write(out / "surviving.tsv", ["family", "method", "species_tree", "root", "losses", "verified",
                                  "refuted", "unresolved"],
          [["ag5", "notung", "concat", "midpoint", 1, 1, 0, 0]])  # fmt: skip
    write(out / "missed_copies.tsv", ["locus", "dataset_id", "sample", "family"],
          [["L9", "A", "yes", "ag5"], ["L8", "B", "no", "ag5"]])  # fmt: skip
    write(out / "absences.tsv", ["family", "class"], [["ag5", "deleted"]])
    write(
        tmp_path / "results/s03_homologs/ag5/candidates.tsv",
        ["dataset_id", "source", "gene", "status", "role"],
        [["A", "gaga", "g1", "included", "ant"], ["A", "gaga", "g2", "included", "ant"]],
    )
    write(tmp_path / "results/s03_homologs/step9_queue.tsv", ["reason"], [["absent"]])
    write(tmp_path / "results/s03_homologs/locus_comparison.tsv", ["class"],
          [["match"], ["gaga_only"]])  # fmt: skip
    (tmp_path / "data/interim/s09_loss_verification").mkdir(parents=True)
    (tmp_path / "data/interim/s09_loss_verification/targets.tsv").write_text("A__gaga\tf\n" * 63)
    (tmp_path / "run").mkdir()
    (tmp_path / "run/provenance.json").write_text(
        json.dumps({"status": "success", "git_dirty": False})
    )
    return tmp_path


def results(root):
    return {r["check"]: r["pass"] for r in checks.run_checks(root, root / "run", ["ag5"])}


def test_a_consistent_run_passes(root):
    found = results(root)
    assert found and "no" not in found.values()


@pytest.mark.parametrize("name, find, replace", [
    ("losses", "B1\tverified", "B2\tverified"),
    ("branch_verdicts", "B1\t", "B7\t"),
    ("sensitivity", "A\tag5\t2", "A\tag5\t1"),
    ("queue", "absent\tdeleted\n", ""),
    ("comparison", "gaga_only\tgaga_right\n", ""),
])  # fmt: skip
def test_an_inconsistent_table_fails(root, name, find, replace):
    path = root / f"results/s09_loss_verification/{name}.tsv"
    assert find in path.read_text()
    path.write_text(path.read_text().replace(find, replace))
    assert "no" in results(root).values()


def test_a_genome_not_searched_fails(root):
    (root / "data/interim/s09_loss_verification/targets.tsv").write_text("A__gaga\tf\n" * 62)
    assert "no" in results(root).values()


def test_the_summary_counts_one_defect_pseudogenes_apart(root):
    rows = {r["item"]: r["value"] for r in summary.rows(root / "results/s09_loss_verification")}
    assert rows["ag5 broken loci, one defect"] == 1
    assert rows["ag5 broken loci, several defects"] == 1
    assert rows["ag5 intact missed copies in the sample"] == 1
    assert rows["ag5 robust losses verified"] == "1 of 1"
    assert rows["GAGA/RefSeq disagreements: gaga_right"] == 1


def test_the_summary_counts_clusters_and_unannotated_loci(root):
    rows = {r["item"]: r["value"] for r in summary.rows(root / "results/s09_loss_verification")}
    assert rows["ag5 tandem clusters"] == 1
    assert rows["ag5 copies in tandem clusters"] == "2 of 3"
    assert rows["ag5 neighbours in clusters that are sister copies"] == "1 of 1"
    assert rows["ag5 unannotated family loci in the sample"] == 2
    assert rows["ag5 unannotated family loci, incomplete without a verdict"] == 0
