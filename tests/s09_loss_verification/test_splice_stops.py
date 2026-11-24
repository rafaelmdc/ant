"""Post hoc check: in-frame stops at splice boundaries (s09 splice_stops.py)."""

import csv

from tests.s09_loss_verification.test_loci9 import Model, load

splice = load("splice_stops")


def model(protein, cds, strand="+"):
    return Model("q", "s", cds[0][0], cds[-1][1], strand, tuple(cds), 90, 1, 100, 100, 0,
                 protein.count("*"), protein)  # fmt: skip


def test_a_stop_within_two_codons_of_a_boundary_is_at_the_boundary():
    two = [(1, 30), (101, 160)]  # exon boundary after codon 10
    assert splice.stop_kind(model("A" * 9 + "*" + "A" * 20, two), 0) == "stop at splice boundary"
    assert splice.stop_kind(model("A" * 11 + "*" + "A" * 18, two), 0) == "stop at splice boundary"
    assert splice.stop_kind(model("A" * 14 + "*" + "A" * 15, two), 0) == "stop inside exon"


def test_the_boundary_is_counted_from_the_start_of_the_protein_on_the_minus_strand():
    cds = [(1, 60), (101, 130)]  # minus strand: the first exon is 101-130, 10 codons
    assert splice.stop_kind(model("A" * 9 + "*" + "A" * 20, cds, "-"), 0) == (
        "stop at splice boundary")  # fmt: skip


def test_one_stop_away_from_a_boundary_is_enough_to_stay_inside():
    two = [(1, 30), (101, 160)]
    assert splice.stop_kind(model("A" * 9 + "*" + "AAAA*" + "A" * 15, two), 0) == (
        "stop inside exon")  # fmt: skip


def test_single_exon_models_have_no_boundary_and_frameshifts_come_first():
    assert splice.stop_kind(model("AA*A", [(1, 12)]), 0) == "stop inside exon"
    assert splice.stop_kind(model("AA*A", [(1, 6), (51, 56)]), 2) == "frameshift"


def locus(name, coverage_end, nearest="B__gaga__1"):
    return {"locus": name, "dataset_id": "A", "family": "ag5", "qstart": "1",
            "qend": str(coverage_end), "qlen": "100", "nearest": nearest}  # fmt: skip


def loss(branch, statuses, sisters, verdict="verified"):
    return {"family": "ag5", "method": "m", "species_tree": "t", "root": "r", "branch": branch,
            "verdict": verdict, "statuses": statuses, "sister_copies": sisters}  # fmt: skip


def test_without_the_stop_a_complete_locus_is_intact_and_a_partial_one_unresolved():
    assert splice.class_without_stop(locus("L1", 80), 0.8) == "intact"
    assert splice.class_without_stop(locus("L1", 79), 0.8) == "unresolved"


def test_only_the_losses_of_its_lineage_with_the_species_a_pseudogene_would_change():
    losses = [loss("B1", "A=pseudogene", "B__gaga__1"), loss("B2", "A=pseudogene", "C__gaga__1"),
              loss("B3", "A=deleted", "B__gaga__1")]  # fmt: skip
    [r] = splice.affected(locus("L1", 100), losses, "intact")
    assert (r["branch"], r["verdict"], r["verdict_without_stop"]) == ("B1", "verified", "refuted")
    [r] = splice.affected(locus("L1", 20), losses, "unresolved")
    assert r["verdict_without_stop"] == "unresolved"
    other = [loss("B1", "A=pseudogene,D=unresolved", "B__gaga__1", "unresolved")]
    assert (
        splice.affected(locus("L1", 100), other, "intact")[0]["verdict_without_stop"] == "refuted"
    )


def test_tables_are_written(tmp_path):
    splice.write(tmp_path, "t", ["a", "b"], [{"a": 1, "b": 2}])
    with (tmp_path / "t.tsv").open(newline="") as handle:
        assert list(csv.DictReader(handle, delimiter="\t")) == [{"a": "1", "b": "2"}]
