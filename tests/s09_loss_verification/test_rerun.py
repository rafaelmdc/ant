"""The one triggered rerun (s09 rerun.py)."""

import pytest

from tests.s09_loss_verification.test_loci9 import Model, load

rerun = load("rerun")


def missed(sample="yes", scaffold="NW_1.1", start="184", family="pla1", protein="MK"):
    return {"locus": "A__gaga__L0001", "dataset_id": "A", "source": "gaga", "sample": sample,
            "family": family, "scaffold": scaffold, "start": start, "protein": protein}  # fmt: skip


def test_every_sample_copy_is_taken_and_named_by_its_place():
    rows = rerun.copies([missed(), missed(sample="no"), missed(start="900")])
    assert [r["name"] for r in rows] == ["A__genome__NW_1.1_184", "A__genome__NW_1.1_900"]


def test_two_copies_with_one_name_are_an_error():
    with pytest.raises(SystemExit, match="A__genome__NW_1.1_184"):
        rerun.copies([missed(), missed()])


def test_no_sample_copy_means_no_rerun(tmp_path, capsys):
    table = tmp_path / "missed_copies.tsv"
    table.write_text("locus\tdataset_id\tsample\nx\tA\tno\n")
    assert rerun.main(["trigger", str(table)]) == 3
    assert "no rerun" in capsys.readouterr().out
    table.write_text("locus\tdataset_id\tsample\nx\tA\tno\ny\tB\tyes\n")
    assert rerun.main(["trigger", str(table)]) == 0


def model(cds, strand, protein):
    return Model("q", "s", cds[0][0], cds[-1][1], strand, tuple(cds), 9, 1, 2, 2, 0, 0, protein)


def test_the_coding_sequence_is_spliced_on_either_strand():
    #        1234567890123456
    genome = "CCATGGTTTTAAACAT"
    assert rerun.spliced(genome, model([(3, 5), (12, 14)], "+", "MK")) == "ATGAAC"
    assert rerun.spliced("TTATTTCCCCATCC", model([(1, 6), (11, 12)], "-", "MK")) == "ATAAATAA"


def test_a_sequence_that_does_not_encode_the_protein_is_an_error():
    with pytest.raises(SystemExit, match="A__genome__x"):
        rerun.check_encodes("A__genome__x", "ATGAAA", "MR")
    rerun.check_encodes("A__genome__x", "ATGAAATAA", "MK")


def test_the_new_copies_must_be_in_every_alignment_and_tree(tmp_path):
    good, bad = tmp_path / "a.fna", tmp_path / "b.nwk"
    good.write_text(">A__genome__x\nAAA\n>B__gaga__1\nAAA\n")
    bad.write_text("(B__gaga__1:1,C__gaga__1:1);\n")
    rerun.check_present(["A__genome__x"], [good])
    with pytest.raises(SystemExit, match="b.nwk"):
        rerun.check_present(["A__genome__x"], [good, bad])


def robust(branch, event, r, highest, family="ag5"):
    return {"family": family, "event": event, "branch": branch, "robust": str(r),
            "max": str(highest), "depends_on": ""}  # fmt: skip


def test_robust_counts_are_compared_per_branch_where_they_differ():
    before = [robust("B1", "losses", 3, 4), robust("B2", "losses", 1, 1)]
    after = [robust("B1", "losses", 3, 4), robust("B3", "losses", 1, 2)]
    rows = rerun.branch_changes(before, after, {"B1": "x", "B2": "y", "B3": "z"})
    assert [(r["branch"], r["robust"], r["rerun_robust"]) for r in rows] == [
        ("B2", "1", "0"), ("B3", "0", "1")]  # fmt: skip
    assert rows[1]["label"] == "z" and rows[0]["rerun_max"] == "0"


def test_the_summary_sets_the_rerun_beside_the_main_result():
    before = [robust("B1", "losses", 3, 4), robust("B1", "duplications", 2, 2)]
    after = [robust("B1", "losses", 2, 4), robust("B1", "duplications", 3, 3)]
    rows = {(r["family"], r["item"]): (r["main"], r["rerun"]) for r in rerun.summary_rows(
        before, after, {"ag5": ["midpoint"]}, {"ag5": ["midpoint", "outgroup"]},
        {"ag5": (128, 129)}, "B1")}  # fmt: skip
    assert rows[("ag5", "copies")] == (128, 129)
    assert rows[("ag5", "roots")] == ("midpoint", "midpoint,outgroup")
    assert rows[("ag5", "robust losses")] == (3, 2)
    assert rows[("ag5", "robust duplications")] == (2, 3)
    assert rows[("ag5", "Formicinae stem: losses, robust/highest")] == ("3/4", "2/4")
