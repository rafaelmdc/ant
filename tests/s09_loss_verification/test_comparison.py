"""GAGA against RefSeq, and Step 3's queue (s09 comparison.py)."""

import pytest

from tests.s09_loss_verification.test_loci9 import load

comparison = load("comparison")


def locus(status="intact", call="family", annotation="none", genes=(), top=("X",), span=(100, 200),
          scaffold="s", strand="+"):  # fmt: skip
    return {"family": "ag5", "status": status, "call": call, "annotation": annotation,
            "genes": tuple(genes), "top": frozenset(top), "scaffold": scaffold, "start": span[0],
            "end": span[1], "strand": strand}  # fmt: skip


def verdict(klass, loci, n_gaga=1, n_refseq=0):
    return comparison.locus_verdict(klass, loci, n_gaga, n_refseq)


def test_a_refseq_only_copy_that_is_intact_is_a_gaga_miss():
    assert verdict("refseq_only", [locus()], 0, 1) == "refseq_right"


def test_a_refseq_only_copy_without_a_family_locus_is_not_one():
    assert verdict("refseq_only", [], 0, 1) == "gaga_right"
    assert verdict("refseq_only", [locus(call="not_family")], 0, 1) == "gaga_right"
    assert verdict("refseq_only", [locus("broken")], 0, 1) == "gaga_right"


def test_a_gaga_only_copy_mirrors_it():
    assert verdict("gaga_only", [locus()]) == "gaga_right"
    assert verdict("gaga_only", [locus("broken")]) == "refseq_right"


def test_unclear_evidence_is_unresolved():
    assert verdict("gaga_only", [locus("unresolved")]) == "unresolved"
    assert verdict("gaga_only", [locus(call="undetermined")]) == "unresolved"
    assert verdict("refseq_only", [locus("broken"), locus("unresolved")], 0, 1) == "unresolved"


def test_merged_and_split_go_with_the_annotation_that_has_as_many_copies():
    two = [locus(span=(100, 200)), locus(span=(300, 400))]
    assert verdict("merged_in_gaga", two, 1, 2) == "refseq_right"
    assert verdict("split_in_gaga", [locus()], 2, 1) == "refseq_right"
    assert verdict("merged_in_gaga", [locus()], 1, 2) == "gaga_right"
    assert verdict("merged_in_gaga", two + [locus(span=(500, 600))], 1, 2) == "neither"
    assert verdict("merged_in_gaga", two + [locus("unresolved")], 1, 2) == "unresolved"


def test_loci_are_found_by_span_on_the_same_strand():
    loci = [locus(span=(100, 200)), locus(span=(150, 260), strand="-"), locus(span=(900, 950))]
    assert comparison.in_span(loci, "s", "+", 180, 300) == [loci[0]]


def test_a_member_is_matched_to_loci_by_best_hit():
    loci = [locus(top=("X",)), locus(top=("X", "Y"), span=(300, 400)), locus(top=("Z",))]
    assert len(comparison.by_member(loci, "X")) == 2


def test_a_surplus_member_is_present_missed_or_absent_in_the_gaga_genome():
    s = comparison.surplus_verdict
    assert s([locus(annotation="member")]) == "annotated"
    assert s([locus()]) == "missed_by_gaga"
    assert s([locus("broken")]) == "broken_in_gaga_genome"
    assert s([]) == "not_in_gaga_genome"
    assert s([locus("unresolved")]) == "unresolved"
    assert s([locus(annotation="excluded:not_secreted")]) == "unresolved"


def test_an_absence_takes_the_best_status_of_the_unannotated_family_loci():
    a = comparison.absence
    assert a([], "ag5") == "deleted"
    assert a([locus("broken")], "ag5") == "pseudogene"
    assert a([locus("broken"), locus()], "ag5") == "annotation_miss"
    assert a([locus(call="undetermined")], "ag5") == "unresolved"
    assert a([locus(annotation="excluded:no_domain")], "ag5") == "unresolved"
    assert a([locus(annotation="excluded:no_domain", call="undetermined")], "ag5") == "unresolved"
    assert a([locus(annotation="excluded:outside_clade", call="not_family")], "ag5") == "deleted"
    assert a([locus(call="not_family"), locus(annotation="other", call="not_family")],
             "ag5") == "deleted"  # fmt: skip
    assert a([locus()], "pla1") == "deleted"


def test_labels_are_read_from_the_refseq_gff(tmp_path):
    import gzip

    f = tmp_path / "g.gff.gz"
    rows = ["s\tG\tpseudogene\t100\t200\t.\t+\t.\tID=gene-A;Dbxref=GeneID:1;pseudo=true",
            "s\tG\tCDS\t500\t600\t.\t+\t0\tDbxref=GeneID:2;product=LOW QUALITY PROTEIN: x",
            "s\tG\tCDS\t700\t800\t.\t+\t0\tDbxref=GeneID:3;product=venom"]  # fmt: skip
    f.write_bytes(gzip.compress(("\n".join(rows) + "\n").encode()))
    labels = comparison.refseq_labels(f)
    assert [(x.kind, x.start) for x in labels] == [
        ("pseudogene", 100),
        ("LOW QUALITY PROTEIN", 500),
    ]
    assert comparison.labels_on(labels, "s", "+", 150, 160) == "pseudogene"
    assert comparison.labels_on(labels, "s", "-", 150, 160) == ""


def test_an_unknown_class_is_an_error():
    with pytest.raises(ValueError, match="complex"):
        verdict("complex", [])
