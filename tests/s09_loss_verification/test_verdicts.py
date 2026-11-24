"""Species statuses, loss verdicts and branch verdicts (s09 verdicts.py)."""

from tests.s09_loss_verification.test_loci9 import load

verdicts = load("verdicts")

LINEAGE = frozenset({"m1", "m2"})


def locus(status="intact", call="family", annotation="none", nearest=("m1",), family="ag5"):
    return {"family": family, "status": status, "call": call, "annotation": annotation,
            "nearest": frozenset(nearest)}  # fmt: skip


def status(*loci):
    return verdicts.species_status(list(loci), "ag5", LINEAGE)


def test_no_locus_is_deleted():
    assert status() == "deleted"


def test_an_intact_locus_of_the_lineage_is_an_annotation_miss():
    assert status(locus()) == "annotation_miss"


def test_an_intact_locus_of_another_lineage_does_not_bear_on_the_loss():
    assert status(locus(nearest=("m9",))) == "deleted"


def test_a_tie_that_reaches_the_lineage_bears_on_it():
    assert status(locus(nearest=("m9", "m2"))) == "unresolved"


def test_broken_is_a_pseudogene_and_intact_outranks_it():
    assert status(locus("broken")) == "pseudogene"
    assert status(locus("broken"), locus()) == "annotation_miss"


def test_undetermined_and_excluded_loci_leave_the_loss_unresolved():
    assert status(locus(call="undetermined")) == "unresolved"
    assert status(locus(annotation="excluded:not_secreted")) == "unresolved"
    assert status(locus("unresolved")) == "unresolved"
    assert status(locus("broken"), locus(call="undetermined")) == "pseudogene"


def test_an_undetermined_locus_on_an_annotated_gene_of_the_lineage_counts():
    x = {"annotation": "excluded:not_secreted", "call": "undetermined"}
    assert status(locus(**x)) == "unresolved"
    assert status(locus(**x, nearest=("m9", "m2"))) == "unresolved"
    assert status(locus(**x, nearest=("m9",))) == "deleted"
    assert status(locus(annotation="other", call="undetermined")) == "unresolved"
    assert status(locus(annotation="excluded:outside_clade", call="not_family")) == "deleted"
    assert status(locus(annotation="member", call="undetermined")) == "deleted"


def test_a_not_family_locus_and_another_family_do_not_count():
    assert status(locus(call="not_family")) == "deleted"
    assert status(locus(family="pla1")) == "deleted"


def test_an_annotated_member_is_not_a_missed_copy():
    assert status(locus(annotation="member")) == "deleted"


def test_loss_verdicts():
    v = verdicts.loss_verdict
    assert v({"A": "deleted", "B": "pseudogene"}) == "verified"
    assert v({"A": "deleted", "B": "unresolved"}) == "unresolved"
    assert v({"A": "unresolved", "B": "annotation_miss"}) == "refuted"


def branch(*per_analysis, robust=1):
    return verdicts.branch([list(x) for x in per_analysis], robust)


def test_a_branch_counts_the_lowest_verified_and_at_most_its_robust_count():
    assert branch(["verified", "verified"], ["verified"], robust=1)["verified"] == 1
    assert branch(["verified"] * 3, ["verified"] * 2, robust=2)["verified"] == 2
    assert branch(["verified"], ["refuted"], robust=1)["verified"] == 0


def test_analyses_that_disagree_are_ambiguous():
    assert branch(["verified"], ["refuted"])["ambiguous"] == "yes"
    assert branch(["verified"], ["verified"])["ambiguous"] == "no"
    assert branch(["refuted", "verified"], ["verified", "refuted"])["ambiguous"] == "no"


def test_an_analysis_without_the_loss_verifies_none_there():
    assert branch(["verified"], [])["verified"] == 0
