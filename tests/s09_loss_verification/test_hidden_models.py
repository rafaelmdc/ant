"""Post hoc check: intact models hidden behind a broken or incomplete locus (s09)."""

from tests.s09_loss_verification.test_classify import gene
from tests.s09_loss_verification.test_loci9 import Model, load

hidden = load("hidden_models")


def model(start, end, query="q", score=90, fs=0, qend=100, strand="+"):
    return Model(query, "s", start, end, strand, ((start, end),), score, 1, qend, 100, fs, 0, "MK")


def locus(status="broken", annotation="none", call="family", m=None):
    return {"locus": "L1", "dataset_id": "A", "family": "ag5", "status": status, "sample": "yes",
            "annotation": annotation, "call": call}, m or model(100, 400, fs=1)  # fmt: skip


def test_only_unannotated_loci_of_the_family_or_undetermined_are_looked_at():
    assert hidden.looked_at(locus()[0]) and hidden.looked_at(locus(call="undetermined")[0])
    assert hidden.looked_at(locus("unresolved")[0])
    for x in (locus("intact"), locus(annotation="member"), locus(call="not_family")):
        assert not hidden.looked_at(x[0])
    assert not hidden.looked_at({**locus()[0], "sample": "no"})


def test_an_intact_model_in_the_same_place_is_hidden_and_the_best_is_first():
    rep = model(100, 400, "rep", fs=1, score=95)
    whole, better = model(120, 400, "a", score=80), model(110, 400, "b", score=85)
    others = [whole, better, model(110, 400, "broken", fs=1), model(110, 400, "part", qend=79),
              model(110, 400, "minus", strand="-"), model(390, 900, "barely")]  # fmt: skip
    assert hidden.intact(rep, [rep, *others], [], 0.8, 0.3) == [better, whole]


def test_a_model_on_an_annotated_gene_is_not_hidden():
    rep, whole = model(100, 400, "rep", fs=1), model(120, 400, "a")
    assert hidden.intact(rep, [rep, whole], [gene("g", "other", (300, 350), scaffold="s")], 0.8,
                         0.3) == []  # fmt: skip


KINDS = {"B__gaga__g1_i1": "undetermined", "B__gaga__g1_i2": "member", "C__gaga__x_i1": "reject"}
GENES = {"B__gaga__g1_i1": ("B", "gaga", "g1"), "B__gaga__g1_i2": ("B", "gaga", "g1"),
         "C__gaga__x_i1": ("C", "gaga", "x")}  # fmt: skip


def test_isoforms_of_a_member_gene_count_as_members_at_the_gene_level():
    by_gene = hidden.gene_kinds(KINDS, GENES)
    assert by_gene == {"B__gaga__g1_i1": "member", "B__gaga__g1_i2": "member",
                       "C__gaga__x_i1": "reject"}  # fmt: skip


def loss(statuses, sisters, verdict="unresolved"):
    return {"family": "ag5", "method": "m", "species_tree": "t", "root": "r", "branch": "B1",
            "verdict": verdict, "statuses": statuses, "sister_copies": sisters}  # fmt: skip


def test_the_losses_of_the_lineage_would_be_refuted():
    losses = [loss("A=unresolved,D=deleted", "m1,m2"), loss("A=unresolved", "m9"),
              loss("D=deleted", "m1")]  # fmt: skip
    [r] = hidden.affected("A", "ag5", {"m1"}, losses)
    assert (r["branch"], r["verdict"], r["verdict_with_model"]) == ("B1", "unresolved", "refuted")
    assert hidden.affected("A", "ag5", {"m1", "m9"}, losses) == []
