"""Annotation overlap, family test and class of a locus (s09 classify.py)."""

import gzip

import pytest

from tests.s09_loss_verification.test_loci9 import Model, load, loci9

classify = load("classify")
Gene = classify.Gene
P = {"min_coverage": 0.8, "edge_bp": 1000}


def locus(start=5000, end=5600, strand="+", scaffold="s", cds=None, qstart=1, qend=100, fs=0, st=0):
    m = Model("q", scaffold, start, end, strand, cds or ((start, end),), 90, qstart, qend, 100,
              fs, st, "MKL")  # fmt: skip
    return loci9.Locus(m, ("q",))


def gene(name, status, *cds, scaffold="s", strand="+"):
    return Gene(name, scaffold, strand, tuple(cds), status)


def test_a_locus_on_a_member_gene_is_annotated():
    genes = [gene("g1", "member", (5100, 5200)), gene("g2", "other", (5550, 5700))]
    assert classify.annotation(locus(), genes) == ("member", ("g1",))


def test_excluded_and_other_genes_are_told_apart():
    assert classify.annotation(locus(), [gene("g", "excluded:not_secreted", (5100, 5200))]) == (
        "excluded:not_secreted", ("g",))  # fmt: skip
    assert classify.annotation(locus(), [gene("g", "other", (5100, 5200))]) == ("other", ("g",))


def test_the_other_strand_another_scaffold_and_an_intron_do_not_count():
    genes = [gene("a", "member", (5100, 5200), strand="-"),
             gene("b", "member", (5100, 5200), scaffold="t")]  # fmt: skip
    assert classify.annotation(locus(), genes) == ("none", ())
    spliced = locus(cds=((5000, 5050), (5500, 5600)))
    assert classify.annotation(spliced, [gene("c", "other", (5100, 5400))]) == ("none", ())


def test_an_excluded_gene_is_named_before_an_unrelated_one():
    genes = [gene("o", "other", (5100, 5200)), gene("x", "excluded:outside_clade", (5300, 5400))]
    assert classify.annotation(locus(), genes)[0] == "excluded:outside_clade"


SUBJECTS = {"m1": "member", "m2": "member", "r1": "reject", "u1": "undetermined"}


def call(*best):
    return classify.family_call(list(best), SUBJECTS)


def test_the_best_hit_decides_the_family():
    assert call(("m1", 200.0), ("r1", 150.0)) == "family"
    assert call(("r1", 200.0), ("m1", 150.0)) == "not_family"
    assert call(("u1", 200.0), ("m1", 150.0)) == "undetermined"


def test_a_tie_with_anything_else_is_undetermined():
    assert call(("m1", 200.0), ("r1", 200.0)) == "undetermined"
    assert call(("m1", 200.0), ("u1", 200.0)) == "undetermined"
    assert call(("m1", 200.0), ("m2", 200.0), ("r1", 10.0)) == "family"


def test_no_hit_is_undetermined():
    assert call() == "undetermined"


def test_an_unknown_subject_is_an_error():
    with pytest.raises(KeyError):
        call(("x", 10.0))


def test_nearest_copies_keep_ties_and_only_the_tree_copies():
    best = [("m1", 200.0), ("m2", 200.0), ("c1", 250.0), ("m3", 100.0)]
    assert classify.nearest(best, {"m1", "m2", "m3"}) == {"m1", "m2"}
    assert classify.nearest([("c1", 10.0)], {"m1"}) == set()


LENGTHS, GAPS = {"s": 100000}, {"s": []}


def test_a_whole_gene_is_intact():
    assert classify.status(locus(), GAPS, LENGTHS, P) == ("intact", 0)


def test_a_frameshift_or_a_stop_is_broken_and_counted():
    assert classify.status(locus(fs=1), GAPS, LENGTHS, P) == ("broken", 1)
    assert classify.status(locus(st=1, fs=1), GAPS, LENGTHS, P) == ("broken", 2)


def test_an_incomplete_locus_is_unresolved():
    assert classify.status(locus(qstart=30), GAPS, LENGTHS, P) == ("unresolved", 0)


def test_an_incomplete_locus_is_unresolved_near_an_end_or_a_gap():
    near_end = locus(start=500, end=900, qstart=50)
    assert classify.status(near_end, GAPS, LENGTHS, P)[0] == "unresolved"
    assert classify.status(locus(), {"s": [(5700, 5800)]}, LENGTHS, P)[0] == "intact"
    assert classify.near_edge(locus(), {"s": [(6000, 6100)]}, LENGTHS, 1000)
    assert not classify.near_edge(locus(), {"s": [(7000, 7100)]}, LENGTHS, 1000)
    assert classify.near_edge(locus(start=99300, end=99900), GAPS, LENGTHS, 1000)


def test_a_broken_locus_beside_a_gap_is_still_unresolved():
    cut = locus(fs=1, qstart=40)
    assert classify.status(cut, {"s": [(4500, 4900)]}, LENGTHS, P) == ("unresolved", 1)


def test_gaga_genes_take_their_coding_sequence_from_their_mrnas(tmp_path):
    f = tmp_path / "g.gff3.gz"
    lines = ["gene\t1\t90\t.\t-\t.\tID=g1;", "mRNA\t1\t90\t.\t-\t.\tID=g1_i1;Parent=g1;a",
             "CDS\t1\t30\t.\t-\t0\tID=c;Parent=g1_i1;a",
             "CDS\t61\t90\t.\t-\t0\tParent=g1_i1"]  # fmt: skip
    f.write_bytes(gzip.compress("".join(f"s\tx\t{x}\n" for x in lines).encode()))
    assert classify.gff_genes(f, "gaga", {"g1": "member"}) == [
        gene("g1", "member", (1, 30), (61, 90), strand="-")]  # fmt: skip


def test_refseq_genes_are_keyed_by_gene_id_and_unlisted_ones_are_other(tmp_path):
    f = tmp_path / "g.gff.gz"
    f.write_bytes(
        gzip.compress(
            b"s\tG\tCDS\t1\t30\t.\t+\t0\tID=cds-X;Parent=rna-1;Dbxref=GeneID:7,Genbank:X\n"
            b"s\tG\tCDS\t50\t80\t.\t+\t0\tID=cds-Y;Parent=rna-2;Dbxref=GeneID:8,Genbank:Y\n"
        )
    )
    found = classify.gff_genes(f, "refseq", {"GeneID:7": "excluded:no_domain"})
    assert [(g.name, g.status) for g in found] == [("GeneID:7", "excluded:no_domain"),
                                                  ("GeneID:8", "other")]  # fmt: skip


def test_gene_statuses_prefer_member_and_skip_other_isoforms():
    rows = [{"dataset_id": "A", "source": "gaga", "gene": "g1", "status": "included"},
            {"dataset_id": "A", "source": "gaga", "gene": "g1", "status": "excluded:other_isoform"},
            {"dataset_id": "A", "source": "gaga", "gene": "g2", "status": "excluded:no_domain"},
            {"dataset_id": "B", "source": "gaga", "gene": "g3", "status": "included"}]  # fmt: skip
    assert classify.gene_statuses(rows, "A", "gaga") == {"g1": "member", "g2": "excluded:no_domain"}
