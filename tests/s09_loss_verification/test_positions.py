"""Sensitivity control and gene positions (s09 controls.py, positions.py)."""

from tests.s09_loss_verification.test_classify import gene
from tests.s09_loss_verification.test_loci9 import Hit, Model, Region, load

controls, positions = load("controls"), load("positions")


def model(start, end, query, strand="+", scaffold="s"):
    return Model(query, scaffold, start, end, strand, ((start, end),), 90, 1, 100, 100, 0, 0, "M")


def test_a_copy_found_only_by_its_own_species_is_not_recovered():
    members = [gene("g1", "member", (100, 200)), gene("g2", "member", (500, 600))]
    models = [model(100, 200, "A__gaga__1"), model(520, 600, "B__gaga__1")]
    everywhere = [Region("R1", "s", 1, 1000)]
    assert controls.recovered(models, members, "A", everywhere) == {"g2"}
    assert controls.recovered(models, members, "C", everywhere) == {"g1", "g2"}


def test_a_model_outside_the_held_out_regions_recovers_nothing():
    members = [gene("g1", "member", (100, 200)), gene("g2", "member", (500, 600))]
    models = [model(100, 200, "B__gaga__1"), model(520, 600, "B__gaga__1")]
    assert controls.recovered(models, members, "A", [Region("R1", "s", 1, 300)]) == {"g1"}
    assert controls.recovered(models, members, "A", [Region("R1", "t", 1, 900)]) == set()
    assert controls.recovered(models, members, "A", [Region("R1", "s", 150, 900)]) == {"g2"}


def test_held_out_regions_are_opened_by_the_familys_other_species_only():
    family = {"A__gaga__1": "ag5", "B__gaga__1": "ag5", "B__gaga__2": "pla1"}
    hits = [Hit("A__gaga__1", "s", 100, 200), Hit("B__gaga__1", "s", 500000, 500100),
            Hit("B__gaga__2", "s", 900000, 900100)]  # fmt: skip
    found = controls.held_out_regions(hits, "A", "ag5", family, {"s": 1000000}, 20000, 5000)
    assert [(r.start, r.end) for r in found] == [(495000, 505100)]


def test_the_other_strand_does_not_recover_a_copy():
    assert controls.recovered([model(100, 200, "B__gaga__1", "-")],
                              [gene("g1", "member", (100, 200))], "A",
                              [Region("R1", "s", 1, 1000)]) == set()  # fmt: skip


def test_the_family_rate_is_compared_with_the_minimum():
    rows = [{"family": "ag5", "copies": 10, "recovered": 9},
            {"family": "pla1", "copies": 10, "recovered": 8}]  # fmt: skip
    found = {r["family"]: r for r in controls.rates(rows, 0.9)}
    assert (found["ag5"]["rate"], found["ag5"]["passes"]) == (0.9, "yes")
    assert found["pla1"]["passes"] == "no"


def scaffold(n_between):
    genes = [gene("c1", "member", (100, 200))]
    genes += [gene(f"o{i}", "other", (1000 * (i + 1), 1000 * (i + 1) + 50))
              for i in range(n_between)]  # fmt: skip
    return genes + [gene("c2", "member", (90000, 90100), strand="-")]


def test_five_genes_between_copies_make_a_cluster_and_six_do_not():
    assert positions.clusters(scaffold(5), {"c1", "c2"}, 5) == [("c1", "c2")]
    assert positions.clusters(scaffold(6), {"c1", "c2"}, 5) == []


def test_copies_on_different_scaffolds_never_cluster():
    genes = [gene("c1", "member", (1, 9)), gene("c2", "member", (1, 9), scaffold="t")]
    assert positions.clusters(genes, {"c1", "c2"}, 5) == []


def test_a_chain_of_neighbours_is_one_cluster():
    genes = [gene(f"c{i}", "member", (100 * i, 100 * i + 50)) for i in (1, 2, 3)]
    assert positions.clusters(genes, {"c1", "c2", "c3"}, 5) == [("c1", "c2", "c3")]


def test_n50_and_the_distance_to_the_scaffold_end():
    assert positions.n50([10, 8, 4, 2]) == 8
    assert positions.end_distance(gene("c", "member", (40, 60)), {"s": 100}) == 39


def test_cherries_of_the_gene_tree_are_sister_pairs():
    tree = "((a__g__1:1,a__g__2:1)99/99:1,(b__g__1:1,(c__g__1:1,c__g__2:1):1):1,d__g__1:1);"
    assert positions.cherries(tree) == {frozenset({"a__g__1", "a__g__2"}),
                                        frozenset({"c__g__1", "c__g__2"})}  # fmt: skip
