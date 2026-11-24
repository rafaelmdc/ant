"""tblastn regions, miniprot models and loci (s09 loci9.py)."""

import importlib.util
import subprocess
import sys

import pytest

from tests.conftest import ROOT, has_env

S09 = ROOT / "scripts/s09_loss_verification"


def load(name):
    spec = importlib.util.spec_from_file_location(f"s09_{name}", S09 / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[f"s09_{name}"] = module
    spec.loader.exec_module(module)
    return module


loci9 = load("loci9")
Hit, Region, Model = loci9.Hit, loci9.Region, loci9.Model


def test_tblastn_hits_are_read_on_either_strand():
    text = "q\ts1\t1\t50\t900\t1049\t1e-20\t200\nq\ts1\t1\t50\t2000\t1851\t1e-9\t80\n"
    assert loci9.parse_tblastn(text) == [Hit("q", "s1", 900, 1049), Hit("q", "s1", 1851, 2000)]


def test_hits_within_the_gap_join_and_get_flanks():
    hits = [Hit("q", "s1", 6000, 6100), Hit("q", "s1", 8000, 8100), Hit("p", "s1", 60000, 60100)]
    found = loci9.regions(hits, {"s1": 62000}, gap=20000, flank=5000)
    assert [(r.scaffold, r.start, r.end) for r in found] == [("s1", 1000, 13100),
                                                             ("s1", 55000, 62000)]  # fmt: skip


def test_regions_that_meet_after_their_flanks_stay_one_each_and_unique():
    hits = [Hit("q", "s1", 5000, 5100), Hit("q", "s1", 30000, 30100)]
    found = loci9.regions(hits, {"s1": 99999}, gap=20000, flank=15000)
    assert len(found) == 1  # overlapping after their flanks: one region, so no locus is found twice


def test_region_names_are_safe_and_unique():
    hits = [Hit("q", "sc|1:x", 100, 200), Hit("q", "sc|2", 100, 200)]
    names = [r.name for r in loci9.regions(hits, {"sc|1:x": 999, "sc|2": 999}, 10, 10)]
    assert names == ["R00001", "R00002"]


GFF = """##gff-version 3
##PAF\tq1\t100\t10\t100\t+\tR00001\t5000\t1000\t1400\t270\t270\t0\tAS:i:500\tms:i:510\tnp:i:90\tfs:i:1\tst:i:2\tcg:Z:90M
##STA\tMKL*
R00001\tminiprot\tmRNA\t1001\t1400\t500\t+\t.\tID=MP1;Target=q1 11 100
R00001\tminiprot\tCDS\t1001\t1100\t200\t+\t0\tParent=MP1;Target=q1 11 40
R00001\tminiprot\tCDS\t1301\t1400\t300\t+\t0\tParent=MP1;Target=q1 41 100
"""


def test_models_are_in_genome_coordinates_with_their_defects():
    [m] = loci9.parse_miniprot(GFF, [Region("R00001", "s1", 2001, 7000)])
    assert (m.scaffold, m.start, m.end, m.strand) == ("s1", 3001, 3400, "+")
    assert m.cds == ((3001, 3100), (3301, 3400))
    assert (m.query, m.qstart, m.qend, m.qlen, m.score) == ("q1", 11, 100, 100, 500)
    assert (m.frameshifts, m.stops, m.protein) == (1, 2, "MKL")


def model(start, end, score, query="q1", strand="+", scaffold="s1"):
    return Model(
        query, scaffold, start, end, strand, ((start, end),), score, 1, 100, 100, 0, 0, "M"
    )


def test_overlapping_models_on_one_strand_are_one_locus_with_the_best_score():
    [locus] = loci9.merge([model(100, 400, 50), model(120, 420, 90, "q2")], 0.3)
    assert (locus.model.query, locus.queries) == ("q2", ("q1", "q2"))


def test_opposite_strands_are_two_loci():
    assert len(loci9.merge([model(100, 400, 50), model(100, 400, 60, strand="-")], 0.3)) == 2


def test_models_that_barely_overlap_are_two_loci():
    assert len(loci9.merge([model(100, 400, 50), model(395, 700, 60)], 0.3)) == 2


def test_an_intron_is_not_an_overlap():
    outer = Model("q", "s1", 100, 900, "+", ((100, 200), (800, 900)), 90, 1, 60, 60, 0, 0, "M")
    assert len(loci9.merge([outer, model(400, 600, 50)], 0.3)) == 2


def whole(start, end, score, query, qend=100, strand="+", scaffold="s"):
    return Model(query, scaffold, start, end, strand, ((start, end),), score, 1, qend, 100, 0, 0,
                 "M")  # fmt: skip


def test_a_model_over_two_whole_genes_is_set_aside_and_each_gene_is_a_locus():
    big = whole(100, 2000, 900, "two_domains")
    one, two = whole(100, 900, 400, "q1"), whole(1200, 2000, 380, "q2")
    kept, aside = loci9.set_aside([big, one, two], 0.8)
    assert kept == [one, two] and aside == [(big, 2)]
    assert [x.model.query for x in loci9.merge(kept, 0.3)] == ["q1", "q2"]


def test_a_model_is_kept_unless_two_separate_whole_models_lie_inside_it():
    big = whole(100, 2000, 900, "big")
    one = whole(100, 900, 400, "q1")
    for other in (whole(800, 2000, 380, "overlaps"), whole(1200, 2000, 380, "partial", qend=79),
                  whole(1200, 2001, 380, "outside"), whole(1200, 2000, 380, "minus", strand="-"),
                  whole(1200, 2000, 380, "elsewhere", scaffold="t")):  # fmt: skip
        assert loci9.set_aside([big, one, other], 0.8)[1] == [], other.query
    edge = whole(1200, 2000, 380, "at the bar", qend=80)
    assert loci9.set_aside([big, one, edge], 0.8)[1] == [(big, 2)]


def test_the_control_leaves_out_the_species_own_queries():
    found = loci9.without_queries([model(1, 9, 5, "A__gaga__1"), model(1, 9, 5, "B__gaga__1")], "A")
    assert [m.query for m in found] == ["B__gaga__1"]


@pytest.mark.skipif(not has_env("ant-phylo"), reason="needs ant-phylo")
def test_every_kind_of_locus_is_found_by_the_real_tools(tmp_path):
    subprocess.run([sys.executable, S09 / "generate_toy.py", tmp_path], check=True)
    script = """source scripts/lib/common.sh
in_env ant-phylo makeblastdb -in "$1/genome.fa" -dbtype nucl -out "$1/db" >/dev/null
in_env ant-phylo tblastn -query "$1/query.faa" -db "$1/db" -evalue 1e-5 \
  -outfmt "6 qseqid sseqid qstart qend sstart send evalue bitscore" >"$1/tblastn.tsv"
ant_py scripts/s09_loss_verification/loci9.py regions "$1/tblastn.tsv" "$1/genome.fa" 20000 5000 \
  "$1/regions.tsv" "$1/regions.fa"
in_env ant-phylo miniprot -t 1 --gff --trans --outs=0 -p 0 -N 1000 "$1/regions.fa" \
  "$1/query.faa" >"$1/miniprot.gff" 2>/dev/null
"""
    query = (tmp_path / "query.faa").read_text().split("\n", 1)[1].replace("\n", "")
    with (tmp_path / "query.faa").open("a") as handle:  # an annotated gene merging two copies
        handle.write(f"\n>two_copies\n{query}{query}\n")
    subprocess.run(["bash", "-c", script, "x", tmp_path], cwd=ROOT, check=True)
    regions = loci9.read_regions(tmp_path / "regions.tsv")
    models = loci9.parse_miniprot((tmp_path / "miniprot.gff").read_text(), regions)
    merged = [x for x in loci9.merge(models, 0.3) if x.model.scaffold == "tandem"]
    assert len(merged) == 1 and merged[0].model.query == "two_copies"
    loci = loci9.merge(loci9.set_aside(models, 0.8)[0], 0.3)
    found = {}
    for x in loci:
        found.setdefault(x.model.scaffold, []).append(x.model)
    assert {k: len(v) for k, v in found.items()} == {
        "intact": 1, "fs": 1, "stop": 1, "edge": 1, "gap": 1, "tandem": 2}  # fmt: skip
    assert (found["fs"][0].frameshifts, found["stop"][0].stops) == (1, 1)
    assert (found["intact"][0].frameshifts, found["intact"][0].stops) == (0, 0)
    assert abs(found["intact"][0].start - 5001) <= 3
    first, second = sorted(found["tandem"], key=lambda m: m.start)
    assert second.start - first.end > 2500
