"""Tests for the Fig. 2 inputs of s05_gene_trees: venom.py and figure_tips.py."""

import importlib.util
import sys

from tests.conftest import ROOT

STEP = ROOT / "scripts/s05_gene_trees"
sys.path.insert(0, str(STEP))


def _load(name):
    spec = importlib.util.spec_from_file_location(name, STEP / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


venom, figure_tips = _load("venom"), _load("figure_tips")

GAGA, REFSEQ = "GAGA study annotation (ERDA)", "NCBI RefSeq"
DATASETS = {
    "NCBI-0002__gaga": {"species": "Solenopsis invicta", "subfamily": "Myrmicinae",
                        "role": "ant", "source": GAGA},
    "NCBI-0002__refseq": {"species": "Solenopsis invicta", "subfamily": "Myrmicinae",
                          "role": "refseq_comparison", "source": REFSEQ},
    "GAGA-0001__gaga": {"species": "Pogonomyrmex barbatus", "subfamily": "Myrmicinae",
                        "role": "ant", "source": GAGA},
    "GCF_9__refseq": {"species": "Vespula vulgaris", "subfamily": "Vespinae",
                      "role": "outgroup", "source": REFSEQ},
}  # fmt: skip
BLAST = (
    "P35778\tNCBI-0002__gaga__Sinv_g1_i1\t98.0\t200\t1e-90\t400\n"
    "P35778\tNCBI-0002__gaga__Sinv_g2_i1\t60.0\t200\t1e-40\t180\n"
    "P35778\tNCBI-0002__refseq__NP_1\t99.0\t210\t1e-95\t420\n"
    "P35778\tGAGA-0001__gaga__Pbar_g1_i1\t99.5\t210\t1e-99\t430\n"  # higher, other species
    "Q05110\tGCF_9__refseq__XP_1\t95.0\t200\t1e-80\t350\n"
)  # fmt: skip
ANCHORS = {"P35778": "Solenopsis invicta", "Q05110": "Vespula vulgaris"}


def test_a_venom_model_is_the_best_hit_in_each_annotation_of_the_references_species():
    rows = venom.models(venom.parse_blast(BLAST), ANCHORS, DATASETS)
    assert [(r["accession"], r["tip"]) for r in rows] == [
        ("P35778", "NCBI-0002__gaga__Sinv_g1_i1"),
        ("P35778", "NCBI-0002__refseq__NP_1"),
        ("Q05110", "GCF_9__refseq__XP_1"),
    ]
    assert rows[0]["reference"] == "Sol i 3" and rows[0]["bitscore"] == 400.0


def test_a_reference_without_a_hit_in_its_species_has_no_model():
    hits = venom.parse_blast("P35778\tGAGA-0001__gaga__Pbar_g1_i1\t99.5\t210\t1e-99\t430\n")
    assert venom.models(hits, ANCHORS, DATASETS) == []


def test_tips_carry_species_subfamily_source_and_venom_mark():
    tips = ["NCBI-0002__gaga__Sinv_g1_i1", "GAGA-0001__gaga__Pbar_g1_i1", "GCF_9__refseq__XP_1"]
    models = [{"tip": "NCBI-0002__gaga__Sinv_g1_i1", "reference": "Sol i 3"}]
    rows = figure_tips.tips(tips, DATASETS, models)
    assert rows[0] == {"tip": "NCBI-0002__gaga__Sinv_g1_i1", "species": "Solenopsis invicta",
                       "subfamily": "Myrmicinae", "role": "ant", "source": "GAGA",
                       "protein": "Sinv_g1_i1", "copy": "", "venom": "Sol i 3"}  # fmt: skip
    assert (rows[2]["role"], rows[2]["source"], rows[2]["venom"]) == ("outgroup", "RefSeq", "")


def test_a_species_copies_are_numbered_by_protein_id_and_a_single_copy_is_not():
    tips = ["NCBI-0002__gaga__Sinv_g9_i1", "GAGA-0001__gaga__Pbar_g1_i1",
            "NCBI-0002__gaga__Sinv_g10_i2", "NCBI-0002__gaga__Sinv_g2_i1"]  # fmt: skip
    rows = figure_tips.tips(tips, DATASETS, [])
    assert [(r["protein"], r["copy"]) for r in rows] == [
        ("Sinv_g9_i1", "2"),
        ("Pbar_g1_i1", ""),
        ("Sinv_g10_i2", "3"),
        ("Sinv_g2_i1", "1"),
    ]
