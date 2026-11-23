"""GeneRax input, output and failures (s08 generax.py)."""

import importlib.util
import subprocess
import sys

import pytest

from tests.conftest import ROOT, has_env

S08 = ROOT / "scripts/s08_reconciliation"


def load(name):
    spec = importlib.util.spec_from_file_location(f"s08_{name}", S08 / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


generax, branches = load("generax"), load("branches")

COUNTS = (
    "species_label, speciations, duplications, losses, transfers, presence, origination\n"
    "B005, 2, 1, 0, 0, 1, 1\nS03, 0, 0, 1, 0, 0, 0\nS04, 1, 0, 0, 0, 1, 0\n"
)


def test_parse_reads_copies_from_the_speciations_column():
    assert generax.parse(COUNTS)["B005"] == {"duplications": 1, "losses": 0, "copies": 2}
    assert generax.parse(COUNTS)["S03"] == {"duplications": 0, "losses": 1, "copies": 0}


def test_transfers_are_an_error():  # UndatedDL has none
    with pytest.raises(ValueError, match="transfer"):
        generax.parse(COUNTS.replace("S04, 1, 0, 0, 0", "S04, 1, 0, 0, 2"))


def test_an_unknown_table_layout_is_an_error():
    with pytest.raises(ValueError, match="columns"):
        generax.parse(COUNTS.replace("speciations, duplications", "duplications, speciations"))


@pytest.mark.parametrize("model", ["part.txt", "GTR+G, p1 = 1-300"])
def test_a_partition_is_refused_not_ignored(tmp_path, model):
    (tmp_path / "part.txt").write_text("GTR+G, p1 = 1-300\n")
    with pytest.raises(ValueError, match="partition"):
        generax.model_name(str(tmp_path / model) if model.endswith(".txt") else model)


def test_one_model_is_accepted():
    assert generax.model_name("GTR+G") == "GTR+G"


@pytest.mark.parametrize(
    "log",
    [
        "Error in family ag5: Cannot read alignment file",
        "WARNING!!! Found 1 invalid families (they will be discarded from the analysis)",
    ],
)
def test_a_discarded_family_is_named(log):
    with pytest.raises(ValueError, match="ag5"):
        generax.check_log(log, "ag5")


def test_a_clean_log_passes():
    generax.check_log("Filtering invalid families...\nEnd of GeneRax execution\n", "ag5")


def test_an_unfinished_run_is_an_error():
    with pytest.raises(ValueError, match="ag5"):
        generax.check_log("Filtering invalid families...\n", "ag5")


def prepared(tmp_path, copies=("A__g__1", "B__g__1", "C__g__1")):
    b = branches.Branches({"concat": "((A,B),C);"})
    tree, aln = tmp_path / "t.nwk", tmp_path / "a.fna"
    tree.write_text("(A__g__1:1,(B__g__1:1,C__g__1:1)99/98:0.5);\n")
    aln.write_text("".join(f">{c}\nACGT\n" for c in copies))
    generax.prepare("ag5", tree, aln, b, "concat", "GTR+G", tmp_path / "in")
    return tmp_path / "in"


def test_prepare_writes_only_safe_names(tmp_path):
    d = prepared(tmp_path)
    for f in ("families.txt", "mapping.txt", "gene.nwk", "aln.fna", "species.nwk"):
        assert "__" not in (d / f).read_text().replace(str(d), ""), f
    assert "99/98" not in (d / "gene.nwk").read_text()
    assert (d / "mapping.txt").read_text().splitlines()[0] == "g001_S01 S01"
    assert "- ag5" in (d / "families.txt").read_text()


def test_prepare_refuses_an_alignment_with_other_copies(tmp_path):
    with pytest.raises(ValueError, match="alignment"):
        prepared(tmp_path, copies=("A__g__1", "B__g__1"))


@pytest.mark.skipif(not has_env("ant-generax"), reason="needs ant-generax")
def test_generax_counts_the_loss_in_a_species_without_copies(tmp_path):
    subprocess.run([sys.executable, S08 / "generax_toy.py", tmp_path / "toy"], check=True)
    run = subprocess.run(
        ["bash", "-c", 'source scripts/lib/common.sh && in_env ant-generax generax "$@"', "x",
         "-f", tmp_path / "toy/missing.families", "-s", tmp_path / "toy/species.nwk", "-r",
         "UndatedDL", "--geneSearchStrategy", "SPR", "--seed", "1", "-p", tmp_path / "out"],
        cwd=ROOT, check=True, capture_output=True, text=True,
    )  # fmt: skip
    generax.check_log(run.stdout, "f")
    found = generax.parse((tmp_path / "out/reconciliations/f_speciesEventCounts.txt").read_text())
    assert {s: found[s]["copies"] for s in "ABCDEFGH"} == {
        **dict.fromkeys("ABEFGH", 2), "C": 0, "D": 1}  # fmt: skip
    assert found["C"]["losses"] == 1 and sum(v["losses"] for v in found.values()) == 2
