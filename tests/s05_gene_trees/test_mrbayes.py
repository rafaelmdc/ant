"""Tests for the MrBayes side of s05_gene_trees: models.py, nexus.py, diagnostics.py."""

import importlib.util
import sys

import pytest

from tests.conftest import ROOT

STEP = ROOT / "scripts/s05_gene_trees"
sys.path.insert(0, str(STEP))


def _load(name):
    spec = importlib.util.spec_from_file_location(name, STEP / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


models, nexus, diagnostics = _load("models"), _load("nexus"), _load("diagnostics")

SETTINGS = {"nruns": 2, "nchains": 4, "samplefreq": 500, "diagnfreq": 5000,
            "burninfrac": 0.25, "stopval": 0.01, "nperts": 5}  # fmt: skip


@pytest.mark.parametrize("iqtree, expected", [
    ("LG+I+G4", ("lg", "invgamma")), ("WAG+G4", ("wag", "gamma")), ("JTT", ("jones", "equal")),
    ("Blosum62+I", ("blosum", "propinv")), ("cpREV+G4", ("cprev", "gamma")),
])  # fmt: skip
def test_models_translate_to_mrbayes(iqtree, expected):
    assert models.mrbayes_model(iqtree) == expected


@pytest.mark.parametrize("iqtree", ["WAG+R4", "LG+F+G4", "mtREV+G4", "LG+I+R3"])
def test_models_mrbayes_cannot_run_stop_the_step(iqtree):
    with pytest.raises(ValueError, match=iqtree.replace("+", r"\+")):
        models.mrbayes_model(iqtree)


def test_best_model_is_read_from_the_iqtree_report(tmp_path):
    report = tmp_path / "ml.iqtree"
    report.write_text("...\nBest-fit model according to BIC: WAG+I+G4\n...\n")
    assert models.best_model(report) == "WAG+I+G4"


def test_nexus_has_the_agreed_settings():
    records = [("t0001", "MKC-"), ("t0002", "MKCA"), ("t0003", "MRCA")]
    start = "((t0001:0.1,t0002:0.2)95.3/100:0.1,t0003:0.3);"
    text = nexus.nexus(records, start, ("lg", "invgamma"), SETTINGS, ngen=1_000_000, seed=20261117)
    for expected in ("ntax=3 nchar=4", "datatype=protein", "tree mltree = [&U] "
                     "((t0001:0.1,t0002:0.2):0.1,t0003:0.3);", "aamodelpr=fixed(lg)",
                     "rates=invgamma ngammacat=4", "ngen=1000000 nruns=2 nchains=4",
                     "stoprule=yes stopval=0.01", "nperts=5", "startvals tau=mltree V=mltree",
                     "usebeagle=yes", "seed=20261117 swapseed=20261117",
                     "sumt conformat=simple contype=allcompat"):  # fmt: skip
        assert expected in text, expected


def test_nexus_refuses_unsafe_taxon_names():
    with pytest.raises(ValueError, match="safe"):
        nexus.nexus([("GAGA-0001__gaga__g1.1", "MK")], "(a);", ("lg", "gamma"), SETTINGS, 10, 1)


CON_TRE = """#NEXUS
begin trees;
	translate
		1	t0001,
		2	t0002,
		3	t0003
		;
   tree con_all_compat = (1:4.7e-01,(2:4.8e-01,3:2.4e-01)0.987:7.6e-02);

   tree con_all_compat = (1:4.7e-01,(2:4.8e-01,3:2.4e-01):7.6e-02);
end;
"""


def test_consensus_tree_uses_names_and_keeps_probabilities(tmp_path):
    path = tmp_path / "mb.con.tre"
    path.write_text(CON_TRE)
    assert (
        nexus.read_consensus(path) == "(t0001:4.7e-01,(t0002:4.8e-01,t0003:2.4e-01)0.987:7.6e-02);"
    )


def _outputs(tmp_path, last_gen, asdsf, ess, psrf):
    prefix = tmp_path / "mb.nex"
    (tmp_path / "mb.nex.mcmc").write_text(
        "[ID: 1]\n[   Gen  --  Generation]\nGen\tSwap(1<>2)$acc_run1\tAvgStdDev(s)\tMaxStdDev(s)\n"
        f"5000\t0.5\t0.2\t0.4\n{last_gen}\t0.5\t{asdsf}\t0.1\n"
    )  # fmt: skip
    (tmp_path / "mb.nex.pstat").write_text(
        "[ID: 1]\nParameter\tMean\tVariance\tLower\tUpper\tMedian\tminESS\tavgESS\tPSRF\n"
        f"TL\t2\t0.1\t1\t3\t2\t{ess}\t{ess + 50}\t{psrf}\nalpha\t1\t0.1\t1\t2\t1\t900\t950\t1.0\n"
    )  # fmt: skip
    return str(prefix)


def test_diagnostics_a_cap_stop_is_not_convergence(tmp_path):
    result = diagnostics.read_diagnostics(_outputs(tmp_path, 1_000_000, 0.02, 400, 1.002),
                                          ngen=1_000_000, max_asdsf=0.01, min_ess=200)  # fmt: skip
    assert result == {"generations": 1_000_000, "stopped_by": "cap", "asdsf": 0.02,
                      "min_ess": 400.0, "max_psrf": 1.002, "converged": False}  # fmt: skip


def test_diagnostics_stop_rule_with_enough_ess_converges(tmp_path):
    result = diagnostics.read_diagnostics(_outputs(tmp_path, 640_000, 0.009, 250, 1.001),
                                          ngen=1_000_000, max_asdsf=0.01, min_ess=200)  # fmt: skip
    assert result["stopped_by"] == "stoprule" and result["converged"] is True


def test_diagnostics_low_ess_is_not_convergence(tmp_path):
    result = diagnostics.read_diagnostics(_outputs(tmp_path, 640_000, 0.009, 150, 1.001),
                                          ngen=1_000_000, max_asdsf=0.01, min_ess=200)  # fmt: skip
    assert result["converged"] is False
