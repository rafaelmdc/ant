from pathlib import Path

import pytest
from antpipe import params

from tests.conftest import ROOT, run_module

FIXTURE = "[global]\nseed = 7\n\n[s05_gene_trees]\nufboot = 1000\n"


@pytest.fixture
def params_file(tmp_path: Path) -> Path:
    path = tmp_path / "params.toml"
    path.write_text(FIXTURE)
    return path


def test_get_dotted_key(params_file):
    assert params.get("s05_gene_trees.ufboot", params_file) == 1000


def test_get_unknown_key_raises(params_file):
    with pytest.raises(KeyError, match="unknown parameter: s05_gene_trees.nope"):
        params.get("s05_gene_trees.nope", params_file)


def test_cli_prints_list_space_joined():
    result = run_module("antpipe.params", "get", "s04_alignment.trimal_modes")
    assert result.returncode == 0, result.stderr
    assert result.stdout.strip() == "none gappyout automated1"


def test_cli_unknown_key_exits_2():
    result = run_module("antpipe.params", "get", "s05_gene_trees.nope")
    assert result.returncode == 2
    assert "s05_gene_trees.nope" in result.stderr


def test_real_params_file_has_required_keys():
    real = ROOT / "config" / "params.toml"
    expected = {
        "s02_busco_qc.lineage": "hymenoptera_odb10",
        "s02_busco_qc.datasets_version": "odb10",
        "s02_busco_qc.min_complete_pct": 90.0,
        "s03_homologs.blastp_evalue": 1e-5,
        "s05_gene_trees.min_ufboot": 95,
        "s05_gene_trees.min_alrt": 80,
        "s06_codon_signal.model": "MFP",
        "s06_codon_signal.ufboot": 1000,
        "s06_codon_signal.alrt": 1000,
        "s07_species_tree.min_taxon_occupancy": 1.0,
        "s08_reconciliation.notung_threshold": 50,
        "s08_reconciliation.notung_costdup": 1.5,
        "s08_reconciliation.notung_costloss": 1.0,
        "s08_reconciliation.notung_maxtrees": 1000,
        "s08_reconciliation.generax_model": "GTR+G",
        "s08_reconciliation.generax_rec_model": "UndatedDL",
        "s08_reconciliation.generax_spr_radius": 5,
        "s08_reconciliation.rooting_constraint": "ant_copies_monophyletic",
        "s08_reconciliation.parallel": 4,
        "s09_loss_verification.region_gap": 20000,
        "s09_loss_verification.region_flank": 5000,
        "s09_loss_verification.miniprot_args": ["--outs=0", "-p", "0", "-N", "1000"],
        "s09_loss_verification.locus_overlap": 0.3,
        "s09_loss_verification.min_coverage": 0.8,
        "s09_loss_verification.edge_bp": 1000,
        "s09_loss_verification.gap_run": 10,
        "s09_loss_verification.family_evalue": 1e-5,
        "s09_loss_verification.min_sensitivity": 0.9,
        "s09_loss_verification.cluster_max_genes": 5,
        "s09_loss_verification.searches": 4,
        "s09_loss_verification.threads": 1,
        "s10b_ancestral_states.stochastic_maps": 500,
        "s10b_ancestral_states.iqtree_threads": 4,
        "s10b_ancestral_states.strong": 0.95,
        "s10b_ancestral_states.likely": 0.70,
        "s10b_ancestral_states.aic_tie": 2,
        "s10b_ancestral_states.fit_starts": 4,
    }
    for key, value in expected.items():
        assert params.get(key, real) == value, key
    assert isinstance(params.get("global.seed", real), int)
    assert isinstance(params.get("global.threads", real), int)
