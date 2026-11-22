"""The concordance-factor command of s07_species_tree scores the given tree; it does not search.

A real IQ-TREE run (ant-phylo) on a 5-taxon toy of two genes; it takes a few seconds.
"""

import random
import subprocess

import pytest

from tests.conftest import ROOT, has_env

TREE = "((a,b),(c,d),e);"  # a topology the random data would not favour by chance


def _fasta(rng, n):
    return "".join(f">{t}\n{''.join(rng.choice('ACDEFGHIKLMNPQRSTVWY') for _ in range(n))}\n"
                   for t in "abcde")  # fmt: skip


@pytest.mark.skipif(not has_env("ant-phylo"), reason="needs the ant-phylo environment")
def test_concordance_keeps_the_species_tree_topology(tmp_path):
    rng = random.Random(20261117)
    g1, g2 = _fasta(rng, 60), _fasta(rng, 60)
    super_faa = "".join(  # the two genes side by side
        f">{t}\n{a.split()[1]}{b.split()[1]}\n"
        for t, a, b in zip("abcde", g1.split(">")[1:], g2.split(">")[1:], strict=True)
    )
    (tmp_path / "super.faa").write_text(super_faa)
    (tmp_path / "species.tre").write_text(TREE + "\n")
    (tmp_path / "genetrees.nwk").write_text("((a,c),(b,d),e);\n((a,b),(c,e),d);\n")
    cmd = (f"source {ROOT}/scripts/lib/common.sh && in_env ant-phylo iqtree2 "
           f"-te {tmp_path}/species.tre -m LG+F+G4 -s {tmp_path}/super.faa "
           f"--gcf {tmp_path}/genetrees.nwk --scf 100 -T 1 -seed 20261117 "
           f"--prefix {tmp_path}/cf -quiet")  # fmt: skip
    result = subprocess.run(["bash", "-c", cmd], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    import importlib.util

    spec = importlib.util.spec_from_file_location(
        "s07_compare", ROOT / "scripts/s07_species_tree/compare.py"
    )
    compare = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(compare)
    out = (tmp_path / "cf.cf.tree").read_text()
    assert compare.rf(out, TREE)[0] == 0
    table = compare.cf_table((tmp_path / "cf.cf.stat").read_text(),
                             (tmp_path / "cf.cf.branch").read_text())  # fmt: skip
    assert frozenset({"a", "b"}) in table or frozenset({"c", "d", "e"}) in table
    assert all("gCF" in v and "sCF" in v for v in table.values())
