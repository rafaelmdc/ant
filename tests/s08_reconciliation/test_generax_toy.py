"""The simulated family that the GeneRax checks run on (scripts/s08_reconciliation)."""

import subprocess
import sys

from tests.conftest import ROOT

TOY = ROOT / "scripts/s08_reconciliation/generax_toy.py"


def test_the_missing_family_lacks_both_copies_of_c_and_one_of_d(tmp_path):
    subprocess.run([sys.executable, TOY, tmp_path], check=True)
    copies = {line.split()[0] for line in (tmp_path / "missing.map").read_text().splitlines()}
    assert copies == {f"{s}{n}" for s in "ABCDEFGH" for n in (1, 2)} - {"C1", "C2", "D2"}
    tree = (tmp_path / "missing.nwk").read_text()
    assert all(c in tree for c in copies) and "C1" not in tree and "D2" not in tree


def test_the_toy_is_the_same_every_time(tmp_path):
    for d in ("a", "b"):
        subprocess.run([sys.executable, TOY, tmp_path / d], check=True)
    assert (tmp_path / "a/full.fna").read_text() == (tmp_path / "b/full.fna").read_text()
