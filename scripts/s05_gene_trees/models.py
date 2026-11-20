"""ModelFinder's best model, translated for MrBayes (PDR, Steps 4-5 rules). Standard library only.

ModelFinder is restricted to models MrBayes can also run (params iqtree_mset, iqtree_mrate,
iqtree_mfreq), so the translation is exact; anything else stops the step with the model named.
"""

import re
from pathlib import Path

# IQ-TREE matrix -> MrBayes aamodelpr name (MrBayes 3.2.9 `help prset`).
MATRICES = {
    "LG": "lg", "WAG": "wag", "JTT": "jones", "Dayhoff": "dayhoff", "VT": "vt",
    "Blosum62": "blosum", "cpREV": "cprev", "rtREV": "rtrev", "Poisson": "poisson",
}  # fmt: skip
GAMMA = re.compile(r"G\d*")


def mrbayes_model(iqtree_model: str) -> tuple[str, str]:
    """'LG+I+G4' -> ('lg', 'invgamma'). Raises ValueError for what MrBayes cannot run."""
    matrix, *parts = iqtree_model.split("+")
    if matrix not in MATRICES:
        raise ValueError(f"no MrBayes matrix for {iqtree_model}")
    other = [p for p in parts if p != "I" and not GAMMA.fullmatch(p)]
    if other:
        raise ValueError(f"MrBayes cannot run {iqtree_model}: {'+'.join(other)}")
    inv, gamma = "I" in parts, any(GAMMA.fullmatch(p) for p in parts)
    rates = {(False, False): "equal", (True, False): "propinv", (False, True): "gamma",
             (True, True): "invgamma"}[(inv, gamma)]  # fmt: skip
    return MATRICES[matrix], rates


def best_model(iqtree_report: Path) -> str:
    match = re.search(r"Best-fit model according to \w+: (\S+)", iqtree_report.read_text())
    if not match:
        raise ValueError(f"no best-fit model in {iqtree_report}")
    return match.group(1)
