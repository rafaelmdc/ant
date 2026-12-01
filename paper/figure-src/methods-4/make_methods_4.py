"""Methods table 4: key resources -- every tool, version, use and citation in one place.

Versions are checked against the pinned environments of the ANT repository (envs/*.lock.txt, envs/fetch_notung.sh,
config) so the table cannot drift from what was run. Writes key-resources.tsv and key-resources.md (to paste into the
report) and methods-4.pdf (a typeset preview). Usage: python make_methods_4.py
"""

import csv
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "shared"))
from figstyle import INK, MUTED, SIZE_SMALL, export  # noqa: E402

OUT = Path(__file__).parent
ANT = Path(__file__).resolve().parents[3]
W = 160.0

# (step, resource, version, used for, reference, conda package checked against the lock files or None)
ROWS = [
    (
        "Data",
        "GAGA genome annotations",
        "–",
        "proteomes, CDS and assemblies of 50 ants",
        "Vizueta et al. 2025",
        None,
    ),
    (
        "Data",
        "NCBI RefSeq",
        "–",
        "6 ants, 4 outgroups; 13 comparison annotations",
        "O'Leary et al. 2016",
        None,
    ),
    (
        "Data",
        "UniProt (reviewed)",
        "–",
        "the eight reference proteins (Table 1)",
        "UniProt Consortium",
        None,
    ),
    (
        "Completeness",
        "BUSCO, hymenoptera_odb10",
        "6.1.0",
        "annotation completeness; single-copy genes",
        "Tegenfeldt et al. 2025; Manni et al. 2021",
        "busco",
    ),
    (
        "Homologues",
        "BLAST+ (BLASTp, tblastn)",
        "2.17.0",
        "similarity and genome searches",
        "Camacho et al. 2009",
        "blast",
    ),
    (
        "Homologues",
        "HMMER, Pfam",
        "3.4, Pfam 39.0",
        "family domains (PF00188, PF00151)",
        "Eddy 2011; Mistry et al. 2021",
        "hmmer",
    ),
    ("Homologues", "SignalP", "6.0", "signal peptides", "Teufel et al. 2022", None),
    ("Alignment", "MAFFT", "7.525", "protein alignments", "Katoh & Standley 2013", "mafft"),
    (
        "Alignment",
        "trimAl",
        "1.5.1",
        "alignment trimming",
        "Capella-Gutiérrez et al. 2009",
        "trimal",
    ),
    (
        "Trees",
        "IQ-TREE (ModelFinder, UFBoot, SH-aLRT)",
        "2.4.0",
        "ML gene, family and species trees; AU tests; concordance factors",
        "Minh et al. 2020; Kalyaanamoorthy et al. 2017; Hoang et al. 2018",
        "iqtree",
    ),
    (
        "Trees",
        "FastTree",
        "2.2.0",
        "PLA1 family-delimitation tree",
        "Price et al. 2010",
        "fasttree",
    ),
    ("Trees", "ASTRAL-III", "5.7.8", "coalescent species tree", "Zhang et al. 2018", "astral-tree"),
    ("Trees", "MrBayes", "3.2.9", "Bayesian gene trees", "Ronquist et al. 2012", "mrbayes"),
    (
        "Trees",
        "phangorn, ape (R)",
        "2.12.1, 5.8-1",
        "neighbour-joining trees; distances; parsimony",
        "Schliep 2011; Paradis & Schliep 2019",
        "r-phangorn",
    ),
    ("Codons", "PAL2NAL", "14.1", "codon alignments", "Suyama et al. 2006", "pal2nal"),
    (
        "Reconciliation",
        "Notung",
        "2.9.1.5",
        "parsimony reconciliation",
        "Chen et al. 2000; Stolzer et al. 2012",
        None,
    ),
    (
        "Reconciliation",
        "GeneRax",
        "2.1.3",
        "likelihood reconciliation (UndatedDL)",
        "Morel et al. 2020",
        "generax",
    ),
    ("Genome checks", "miniprot", "0.18", "protein-to-genome gene models", "Li 2023", "miniprot"),
    (
        "Traits",
        "phytools (R)",
        "2.5-2",
        "Mk models, stochastic character maps",
        "Revell 2024",
        "r-phytools",
    ),
    (
        "Environment",
        "R; Python, Biopython",
        "4.5.3; 3.13, 1.88",
        "analysis scripts",
        "R Core Team; Cock et al. 2009",
        "r-base",
    ),
]


def pinned():
    found = {}
    for f in (ANT / "envs").glob("*.lock.txt"):
        for line in open(f):
            m = re.search(r"/([a-z0-9][a-z0-9_.-]*?)-(\d[\w.]*)-[^/-]+\.(?:conda|tar\.bz2)", line)
            if m:
                found.setdefault(m.group(1), set()).add(m.group(2).replace("_", "-"))
    return found


def check():
    pins = pinned()
    for step, res, ver, use, ref, pkg in ROWS:
        if pkg:
            first = re.split(r"[,;]", ver)[0].strip()
            assert first in pins.get(pkg, set()), (res, ver, pins.get(pkg))
    assert (
        "7.525" in pins["mafft"]
    )  # step-3 and step-4 alignments run in ant-phylo (7.526 is BUSCO's own copy)
    assert "5.8-1" in pins["r-ape"] and "1.88" in pins["biopython"]
    assert 'VERSION="2.9.1.5"' in (ANT / "envs/fetch_notung.sh").read_text()
    cfg = "\n".join(p.read_text() for p in (ANT / "config").glob("*.toml"))
    assert "hymenoptera_odb10" in cfg and '"39.0"' in cfg


def write_text():
    head = ["Step", "Resource", "Version", "Used for", "Reference"]
    with open(OUT / "key-resources.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(head)
        for r in ROWS:
            w.writerow(r[:5])
    md = ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
    md += ["| " + " | ".join(r[:5]) + " |" for r in ROWS]
    (OUT / "key-resources.md").write_text("\n".join(md) + "\n")


def render(c):
    cols = [(2.0, "Step"), (24.0, "Resource"), (68.0, "Version"), (88.0, "Used for")]
    y = 4.0
    for x, h in cols:
        c.text(x, y, h, size=SIZE_SMALL, weight="bold")
    c.line([2.0, W - 2.0], [y + 1.4] * 2, color=INK, lw=0.6)
    y += 1.4
    prev = None
    for step, res, ver, use, ref, _ in ROWS:
        y += 3.5
        if step != prev and prev is not None:
            c.line([2.0, W - 2.0], [y - 2.6] * 2, color="#dddddd", lw=0.4)
        c.text(2.0, y, step if step != prev else "", size=SIZE_SMALL - 0.5, color=MUTED)
        c.text(24.0, y, res, size=SIZE_SMALL - 0.5)
        c.text(68.0, y, ver, size=SIZE_SMALL - 0.5)
        c.text(88.0, y, use, size=SIZE_SMALL - 0.5, color=MUTED)
        prev = step
    c.line([2.0, W - 2.0], [y + 1.6] * 2, color=INK, lw=0.6)
    return y + 2.0


def caption():
    return (
        "Table M4. Key resources. Versions are those pinned in the analysis environments; references are given in "
        "full in the reference list."
    )


if __name__ == "__main__":
    check()
    write_text()
    export(render, OUT, W, caption(), "methods-4")
