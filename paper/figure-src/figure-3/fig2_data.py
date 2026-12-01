"""Data layer for Figure 2 (v2): splits, support and AU tests from the committed ANT step-5 outputs."""

import csv
import re
from pathlib import Path

from Bio import Phylo

ANT = Path(__file__).resolve().parents[3]
S05 = ANT / "docs/reports/s05_gene_trees"
TREES = {  # column key -> (file, support kind)
    "gappyout": ("ml_gappyout.treefile", "ml"),
    "untrimmed": ("ml_untrimmed.treefile", "ml"),
    "automated1": ("ml_automated1.treefile", "ml"),
    "bayes": ("bayes.con.tre", "pp"),
    "nj": ("nj.treefile", "bs"),
}


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def tips_table(fam):
    return {r["tip"]: r for r in read_tsv(S05 / f"figures/fig_2/{fam}_tips.tsv")}


def support_of(clade, kind):
    """Return dict of support values for an internal clade (0-100 scale)."""
    raw = clade.name if clade.name else clade.confidence
    if kind == "ml":
        m = re.fullmatch(r"([\d.]+)/([\d.]+)", str(raw or ""))
        return {"alrt": float(m[1]), "ufboot": float(m[2])} if m else {}
    if raw is None or str(raw) == "NA":  # phangorn NA = in no bootstrap tree = 0
        return {"value": 0.0}
    v = float(raw)
    return {"value": v * 100 if kind == "pp" else v}


def canon(side, all_tips):
    other = all_tips - side
    return min(side, other, key=lambda s: (len(s), sorted(s)))


def splits(tree, kind):
    all_tips = frozenset(t.name for t in tree.get_terminals())
    out = {}
    for c in tree.get_nonterminals():
        side = frozenset(t.name for t in c.get_terminals())
        if 1 < len(side) < len(all_tips) - 1:
            key = canon(side, all_tips)
            s = support_of(c, kind)
            if (
                key not in out or s
            ):  # root edge appears twice in rooted views; keep the labelled one
                out[key] = s
    return all_tips, out


def load_family(fam):
    trees, sp = {}, {}
    for col, (fn, kind) in TREES.items():
        t = Phylo.read(S05 / f"trees/{fam}/{fn}", "newick")
        trees[col] = t
        all_tips, sp[col] = splits(t, kind)
    return trees, all_tips, sp


def resolved(s):
    return bool(s) and s["ufboot"] >= 95 and s["alrt"] >= 80


def robust(key, sp):
    return resolved(sp["gappyout"].get(key)) and key in sp["bayes"] and key in sp["nj"]


def cell(key, col, sp):
    """Support shown in a matrix cell (0-100) or None if the split is absent."""
    if key not in sp[col]:
        return None
    s = sp[col][key]
    return s["ufboot"] if "ufboot" in s else s.get("value", 0.0)


def au_table(fam):
    return {
        r["hypothesis"]: float(r["p_au"])
        for r in read_tsv(S05 / f"tables/{fam}/au.tsv")
        if r["hypothesis"] != "ml"
    }


def clade_file(name, tips):
    keys = {(r["species"], r["protein"]) for r in read_tsv(ANT / f"config/au_clades/{name}.tsv")}
    return frozenset(t for t, r in tips.items() if (r["species"], r["protein"]) in keys)
