"""The numbers of the Step 7 report and its checks, against the committed tables and trees."""

import sys
from statistics import median

import pytest

from tests.conftest import ROOT, agrees, md_table, report, says, tsv

sys.path.insert(0, str(ROOT / "scripts/s03_homologs"))
from tree import leaf_names, parse_newick  # noqa: E402

TEXT = report("s07_species_tree")
BASE = "docs/reports/s07_species_tree/"
TABLES = BASE + "tables/"
TAXA = {r["dataset_id"]: r for r in tsv(TABLES + "taxa.tsv")}
ANTS = {d for d, r in TAXA.items() if r["role"] == "ant"}
SPECIES = {r["species"]: d for d, r in TAXA.items()}


def _branches(name):
    """Each split of a concordance tree (its ant-side clade as a frozenset): support, gCF, sCF."""
    tree = parse_newick((ROOT / f"{BASE}trees/{name}_cf.tre").read_text())
    everything, out = frozenset(leaf_names(tree)), {}

    def walk(n):
        for c in n.children:
            if c.children:
                side = frozenset(leaf_names(c))
                values = [x for x in str(c.label or "").split("/")]
                if len(values) == 3:
                    out[side] = out[everything - side] = tuple(map(float, values))
                walk(c)

    walk(tree)
    return out


def clade(*names):
    """The datasets of subfamilies or species."""
    out = set()
    for n in names:
        mine = {
            d
            for d, r in TAXA.items()
            if n in (r["subfamily"], r["species"]) or r["species"].startswith(n + " ")
        }
        assert mine, n
        out |= mine
    return frozenset(out)


@pytest.mark.parametrize("name", ["concat", "astral"])
def test_support_and_concordance(name):
    rows = [r for r in tsv(f"{TABLES}concordance_{name}.tsv") if r["gCF"] not in ("", "NA")]
    label = {"concat": "Concatenated", "astral": "ASTRAL"}[name]
    [shown] = [r for r in md_table(TEXT, "Tree", "Data", "Internal branches") if r[0] == label]
    support = [float(r["Label"]) for r in rows if r["Label"]]
    weak = sorted(s for s in support if s < (80 if name == "concat" else 0.95))
    gcf = [float(r["gCF"]) for r in rows]
    assert int(shown[2]) == len(rows) == 57
    low, high = (f"{weak[0]:.4g}", f"{weak[-1]:.4g}")
    assert shown[3].startswith(f"{len(weak)} with") and f"({low}–{high})" in shown[3], (low, high)
    assert shown[4] == f"{median(gcf):.0f}% ({min(gcf):.0f}–{max(gcf):.0f})"
    assert int(shown[5]) == sum(g < 50 for g in gcf)
    top = sum(s == (100 if name == "concat" else 1) for s in support)
    phrase = (
        "SH-aLRT is 100 on {} of the 57 branches" if name == "concat" else "the local PP is 1 on {}"
    )
    assert says(TEXT, phrase.format(top)) == []


def test_where_the_trees_differ():
    rows = tsv(TABLES + "conflicts.tsv")
    shown = md_table(TEXT, "Tree", "Clade (found only in this tree)")
    assert len(shown) == len(rows) == 8
    columns = ("support", "gCF", "gDF1", "gDF2", "gDFP", "sCF", "sDF1", "sDF2")
    for cells in shown:
        tree = {"Concatenated": "concat", "ASTRAL": "astral"}[cells[0]]
        match = [
            r
            for r in rows
            if r["tree"] == tree
            and all(agrees(c, r[k]) for c, k in zip(cells[2:], columns, strict=True))
        ]
        assert len(match) == 1, cells
        ids = match[0]["split"].split(",")
        taxa = {r["dataset_id"]: r for r in tsv(TABLES + "taxa.tsv")}
        held = {taxa[i]["species"].split()[0] for i in ids} | {taxa[i]["subfamily"] for i in ids}
        clade = cells[1].replace("*", "")
        if " without " in clade:  # shown from the side without the outgroups
            whole, left_out = clade.split(" without ")
            side = set(taxa) - set(ids)
            assert {taxa[i]["subfamily"] for i in side} == {whole}
            assert left_out not in {taxa[i]["species"].split()[0] for i in side}
        else:
            assert all(name in held for name in clade.split(" + ")), clade


def test_robinson_foulds_distances():
    rows = {(r["a"], r["b"]): r for r in tsv(TABLES + "comparison.tsv")}
    a = rows[("concat", "astral")]
    assert (
        says(
            TEXT,
            f"(Robinson–Foulds distance {a['rf']}, normalised {float(a['rf_normalised']):.2f})",
        )
        == []
    )
    for pair in (("concat", "gaga"), ("astral", "gaga")):
        r = rows[pair]
        assert r["shared_taxa"] == "50"
        assert says(TEXT, f"(RF {r['rf']}, normalised {float(r['rf_normalised']):.2f})") == []


def test_genes():
    used = (ROOT / TABLES / "used.txt").read_text().split()
    concat = (ROOT / TABLES / "concat_genes.txt").read_text().split()
    assert len(tsv(TABLES + "excluded.tsv")) == 0 and set(concat) <= set(used)
    assert (
        says(
            TEXT, f"{len(used):,} of the 5,991 BUSCO genes", f"sample of {len(concat)} of the genes"
        )
        == []
    )
    assert {r["n_genes"] for r in TAXA.values()} == {str(len(used))} and len(TAXA) == 60


def test_named_clades():
    concat, astral = _branches("concat"), _branches("astral")
    expected = {
        (
            "Dolichoderinae",
            "Myrmeciinae",
            "Pseudomyrmecinae",
        ): "Dolichoderinae with Myrmeciinae + Pseudomyrmecinae: gCF {}%",
        ("Myrmeciinae", "Pseudomyrmecinae"): "Myrmeciinae with Pseudomyrmecinae: {}%",
        (
            "Formicinae",
            "Myrmicinae",
            "Ectatomminae",
        ): "Formicinae with Myrmicinae + Ectatomminae: {}%",
        ("Myrmicinae", "Ectatomminae"): "Myrmicinae with Ectatomminae: {}%",
    }
    for names, phrase in expected.items():
        assert says(TEXT, phrase.format(f"{concat[clade(*names)][1]:.0f}")) == [], names
        assert clade(*names) in astral, "the same in both trees"
    pseudo = [t[clade("Pseudomyrmecinae")] for t in (concat, astral)]
    assert (
        says(
            TEXT,
            f"with gCF {pseudo[0][1]:.0f}% and sCF {min(p[2] for p in pseudo):.0f}–"
            f"{max(p[2] for p in pseudo):.0f}%",
        )
        == []
    )
    sister = [t[clade("Pseudomyrmecinae", "Myrmeciinae")] for t in (concat, astral)]
    assert (
        says(
            TEXT,
            f"SH-aLRT {sister[0][0]:.0f} and local PP {sister[1][0]:.0f} but only "
            f"{sister[0][1]:.0f}% of the gene trees",
        )
        == []
    )
    bees = [
        t[clade("Apis mellifera", "Polistes canadensis", "Vespula vulgaris")]
        for t in (concat, astral)
    ]
    assert (
        says(
            TEXT,
            f"(SH-aLRT {bees[0][0]}, local PP {bees[1][0]}, gCF {bees[0][1]:.0f}%, sCF "
            f"{bees[0][2]:.0f}%)",
        )
        == []
    )
    ants = concat[frozenset(ANTS)]
    assert says(TEXT, f"in {ants[1]:.0f}% of the gene trees") == []


def test_tree_differences_check():
    rows = tsv(BASE + "checks/tree_differences/differences.tsv")
    text = report("s07_species_tree", "checks/tree_differences.md")
    ours = [r for r in rows if (r["a"], r["b"]) == ("concat", "astral")]
    shown = [
        c
        for c in md_table(text, "Pair (shared taxa)", "Clade found only in")
        if c[3].count("/") == 2
    ]
    assert len(shown) == len(ours) == 8
    for cells, r in zip(shown, ours, strict=True):
        for cell, column in zip(cells[3].split(" / "), ("support", "gCF", "sCF"), strict=True):
            assert agrees(cell, r[column]), (cells[2], column)


def test_run_checks():
    rows = tsv(BASE + "checks/run_checks.tsv")
    assert "no" not in {r["pass"] for r in rows}
    assert says(TEXT, f"All {len(rows)} run checks pass or only report") == []
