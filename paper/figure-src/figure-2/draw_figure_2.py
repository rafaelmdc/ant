"""Figure 2 (v2): the concatenated and coalescent species trees agree except in two regions, and
high branch support coexists with low agreement among genes.

Every value is recomputed from the committed ANT step-7 outputs (ant/docs/reports/s07_species_tree):
  trees/concat_rooted.tre, trees/astral_rooted.tre        (topologies, rooted on the outgroups)
  trees/concat_cf.tre, trees/astral_cf.tre                (support/gCF/sCF node labels, read per split)
  tables/taxa.tsv, tables/comparison.tsv
Usage: python draw_figure_2.py
"""

import csv
import sys
from collections import Counter
from pathlib import Path

from Bio import Phylo

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "shared"))
from figstyle import INK, MUTED, RAMP, SIZE_SMALL, WEDGE, export, lerp_hex, letter, species  # noqa: E402

OUT = Path(__file__).parent
S07 = Path(__file__).resolve().parents[3] / "docs/reports/s07_species_tree"
W = 160.0
DISPUTED = "#707070"


def tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


# ---------------------------------------------------------------- data
def tips(cl):
    return frozenset(t.name for t in cl.get_terminals())


def split_labels(path):
    """{canonical bipartition: (support, gCF, sCF)} read from the tree as stored (no rerooting)."""
    t = Phylo.read(path, "newick")
    every = tips(t.root)
    out = {}
    for cl in t.get_nonterminals():
        s = tips(cl)
        if 1 < len(s) < len(every) - 1:
            raw = cl.name if cl.name else (str(cl.confidence) if cl.confidence is not None else "")
            parts = raw.split("/")
            if len(parts) == 3 and parts[1] != "NA":
                key = min(s, every - s, key=lambda x: (len(x), sorted(x)))
                out[key] = tuple(float(p) for p in parts)
    return every, out


def load():
    taxa = {r["dataset_id"]: r for r in tsv(S07 / "tables/taxa.tsv")}
    trees = {}
    for k in ("concat", "astral"):
        t = Phylo.read(S07 / f"trees/{k}_rooted.tre", "newick")
        t.ladderize(reverse=True)  # same row order as the other figures
        trees[k] = t
    every, lab = {}, {}
    for k in ("concat", "astral"):
        every[k], lab[k] = split_labels(S07 / f"trees/{k}_cf.tre")
    allt = every["concat"]
    canon = lambda s: min(s, allt - s, key=lambda x: (len(x), sorted(x)))
    clades = {k: {tips(c) for c in trees[k].get_nonterminals()} for k in trees}
    unique = {
        k: {c for c in clades[k] if c not in clades[o] and 1 < len(c) < len(allt) - 1}
        for k, o in (("concat", "astral"), ("astral", "concat"))
    }
    # checks against the Results text
    comp = {(r["a"], r["b"]): r for r in tsv(S07 / "tables/comparison.tsv")}
    assert int(comp[("concat", "astral")]["rf"]) == 8
    assert len(unique["concat"]) == 4 and len(unique["astral"]) == 4
    internal = [v for k, v in lab["concat"].items()]
    assert len(internal) == 57
    assert sum(v[1] < 50 for v in internal) == 26
    assert sum(v[0] == 100 for v in internal) == 48
    ast = list(lab["astral"].values())
    assert (
        len(ast) == 57 and sum(v[0] == 1 for v in ast) == 49 and sum(v[1] < 50 for v in ast) == 26
    )
    return taxa, trees, lab, unique, canon


TAXA, TREES, LAB, UNIQUE, CANON = load()


def cf(tree, clade):
    return LAB[tree].get(CANON(clade))


def gcf_color(g):
    return lerp_hex(RAMP[0], RAMP[1], 0.4 + 0.6 * g / 100)


# ---------------------------------------------------------------- generic reduced-tree drawing
class N:
    def __init__(self, label=None, n=1, kids=(), tipset=frozenset(), focal=False):
        self.label, self.n, self.kids, self.tips, self.focal = label, n, list(kids), tipset, focal


def collapse(tree_key, clade, keep):
    """Collapse every subtree for which keep(tipset) is False into one leaf."""
    s = tips(clade)
    if clade.is_terminal() or not keep(s):
        return N(None, len(s), tipset=s)
    return N(None, len(s), [collapse(tree_key, ch, keep) for ch in clade.clades], tipset=s)


def draw_tree(c, tree_key, root, x0, y0, row, step, label_fn, label_w, show_cf=True, x_leaf=None):
    leaves = []

    def collect(n):
        if not n.kids:
            leaves.append(n)
        for k in n.kids:
            collect(k)

    def depth(n):
        return 0 if not n.kids else 1 + max(depth(k) for k in n.kids)

    collect(root)
    if x_leaf is None:
        x_leaf = x0 + depth(root) * step
    for i, lf in enumerate(leaves):
        lf.y = y0 + i * row

    def place(n, lvl):
        n.x = x0 + lvl * step
        if n.kids:
            for k in n.kids:
                place(k, lvl + 1)
            n.y = (n.kids[0].y + n.kids[-1].y) / 2
        else:
            n.x = x_leaf

    place(root, 0)

    seen = set()

    def draw(n):
        for k in n.kids:
            v = cf(tree_key, k.tips) if k.kids else None
            key = CANON(k.tips)
            dup = key in seen
            seen.add(key)
            uniq = k.tips in UNIQUE[tree_key]
            col = gcf_color(v[1]) if v else INK
            st = dict(color=col, lw=1.3 if v else 0.6)
            if uniq:
                st = dict(color=col, lw=1.3, dashes=(1.6, 0.9))
            c.line([n.x, n.x], [n.y, k.y], color=INK, lw=0.5, solid_capstyle="projecting")
            xe = k.x if k.kids else x_leaf - (2.4 if k.n > 1 else 0)
            c.line([n.x, xe], [k.y, k.y], **st)
            if v and show_cf and not dup:
                c.text(
                    (n.x + k.x) / 2,
                    k.y - 0.7,
                    f"{v[1]:.0f}",
                    size=SIZE_SMALL - 0.5,
                    ha="center",
                    color=INK,
                    weight="bold" if uniq else "normal",
                )
            draw(k)
        if not n.kids:
            if n.n > 1:
                h = min(1.2, 0.5 + 0.12 * n.n)
                c.poly(
                    [(x_leaf - 2.4, n.y), (x_leaf, n.y - h), (x_leaf, n.y + h)],
                    facecolor=WEDGE,
                    edgecolor="none",
                )
            c.text(x_leaf + 1.0, n.y + 0.75, label_fn(n), size=SIZE_SMALL)

    draw(root)
    c.line([root.x - 1.4, root.x], [root.y, root.y], color=INK, lw=0.5)
    return leaves[-1].y


def genus_label(n):
    names = [TAXA[t]["species"] for t in sorted(n.tips)]
    genera = Counter(nm.split()[0] for nm in names)
    top = [g for g, _ in genera.most_common()]
    if len(names) == 1:
        return f"*{top[0]}*"
    if len(top) == 1:
        return f"*{top[0]}* ({len(names)})"
    return f"*{top[0]}*, *{top[1]}*" + (" …" if len(top) > 2 else "") + f" ({len(names)})"


# ---------------------------------------------------------------- panel a: subfamily backbone
def panel_a(c):
    letter(c, 0.5, 2.0, "a")
    c.text(
        4.0,
        4.6,
        "numbers: gCF, % of the 1,202 gene trees with the branch",
        size=SIZE_SMALL - 0.5,
        color=MUTED,
    )
    t = TREES["concat"]
    sub = lambda s: {TAXA[x]["subfamily"] if TAXA[x]["role"] == "ant" else None for x in s}

    def keep(s):
        g = sub(s)
        return not (len(g) == 1 and None not in g)  # collapse single-subfamily clades

    root = collapse("concat", t.root, keep)

    def label(n):
        if len(n.tips) == 1 and TAXA[next(iter(n.tips))]["role"] != "ant":
            return species(TAXA[next(iter(n.tips))]["species"])
        name = TAXA[next(iter(n.tips))]["subfamily"]
        note = ""
        inside = [u for u in UNIQUE["concat"] | UNIQUE["astral"] if u < n.tips]
        if inside:
            note = (
                "  (2 regions differ: b)"
                if False
                else f"  ({len([u for u in UNIQUE['concat'] if u < n.tips])} disputed, see b)"
            )
        return (f"**{name}**" if False else name) + (f" ({n.n})" if n.n > 1 else "") + note

    yb = draw_tree(c, "concat", root, 4.0, 10.0, 4.0, 4.2, label, 30.0)
    return yb


# ---------------------------------------------------------------- panel b: the two disputed regions
FORMICOIDS = {
    "Myrmicinae",
    "Ectatomminae",
    "Formicinae",
    "Pseudomyrmecinae",
    "Myrmeciinae",
    "Dolichoderinae",
    "Dorylinae",
}


def region(tree_key, members):
    t = TREES[tree_key]
    clade = t.common_ancestor([x for x in members])
    path = t.get_path(clade)
    top = path[-2] if len(path) > 1 else t.root  # include the sister group: it roots the region
    inside = frozenset(members)
    disputed = UNIQUE["concat"] | UNIQUE["astral"]
    both = {tips(cl) for cl in TREES["concat"].get_nonterminals()} & {
        tips(cl) for cl in TREES["astral"].get_nonterminals()
    }

    def keep(s):
        if len(s) == 1:
            return False
        if not s & inside:
            return False  # the sister group (outgroup) is drawn collapsed
        if s in both and not any(u < s for u in disputed):
            return False  # identical in both trees and no conflict inside: collapse
        return True

    root = collapse(tree_key, top, keep)
    order = {x.name: i for i, x in enumerate(TREES["concat"].get_terminals())}

    def untangle(n):
        for k in n.kids:
            untangle(k)
        n.kids.sort(key=lambda k: min(order[t] for t in k.tips))

    if tree_key == "astral":
        untangle(root)
    return root


def panel_b(c, x0, y0):
    letter(c, x0 - 3.0, y0, "b")
    c.text(
        x0,
        y0 + 2.6,
        "dashed: branch found in only one tree (gCF in bold)",
        size=SIZE_SMALL - 0.5,
        color=MUTED,
    )
    regions = [
        (
            "Poneroids",
            [
                d
                for d, r in TAXA.items()
                if r["subfamily"]
                in ("Ponerinae", "Paraponerinae", "Amblyoponinae", "Proceratiinae")
            ],
        ),
        ("Base of Myrmicinae", [d for d, r in TAXA.items() if r["subfamily"] == "Myrmicinae"]),
    ]

    current = {}

    def sublabel(n):
        subs = {TAXA[t]["subfamily"] for t in n.tips}
        if not n.tips & current["members"]:  # the collapsed sister group
            if subs <= FORMICOIDS:
                name = "formicoids" if len(subs) > 1 else next(iter(subs))
            else:
                name = "other ants"
            return f"outgroup: {name} ({n.n})"
        if (
            len(subs) == 1
            and n.n > 1
            and len(n.tips) == sum(1 for r in TAXA.values() if r["subfamily"] in subs)
        ):
            return f"{next(iter(subs))} ({n.n})"
        return genus_label(n)

    y = y0 + 7.4
    col_w = (W - 3.0 - x0) / 2
    for name, members in regions:
        current["members"] = frozenset(members)
        c.text(x0, y, name, size=SIZE_SMALL, weight="bold")
        yb = y
        roots = {k: region(k, members) for k in ("concat", "astral")}

        def depth(n):
            return 0 if not n.kids else 1 + max(depth(k) for k in n.kids)

        dmax = max(depth(r) for r in roots.values())  # one leaf column for both trees of a region
        for j, (k, title) in enumerate(
            (("concat", "concatenated"), ("astral", "coalescent (ASTRAL)"))
        ):
            xx = x0 + j * col_w
            c.text(xx, y + 3.0, title, size=SIZE_SMALL - 0.5, color=MUTED)
            yb = max(
                yb,
                draw_tree(
                    c,
                    k,
                    roots[k],
                    xx + 1.4,
                    y + 6.4,
                    3.4,
                    2.3,
                    sublabel,
                    col_w - 14.0,
                    x_leaf=xx + 1.4 + dmax * 2.3 + 2.4,
                ),
            )
        y = yb + 6.0
    return y - 4.0


# ---------------------------------------------------------------- panel c: support vs concordance
def panel_c(c, x0, y0):
    letter(c, x0 - 3.0, y0, "c")
    c.text(
        x0,
        y0 + 2.6,
        "each dot one of the 57 branches of the concatenated tree",
        size=SIZE_SMALL - 0.5,
        color=MUTED,
    )
    px0, px1 = x0 + 2.0, W - 6.0
    px = lambda g: px0 + g / 100 * (px1 - px0)
    base = y0 + 19.0
    vals = sorted(LAB["concat"].items(), key=lambda kv: kv[1][1])
    stacks = Counter()
    uniq_keys = {CANON(u) for u in UNIQUE["concat"]}
    named = {}
    for key, (sup, g, s) in vals:
        b = int(g // 4)
        yy = base - 1.3 - stacks[b] * 1.5
        stacks[b] += 1
        x = px(b * 4 + 2)
        full = sup == 100
        c.marker(
            x,
            yy,
            "o",
            3.0,
            markerfacecolor=INK if full else "white",
            markeredgecolor=INK,
            markeredgewidth=0.6,
            zorder=5,
        )
        if key in uniq_keys:
            c.marker(
                x,
                yy,
                "o",
                5.2,
                markerfacecolor="none",
                markeredgecolor=DISPUTED,
                markeredgewidth=0.6,
                zorder=4,
            )
        named[key] = (x, yy)
    # 50% line
    c.line([px(50)] * 2, [y0 + 5.0, base + 0.4], color=MUTED, lw=0.5, dashes=(2, 1.5))
    below = sum(v[1] < 50 for v in LAB["concat"].values())
    c.text(
        px(50) - 1.0,
        y0 + 6.6,
        f"{below} of 57 below 50%",
        size=SIZE_SMALL - 0.5,
        ha="right",
        weight="bold",
    )
    c.text(px(50) + 1.0, y0 + 6.6, f"{57 - below} above", size=SIZE_SMALL - 0.5, color=MUTED)
    c.line([px0, px1], [base + 0.4] * 2, color=INK, lw=0.5)
    for v in range(0, 101, 20):
        c.line([px(v)] * 2, [base + 0.4, base + 1.2], color=INK, lw=0.5)
        c.text(px(v), base + 3.6, str(v), size=SIZE_SMALL - 0.5, ha="center")
    c.text(
        (px0 + px1) / 2,
        base + 6.8,
        "gene concordance factor, gCF (%)",
        size=SIZE_SMALL - 0.5,
        ha="center",
    )
    ly = base + 10.6
    c.marker(x0 + 0.8, ly - 0.8, "o", 3.0, color=INK, markeredgewidth=0)
    c.text(x0 + 2.2, ly, "SH-aLRT 100", size=SIZE_SMALL - 0.5, color=MUTED)
    c.marker(
        x0 + 19.8,
        ly - 0.8,
        "o",
        3.0,
        markerfacecolor="white",
        markeredgecolor=INK,
        markeredgewidth=0.6,
    )
    c.text(x0 + 21.2, ly, "below 100", size=SIZE_SMALL - 0.5, color=MUTED)
    c.marker(
        x0 + 36.8,
        ly - 0.8,
        "o",
        5.2,
        markerfacecolor="none",
        markeredgecolor=DISPUTED,
        markeredgewidth=0.6,
    )
    c.text(x0 + 38.6, ly, "branch not in the coalescent tree", size=SIZE_SMALL - 0.5, color=MUTED)
    return ly + 1.0


def render(c):
    ya = panel_a(c)
    xr = 70.0
    c.line([xr - 4.0] * 2, [2.0, ya + 2.0], color="#b4b4b4", lw=0.5)
    yb = panel_b(c, xr, 2.0)
    ytop = max(ya, yb) + 5.0
    c.line([3.0, W - 3.0], [ytop - 2.5] * 2, color="#b4b4b4", lw=0.5)
    return panel_c(c, 4.0, ytop)


def caption():
    return (
        "Figure 2. The concatenated and coalescent species trees agree on 53 of their 57 branches, and high branch "
        "support coexists with low agreement among genes. (a) The tree from 200 concatenated single-copy genes, "
        "rooted on the four outgroups and collapsed to subfamilies (number of species in brackets); topology only. "
        "Branch shading and numbers give the gene concordance factor (gCF), the percentage of the 1,202 gene trees "
        "that contain the branch. Dashed branches are not in the coalescent tree. (b) The two regions where the trees "
        "differ, drawn from each tree with every clade the two trees share collapsed. Bold numbers are the gCF of the "
        "branches found in only one tree (12–27%). (c) gCF of every branch of the concatenated tree, binned by 4%. "
        "Filled dots have SH-aLRT support of 100. The coalescent tree gives the same picture (local posterior "
        "probability 1 on 49 of its 57 branches; 26 branches with gCF below 50%)."
    )


if __name__ == "__main__":
    export(render, OUT, W, caption(), "figure-2")
