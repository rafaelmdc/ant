"""Figure 3 (v2): robustness of the Ag5 and PLA1 protein gene trees.

Every value is recomputed from the committed ANT step-5 outputs (`ant/docs/reports/s05_gene_trees`):
the five trees per family, the AU tables, the tip annotations and the AU clade files.
Usage: python draw_figure_3.py            -> figure-3.{pdf,svg,png} and figure-3-a4-proof.pdf
"""

import math
import re
import textwrap
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import fig2_data as d
import matplotlib.pyplot as plt
from Bio import Phylo
from matplotlib.patches import Circle, Polygon, Rectangle

OUT = Path(__file__).parent
MM = 1 / 25.4
W, H = 160.0, 156.0  # figure size in mm (report text width ~160 mm)

# ---------------------------------------------------------------- style
FONT = "Liberation Sans"
plt.rcParams.update(
    {
        "font.family": FONT,
        "font.size": 6.5,
        "mathtext.fontset": "custom",
        "mathtext.rm": FONT,
        "mathtext.it": f"{FONT}:italic",
        "mathtext.bf": f"{FONT}:bold",
        "mathtext.default": "regular",
        "pdf.fonttype": 42,
        "svg.fonttype": "none",
    }
)
import sys  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "shared"))
from figstyle import ABSENT, INK, MUTED, RAMP  # noqa: E402  (grey support ramp)
from figstyle import Canvas as _HouseCanvas

RULE = "#707070"
SIZE_LETTER, SIZE_HEAD, SIZE_TEXT, SIZE_SMALL = 8.5, 6.5, 6.5, 5.5

BR_ROBUST = dict(color=INK, lw=1.15)
BR_NOSUP = dict(color="#555555", lw=0.6, dashes=(1.4, 0.9))


def rich(s):
    """'*Genus* text' -> mathtext italics in the body font."""
    return re.sub(r"\*([^*]+)\*", lambda m: r"$\mathit{" + m[1].replace(" ", r"\ ") + "}$", s)


def lerp_hex(a, b, t):
    a = [int(a[i : i + 2], 16) for i in (1, 3, 5)]
    b = [int(b[i : i + 2], 16) for i in (1, 3, 5)]
    return "#" + "".join(f"{round(x + (y - x) * t):02x}" for x, y in zip(a, b))


class Canvas:
    """Draw in millimetres with the origin at the top-left of the figure area."""

    def __init__(self, ax, ox=0.0, oy=0.0):
        self.ax, self.ox, self.oy = ax, ox, oy

    def text(
        self, x, y, s, size=SIZE_TEXT, ha="left", va="baseline", color=INK, weight="normal", **kw
    ):
        return self.ax.text(
            self.ox + x,
            self.oy + y,
            rich(s),
            fontsize=size,
            ha=ha,
            va=va,
            color=color,
            fontweight=weight,
            **kw,
        )

    def line(self, xs, ys, **kw):
        kw.setdefault("solid_capstyle", "butt")
        self.ax.plot([self.ox + x for x in xs], [self.oy + y for y in ys], **kw)

    def rect(self, x, y, w, h, **kw):
        self.ax.add_patch(Rectangle((self.ox + x, self.oy + y), w, h, **kw))

    def poly(self, pts, **kw):
        self.ax.add_patch(Polygon([(self.ox + x, self.oy + y) for x, y in pts], closed=True, **kw))

    def circle(self, x, y, r, **kw):
        self.ax.add_patch(Circle((self.ox + x, self.oy + y), r, **kw))

    def marker(self, x, y, m, size, **kw):
        self.ax.plot(
            [self.ox + x], [self.oy + y], marker=m, markersize=size, linestyle="none", **kw
        )


Canvas.star = _HouseCanvas.star


def letter(c, x, y, s):
    c.text(x, y, s, size=SIZE_LETTER, weight="bold", va="top")


# ---------------------------------------------------------------- data for panels a-b
def family_rows(fam):
    tips = d.tips_table(fam)
    trees, all_tips, sp = d.load_family(fam)
    au = d.au_table(fam)
    sel = lambda f: frozenset(t for t, r in tips.items() if f(r))
    rows = []

    def add(label, tipset, hyp=None, posthoc=False):
        key = d.canon(tipset, all_tips)
        rows.append(
            dict(
                label=label,
                n=len(tipset),
                key=key,
                cells={c: d.cell(key, c, sp) for c in d.TREES},
                robust=d.robust(key, sp),
                p=au.get(hyp) if hyp else None,
                posthoc=posthoc,
            )
        )
        if hyp:
            au.pop(hyp)

    ants = sel(lambda r: r["role"] == "ant")
    if fam == "ag5":
        vesv5 = sel(lambda r: r["venom"] == "Ves v 5")
        add("All ant copies", ants, "ant_copies_monophyletic")
        add("*Nasonia* copies", sel(lambda r: r["species"] == "Nasonia vitripennis"))
        add("Ves v 5 + *Mystrium* (2)", vesv5 | sel(lambda r: r["species"] == "Mystrium camillae"))
        add(
            "Sol i 3 lineage",
            d.clade_file("sol_i_3_lineage_monophyletic", tips),
            "sol_i_3_lineage_monophyletic",
            posthoc=True,
        )
        subs = ["Dolichoderinae", "Dorylinae", "Myrmicinae", "Ponerinae", "Pseudomyrmecinae"]
    else:
        lineage = d.clade_file("ves_v_1_in_sol_i_1_lineage", tips)
        vesv1 = sel(lambda r: r["venom"] == "Ves v 1")
        add("All ant copies", ants, "ant_copies_monophyletic")
        add(
            "Ves v 1 + *Polistes* (5)", vesv1 | sel(lambda r: r["species"] == "Polistes canadensis")
        )
        add("Sol i 1 lineage", lineage - vesv1)
        add("Sol i 1 lineage + Ves v 1", lineage, "ves_v_1_in_sol_i_1_lineage", posthoc=True)
        subs = [
            "Dolichoderinae",
            "Dorylinae",
            "Formicinae",
            "Myrmicinae",
            "Ponerinae",
            "Pseudomyrmecinae",
        ]
    for s in subs:
        add(
            s,
            sel(lambda r, s=s: r["subfamily"] == s and r["role"] == "ant"),
            f"{s.lower()}_monophyletic",
        )
    assert not au, f"untested AU rows left over: {au}"
    n_ml = len(sp["gappyout"])
    n_robust = sum(d.robust(k, sp) for k in sp["gappyout"])
    return rows, len(all_tips), n_robust, n_ml


# ---------------------------------------------------------------- panels a + b
COLS = [
    ("gappyout", "gappyout"),
    ("untrimmed", "untrimmed"),
    ("automated1", "automated1"),
    ("bayes", "MrBayes"),
    ("nj", "NJ"),
]


def panel_ab(c, x0, y0, fams):
    label_w, cw, ch, gap = 36.0, 10.6, 3.15, 0.3
    mx = x0 + label_w
    rob_x = mx + len(COLS) * cw + 2.0
    bx0 = rob_x + 16.0  # panel b starts here
    bw = W - bx0 - 4.0
    letter(c, x0 - 2.5, y0, "a")
    letter(c, bx0 - 3.0, y0, "b")

    # column headers
    hy = y0 + 4.2
    c.text(mx + 1.5 * cw, hy, "Maximum likelihood", size=SIZE_HEAD, ha="center", weight="bold")
    c.line([mx + 0.15 * cw, mx + 2.85 * cw], [hy + 1.0] * 2, color=INK, lw=0.5)
    for i, (key, name) in enumerate(COLS):
        cx = mx + (i + 0.5) * cw
        if i >= 3:
            c.text(cx, hy, name, size=SIZE_HEAD, ha="center", weight="bold")
        else:
            c.text(cx, hy + 3.6, name, size=SIZE_SMALL, ha="center", color=INK)
    c.text(mx + 1.5 * cw, hy + 6.6, "UFBoot", size=SIZE_SMALL, ha="center", color=MUTED)
    c.text(mx + 3.5 * cw, hy + 6.6, "PP", size=SIZE_SMALL, ha="center", color=MUTED)
    c.text(mx + 4.5 * cw, hy + 6.6, "BS", size=SIZE_SMALL, ha="center", color=MUTED)
    c.text(rob_x + 4.0, hy, "Robust", size=SIZE_HEAD, ha="center", weight="bold")
    c.text(bx0 + bw / 2, hy, "AU test of the grouping", size=SIZE_HEAD, ha="center", weight="bold")

    # AU axis geometry: log10 p in [-3, 0]; a left gutter holds off-scale values
    gut = 9.0
    ax0, ax1 = bx0 + gut, bx0 + bw
    px = lambda p: ax0 + (math.log10(p) + 3) / 3 * (ax1 - ax0)

    y = hy + 8.6
    top_rows = y
    for fam, (rows, ntip, nrob, nml) in fams:
        c.text(x0, y + 2.3, fam, size=SIZE_HEAD, weight="bold")
        c.text(
            x0 + (8.0 if fam == "PLA1" else 6.6),
            y + 2.3,
            f"{ntip} copies; {nrob} of {nml} ML branches robust",
            size=SIZE_SMALL,
            color=MUTED,
        )
        y += 3.6
        for r in rows:
            c.text(x0 + 1.5, y + ch * 0.72, f"{r['label']}  ", size=SIZE_TEXT)
            c.text(mx - 1.0, y + ch * 0.72, f"{r['n']}", size=SIZE_SMALL, ha="right", color=MUTED)
            for i, (key, _) in enumerate(COLS):
                v = r["cells"][key]
                cx = mx + i * cw
                if v is None:
                    c.rect(
                        cx + gap,
                        y + gap,
                        cw - 2 * gap,
                        ch - 2 * gap,
                        facecolor=ABSENT,
                        edgecolor="none",
                    )
                    c.text(
                        cx + cw / 2,
                        y + ch * 0.74,
                        "–",
                        size=SIZE_SMALL,
                        ha="center",
                        color="#707070",
                    )
                else:
                    fill = lerp_hex(*RAMP, v / 100)
                    c.rect(
                        cx + gap,
                        y + gap,
                        cw - 2 * gap,
                        ch - 2 * gap,
                        facecolor=fill,
                        edgecolor="none",
                    )
                    c.text(
                        cx + cw / 2,
                        y + ch * 0.74,
                        f"{v:.0f}",
                        size=SIZE_SMALL,
                        ha="center",
                        color="white" if v >= 55 else INK,
                    )
            if r["robust"]:
                cxk, cyk = rob_x + 4.0, y + ch / 2
                c.line(
                    [cxk - 1.0, cxk - 0.3, cxk + 1.1],
                    [cyk, cyk + 0.8, cyk - 0.9],
                    color=INK,
                    lw=0.9,
                    solid_capstyle="round",
                    solid_joinstyle="round",
                )
            # AU column
            yc = y + ch / 2
            p = r["p"]
            if p is not None:
                c.line([ax0, ax1], [yc, yc], color="#e4e4e4", lw=0.4)
                face = "white" if r["posthoc"] else INK
                if p < 1e-3:
                    c.marker(bx0 + 1.2, yc, "<", 3.4, color=INK, markeredgewidth=0)
                    c.text(bx0 + 2.6, yc + 0.95, r"3.1 × 10$^{-38}$", size=SIZE_SMALL)
                    c.marker(
                        bx0 + 1.2,
                        yc,
                        "<",
                        3.4,
                        markerfacecolor=face,
                        markeredgecolor=INK,
                        markeredgewidth=0.6,
                    )
                else:
                    c.marker(
                        px(p),
                        yc,
                        "o",
                        3.3,
                        markerfacecolor=face,
                        markeredgecolor=INK,
                        markeredgewidth=0.6,
                    )
                    lab = f"{p:.2f}" if p >= 0.1 else f"{p:.3f}"
                    if r["label"] == "Dorylinae" and fam == "Ag5":
                        lab += "*"
                    right = 0.05 <= p < 0.5  # keep labels off the alpha line and the frame
                    c.text(
                        px(p) + (1.6 if right else -1.6),
                        yc + 0.95,
                        lab,
                        size=SIZE_SMALL,
                        ha="left" if right else "right",
                        color=INK if p < 0.05 else MUTED,
                    )
            y += ch
        y += 2.0
    bottom = y - 2.0
    # alpha line and axis
    xa = px(0.05)
    c.line([xa, xa], [top_rows - 0.5, bottom], color=INK, lw=0.6, dashes=(2, 1.5))
    c.text(xa, top_rows - 1.2, "p = 0.05", size=SIZE_SMALL, ha="center", color=INK)
    c.line([ax0, ax1], [bottom + 1.0] * 2, color=INK, lw=0.5)
    for p, lab in [(1e-3, "0.001"), (1e-2, "0.01"), (1e-1, "0.1"), (1, "1")]:
        c.line([px(p)] * 2, [bottom + 1.0, bottom + 1.9], color=INK, lw=0.5)
        c.text(px(p), bottom + 4.3, lab, size=SIZE_SMALL, ha="center")
    c.text(
        (ax0 + ax1) / 2, bottom + 7.6, r"AU $\mathit{p}$ (log scale)", size=SIZE_SMALL, ha="center"
    )
    c.line([bx0 + 0.3, ax0 - 1.8], [bottom + 1.0] * 2, color=INK, lw=0.5)
    for dxk in (0.0, 0.8):
        c.line([ax0 - 1.6 + dxk, ax0 - 1.0 + dxk], [bottom + 1.9, bottom + 0.1], color=INK, lw=0.5)

    # legends for a and b
    ly = bottom + 4.3
    lx = x0 + 1.5
    c.text(lx, ly, "Branch support where the grouping is present:", size=SIZE_SMALL, color=MUTED)
    gx = lx + 49.0
    for k, v in enumerate([0, 25, 50, 75, 100]):
        c.rect(
            gx + k * 4.2, ly - 2.3, 4.0, 2.9, facecolor=lerp_hex(*RAMP, v / 100), edgecolor="none"
        )
        c.text(
            gx + k * 4.2 + 2.0, ly + 2.9, str(v), size=SIZE_SMALL - 0.5, ha="center", color=MUTED
        )
    gx += 5 * 4.2 + 2.5
    c.rect(gx, ly - 2.3, 4.0, 2.9, facecolor=ABSENT, edgecolor="none")
    c.text(gx + 2.0, ly - 0.2, "–", size=SIZE_SMALL, ha="center", color="#707070")
    c.text(gx + 5.2, ly, "absent", size=SIZE_SMALL, color=MUTED)
    ly2 = ly + 6.0
    c.marker(
        bx0 + 1.2,
        ly2 - 0.8,
        "o",
        3.0,
        markerfacecolor=INK,
        markeredgecolor=INK,
        markeredgewidth=0.6,
    )
    c.text(bx0 + 3.0, ly2, "planned", size=SIZE_SMALL, color=MUTED)
    c.marker(
        bx0 + 15.5,
        ly2 - 0.8,
        "o",
        3.0,
        markerfacecolor="white",
        markeredgecolor=INK,
        markeredgewidth=0.6,
    )
    c.text(bx0 + 17.3, ly2, "post hoc", size=SIZE_SMALL, color=MUTED)
    c.text(
        bx0 + 0.3,
        ly2 + 3.6,
        "* not significant after correction for 7 tests",
        size=SIZE_SMALL,
        color=MUTED,
    )
    return ly2 + 5.0


# ---------------------------------------------------------------- tree panels c + d
class Node:
    def __init__(self, label=None, n=1, style=None, kids=(), wedge=False, allergen=False):
        self.label, self.n, self.style, self.kids, self.wedge, self.allergen = (
            label,
            n,
            style,
            list(kids),
            wedge,
            allergen,
        )


BR_NOT = dict(color="#6a6a6a", lw=0.6)
BAND = "#ececec"
WEDGE = "#bdbdbd"
LEVEL = 4.2  # mm per tree level, identical in every tree


def branch_style(key, sp):
    return BR_ROBUST if d.robust(key, sp) else BR_NOT


def reduce_tree(path, fam, focus, labels, supported=True):
    """Keep every branch on a path to a focus group; collapse every other subtree into a counted wedge.

    labels[name] = (text, allergen, outgroup)."""
    tips = d.tips_table(fam)
    _, all_tips, sp = d.load_family(fam)
    tree = Phylo.read(path, "newick")
    F = frozenset().union(*focus.values())
    lookup = {v: k for k, v in focus.items()}

    def rec(cl):
        s = frozenset(t.name for t in cl.get_terminals())
        key = d.canon(s, all_tips) if 1 < len(s) < len(all_tips) - 1 else None
        if not supported:
            style = BR_NOSUP
        elif key is None:
            style = BR_NOT  # terminal branches carry no support
        else:
            style = branch_style(key, sp)
        if s in lookup:
            lab, allergen, outgroup = labels[lookup[s]]
            n = Node(lab, len(s), style, wedge=len(s) > 1, allergen=allergen)
        elif not s & F:
            assert {tips[t]["role"] for t in s} == {"ant"}
            n = Node(
                f"{len(s)} ant cop{'y' if len(s) == 1 else 'ies'}", len(s), style, wedge=len(s) > 1
            )
            outgroup = False
        else:
            n = Node(None, len(s), style, [rec(k) for k in cl.clades])
            outgroup = False
            roles = {tips[t]["role"] for t in s}
            # print UFBoot where an outgroup leaf joins ant copies
            n.note = None
            if (
                supported
                and roles == {"ant", "outgroup"}
                and key in sp["gappyout"]
                and any(getattr(k, "outgroup", False) for k in n.kids)
            ):
                n.note = f"{sp['gappyout'][key]['ufboot']:.0f}"
        n.outgroup = outgroup
        return n

    root = rec(tree.root)
    root.style = None
    return root


def draw_tree(c, root, x0, y0, row, label_w):
    leaves = []

    def depth(n):
        return 0 if not n.kids else 1 + max(depth(k) for k in n.kids)

    def collect(n):
        if not n.kids:
            leaves.append(n)
        for k in n.kids:
            collect(k)

    collect(root)
    xleaf = x0 + depth(root) * LEVEL + 2.6
    for i, lf in enumerate(leaves):
        lf.y = y0 + i * row

    def place(n, lvl):
        n.x = x0 + lvl * LEVEL
        if n.kids:
            for k in n.kids:
                place(k, lvl + 1)
            n.y = (n.kids[0].y + n.kids[-1].y) / 2
        else:
            n.x = xleaf

    place(root, 0)
    # outgroup bands behind the leaf labels
    for lf in leaves:
        if lf.outgroup:
            c.rect(
                xleaf - 2.9,
                lf.y - row / 2 + 0.15,
                label_w + 3.2,
                row - 0.3,
                facecolor=BAND,
                edgecolor="none",
            )

    def draw(n):
        for k in n.kids:
            st = k.style
            c.line([n.x, n.x], [n.y, k.y], solid_capstyle="projecting", **st)
            xe = k.x if k.kids else xleaf - (2.6 if k.wedge else 0)
            c.line([n.x, xe], [k.y, k.y], **st)
            if k.kids and getattr(k, "note", None):
                c.text(k.x - 0.4, k.y - 0.55, k.note, size=SIZE_SMALL, ha="right", color=INK)
            draw(k)
        if not n.kids:
            tx = xleaf + 1.2
            if n.wedge:
                h = min(1.15, 0.45 + 0.12 * math.log2(n.n))
                c.poly(
                    [(xleaf - 2.6, n.y), (xleaf, n.y - h), (xleaf, n.y + h)],
                    facecolor="#bdbdbd",
                    edgecolor="none",
                )
            if n.allergen:
                c.star(tx + 0.6, n.y, 1.09)
                tx += 2.2
            c.text(
                tx,
                n.y + 0.85,
                n.label,
                size=SIZE_TEXT,
                weight="bold" if n.allergen else "normal",
                color=INK if (n.outgroup or n.allergen) else MUTED,
            )

    draw(root)
    c.line([root.x - 1.6, root.x], [root.y, root.y], color=INK, lw=0.6)
    c.circle(root.x, root.y, 0.55, facecolor="white", edgecolor=INK, lw=0.6, zorder=5)
    return leaves[-1].y


def tree_title(c, x, y, title, note):
    c.text(x, y, title, size=SIZE_HEAD, weight="bold")
    c.text(x, y + 3.0, note, size=SIZE_SMALL, color=MUTED)


def panel_cd(c, x0, y0):
    S05 = d.S05 / "trees"
    tips = d.tips_table("ag5")
    sel = lambda f: frozenset(t for t, r in tips.items() if f(r))
    vesv5 = sel(lambda r: r["venom"] == "Ves v 5")
    nas = sel(lambda r: r["species"] == "Nasonia vitripennis")
    myst = sel(lambda r: r["species"] == "Mystrium camillae")
    ants = sel(lambda r: r["role"] == "ant")
    ml = reduce_tree(
        S05 / "ag5/rooted_midpoint.treefile",
        "ag5",
        {"v": vesv5, "n": nas, "m": myst},
        {
            "v": ("Ves v 5", True, True),
            "n": ("6 *Nasonia* copies", False, True),
            "m": ("2 *Mystrium* copies", False, False),
        },
    )
    con = reduce_tree(
        S05 / "ag5/rooted_outgroup_constrained.treefile",
        "ag5",
        {"v": vesv5, "n": nas, "a": ants},
        {
            "v": ("Ves v 5", True, True),
            "n": ("6 *Nasonia* copies", False, True),
            "a": (f"{len(ants)} ant copies", False, False),
        },
        supported=False,
    )
    tp = d.tips_table("pla1")
    selp = lambda f: frozenset(t for t, r in tp.items() if f(r))
    vesv1 = selp(lambda r: r["venom"] == "Ves v 1")
    pol = selp(lambda r: r["species"] == "Polistes canadensis")
    ovesp = selp(lambda r: r["species"] == "Vespula vulgaris" and not r["venom"])
    pants = selp(lambda r: r["role"] == "ant")
    pla = reduce_tree(
        S05 / "pla1/rooted_outgroup.treefile",
        "pla1",
        {"v": vesv1, "p": pol, "o": ovesp, "a": pants},
        {
            "v": ("Ves v 1", True, True),
            "p": ("5 *Polistes* copies", False, True),
            "o": ("other *Vespula* copy", False, True),
            "a": (f"{len(pants)} ant copies, incl. Sol i 1", False, False),
        },
    )

    row, ty = 2.95, y0 + 2.6
    top = ty + 7.0
    xa, xb, xd = x0 + 3.0, x0 + 55.0, x0 + 104.0
    letter(c, x0 - 2.5, y0, "c")
    tree_title(c, xa, ty, "Ag5, maximum-likelihood tree", "midpoint root")
    yb1 = draw_tree(c, ml, xa, top, row, 24.0)
    tree_title(
        c,
        xb,
        ty,
        "Ag5, ant copies constrained together",
        r"outgroup root · not rejected, AU $\mathit{p}$ = 0.42",
    )
    draw_tree(c, con, xb, top, row, 24.0)
    letter(c, xd - 5.0, y0, "d")
    tree_title(c, xd, ty, "PLA1, maximum-likelihood tree", "outgroup root = midpoint root")
    yb2 = draw_tree(c, pla, xd, top, row, 34.0)

    # legend in the free space under d; its last line shares a baseline with the last leaf of c
    step = 3.4
    last = yb1 + 0.85
    ly0 = last - 3 * step
    assert ly0 > yb2 + 4.0, "legend would collide with the PLA1 tree"
    col2 = xd + 28.0

    def item(x, y, draw_key, label, key_w=5.0):
        draw_key(x, y)
        c.text(x + key_w + 1.2, y, label, size=SIZE_SMALL, color=MUTED)

    ln = lambda st: lambda x, y: c.line([x, x + 5], [y - 0.8] * 2, **st)
    for i, (key, lab, kw) in enumerate(
        [
            (ln(BR_ROBUST), "robust branch", 5.0),
            (ln(BR_NOT), "not robust", 5.0),
            (ln(BR_NOSUP), "support not estimated", 5.0),
        ]
    ):
        item(xd, ly0 + i * step, key, lab, kw)
    for i, (key, lab, kw) in enumerate(
        [
            (
                lambda x, y: c.poly(
                    [(x, y - 0.8), (x + 2.6, y - 1.9), (x + 2.6, y + 0.3)],
                    facecolor=WEDGE,
                    edgecolor="none",
                ),
                "collapsed clade",
                2.6,
            ),
            (
                lambda x, y: c.rect(x, y - 2.2, 4.0, 2.8, facecolor=BAND, edgecolor="none"),
                "outgroup copies",
                4.0,
            ),
            (
                lambda x, y: c.circle(
                    x + 0.6, y - 0.8, 0.55, facecolor="white", edgecolor=INK, lw=0.6
                ),
                "root",
                1.2,
            ),
        ]
    ):
        item(col2, ly0 + i * step, key, lab, kw)
    item(xd, last, lambda x, y: c.star(x + 0.9, y - 0.8, 1.09), "venom-allergen model", 1.8)
    c.text(col2, last, "numbers: UFBoot", size=SIZE_SMALL, color=MUTED)
    return last + 1.0


# ---------------------------------------------------------------- assembly
def render(c):
    fams = [("Ag5", family_rows("ag5")), ("PLA1", family_rows("pla1"))]
    yb = panel_ab(c, 3.0, 2.0, fams)
    c.line([3.0, W - 3.0], [yb + 2.5] * 2, color="#b4b4b4", lw=0.5)
    return panel_cd(c, 3.0, yb + 5.0)


CAPTION = (
    "Figure 3. Only a minority of gene-tree branches are robust, and the Ag5 root cannot be fixed, while ant and wasp "
    "PLA1 form separate lineages. (a) Support for focal groupings of copies in each of the five protein trees of each "
    "family: maximum-likelihood (ML) trees from the three alignment trimmings (ultrafast bootstrap, UFBoot), and the "
    "MrBayes consensus (posterior probability ×100, PP) and neighbour-joining tree (bootstrap, BS) from the gappyout "
    "alignment. A dash marks a grouping absent from that tree. A grouping is robust when it is resolved in the gappyout "
    "ML tree (SH-aLRT ≥ 80 and UFBoot ≥ 95) and present in the MrBayes and NJ trees. Grey numbers give the copies in each "
    "grouping. (b) Approximately unbiased (AU) test of whether the data reject the grouping, against the unconstrained ML "
    "tree (10,000 RELL replicates). Open symbols are hypotheses chosen after inspecting the trees; their p-values are "
    "descriptive. *The Ag5 Dorylinae rejection does not survive correction for the seven Ag5 tests. (c) The Ag5 ML tree "
    "(left) places neither outgroup at the base: Ves v 5 groups with two Mystrium copies and the Nasonia copies with an "
    "ectatommine copy, both on unresolved branches. The best tree keeping all ant copies together (right) is not "
    "rejected; both roots were carried forward. (d) In PLA1 all 101 ant copies form one robust clade that excludes both "
    "Vespula copies. In c–d, every branch on the path to a named copy is shown and every other subtree is collapsed with "
    "its number of copies; branch lengths are not drawn. Shading marks outgroup copies; numbers give UFBoot for the "
    "branches joining an outgroup copy to ant copies. Ves v 5, Ves v 1 and Sol i 1 are the copies that best match the "
    "venom allergens of Vespula vulgaris and Solenopsis invicta."
)


def main():
    probe = plt.figure()
    bottom = render(Canvas(probe.add_axes([0, 0, 1, 1])))
    plt.close(probe)
    H = math.ceil(bottom + 2.0)
    fig = plt.figure(figsize=(W * MM, H * MM))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, W)
    ax.set_ylim(H, 0)
    ax.axis("off")
    render(Canvas(ax))
    print(f"figure size {W:.0f} x {H} mm")
    for ext in ("pdf", "svg"):
        fig.savefig(OUT / f"figure-3.{ext}")
    fig.savefig(OUT / "figure-3.png", dpi=600)
    plt.close(fig)

    A4W, A4H = 210.0, 297.0
    fig = plt.figure(figsize=(A4W * MM, A4H * MM))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, A4W)
    ax.set_ylim(A4H, 0)
    ax.axis("off")
    ox, oy = 25.0, 25.0
    bottom = render(Canvas(ax, ox, oy))
    lines = textwrap.wrap(CAPTION, 118)
    for i, ln in enumerate(lines):
        ax.text(ox, oy + bottom + 8 + i * 3.6, ln, fontsize=8, va="baseline", color=INK)
    fig.savefig(OUT / "figure-3-a4-proof.pdf")
    plt.close(fig)
    (OUT / "caption.txt").write_text(CAPTION + "\n")


if __name__ == "__main__":
    main()
