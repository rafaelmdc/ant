"""Figure 4 (v2): third positions saturate between subfamilies, yet nucleotide trees fit the species tree
at least as well as protein trees.

Every value is recomputed from the committed ANT step-6 outputs (ant/docs/reports/s06_codon_signal):
  figures/fig_4/saturation_<fam>.tsv, figures/fig_4/taxa.tsv   (panel a)
  tables/saturation_summary.tsv                                 (cross-check of panel a classes)
  tables/comparison.tsv                                         (panel b)
Usage: python draw_figure_4.py
"""

import csv
import random
import sys
import textwrap
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "shared"))
from figstyle import (
    DUPLICATION,
    INK,
    MM,
    MUTED,
    RAMP,
    SIZE_HEAD,
    SIZE_SMALL,
    Canvas,
    lerp_hex,
    letter,
    plt,
)
from figstyle import LOSS as LOSS_COL

OUT = Path(__file__).parent
S06 = Path(__file__).resolve().parents[3] / "docs/reports/s06_codon_signal"
W, H = 160.0, 99.0

CLASSES = ["within a subfamily", "between subfamilies", "with an outgroup"]
COLOR = {
    "within a subfamily": lerp_hex(*RAMP, 0.38),
    "between subfamilies": lerp_hex(*RAMP, 0.7),
    "with an outgroup": INK,
}
XMAX, YMAX = 3.0, 0.8


def tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


# ---------------------------------------------------------------- data
def load():
    taxa = {r["dataset_id"]: r for r in tsv(S06 / "figures/fig_4/taxa.tsv")}

    def klass(a, b):
        ta, tb = taxa[a.split("__")[0]], taxa[b.split("__")[0]]
        if "outgroup" in (ta["role"], tb["role"]):
            return "with an outgroup"
        return "within a subfamily" if ta["subfamily"] == tb["subfamily"] else "between subfamilies"

    sat = {}
    for fam in ("ag5", "pla1"):
        for r in tsv(S06 / f"figures/fig_4/saturation_{fam}.tsv"):
            k = klass(r["a"], r["b"])
            corr = None if r["corrected"] == "NA" else float(r["corrected"])
            sat.setdefault((fam, r["positions"]), []).append((k, float(r["p"]), corr))
    # cross-check pair classes and undefined counts against the committed summary
    for s in tsv(S06 / "tables/saturation_summary.tsv"):
        rows = [x for x in sat[(s["family"], s["positions"])] if x[0] == s["pairs_of"]]
        assert len(rows) == int(s["pairs"]), s
        assert sum(x[2] is None for x in rows) == int(s["undefined"]), s
    assert max(x[2] for v in sat.values() for x in v if x[2] is not None) < XMAX + 0.5

    comp = [r for r in tsv(S06 / "tables/comparison.tsv")]
    fit = {}
    for r in comp:
        if r["species_tree"] == "concat":
            fit[(r["family"], r["data"])] = r
    for r in comp:  # the shares are identical under the ASTRAL tree (as the caption states)
        assert r["share"] == fit[(r["family"], r["data"])]["share"], r
    chosen = {r["family"]: r["data"] for r in tsv(S06 / "tables/decision.tsv")}
    return sat, fit, chosen


SAT, FIT, CHOSEN = load()


# ---------------------------------------------------------------- panel a (real axes placed in mm)
def axes_mm(fig, fw, fh, x, y, w, h):
    return fig.add_axes([x / fw, 1 - (y + h) / fh, w / fw, h / fh])


def style_axes(ax, left, bottom):
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_linewidth(0.5)
        ax.spines[side].set_color(INK)
    ax.tick_params(length=2, width=0.5, labelsize=SIZE_SMALL, colors=INK, pad=1.5)
    if not left:
        ax.set_yticklabels([])
    if not bottom:
        ax.set_xticklabels([])


def panel_a(c, fig, fw, fh, ox, oy):
    x0, y0 = 3.0, 2.0
    letter(c, x0 - 2.5, y0, "a")
    pw, ph, gx, gy = 29.0, 31.0, 9.0, 9.0
    sw = 4.2  # 'undefined' strip
    ax0, ay0 = x0 + 13.0, y0 + 9.0
    c.text(ax0 + pw / 2, y0 + 5.2, "Positions 1 and 2", size=SIZE_HEAD, weight="bold", ha="center")
    c.text(
        ax0 + pw + gx + pw / 2, y0 + 5.2, "Position 3", size=SIZE_HEAD, weight="bold", ha="center"
    )
    rnd = random.Random(1)
    for i, (fam, name) in enumerate((("ag5", "Ag5"), ("pla1", "PLA1"))):
        ay = ay0 + i * (ph + gy)
        c.text(x0, ay + ph / 2, name, size=SIZE_HEAD, weight="bold", va="center")
        for j, pos in enumerate(("12", "3")):
            ax_x = ax0 + j * (pw + gx)
            ax = axes_mm(fig, fw, fh, ox + ax_x, oy + ay, pw, ph)
            pts = SAT[(fam, pos)]
            ax.plot([0, YMAX], [0, YMAX], color=MUTED, lw=0.5, dashes=(2, 1.5), zorder=1)
            for k in ("between subfamilies", "with an outgroup", "within a subfamily"):
                xs = [p[2] for p in pts if p[0] == k and p[2] is not None]
                ys = [p[1] for p in pts if p[0] == k and p[2] is not None]
                ax.scatter(
                    xs,
                    ys,
                    s=0.6,
                    color=COLOR[k],
                    alpha=0.45,
                    linewidths=0,
                    rasterized=True,
                    zorder=2,
                )
            ax.set_xlim(0, XMAX)
            ax.set_ylim(0, YMAX)
            ax.set_xticks([0, 1, 2, 3])
            ax.set_yticks([0, 0.2, 0.4, 0.6, 0.8])
            ax.set_yticklabels(["0", "0.2", "0.4", "0.6", "0.8"])
            style_axes(ax, left=(j == 0), bottom=(i == 1))
            # undefined strip: the pairs too saturated for a corrected distance, at their uncorrected distance
            und = [p for p in pts if p[2] is None]
            sx = axes_mm(fig, fw, fh, ox + ax_x + pw + 1.2, oy + ay, sw, ph)
            for k in ("between subfamilies", "with an outgroup", "within a subfamily"):
                ys = [p[1] for p in und if p[0] == k]
                sx.scatter(
                    [rnd.uniform(0.1, 0.9) for _ in ys],
                    ys,
                    s=0.6,
                    color=COLOR[k],
                    alpha=0.45,
                    linewidths=0,
                    rasterized=True,
                )
            sx.set_xlim(0, 1)
            sx.set_ylim(0, YMAX)
            sx.axis("off")
            sx.add_patch(
                plt.Rectangle((0, 0), 1, YMAX, facecolor="#f4f4f4", edgecolor="none", zorder=0)
            )
            c.text(
                ax_x + pw + 1.2 + sw + 1.7,
                ay + ph,
                "too saturated to correct",
                size=SIZE_SMALL - 0.5,
                ha="center",
                va="bottom",
                rotation=90,
                color=MUTED,
            )
            n_und = len(und)
            c.text(
                ax_x + pw + 1.2 + sw / 2,
                ay - 0.8,
                f"{n_und:,}" if n_und else "0",
                size=SIZE_SMALL - 0.5,
                ha="center",
                color=INK if n_und else MUTED,
            )
    yb = ay0 + 2 * ph + gy
    c.text(
        ax0 + pw + gx / 2,
        yb + 6.0,
        "Corrected distance (TN93, substitutions per site)",
        size=SIZE_SMALL,
        ha="center",
    )
    c.text(
        x0 + 6.6,
        ay0 + ph + gy / 2,
        "Uncorrected distance (proportion of sites)",
        size=SIZE_SMALL,
        ha="center",
        va="center",
        rotation=90,
    )
    # legend: two lines
    ly = yb + 11.0
    keys = [
        [("dot", "within a subfamily"), ("dot", "between subfamilies")],
        [("dot", "with an outgroup"), ("dash", "equal distances (no saturation)")],
    ]
    for li, line in enumerate(keys):
        yy = ly + li * 3.4
        for ki, (kind, k) in enumerate(line):
            x = ax0 + ki * 30.0
            if kind == "dot":
                c.marker(x + 0.8, yy - 0.8, "o", 3.0, color=COLOR[k], markeredgewidth=0)
                c.text(x + 2.2, yy, f"pairs {k}", size=SIZE_SMALL, color=MUTED)
            else:
                c.line([x, x + 4.0], [yy - 0.8] * 2, color=MUTED, lw=0.5, dashes=(2, 1.5))
                c.text(x + 5.0, yy, k, size=SIZE_SMALL, color=MUTED)
    ly += 3.4
    rows = [ay0 + i * (ph + gy) for i in range(2)]  # tops of the Ag5 and PLA1 plots, for panel b
    return ly + 1.0, ax0 + 2 * pw + gx + sw + 1.2, rows, ph, yb


# ---------------------------------------------------------------- panel b
DATA_LABEL = {"aa": "Protein", "nt": "All nucleotides", "nt12": "Positions 1+2"}


LOSS = LOSS_COL


def panel_b(c, x0, y0, width, rows, ph, yb):
    """Each family's bars span the height of its plots in panel a; axis, axis title and key share panel a's lines."""
    letter(c, x0 - 3.0, y0, "b")
    lab_w = 19.0
    px0, px1 = x0 + lab_w, x0 + width - 7.0
    vmax = 350.0
    assert all(int(r["duplications"]) + int(r["losses"]) < vmax for r in FIT.values())
    px = lambda v: px0 + v / vmax * (px1 - px0)
    bh = 3.0
    for (fam, name), top in zip((("ag5", "Ag5"), ("pla1", "PLA1")), rows):
        c.text(x0, top + 2.6, name, size=SIZE_HEAD, weight="bold")
        for k, data in enumerate(("aa", "nt", "nt12")):
            r = FIT[(fam, data)]
            dup, loss = int(r["duplications"]), int(r["losses"])
            y = top + 9.5 + k * 6.0
            yc = y - 0.8
            chosen = CHOSEN[fam] == data
            c.text(
                x0 + 1.5,
                y,
                DATA_LABEL[data],
                size=SIZE_SMALL,
                weight="bold" if chosen else "normal",
            )
            c.rect(
                px(0),
                yc - bh / 2,
                px(dup) - px(0) - 0.2,
                bh,
                facecolor=DUPLICATION,
                edgecolor="none",
            )
            c.rect(
                px(dup) + 0.2,
                yc - bh / 2,
                px(dup + loss) - px(dup) - 0.2,
                bh,
                facecolor=LOSS,
                edgecolor="none",
            )
            c.text(
                (px(0) + px(dup)) / 2,
                y - 0.2,
                str(dup),
                size=SIZE_SMALL - 0.5,
                ha="center",
                color="white",
            )
            c.text(
                (px(dup) + px(dup + loss)) / 2,
                y - 0.2,
                str(loss),
                size=SIZE_SMALL - 0.5,
                ha="center",
                color=INK,
            )
            c.text(
                px(dup + loss) + 1.0,
                y - 0.2,
                str(dup + loss),
                size=SIZE_SMALL - 0.5,
                weight="bold" if chosen else "normal",
                color=INK if chosen else MUTED,
            )
        if fam == "ag5":
            n, a = FIT[("ag5", "nt")], FIT[("ag5", "aa")]
            c.text(
                x0 + 1.5,
                top + ph - 1.5,
                f"A tie by the pre-set rule: duplication share {float(n['share']):.3f} "
                f"vs. {float(a['share']):.3f}",
                size=SIZE_SMALL - 0.5,
                color=MUTED,
            )
    # zero-based axis on panel a's x-axis line, its title on panel a's axis-title line
    ya = yb
    c.line([px0, px1], [ya, ya], color=INK, lw=0.5)
    for v in (0, 100, 200, 300):
        c.line([px(v)] * 2, [ya, ya + 0.9], color=INK, lw=0.5)
        c.text(px(v), ya + 3.4, str(v), size=SIZE_SMALL, ha="center")
    c.text(
        (px0 + px1) / 2,
        yb + 6.0,
        "events to fit the species tree (number)",
        size=SIZE_SMALL,
        ha="center",
    )
    # key on panel a's two key lines
    ly = yb + 11.0
    c.rect(x0, ly - 2.0, 3.0, 2.4, facecolor=DUPLICATION, edgecolor="none")
    c.text(x0 + 4.0, ly, "duplications", size=SIZE_SMALL, color=MUTED)
    c.rect(x0 + 20.0, ly - 2.0, 3.0, 2.4, facecolor=LOSS, edgecolor="none")
    c.text(x0 + 24.0, ly, "losses", size=SIZE_SMALL, color=MUTED)
    c.text(x0, ly + 3.4, "Bold: the data used downstream", size=SIZE_SMALL, color=MUTED)
    return ly + 4.4


# ---------------------------------------------------------------- assembly
def render(fig, fw, fh, ox=0.0, oy=0.0):
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, fw)
    ax.set_ylim(fh, 0)
    ax.axis("off")
    c = Canvas(ax, ox, oy)
    ya, xa_end, rows, ph, yb_a = panel_a(c, fig, fw, fh, ox, oy)
    xb = xa_end + 8.0
    c.line([xb - 4.0] * 2, [2.0, ya], color="#b4b4b4", lw=0.5)
    yb = panel_b(c, xb, 2.0, W - 3.0 - xb, rows, ph, yb_a)
    return max(ya, yb)


def caption():
    a, n = FIT[("ag5", "aa")], FIT[("ag5", "nt")]
    und = {
        f: (sum(x[2] is None for x in SAT[(f, "3")]), len(SAT[(f, "3")])) for f in ("ag5", "pla1")
    }
    return (
        "Figure 4. Third codon positions saturate between subfamilies, yet the all-nucleotide trees fit the species "
        "tree at least as well as the protein trees. (a) Each point is a pair of Ag5 or PLA1 sequences: uncorrected "
        "distance against the TN93 distance corrected for multiple changes. Points falling below the dashed line of "
        "equal distances show saturation. Shading darkens with divergence. The grey strip at the right of each plot "
        "holds the pairs too saturated for a corrected distance to be computed, at their uncorrected distance, with their "
        f"number above (position 3: {und['ag5'][0]:,} of {und['ag5'][1]:,} Ag5 pairs and {und['pla1'][0]:,} of "
        f"{und['pla1'][1]:,} PLA1 pairs, almost all between subfamilies or with an outgroup). "
        "(b) Duplications and losses inferred when each data type's gene tree is reconciled with the concatenated "
        "species tree; fewer events mean a better fit (the ASTRAL tree gives the same decision). The rule set before "
        "the run compared the share of supported gene-tree nodes that are duplications, and chose the all-nucleotide "
        f"tree for both families. For PLA1 it fits better by every measure; for Ag5 the share differs by less than "
        f"one duplication ({float(n['share']):.3f} against {float(a['share']):.3f}), a tie broken by the rule."
    )


def main():
    fig = plt.figure(figsize=(W * MM, H * MM))
    bottom = render(fig, W, H)
    assert bottom < H, f"content overflows: {bottom:.1f} > {H}"
    print(f"figure-4: {W:.0f} x {H:.0f} mm (content to {bottom:.1f})")
    for ext in ("pdf", "svg"):
        fig.savefig(OUT / f"figure-4.{ext}", dpi=600)
    fig.savefig(OUT / "figure-4.png", dpi=600)
    plt.close(fig)
    fig = plt.figure(figsize=(210 * MM, 297 * MM))
    render(fig, 210.0, 297.0, 25.0, 25.0)
    for i, ln in enumerate(textwrap.wrap(caption(), 118)):
        fig.text(25.0 / 210, 1 - (25.0 + bottom + 8 + i * 3.6) / 297, ln, fontsize=8, color=INK)
    fig.savefig(OUT / "figure-4-a4-proof.pdf", dpi=600)
    plt.close(fig)
    (OUT / "caption.txt").write_text(caption() + "\n")


if __name__ == "__main__":
    main()
