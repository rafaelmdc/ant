"""Figure 5 (v2): where Ag5 and PLA1 were duplicated and lost, and which losses the genomes support.

Merges the report's Figures 4 and 5 (same species tree, events and their genome verdicts together).
Every value is recomputed from the committed ANT outputs:
  s07_species_tree/trees/concat_rooted.tre, tables/taxa.tsv         (tree, names; row order as Fig. 1a)
  s08_reconciliation/tables/robust.tsv, branches.tsv, copy_numbers.tsv, rearrangement.tsv
  s09_loss_verification/tables/branch_verdicts.tsv
Usage: python draw_figure_5.py
"""

import csv
import sys
from pathlib import Path

from Bio import Phylo

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "shared"))
from figstyle import (  # noqa: E402
    DUPLICATION,
    INK,
    LOSS,
    MUTED,
    SIZE_HEAD,
    SIZE_SMALL,
    SIZE_TEXT,
    SUBFAMILY,
    export,
    letter,
    tint,
)

OUT = Path(__file__).parent
REP = Path(__file__).resolve().parents[3] / "docs/reports"
W = 160.0
NOCOPY = "#777777"
INTERNAL = tint(DUPLICATION, 0.52)
FORMICINAE_BAND = tint(SUBFAMILY["Formicinae"], 0.13)
# Ag5's two deepest robust duplications: equal counts in every analysis, but different copies (s08 README, post hoc)
UNSETTLED = {("ag5", "B119"), ("ag5", "B121")}


def tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


# ---------------------------------------------------------------- data
def load():
    taxa = {r["dataset_id"]: r for r in tsv(REP / "s07_species_tree/tables/taxa.tsv")}
    tree = Phylo.read(REP / "s07_species_tree/trees/concat_rooted.tre", "newick")
    tree.ladderize(reverse=True)  # same row order as Fig. 1a
    branches = {
        frozenset(r["members"].split(",")): r
        for r in tsv(REP / "s08_reconciliation/tables/branches.tsv")
        if "concat" in r["trees"]
    }
    ev = {}
    for r in tsv(REP / "s08_reconciliation/tables/robust.tsv"):
        if int(r["robust"]) > 0:
            ev[(r["family"], r["event"], r["branch"])] = int(r["robust"])
    copies = {
        (r["family"], r["branch"]): int(r["highest"])
        for r in tsv(REP / "s08_reconciliation/tables/copy_numbers.tsv")
    }
    verified = {}
    for r in tsv(REP / "s09_loss_verification/tables/branch_verdicts.tsv"):
        if int(r["robust"]) > 0:
            assert ev[(r["family"], "losses", r["branch"])] == int(r["robust"])
            verified[(r["family"], r["branch"])] = int(r["verified"])
    rearr = tsv(REP / "s08_reconciliation/tables/rearrangement.tsv")

    def total(fam, event):
        return sum(v for (f, e, _), v in ev.items() if f == fam and e == event)

    assert (
        total("ag5", "duplications"),
        total("ag5", "losses"),
        total("pla1", "duplications"),
        total("pla1", "losses"),
    ) == (48, 31, 24, 19)
    assert sum(v for (f, _), v in verified.items() if f == "ag5") == 25
    assert sum(v for (f, _), v in verified.items() if f == "pla1") == 10
    return taxa, tree, branches, ev, copies, verified, rearr


TAXA, TREE, BRANCHES, EV, COPIES, VERIFIED, REARR = load()
# branches with genome-supported losses in both families (conclusion C7a)
SHARED = {r["branch"] for r in tsv(REP / "s11_synthesis/tables/shared_losses.tsv")}
assert len(SHARED) == 5
assert all(VERIFIED.get(("ag5", b), 0) > 0 and VERIFIED.get(("pla1", b), 0) > 0 for b in SHARED)
assert SHARED == {b for (f, b), v in VERIFIED.items() if f == "ag5" and v > 0} & {
    b for (f, b), v in VERIFIED.items() if f == "pla1" and v > 0
}
HALO = "#d4d4d4"


def branch_id(clade):
    key = frozenset(t.name for t in clade.get_terminals())
    r = BRANCHES.get(key)
    return r["branch"] if r else None


# ---------------------------------------------------------------- panel a: mirrored trees
def draw_tree(c, fam, x_root, x_leaf, ys):
    """Cladogram from x_root to x_leaf (x_leaf < x_root mirrors it). Returns branch midpoints for callouts."""
    depths = TREE.depths(unit_branch_lengths=True)
    dmax = max(depths.values())
    step = (x_leaf - x_root) / dmax
    sign = 1 if x_leaf > x_root else -1
    found = {}

    def ypos(cl):
        if cl.is_terminal():
            return ys[cl.name]
        return (ypos(cl.clades[0]) + ypos(cl.clades[-1])) / 2

    def markers(b, xa, xb, y):
        """Events on the branch segment xa->xb at height y."""
        items = []
        nd = EV.get((fam, "duplications", b), 0)
        nl = EV.get((fam, "losses", b), 0)
        if nd:
            items.append(("dup", nd))
        nv = VERIFIED.get((fam, b), 0)
        items += [("loss", True)] * nv + [("loss", False)] * (nl - nv)
        if not items:
            return
        widths = [
            1.25 + (0.95 * len(str(v)) + 0.3 if k == "dup" and v > 1 else 0) for k, v in items
        ]
        span = sum(widths) - 1.25
        xm = (xa + xb) / 2
        x = xm - sign * span / 2
        for (kind, val), w in zip(items, widths):
            if kind == "dup":
                open_ = (fam, b) in UNSETTLED
                c.marker(
                    x,
                    y,
                    "^",
                    3.4,
                    markerfacecolor="white" if open_ else DUPLICATION,
                    markeredgecolor=DUPLICATION,
                    markeredgewidth=0.6,
                    zorder=6,
                )
                if val > 1:
                    c.text(
                        x + sign * 0.9,
                        y + 0.75,
                        str(val),
                        size=SIZE_SMALL - 0.5,
                        ha="left" if sign > 0 else "right",
                        color=DUPLICATION,
                        weight="bold",
                    )
            else:
                if val and b in SHARED:
                    c.marker(x, y, "o", 5.4, color=HALO, markeredgewidth=0, zorder=5)
                c.marker(
                    x,
                    y,
                    "o",
                    2.9,
                    markerfacecolor=LOSS if val else "white",
                    markeredgecolor=LOSS,
                    markeredgewidth=0.6,
                    zorder=6,
                )
            x += sign * w
        found[b] = (xm, y)

    def draw(cl, x):
        y = ypos(cl)
        bc = branch_id(cl)
        empty = bc is not None and COPIES.get((fam, bc), 1) == 0
        vst = dict(color=NOCOPY, lw=0.45, dashes=(1.2, 0.8)) if empty else dict(color=INK, lw=0.62)
        for ch in cl.clades:
            xc = x_leaf if ch.is_terminal() else x + step
            yc = ypos(ch)
            b = branch_id(ch)
            nocopy = b is not None and COPIES.get((fam, b), 1) == 0
            st = (
                dict(color=NOCOPY, lw=0.45, dashes=(1.2, 0.8))
                if nocopy
                else dict(color=INK, lw=0.62)
            )
            c.line([x, x], [y, yc], solid_capstyle="projecting", **vst)
            c.line([x, xc], [yc, yc], **st)
            if b:
                markers(b, x, xc, yc)
            if not ch.is_terminal():
                draw(ch, xc)

    draw(TREE.root, x_root)
    c.line([x_root - sign * 1.2, x_root], [ypos(TREE.root)] * 2, color=INK, lw=0.62)
    return found


def panel_a(c):
    letter(c, 0.5, 2.0, "a")
    order = [t.name for t in TREE.get_terminals()]
    row, y0 = 2.0, 11.0
    ys = {n: y0 + i * row for i, n in enumerate(order)}
    xl_root, xl_leaf = 4.0, 57.0
    xr_leaf, xr_root = 103.0, 156.0
    xc = (xl_leaf + xr_leaf) / 2
    c.text((xl_root + xl_leaf) / 2, 6.0, "Ag5", size=SIZE_HEAD, weight="bold", ha="center")
    c.text((xr_root + xr_leaf) / 2, 6.0, "PLA1", size=SIZE_HEAD, weight="bold", ha="center")
    form = [n for n in order if TAXA[n]["subfamily"] == "Formicinae"]
    fy0, fy1 = ys[form[0]] - row / 2, ys[form[-1]] + row / 2
    assert (
        len(form) == 11 and order.index(form[-1]) - order.index(form[0]) == 10
    )  # contiguous block
    c.rect(0.3, fy0, W - 0.6, fy1 - fy0, facecolor=FORMICINAE_BAND, edgecolor="none")
    for n in order:
        sp = TAXA[n]["species"]
        c.text(xc, ys[n] + 0.7, _species(sp), size=SIZE_SMALL, ha="center")
        for xa, xb in (
            (xl_leaf + 0.6, xc - 1.0 - _halfw(sp)),
            (xc + 1.0 + _halfw(sp), xr_leaf - 0.6),
        ):
            if xb - xa > 1.0:
                c.line([xa, xb], [ys[n]] * 2, color="#e3e3e3", lw=0.3)
    draw_tree(c, "ag5", xl_root, xl_leaf, ys)
    draw_tree(c, "pla1", xr_root, xr_leaf, ys)
    # callout: the Ag5 losses on the formicine stem
    # label the shaded block in the margin, never over the tree
    c.text(
        1.6,
        (fy0 + fy1) / 2,
        "Formicinae",
        size=SIZE_SMALL,
        weight="bold",
        ha="center",
        va="center",
        rotation=90,
    )
    stem = (EV[("ag5", "losses", "B113")], VERIFIED[("ag5", "B113")])
    assert COPIES[("pla1", "B113")] == 1 and not any(k[0] == "pla1" and k[2] == "B113" for k in EV)
    yend = y0 + (len(order) - 1) * row
    # legend
    ly = yend + 4.2
    x = xl_root
    items = [
        ("^", DUPLICATION, DUPLICATION, "duplication (number if more than one)"),
        ("^", "white", DUPLICATION, "duplication, copies differ between analyses"),
        ("o", LOSS, LOSS, "loss supported by the genome"),
        ("o", "white", LOSS, "loss unresolved by the genome"),
    ]
    for i, (m, fc, ec, lab) in enumerate(items):
        xx, yy = x + (i % 2) * 62.0, ly + (i // 2) * 3.4
        c.marker(
            xx + 0.8, yy - 0.75, m, 2.9, markerfacecolor=fc, markeredgecolor=ec, markeredgewidth=0.6
        )
        c.text(xx + 2.4, yy, lab, size=SIZE_SMALL, color=MUTED)
    xx = x + 124.0
    c.line([xx, xx + 4.0], [ly - 0.75] * 2, color=NOCOPY, lw=0.45, dashes=(1.2, 0.8))
    c.text(xx + 5.0, ly, "lineage without a copy", size=SIZE_SMALL, color=MUTED)
    c.rect(xx, ly + 3.4 - 2.2, 4.0, 2.8, facecolor=FORMICINAE_BAND, edgecolor="none")
    c.text(xx + 5.0, ly + 3.4, "Formicinae", size=SIZE_SMALL, color=MUTED)
    n, v = stem
    c.marker(x + 0.8, ly + 6.8, "o", 5.4, color=HALO, markeredgewidth=0)
    c.marker(x + 0.8, ly + 6.8, "o", 2.9, color=LOSS, markeredgewidth=0)
    c.text(
        x + 2.4,
        ly + 7.6,
        f"supported losses of both families on the same branch ({len(SHARED)} branches)",
        size=SIZE_SMALL,
        color=MUTED,
    )
    c.text(
        x,
        ly + 11.8,
        f"Formicine stem: {n} Ag5 losses, {v} supported by the genomes and {n - v} unresolved; "
        "PLA1 keeps one copy, with no loss there.",
        size=SIZE_SMALL,
        weight="bold",
    )
    return ly + 11.8 + 1.0


def _species(name):
    from figstyle import species

    return species(name)


def _halfw(name):
    return len(name) * 0.95 * 0.5  # approximate half width in mm at 5.5 pt italic


# ---------------------------------------------------------------- panel b: totals
def panel_b(c, y0):
    """One diverging bar per family: losses to the left of zero, duplications to the right."""
    letter(c, 0.5, y0, "b")
    vmax, half = 50.0, 58.0
    x0 = W / 2 + 4.0  # zero line, shifted right to leave room for family names
    px = lambda v: x0 + v / vmax * half  # v < 0 for losses
    loss_parts = [("loss supported by the genome", LOSS), ("loss unresolved", "white")]
    dup_parts = [
        ("duplication on a terminal branch", DUPLICATION),
        ("duplication on an internal branch", INTERNAL),
    ]
    yh = y0 + 1.2
    c.text(px(-vmax / 2), yh, "robust losses", size=SIZE_SMALL, ha="center", color=MUTED)
    c.text(px(vmax / 2), yh, "robust duplications", size=SIZE_SMALL, ha="center", color=MUTED)
    y = yh + 1.0
    for fam, name in (("ag5", "Ag5"), ("pla1", "PLA1")):
        y += 5.0
        yc = y - 0.8
        dups = [(b, v) for (f, e, b), v in EV.items() if f == fam and e == "duplications"]
        term = sum(v for b, v in dups if _n_taxa(b) == 1)
        dvals = [term, sum(v for _, v in dups) - term]
        loss_total = sum(v for (f, e, b), v in EV.items() if f == fam and e == "losses")
        sup = sum(v for (f, _), v in VERIFIED.items() if f == fam)
        lvals = [sup, loss_total - sup]
        c.text(px(-vmax) - 9.0, y - 0.2, name, size=SIZE_TEXT, weight="bold")
        for sign, vals, parts in ((-1, lvals, loss_parts), (1, dvals, dup_parts)):
            xx = px(0)
            for v, (lab, col) in zip(vals, parts):
                xe = px(sign * (abs((xx - x0) / half * vmax) + v))
                lo, hi = sorted((xx, xe))
                c.rect(
                    lo + (0.15 if sign > 0 else 0),
                    yc - 1.6,
                    hi - lo - 0.3,
                    3.2,
                    facecolor=col,
                    edgecolor=LOSS if col == "white" else "none",
                    lw=0.4,
                )
                if v:
                    c.text(
                        (lo + hi) / 2,
                        y - 0.2,
                        str(v),
                        size=SIZE_SMALL - 0.5,
                        ha="center",
                        color="white" if col in (DUPLICATION, LOSS) else INK,
                    )
                xx = xe
            c.text(
                xx + sign * 1.0,
                y - 0.2,
                str(sum(vals)),
                size=SIZE_SMALL - 0.5,
                color=MUTED,
                ha="left" if sign > 0 else "right",
            )
    c.line([x0, x0], [yh + 1.6, y + 1.6], color=INK, lw=0.6)
    # axis
    ya = y + 2.8
    c.line([px(-vmax), px(vmax)], [ya, ya], color=INK, lw=0.5)
    for v in range(-50, 51, 10):
        c.line([px(v)] * 2, [ya, ya + 0.8], color=INK, lw=0.5)
        c.text(px(v), ya + 3.2, str(abs(v)), size=SIZE_SMALL - 0.5, ha="center")
    c.text(px(0), ya + 6.4, "events (number)", size=SIZE_SMALL - 0.5, ha="center")
    # key
    ky = ya + 9.5
    for i, (lab, col) in enumerate(loss_parts[::-1] + dup_parts):
        kx = 6.0 + i * 38.5
        c.rect(
            kx,
            ky - 2.0,
            3.0,
            2.4,
            facecolor=col,
            edgecolor=LOSS if col == "white" else "none",
            lw=0.4,
        )
        c.text(kx + 4.0, ky, lab, size=SIZE_SMALL, color=MUTED)
    return ky + 1.0


def _n_taxa(b):
    for r in BRANCHES.values():
        if r["branch"] == b:
            return int(r["n_taxa"])
    raise KeyError(b)


def render(c):
    ya = panel_a(c)
    c.line([3.0, W - 3.0], [ya + 1.8] * 2, color="#b4b4b4", lw=0.5)
    return panel_b(c, ya + 3.5)


def caption():
    d = [float(r["duplications_removed_pct"]) for r in REARR]
    lo_ = [float(r["losses_removed_pct"]) for r in REARR]
    return (
        "Figure 5. Most duplications are confined to single species, and Ag5 was lost on the branch leading to "
        "Formicinae, a loss the genomes support. (a) Robust duplications and losses of Ag5 (left) and PLA1 (right) on "
        "the species tree built from concatenated genes, drawn as mirrored cladograms around the shared species "
        "column (same order as Fig. 1a). An event is robust when every analysis, across reconciliation methods, "
        "species trees and roots, places it on that branch. Triangles are duplications; Ag5's two deepest are open "
        "because the analyses agree on their number but not on the copies involved. Circles are losses, filled when "
        "the genome holds no intact copy of the lost lineage and open when the genome search was unresolved; no loss "
        "was refuted. Grey halos mark the five branches where both families have a supported loss. These are the primary verdicts: three losses are doubtful on other evidence, among them the "
        "supported Ag5 loss in Tetraponera, whose genome holds an intact copy the annotation missed (see text). Dashed branches lead to lineages without a copy. (b) Totals of robust events. Before these "
        f"counts, rearranging weakly supported gene-tree branches removed {min(d):.0f}–{max(d):.0f}% of the inferred "
        f"duplications and {min(lo_):.0f}–{max(lo_):.0f}% of the losses. The ASTRAL species tree gives the same "
        "events and verdicts."
    )


if __name__ == "__main__":
    export(render, OUT, W, caption(), "figure-5")
