"""Figure 6 (v2): what the four missed copies change, and how Ag5 and PLA1 copies sit on the genomes.

Every value is recomputed from the committed ANT step-9 outputs (ant/docs/reports/s09_loss_verification/tables):
  rerun/comparison.tsv, rerun/branch_changes.tsv, missed_copies.tsv     (panel a)
  clusters.tsv, ../../s03_homologs/tables/copy_number.tsv               (panel b)
Usage: python draw_figure_6.py
"""

import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "shared"))
from figstyle import (  # noqa: E402
    DUPLICATION,
    GREY_MID,
    INK,
    LOSS,
    MUTED,
    SIZE_SMALL,
    export,
    letter,
    p_text,
    wilson,
)
from scipy.stats import wilcoxon  # noqa: E402

OUT = Path(__file__).parent
REP = Path(__file__).resolve().parents[3] / "docs/reports"
S09 = REP / "s09_loss_verification/tables"
W = 160.0


def tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


# ---------------------------------------------------------------- data
def load():
    comp = {(r["family"], r["item"]): r for r in tsv(S09 / "rerun/comparison.tsv")}
    changes = tsv(S09 / "rerun/branch_changes.tsv")
    changed = {}
    for r in changes:
        if r["robust"] != r["rerun_robust"]:
            changed[(r["family"], r["event"])] = changed.get((r["family"], r["event"]), 0) + 1
    missed = tsv(S09 / "missed_copies.tsv")
    clusters = tsv(S09 / "clusters.tsv")
    copies = {}
    for r in tsv(REP / "s03_homologs/tables/copy_number.tsv"):
        if r["role"] != "refseq_comparison":
            copies[r["family"]] = copies.get(r["family"], 0) + int(r["members"])
    cl = {}
    for f in ("ag5", "pla1"):
        rows = [x for x in clusters if x["family"] == f]
        cl[f] = dict(
            n=len(rows),
            copies=sum(int(x["size"]) for x in rows),
            total=copies[f],
            pairs=sum(int(x["neighbour_pairs"]) for x in rows),
            sister=sum(int(x["sister_pairs"]) for x in rows),
        )
    # checks against the Results text
    assert len(missed) == 4
    assert [
        comp[(f, f"robust {e}")]["main"] + ">" + comp[(f, f"robust {e}")]["rerun"]
        for f in ("ag5", "pla1")
        for e in ("duplications", "losses")
    ] == ["48>54", "31>38", "24>30", "19>21"]
    assert comp[("ag5", "Formicinae stem: losses, robust/highest")]["rerun"] == "3/4"
    assert (cl["ag5"]["copies"], cl["ag5"]["n"], cl["pla1"]["copies"], cl["pla1"]["n"]) == (
        82,
        28,
        33,
        13,
    )
    assert (cl["ag5"]["sister"], cl["ag5"]["pairs"], cl["pla1"]["sister"], cl["pla1"]["pairs"]) == (
        14,
        54,
        5,
        20,
    )
    return comp, changed, missed, cl


COMP, CHANGED, MISSED, CL = load()


def paired_clustering():
    """Within each species with >= 2 copies of both families: share of copies in tandem clusters, Ag5 vs PLA1.

    Both families sit in the same assembly, so assembly contiguity cancels out; each species counts once."""
    per = {}
    for r in tsv(S09 / "positions.tsv"):
        x = per.setdefault(r["dataset_id"], {}).setdefault(r["family"], [0, 0])
        x[0] += 1
        x[1] += 1 if r["cluster"] else 0
    pairs = [
        (v["ag5"][1] / v["ag5"][0], v["pla1"][1] / v["pla1"][0])
        for v in per.values()
        if v.get("ag5", [0])[0] >= 2 and v.get("pla1", [0])[0] >= 2
    ]
    diff = [a - b for a, b in pairs]
    test = wilcoxon([a for a, _ in pairs], [b for _, b in pairs])
    return dict(
        n=len(pairs),
        ag5=sum(d > 0 for d in diff),
        pla1=sum(d < 0 for d in diff),
        ties=sum(d == 0 for d in diff),
        p=test.pvalue,
    )


PAIRED = paired_clustering()
assert (PAIRED["n"], PAIRED["ag5"], PAIRED["pla1"], PAIRED["ties"]) == (18, 13, 1, 4)


# ---------------------------------------------------------------- panel a: before / after the missed copies
def panel_a(c, x0, y0, x1):
    letter(c, x0 - 3.0, y0, "a")
    lab_w = 25.0
    px0, px1 = x0 + lab_w, x1 - 14.0
    vmax = 60.0
    px = lambda v: px0 + v / vmax * (px1 - px0)
    c.text(x1, y0 + 3.6, "branches", size=SIZE_SMALL - 0.5, ha="right", color=MUTED)
    c.text(x1, y0 + 6.2, "changed", size=SIZE_SMALL - 0.5, ha="right", color=MUTED)
    rows = []
    for f, name in (("ag5", "Ag5"), ("pla1", "PLA1")):
        for e, col in (("duplications", DUPLICATION), ("losses", LOSS)):
            r = COMP[(f, f"robust {e}")]
            rows.append((name, e, int(r["main"]), int(r["rerun"]), col, CHANGED.get((f, e), 0)))
    y = y0 + 6.2
    for fam, ev, a, b, col, nch in rows:
        y += 4.4
        yc = y - 0.8
        c.text(x0, y, fam, size=SIZE_SMALL, weight="bold")
        c.text(x0 + 7.0, y, ev, size=SIZE_SMALL)
        c.line([px0, px1], [yc, yc], color="#eeeeee", lw=0.4)
        c.line([px(a) + 0.8, px(b) - 1.1], [yc, yc], color=col, lw=0.8)
        c.poly(
            [(px(b) - 0.6, yc), (px(b) - 1.4, yc - 0.5), (px(b) - 1.4, yc + 0.5)],
            facecolor=col,
            edgecolor="none",
        )
        c.marker(px(a), yc, "o", 3.2, color=col, markeredgewidth=0, zorder=5)
        c.marker(
            px(b),
            yc,
            "o",
            3.2,
            markerfacecolor="white",
            markeredgecolor=col,
            markeredgewidth=0.8,
            zorder=5,
        )
        c.text(px(a) - 1.4, y, str(a), size=SIZE_SMALL - 0.5, ha="right", color=col)
        c.text(px(b) + 1.4, y, str(b), size=SIZE_SMALL - 0.5, color=col, weight="bold")
        c.text(x1, y, str(nch), size=SIZE_SMALL - 0.5, ha="right", color=MUTED)
    ya = y + 2.2
    c.line([px0, px1], [ya, ya], color=INK, lw=0.5)
    for v in range(0, 61, 10):
        c.line([px(v)] * 2, [ya, ya + 0.8], color=INK, lw=0.5)
        c.text(px(v), ya + 3.2, str(v), size=SIZE_SMALL - 0.5, ha="center")
    c.text((px0 + px1) / 2, ya + 6.4, "robust events (number)", size=SIZE_SMALL - 0.5, ha="center")
    stem = COMP[("ag5", "Formicinae stem: losses, robust/highest")]
    (m_r, m_h), (r_r, r_h) = stem["main"].split("/"), stem["rerun"].split("/")
    assert (m_r, m_h) == (r_r, r_h)
    y = ya + 11.0
    c.text(
        x0,
        y,
        f"Ag5, formicine stem: {m_r} robust losses ({m_h} at most) in both analyses",
        size=SIZE_SMALL,
    )
    ly = y + 4.6
    c.marker(x0 + 0.8, ly - 0.8, "o", 3.2, color=INK, markeredgewidth=0)
    c.text(x0 + 2.2, ly, "main analysis", size=SIZE_SMALL - 0.5, color=MUTED)
    c.marker(
        x0 + 18.0,
        ly - 0.8,
        "o",
        3.2,
        markerfacecolor="white",
        markeredgecolor=INK,
        markeredgewidth=0.8,
    )
    c.text(
        x0 + 19.4,
        ly,
        "with the 4 missed copies (added losses not genome-checked)",
        size=SIZE_SMALL - 0.5,
        color=MUTED,
    )
    return ly + 1.0


# ---------------------------------------------------------------- panel b: tandem clusters
def panel_b(c, x0, y0, bottom):
    """Proportions with 95% Wilson intervals; clustering compared within species (Wilcoxon signed-rank)."""
    letter(c, x0 - 3.0, y0, "b")
    px0, px1 = x0 + 10.0, W - 20.0
    px = lambda v: px0 + v * (px1 - px0)
    blocks = [
        (
            "Copies in tandem clusters",
            lambda d: (d["copies"], d["total"]),
            lambda d: f"{d['copies']}/{d['total']} ({d['n']} clusters)",
        ),
        (
            "Neighbouring pairs that are sister copies",
            lambda d: (d["sister"], d["pairs"]),
            lambda d: f"{d['sister']}/{d['pairs']}",
        ),
    ]
    y = y0 + 3.6
    for title, frac, lab in blocks:
        c.text(x0, y, title, size=SIZE_SMALL, weight="bold")
        ks = {}
        for f, name, col in (("ag5", "Ag5", INK), ("pla1", "PLA1", GREY_MID)):
            y += 4.0
            yc = y - 0.8
            k, n = frac(CL[f])
            ks[f] = (k, n)
            lo, hi = wilson(k, n)
            c.text(x0, y, name, size=SIZE_SMALL)
            c.line([px0, px1], [yc, yc], color="#eeeeee", lw=0.4)
            c.line([px(lo), px(hi)], [yc, yc], color=col, lw=1.0)
            c.marker(px(k / n), yc, "o", 3.4, color=col, markeredgewidth=0, zorder=5)
            c.text(px1 + 1.2, y, lab(CL[f]), size=SIZE_SMALL - 0.5, color=INK)
        if title == "Copies in tandem clusters":
            q = PAIRED
            c.text(
                x0,
                y + 3.6,
                f"within species: Ag5 higher in {q['ag5']} of {q['n']}, PLA1 in {q['pla1']}; "
                rf"$\mathit{{p}}$ = {p_text(q['p'])}",
                size=SIZE_SMALL - 0.5,
                color=MUTED,
            )
            y += 7.8
        else:
            y += 6.0
    ya = y - 5.0
    c.line([px0, px1], [ya, ya], color=INK, lw=0.5)
    for v in (0, 0.25, 0.5, 0.75, 1.0):
        c.line([px(v)] * 2, [ya, ya + 0.8], color=INK, lw=0.5)
        c.text(px(v), ya + 3.2, f"{v * 100:.0f}", size=SIZE_SMALL - 0.5, ha="center")
    c.text(
        (px0 + px1) / 2,
        ya + 6.4,
        "share (%), with 95% confidence interval",
        size=SIZE_SMALL - 0.5,
        ha="center",
    )
    return ya + 6.4


def render(c):
    xmid = 96.0
    ya = panel_a(c, 4.0, 2.0, xmid - 4.0)
    c.line([xmid] * 2, [2.0, ya], color="#b4b4b4", lw=0.5)
    yb = panel_b(c, xmid + 5.0, 2.0, ya)
    return max(ya, yb)


def caption():
    a = COMP[("ag5", "roots")]
    return (
        "Figure 6. The four missed copies change the event totals but not the formicine result, and Ag5 copies lie "
        "in tandem clusters more often than PLA1 copies. (a) Robust duplications and losses before (filled) and "
        "after (open) the four intact copies that no annotation contained were added to the gene sets (Ag5 in "
        "Leptanilla and Tetraponera, PLA1 in Stictoponera and Vollenhovia) and the gene trees and reconciliation "
        "were repeated. Notes give the number of branches whose robust count changed. The losses added in the "
        "reanalysis were not checked against the genomes. The Ag5 reanalysis used the outgroup root only "
        f"(main analysis: {a['main'].replace(',', ' and ').replace('_', ' ')}). (b) Share of each family's copies "
        "in tandem clusters (copies with at most five annotated genes between them on a scaffold), and share of "
        "neighbouring pairs whose copies are each other's closest relatives in the gene tree, with 95% Wilson "
        "intervals. Clustering was also compared within species, where both families share one assembly: in the "
        f"{PAIRED['n']} species with at least two copies of each family, the share of copies in clusters was higher "
        f"for Ag5 in {PAIRED['ag5']}, higher for PLA1 in {PAIRED['pla1']} and equal in {PAIRED['ties']} (Wilcoxon "
        f"signed-rank test, p = {PAIRED['p']:.4f}; species are related, so they are not fully independent). Assembly "
        "contiguity differs widely between species (scaffold N50 18 kb to 30 Mb), so clusters on short scaffolds "
        "can be missed."
    )


if __name__ == "__main__":
    export(render, OUT, W, caption(), "figure-6")
