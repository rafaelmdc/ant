"""Methods figure 3: how a genome search becomes a verdict on an inferred loss.

Three levels, as in the Methods: each unannotated locus, each species below the loss branch, each inferred loss.
Counts are read from the committed step-9 outputs (ant/docs/reports/s09_loss_verification/tables).
Usage: python draw_methods_3.py
"""

import csv
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "shared"))
from figstyle import INK, MUTED, export  # noqa: E402

# Sparse figure: larger type than the house minimum, so it stays readable when printed.
SIZE_HEAD, SIZE_TEXT, SIZE_SMALL = 7.5, 7.5, 6.5

OUT = Path(__file__).parent
S09 = Path(__file__).resolve().parents[3] / "docs/reports/s09_loss_verification/tables"
W = 160.0
BOX = "#f3f3f3"


def tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def counts():
    loci = [
        r
        for r in tsv(S09 / "loci.tsv")
        if r["call"] == "family" and r["annotation"] == "none" and r["sample"] == "yes"
    ]
    lc = Counter(r["status"] for r in loci)
    bv = [r for r in tsv(S09 / "branch_verdicts.tsv") if int(r["robust"]) > 0]
    v = {}
    for fam in ("ag5", "pla1"):
        rows = [r for r in bv if r["family"] == fam]
        rob = sum(int(r["robust"]) for r in rows)
        ver = sum(int(r["verified"]) for r in rows)
        ref = sum(int(r["refuted_max"]) for r in rows)
        v[fam] = dict(robust=rob, verified=ver, refuted=ref, unresolved=rob - ver - ref)
    ab = Counter(r["class"] for r in tsv(S09 / "absences.tsv"))
    # checks against the Results text
    assert (lc["intact"], lc["broken"], lc["unresolved"]) == (4, 56, 160), lc
    assert (
        v["ag5"]["verified"],
        v["ag5"]["robust"],
        v["pla1"]["verified"],
        v["pla1"]["robust"],
    ) == (25, 31, 10, 19)
    assert v["ag5"]["refuted"] == v["pla1"]["refuted"] == 0
    assert (ab["deleted"], ab["pseudogene"], ab["unresolved"]) == (11, 1, 6), ab
    return lc, v, ab


LC, V, AB = counts()


# ---------------------------------------------------------------- panel a: locus classes as gene models
EXON = INK
SCAF = "#707070"


def gene_model(
    c, y, exons, stop_at=None, frameshift_at=None, scaffold=(None, None), nrun=None, end_cut=None
):
    """Draw exons (list of (start, end) in mm) on a scaffold line at height y."""
    s0, s1 = scaffold
    c.line([s0, s1], [y, y], color=SCAF, lw=0.6)
    for (a, b), (cc, d) in zip(exons, exons[1:]):  # introns
        mid = (b + cc) / 2
        c.line([b, mid, cc], [y, y - 1.0, y], color=EXON, lw=0.5)
    for a, b in exons:
        c.rect(a, y - 0.9, b - a, 1.8, facecolor=EXON, edgecolor="none")
    if stop_at is not None:
        c.text(stop_at, y - 1.4, "*", size=SIZE_TEXT + 1, ha="center", weight="bold", color=INK)
    if frameshift_at is not None:
        c.line([frameshift_at, frameshift_at], [y - 1.6, y + 1.6], color="white", lw=1.4)
    if nrun is not None:
        a, b = nrun
        c.rect(a, y - 0.9, b - a, 1.8, facecolor="white", edgecolor=SCAF, lw=0.5, hatch="//////")
        c.text((a + b) / 2, y - 1.8, "run of N", size=SIZE_SMALL - 1.0, ha="center", color=MUTED)
    if end_cut is not None:
        c.line([end_cut, end_cut], [y - 1.8, y + 1.8], color=SCAF, lw=0.8)


def panel_a(c, x0, y0, w):
    """The three locus classes in three equal columns: query reference, gene model, class and rule."""
    from figstyle import letter

    letter(c, x0 - 2.0, y0, "a")
    gutter = 8.0
    colw = (W - 4.0 - x0 - 2 * gutter) / 3
    y = y0 + 4.4  # query bars
    ym = y + 5.6  # gene models
    full = [(0.0, 0.28), (0.37, 0.65), (0.74, 1.0)]
    for i, (name, rule, kind) in enumerate(
        [
            (
                f"intact ({LC['intact']})",
                ["≥ 80% of the query,", "no frameshift or stop codon"],
                "intact",
            ),
            (
                f"broken ({LC['broken']})",
                ["frameshift (gap) or premature", "stop codon (*): a pseudogene"],
                "broken",
            ),
            (
                f"unresolved ({LC['unresolved']})",
                ["partial, or within 1 kb of a scaffold", "end or a run of ≥ 10 N"],
                "unresolved",
            ),
        ]
    ):
        cx = x0 + i * (colw + gutter)
        q0, q1 = cx + 3.0, cx + colw - 3.0  # query span; scaffold overhangs 3 mm each side
        f = lambda t, q0=q0, q1=q1: q0 + t * (q1 - q0)
        c.rect(q0, y - 0.6, q1 - q0, 1.2, facecolor="#d9d9d9", edgecolor="none")
        if kind == "intact":
            gene_model(c, ym, [(f(a), f(b)) for a, b in full], scaffold=(cx, cx + colw))
        elif kind == "broken":
            gene_model(
                c,
                ym,
                [(f(a), f(b)) for a, b in full],
                scaffold=(cx, cx + colw),
                stop_at=f(0.51),
                frameshift_at=f(0.87),
            )
        else:
            gene_model(
                c,
                ym,
                [(f(0.30), f(0.48)), (f(0.57), f(0.75))],
                scaffold=(cx, cx + colw),
                nrun=(f(0.77), f(1.0)),
            )
        c.text(q0, ym + 6.4, name, size=SIZE_SMALL, weight="bold")
        for k, ln in enumerate(rule):
            c.text(q0, ym + 9.2 + k * 2.6, ln, size=SIZE_SMALL - 0.5, color=MUTED)
    yb = ym + 9.2 + 2.6 + 4.8
    c.text(
        x0 + 3.0,
        yb,
        "Loci found by the genome search and contained in no annotation, in the 60 sampled genomes. "
        "Grey bar: the query protein; black: exons.",
        size=SIZE_SMALL - 0.5,
        color=MUTED,
    )
    return yb


# ---------------------------------------------------------------- panel b: the verdict rule as a table
def panel_b(c, x0, y0):
    from figstyle import letter

    letter(c, x0 - 2.0, y0, "b")
    a, p = V["ag5"], V["pla1"]
    cv, cr, ca, cp = x0 + 3.0, x0 + 27.0, W - 26.0, W - 7.0
    y = y0 + 6.0
    c.text(cv, y, "Verdict", size=SIZE_SMALL, weight="bold")
    c.text(
        cr,
        y,
        "Rule, in order, over every species below the loss branch",
        size=SIZE_SMALL,
        weight="bold",
    )
    c.text(ca, y, "Ag5", size=SIZE_SMALL, weight="bold", ha="right")
    c.text(cp, y, "PLA1", size=SIZE_SMALL, weight="bold", ha="right")
    c.line([x0 + 3.0, W - 4.0], [y + 1.3] * 2, color=INK, lw=0.6)
    rows = [
        (
            "1  Refuted",
            ["an intact locus of the lost lineage", "a copy the annotation missed"],
            a["refuted"],
            p["refuted"],
        ),
        (
            "2  Unresolved",
            [
                "otherwise, an unresolved locus of the lost lineage, or a locus of uncertain family "
                "or lineage",
                "partial or near an assembly gap; best hit tied or not decisive",
            ],
            a["unresolved"],
            p["unresolved"],
        ),
        (
            "3  Supported",
            [
                "otherwise: only broken loci of the lost lineage, or none",
                "pseudogenisation or deletion in every species",
            ],
            a["verified"],
            p["verified"],
        ),
    ]
    y += 1.3
    for i, (verdict, rule, na, npl) in enumerate(rows):
        y += 4.2
        c.text(cv, y, verdict, size=SIZE_SMALL, weight="bold", color=INK)
        for k, ln in enumerate(rule):
            c.text(cr, y + k * 2.6, ln, size=SIZE_SMALL - 0.5, color=INK if k == 0 else MUTED)
        c.text(ca, y, str(na), size=SIZE_SMALL, ha="right", weight="bold" if i == 2 else "normal")
        c.text(cp, y, str(npl), size=SIZE_SMALL, ha="right", weight="bold" if i == 2 else "normal")
        y += 5.2
        if i < 2:
            c.line([x0 + 3.0, W - 4.0], [y - 1.0] * 2, color="#dddddd", lw=0.4)
    c.line([x0 + 3.0, W - 4.0], [y + 0.2] * 2, color=INK, lw=0.6)
    y += 3.6
    c.text(cr, y, "robust losses", size=SIZE_SMALL - 0.5, color=MUTED)
    c.text(ca, y, str(a["robust"]), size=SIZE_SMALL - 0.5, ha="right", color=MUTED)
    c.text(cp, y, str(p["robust"]), size=SIZE_SMALL - 0.5, ha="right", color=MUTED)
    y += 4.4
    c.text(
        x0 + 3.0,
        y,
        f"Whole-family absences, same rule: {AB['deleted']} deletions, {AB['pseudogene']} pseudogene, "
        f"{AB['unresolved']} unresolved.",
        size=SIZE_SMALL - 0.5,
        color=MUTED,
    )
    return y


def render(c):
    ya = panel_a(c, 4.0, 2.0, W)
    c.line([3.0, W - 3.0], [ya + 3.0] * 2, color="#b4b4b4", lw=0.5)
    yb = panel_b(c, 4.0, ya + 5.0)
    return yb + 1.0


def caption():
    return (
        "Figure M3. Verdicts on inferred losses from the genome search. (a) Classes of the loci that the genome "
        "search assigned to a family and that no annotation contained, drawn as gene models (exons in black) against "
        "the query protein: intact, broken by a frameshift or a premature stop codon (a putative pseudogene), or "
        "unresolved because partial or next to an assembly gap. (b) Each inferred loss was tested in every species "
        "below its branch against the lost lineage, the copies sister to the lost one in the gene tree. The rules "
        "are applied in order; counts are robust losses, and a branch's supported count is the lowest over the "
        "analyses behind its robust count. No loss was refuted."
    )


if __name__ == "__main__":
    export(render, OUT, W, caption(), "methods-3")
