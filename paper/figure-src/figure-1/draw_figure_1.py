"""Figure 1 (v2): what was counted -- copies per species, family membership, annotation agreement.

Every value is recomputed from the committed ANT outputs:
  s07_species_tree/trees/concat_rooted.tre, s07_species_tree/tables/taxa.tsv   (panel a tree, names)
  s03_homologs/tables/copy_number.tsv                                          (panel a counts)
  s03_homologs/gene_sets/<fam>/exploratory.treefile + figures/fig_s1/<fam>_tips.tsv  (panel b)
  s03_homologs/tables/annotation_comparison.tsv, locus_comparison.tsv          (panels c-d)
Usage: python draw_figure_1.py
"""

import csv
import sys
from collections import Counter
from pathlib import Path

from Bio import Phylo

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "shared"))
from figstyle import (  # noqa: E402
    BAND,
    FAINT,
    GREY_LIGHT,
    INK,
    MUTED,
    SIZE_HEAD,
    SIZE_SMALL,
    WEDGE,
    export,
    letter,
    species,
)

OUT = Path(__file__).parent
REP = Path(__file__).resolve().parents[3] / "docs/reports"
W = 160.0
LIGHT = GREY_LIGHT  # disagreement segments
# short names for the human out-anchors (UniProt accession -> gene symbol / name used in the report)
SYMBOL = {"P48060": "GLIPR1", "Q9H4G4": "GAPR-1", "P16233": "PNLIP", "P06858": "LPL"}


def tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


# ---------------------------------------------------------------- data
def load():
    taxa = {r["dataset_id"]: r for r in tsv(REP / "s07_species_tree/tables/taxa.tsv")}
    tree = Phylo.read(REP / "s07_species_tree/trees/concat_rooted.tre", "newick")
    tree.ladderize(reverse=True)
    copies = {
        (r["dataset_id"], r["family"]): int(r["members"])
        for r in tsv(REP / "s03_homologs/tables/copy_number.tsv")
        if r["role"] != "refseq_comparison"
    }
    order = [t.name for t in tree.get_terminals()]
    assert set(order) == set(taxa) == {k[0] for k in copies} and len(order) == 60
    assert sum(v for (_, f), v in copies.items() if f == "ag5") == 128
    assert sum(v for (_, f), v in copies.items() if f == "pla1") == 108

    split = {}
    for fam in ("ag5", "pla1"):
        rows = {r["tip"]: r for r in tsv(REP / f"s03_homologs/figures/fig_s1/{fam}_tips.tsv")}
        t = Phylo.read(REP / f"s03_homologs/gene_sets/{fam}/exploratory.treefile", "newick")
        fam_side = frozenset(k for k, r in rows.items() if r["class"] in ("member", "in_anchor"))
        everything = frozenset(rows)
        sup = None
        for cl in (
            t.get_nonterminals()
        ):  # read support on the unrooted tree as stored: rerooting moves labels
            s = frozenset(x.name for x in cl.get_terminals())
            if s in (fam_side, everything - fam_side):
                sup = cl.confidence if cl.confidence is not None else float(cl.name)
        assert sup is not None, f"{fam}: defining split not found"
        sample = lambda side, rows=rows: sum(
            1 for k in side if rows[k]["role"] in ("ant", "outgroup")
        )
        split[fam] = dict(
            inside=sample(fam_side),
            outside=sample(everything - fam_side),
            support=sup,
            in_anchors=[
                rows[k]["label"].split(",")[0] for k in fam_side if rows[k]["class"] == "in_anchor"
            ],
            out_anchors=[
                SYMBOL[k.split("__")[1]]
                for k in everything - fam_side
                if rows[k]["class"] == "out_anchor"
            ],
        )
    assert (split["ag5"]["inside"], split["pla1"]["inside"]) == (128, 108)

    ann = [
        r
        for r in tsv(REP / "s03_homologs/tables/annotation_comparison.tsv")
        if r["shared_assembly"] == "yes"
    ]
    shared = {r["dataset_id"] for r in ann}
    loci = [
        r
        for r in tsv(REP / "s03_homologs/tables/locus_comparison.tsv")
        if r["dataset_id"] in shared
    ]
    counts = dict(equal=sum(r["difference"] == "0" for r in ann), n=len(ann), ants=len(shared))
    locus = Counter(r["class"] for r in loci)
    order_cls = ["match", "split_in_gaga", "merged_in_gaga", "refseq_only", "gaga_only"]
    matrix = []
    for r in sorted(ann, key=lambda r: (r["family"], r["species"])):
        rl = sorted(
            (x for x in loci if (x["dataset_id"], x["family"]) == (r["dataset_id"], r["family"])),
            key=lambda x: order_cls.index(x["class"]),
        )
        genes = lambda g: len([x for x in g.split(";") if x])
        matrix.append(
            dict(
                family=r["family"],
                species=r["species"],
                gaga=int(r["gaga_members"]),
                refseq=int(r["refseq_members"]),
                loci=[(genes(x["gaga_genes"]), genes(x["refseq_genes"]), x["class"]) for x in rl],
            )
        )
    mpha = [r for r in loci if r["dataset_id"] == "GAGA-0245" and r["family"] == "ag5"]
    return taxa, tree, order, copies, split, counts, locus, mpha, matrix


# ---------------------------------------------------------------- panel a
def panel_a(c, taxa, tree, order, copies, legend_y):
    """Rows are spaced so the legend baseline lands on legend_y (aligned with the last line of panel c)."""
    x_tree, x_leaf, x_name = 3.0, 19.5, 22.4
    x_ag5, x_pla, dx = 51.0, 69.0, 1.18
    x_br = 77.5
    y0 = 11.0
    row = (legend_y - 8.4 - y0) / (len(order) - 1)
    assert row >= 1.9, f"panel a rows too tight: {row:.2f} mm"
    letter(c, 0.5, 2.0, "a")
    c.text(x_ag5 - 0.5, 6.0, "Ag5", size=SIZE_HEAD, weight="bold")
    c.text(x_pla - 0.5, 6.0, "PLA1", size=SIZE_HEAD, weight="bold")
    c.text(x_ag5 - 0.5, 8.6, "annotated copies per species", size=SIZE_SMALL, color=MUTED)

    ys = {name: y0 + i * row for i, name in enumerate(order)}
    depths = tree.depths(unit_branch_lengths=True)
    dmax = max(depths.values())
    step = (x_leaf - x_tree) / dmax

    def ypos(cl):
        if cl.is_terminal():
            return ys[cl.name]
        return (ypos(cl.clades[0]) + ypos(cl.clades[-1])) / 2

    def draw(cl, x):
        y = ypos(cl)
        for ch in cl.clades:
            xc = x_leaf if ch.is_terminal() else x + step
            yc = ypos(ch)
            c.line([x, x], [y, yc], color=INK, lw=0.4, solid_capstyle="projecting")
            c.line([x, xc], [yc, yc], color=INK, lw=0.4)
            if not ch.is_terminal():
                draw(ch, xc)

    draw(tree.root, x_tree)
    c.line([x_tree - 1.2, x_tree], [ypos(tree.root)] * 2, color=INK, lw=0.4)

    allergen_species = {"Solenopsis invicta", "Vespula vulgaris"}
    for name in order:
        y = ys[name]
        sp = taxa[name]["species"]
        c.text(x_name, y + 0.68, species(sp), size=SIZE_SMALL)
        if sp in allergen_species:
            c.star(x_name - 1.4, y, 0.92)
        for fam, x0 in (("ag5", x_ag5), ("pla1", x_pla)):
            n = copies[(name, fam)]
            if n == 0:
                mark = ABSENCE_MARK[ABSENCE[(name, fam)]]
                c.text(x0, y + 0.7, mark, size=SIZE_SMALL, ha="center", color=INK)
            for k in range(n):
                c.marker(x0 + k * dx, y, "o", 2.55, color=INK, markeredgewidth=0)

    # subfamily brackets (contiguous runs in tree order)
    runs, cur = [], None
    for name in order:
        t = taxa[name]
        grp = t["subfamily"] if t["role"] == "ant" else "Outgroups"
        if cur and cur[0] == grp:
            cur[2] = name
        else:
            cur = [grp, name, name]
            runs.append(cur)
    for grp, first, last in runs:
        ya, yb = ys[first] - 0.55, ys[last] + 0.55
        focal = grp == "Formicinae"
        c.line([x_br, x_br], [ya, yb], color=INK, lw=0.9 if focal else 0.5)
        n = sum(1 for nm in order[order.index(first) : order.index(last) + 1])
        label = f"{grp} ({n})" if focal else grp
        c.text(
            x_br + 1.2,
            (ya + yb) / 2 + 0.7,
            label,
            size=SIZE_SMALL,
            color=INK if focal else MUTED,
            weight="bold" if focal else "normal",
        )
    yend = y0 + (len(order) - 1) * row
    ly = yend + 5.0
    c.marker(x_name + 0.5, ly - 0.7, "o", 2.55, color=INK, markeredgewidth=0)
    c.text(x_name + 1.8, ly, "one copy", size=SIZE_SMALL, color=MUTED)
    c.star(x_name + 13.0, ly - 0.7, 0.92)
    c.text(
        x_name + 14.3, ly, "source of the venom-allergen references", size=SIZE_SMALL, color=MUTED
    )
    ly += 3.4
    c.text(x_name, ly, "none annotated, genome search:", size=SIZE_SMALL, color=MUTED)
    x = x_name + 30.5
    for cls, lab in (
        ("deleted", "no locus"),
        ("pseudogene", "pseudogene"),
        ("unresolved", "unresolved"),
    ):
        c.text(x, ly, ABSENCE_MARK[cls], size=SIZE_SMALL, ha="center", color=INK)
        c.text(x + 1.4, ly, lab, size=SIZE_SMALL, color=MUTED)
        x += 1.4 + len(lab) * 1.0 + 2.6
    return ly + 1.0


# ---------------------------------------------------------------- panel b
def panel_b(c, x0, y0, split):
    letter(c, x0 - 3.0, y0, "b")
    scale = 31.0 / 864.0  # mm per candidate, shared by both families
    xe0, xe1, h = x0 + 33.0, x0 + 40.0, 3.6
    y = y0 + 9.0
    for fam, name in (("ag5", "Ag5"), ("pla1", "PLA1")):
        s = split[fam]
        wout, win = s["outside"] * scale, s["inside"] * scale
        c.text(x0, y - 3.2, name, size=SIZE_HEAD, weight="bold")
        c.poly(
            [(xe0, y), (xe0 - wout, y - h / 2), (xe0 - wout, y + h / 2)],
            facecolor=WEDGE,
            edgecolor="none",
        )
        c.poly(
            [(xe1, y), (xe1 + win, y - h / 2), (xe1 + win, y + h / 2)],
            facecolor=INK,
            edgecolor="none",
        )
        c.line([xe0, xe1], [y, y], color=INK, lw=1.15)
        sup = f"UFBoot {s['support']:.0f}" if fam == "ag5" else f"SH-like {s['support']:.2f}"
        c.text((xe0 + xe1) / 2, y - 2.6, sup, size=SIZE_SMALL, ha="center")
        c.text(
            xe0 - 1.0,
            y + h / 2 + 3.0,
            f"{s['outside']} other candidates",
            size=SIZE_SMALL,
            ha="right",
        )
        c.text(
            xe0 - 1.0,
            y + h / 2 + 5.6,
            f"incl. human {', '.join(sorted(s['out_anchors']))}",
            size=SIZE_SMALL,
            ha="right",
            color=MUTED,
        )
        c.text(
            xe1 + 1.0,
            y + h / 2 + 3.0,
            f"{s['inside']} {name} copies",
            size=SIZE_SMALL,
            weight="bold",
        )
        c.star(xe1 + 1.6, y + h / 2 + 4.9, 0.92)
        c.text(
            xe1 + 2.8,
            y + h / 2 + 5.6,
            ", ".join(sorted(s["in_anchors"], reverse=True)),
            size=SIZE_SMALL,
            color=MUTED,
        )
        y += 19.0
    # scale bar for wedge width
    sy = y - 8.0
    c.line([xe0 - 100 * scale, xe0], [sy, sy], color=INK, lw=0.8)
    for xx in (xe0 - 100 * scale, xe0):
        c.line([xx, xx], [sy - 0.6, sy + 0.6], color=INK, lw=0.5)
    c.text(
        xe0 - 100 * scale - 1.2,
        sy + 0.8,
        "wedge width: 100 candidates",
        size=SIZE_SMALL - 0.5,
        ha="right",
        color=MUTED,
    )
    return sy + 1.0


# ---------------------------------------------------------------- panel c
GW, GH, GSTEP = 2.0, 0.95, 2.5  # locus glyph: width, half height, horizontal step


def glyph(c, x, y, n_gaga, n_ref):
    """One locus: GAGA models in the top half, RefSeq models in the bottom half."""
    for n, yy in ((n_gaga, y - GH - 0.1), (n_ref, y + 0.1)):
        if n == 0:
            c.rect(
                x + 0.15,
                yy + 0.15,
                GW - 0.3,
                GH - 0.3,
                facecolor="white",
                edgecolor="#707070",
                lw=0.4,
            )
            continue
        w = (GW - 0.3 * (n - 1)) / n
        for k in range(n):
            c.rect(x + k * (w + 0.3), yy, w, GH, facecolor=INK, edgecolor="none")


def panel_c(c, x0, y0, counts, locus, matrix):
    letter(c, x0 - 3.0, y0, "c")
    xg, xr, xl = x0 + 18.0, x0 + 25.5, x0 + 28.5
    row = 2.55
    y = y0 + 5.0
    c.text((xg + xr) / 2 - 2.2, y - 2.9, "copies", size=SIZE_SMALL, ha="center", color=MUTED)
    c.line([xg - 4.4, xr], [y - 2.2] * 2, color=MUTED, lw=0.4)
    c.text(xg, y, "GAGA", size=SIZE_SMALL, ha="right", color=MUTED)
    c.text(xr, y, "RefSeq", size=SIZE_SMALL, ha="right", color=MUTED)
    c.text(xl, y, "loci", size=SIZE_SMALL, color=MUTED)
    y += 1.0
    for fam, name in (("ag5", "Ag5"), ("pla1", "PLA1")):
        y += 2.6 if fam == "ag5" else 4.4
        c.text(x0, y, name, size=SIZE_HEAD, weight="bold")
        y += 0.6
        for r in (m for m in matrix if m["family"] == fam):
            y += row
            yc = y - 0.8
            hidden = r["gaga"] == r["refseq"] and any(k != "match" for *_, k in r["loci"])
            if hidden:
                c.rect(
                    x0 - 1.0,
                    yc - row / 2 + 0.05,
                    W - 3.0 - x0 + 1.0,
                    row - 0.1,
                    facecolor=BAND,
                    edgecolor="none",
                )
            g, s_ = r["species"].split()[:2]
            c.text(x0, y, f"{g[0]}. {s_}", size=SIZE_SMALL, style="italic")
            c.text(xg, y, str(r["gaga"]), size=SIZE_SMALL, ha="right")
            c.text(xr, y, str(r["refseq"]), size=SIZE_SMALL, ha="right")
            if not r["loci"]:
                c.line([xl, xl + 0.9], [yc, yc], color=FAINT, lw=0.6)
            for i, (ng, nr, _) in enumerate(r["loci"]):
                glyph(c, xl + i * GSTEP, yc, ng, nr)
            if hidden:
                c.text(
                    xl + len(r["loci"]) * GSTEP + 1.0,
                    y,
                    "no locus shared",
                    size=SIZE_SMALL,
                    weight="bold",
                )
    nl, m = sum(locus.values()), locus["match"]
    assert nl == 41 and m == 26 and sum(len(r["loci"]) for r in matrix) == nl
    y += 5.0
    c.text(
        x0,
        y,
        f"Counts equal in {counts['equal']} of {counts['n']}; loci match in {m} of {nl}.",
        size=SIZE_SMALL,
    )
    v = VERDICTS
    assert sum(v.values()) == nl - m
    y += 3.4
    c.text(
        x0,
        y,
        f"Genome check of the {nl - m}: GAGA right {v['gaga_right']}, RefSeq {v['refseq_right']}, "
        f"unresolved {v['unresolved']}.",
        size=SIZE_SMALL,
    )
    # glyph key
    keys = [
        ((1, 1, "match"), (0, 1, "RefSeq only"), (1, 0, "GAGA only")),
        ((2, 1, "split in GAGA"), (1, 2, "merged in GAGA")),
    ]
    for line in keys:
        y += 4.4
        for i, (ng, nr, lab) in enumerate(line):
            x = x0 + i * 18.0
            glyph(c, x, y - 0.8, ng, nr)
            c.text(x + GW + 0.9, y, lab, size=SIZE_SMALL, color=MUTED)
    c.text(
        x0,
        y + 3.6,
        "Each locus: GAGA models above, RefSeq models below.",
        size=SIZE_SMALL,
        color=MUTED,
    )
    return y + 3.6  # baseline of the last line


# ---------------------------------------------------------------- assembly
DATA = load()
ABSENCE = {
    (r["dataset_id"], r["family"]): r["class"]
    for r in tsv(REP / "s09_loss_verification/tables/absences.tsv")
}
ABSENCE_MARK = {"deleted": "\u00d7", "pseudogene": "\u03c8", "unresolved": "?"}
VERDICTS = Counter(r["verdict"] for r in tsv(REP / "s09_loss_verification/tables/comparison.tsv"))
_, _, _, _, SPLIT, COUNTS, LOCUS, MPHA, MATRIX = DATA


def render(c):
    taxa, tree, order, copies, split, counts, locus, mpha, matrix = DATA
    xr = 103.0
    yb = panel_b(c, xr, 2.0, split)
    c.line([xr - 3.0, W - 3.0], [yb + 3.5] * 2, color="#b4b4b4", lw=0.5)
    yc = panel_c(c, xr, yb + 6.0, counts, locus, matrix)
    ya = panel_a(c, taxa, tree, order, copies, legend_y=yc)
    return max(ya, yc + 1.0)


def caption():
    split_r = next(r for r in MPHA if r["class"] == "split_in_gaga")
    only_r = next(r for r in MPHA if r["class"] == "refseq_only")
    g1, g2 = split_r["gaga_genes"].split(";")
    a, p = SPLIT["ag5"], SPLIT["pla1"]
    return (
        "Figure 1. Ag5 is absent from every formicine annotation, whereas PLA1 is nearly universal; family membership "
        "is set by one well-supported split, and the two annotations of the same genome often disagree. "
        "(a) Annotated Ag5 and PLA1 copies (dots) in the 60 sampled species, ordered by the "
        "concatenated species tree (topology only). Where no copy is annotated, the symbol gives the result of the "
        "genome search: no locus of the family (×), a pseudogene (ψ) or an unresolved locus (?). Brackets give "
        "subfamilies. "
        f"(b) Family membership in the exploratory trees. Each family is the side of one split that holds both venom "
        f"allergens ({', '.join(sorted(a['in_anchors'], reverse=True))}; {', '.join(sorted(p['in_anchors'], reverse=True))}) "
        f"and neither human non-venom relative ({', '.join(sorted(a['out_anchors']))}; pancreatic lipase PNLIP and "
        "lipoprotein lipase LPL). Wedge widths are proportional to the candidates on each side, on one "
        "scale for both families; counts cover the 60 sampled species, without the RefSeq comparison annotations "
        f"or the four reference proteins. Support for the split: UFBoot {a['support']:.0f} (Ag5, IQ-TREE) and "
        f"SH-like {p['support']:.2f} (PLA1, FastTree). "
        f"(c) The GAGA and RefSeq annotations of the {COUNTS['ants']} ants whose annotations share an assembly, so "
        "that any difference comes from the annotation. For each species and family, the copy counts of both "
        "annotations and one glyph per locus: GAGA's gene models in the upper half, RefSeq's in the lower half, an open "
        "outline where an annotation has no model. In Monomorium pharaonis (shaded), both annotations count two Ag5 copies "
        f"but share no locus: GAGA splits RefSeq gene {split_r['refseq_genes']} into two models ({g1}, {g2}) and has "
        f"no model for {only_r['refseq_genes']}. Of the {sum(VERDICTS.values())} loci that differ, the genome "
        f"supports GAGA at {VERDICTS['gaga_right']}, RefSeq at {VERDICTS['refseq_right']} and neither clearly at "
        f"{VERDICTS['unresolved']}. Black stars mark the venom-allergen references and the species they come from."
    )


if __name__ == "__main__":
    export(render, OUT, W, caption(), "figure-1")
