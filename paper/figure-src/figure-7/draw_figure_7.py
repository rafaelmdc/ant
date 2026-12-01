"""Figure 7 (v2): the sting and venom changes, and the Ag5 and PLA1 events on the branches where they happen.

Every value is recomputed from the committed ANT outputs:
  s07_species_tree/trees/concat_rooted.tre (rooted on the outgroups), s07 tables/taxa.tsv
  s10_trait_evolution/tables/review.tsv                       (tip states and their evidence level)
  s10b_ancestral_states/tables/nodes_sting_{main,species}.tsv, counts.tsv
  s11_synthesis/tables/trait_branches.tsv, baseline.tsv
  s03_homologs/tables/copy_number.tsv                         (copies per species)
Usage: python draw_figure_7.py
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
    SIZE_SMALL,
    SIZE_TEXT,
    STING_BRANCH,
    STING_FILL,
    SUBFAMILY,
    export,
    letter,
    species,
    tint,
    wilson,
)

OUT = Path(__file__).parent
REP = Path(__file__).resolve().parents[3] / "docs/reports"
W = 160.0
STING = STING_BRANCH  # branch colours; boxes and chips use STING_FILL with an ink edge
UNKNOWN = INK  # equivocal branches: thin dotted ink (dashed is the outgroup)
EQUIVOCAL = dict(dashes=(0.5, 0.8))
SMALL = 0.65  # weaker evidence = smaller mark
CHEM = {"protein": "o", "formic_acid": "^", "alkaloid": "D", "non_venom_defence": "x"}
CHEM_LABEL = {
    "protein": "protein",
    "formic_acid": "formic acid",
    "alkaloid": "alkaloid",
    "non_venom_defence": "non-venom defence",
}


def tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


# ---------------------------------------------------------------- data
def load():
    taxa = {r["dataset_id"]: r for r in tsv(REP / "s07_species_tree/tables/taxa.tsv")}
    tree = Phylo.read(REP / "s07_species_tree/trees/concat_rooted.tre", "newick")
    tree.ladderize(reverse=True)  # rooted on the four outgroups; same row order as Figs. 1a and 5
    assert len(tree.get_terminals()) == 60
    tips = {}
    for r in tsv(REP / "s10_trait_evolution/tables/review.tsv"):
        tips[(r["dataset_id"], r["character"])] = (r["after_state"], r["after_level"])
    nodes = {
        run: {
            frozenset(r["key"].split(",")): r
            for r in tsv(REP / f"s10b_ancestral_states/tables/nodes_sting_{run}.tsv")
        }
        for run in ("main", "species")
    }
    counts = {
        (r["run"], r["count"]): r for r in tsv(REP / "s10b_ancestral_states/tables/counts.tsv")
    }
    tb = tsv(REP / "s11_synthesis/tables/trait_branches.tsv")
    base = {
        r["family"]: r
        for r in tsv(REP / "s11_synthesis/tables/baseline.tsv")
        if r["branches"] == "inner"
    }
    copies = {
        (r["dataset_id"], r["family"]): int(r["members"])
        for r in tsv(REP / "s03_homologs/tables/copy_number.tsv")
        if r["role"] != "refseq_comparison"
    }
    # checks against the Results text
    known = [d for (d, ch), (s, _) in tips.items() if ch == "sting" and s != "unknown"]
    assert len(known) == 49
    form = [d for d in taxa if taxa[d]["subfamily"] == "Formicinae"]
    assert (
        all(copies[(d, "ag5")] == 0 and 1 <= copies[(d, "pla1")] <= 3 for d in form)
        and len(form) == 11
    )
    assert (
        counts[("sting_main", "reductions")]["median"],
        counts[("sting_species", "reductions")]["median"],
    ) == ("4", "2")
    return taxa, tree, tips, nodes, counts, tb, base, copies


TAXA, TREE, TIPS, NODES, COUNTS, TB, BASE, COPIES = load()
OUTGROUPS = {d for d, t in TAXA.items() if t["role"] != "ant"}
assert len(OUTGROUPS) == 4
OUTCOL = "#707070"  # outgroup lineages: rooting only, no trait reconstruction


def node_state(clade, run="main"):
    key = frozenset(t.name for t in clade.get_terminals())
    if key & OUTGROUPS:
        return "outgroup"
    if len(key) == 1:
        s, _ = TIPS[(next(iter(key)), "sting")]
        return s if s in STING else None
    r = NODES[run].get(key)
    if r is None or r["tier"] not in ("called", "favoured"):
        return None
    return r["top_state"]


# branches where the reconstruction changes a trait, numbered in tree order
def changed_branches():
    by_branch = {}
    for r in TB:
        by_branch.setdefault(r["branch"], []).append(r)
    return by_branch


CHANGES = changed_branches()
SP_FUNGUS = next(r for r in NODES["species"].values() if r["branch"] == "B105")


def branch_key(b):
    r = (
        next(x for x in NODES["main"].values() if x["branch"] == b)
        if any(x["branch"] == b for x in NODES["main"].values())
        else None
    )
    if r:
        return frozenset(r["key"].split(","))
    # terminal branch: find the tip by label
    label = CHANGES[b][0]["label"]
    d = next(d for d, t in TAXA.items() if t["species"] == label)
    return frozenset([d])


# ---------------------------------------------------------------- panel a
def panel_a(c):
    letter(c, 0.5, 2.0, "a")
    order = [t.name for t in TREE.get_terminals()]
    row, y0 = 2.0, 11.5
    ys = {n: y0 + i * row for i, n in enumerate(order)}
    x_root, x_leaf, x_name = 3.5, 36.0, 37.5
    x_st, x_ch, x_ag, x_pl = 69.0, 76.0, 82.8, 88.8
    for x, lab in ((x_st, "Sting"), (x_ch, "Venom"), (x_ag, "Ag5"), (x_pl, "PLA1")):
        c.text(x, 9.2, lab, size=SIZE_SMALL, weight="bold", ha="center")
    c.text((x_ag + x_pl) / 2, 6.4, "copies", size=SIZE_SMALL, ha="center", color=MUTED)
    c.line([x_ag - 2.0, x_pl + 2.0], [7.1, 7.1], color=MUTED, lw=0.4)

    depths = TREE.depths(unit_branch_lengths=True)
    step = (x_leaf - x_root) / max(depths.values())

    def ypos(cl):
        return ys[cl.name] if cl.is_terminal() else (ypos(cl.clades[0]) + ypos(cl.clades[-1])) / 2

    def col(cl):
        s = node_state(cl)
        return OUTCOL if s == "outgroup" else (STING[s] if s else UNKNOWN)

    def dash(cl):
        st = node_state(cl)
        return dict(dashes=(1.4, 0.9)) if st == "outgroup" else (EQUIVOCAL if not st else {})

    tag_pos = {}
    change_keys = {b: branch_key(b) for b in CHANGES}

    def draw(cl, x):
        y = ypos(cl)
        for ch in cl.clades:
            xc = x_leaf if ch.is_terminal() else x + step
            yc = ypos(ch)
            cc = col(ch)
            lw = 0.8
            c.line([x, x], [y, yc], color=col(cl), lw=0.63, solid_capstyle="projecting", **dash(cl))
            c.line([x, xc], [yc, yc], color=cc, lw=lw, **dash(ch))
            k = frozenset(t.name for t in ch.get_terminals())
            for b, kk in change_keys.items():
                if kk == k:
                    tag_pos[b] = ((x + min(xc, x + 6.0)) / 2, yc)
            if not ch.is_terminal():
                draw(ch, xc)

    draw(TREE.root, x_root)
    c.line([x_root - 1.2, x_root], [ypos(TREE.root)] * 2, color=OUTCOL, lw=0.5)
    # numbered tags on the changed branches, in tree order (top to bottom)
    numbered = sorted(tag_pos, key=lambda b: tag_pos[b][1])
    for i, b in enumerate(numbered, 1):
        x, y = tag_pos[b]
        c.circle(x, y, 0.95, facecolor="white", edgecolor=INK, lw=0.5, zorder=7)
        c.text(x, y + 0.6, str(i), size=SIZE_SMALL - 1.0, ha="center", weight="bold", zorder=8)

    # tip rows
    form = [n for n in order if TAXA[n]["subfamily"] == "Formicinae"]
    fy0, fy1 = ys[form[0]] - row / 2, ys[form[-1]] + row / 2
    c.rect(
        x_name - 1.0,
        fy0,
        x_pl + 3.0 - (x_name - 1.0),
        fy1 - fy0,
        facecolor=tint(SUBFAMILY["Formicinae"], 0.13),
        edgecolor="none",
        zorder=0,
    )
    for n in order:
        y = ys[n]
        c.text(x_name, y + 0.68, species(TAXA[n]["species"]), size=SIZE_SMALL + 0.3)
        if n in OUTGROUPS:  # no trait codes: rooting only
            c.text(
                (x_st + x_ch) / 2,
                y + 0.68,
                "traits not scored",
                size=SIZE_SMALL - 1.0,
                ha="center",
                color=MUTED,
            )
            for fam, x in (("ag5", x_ag), ("pla1", x_pl)):
                v = COPIES[(n, fam)]
                c.text(
                    x, y + 0.68, str(v), size=SIZE_SMALL, ha="center", color=INK if v else "#707070"
                )
            continue
        # sting box: fill = state; full size at species level, smaller from a congener or the subfamily
        s, lev = TIPS[(n, "sting")]
        states = [x for x in s.split("|") if x in STING]
        if not states:
            c.line([x_st - 0.5, x_st + 0.5], [y, y], color=UNKNOWN, lw=0.6)
        for k, st in enumerate(states):
            w = 2.2 / len(states)
            xx = x_st - 1.1 + k * w
            k_ = 1.0 if lev == "species" else SMALL
            c.rect(
                xx + w * (1 - k_) / 2,
                y - 0.75 * k_,
                w * k_,
                1.5 * k_,
                facecolor=STING_FILL[st],
                edgecolor=INK,
                lw=0.4,
            )
        # chemistry glyph
        s, lev = TIPS[(n, "chemistry")]
        chems = [x for x in s.split("|") if x in CHEM]
        if not chems:
            c.line([x_ch - 0.5, x_ch + 0.5], [y, y], color=UNKNOWN, lw=0.6)
        for k, ch in enumerate(chems):
            xx = x_ch + (k - (len(chems) - 1) / 2) * 1.6
            k_ = 1.0 if lev == "species" else SMALL
            c.marker(
                xx,
                y,
                CHEM[ch],
                (2.6 if ch != "x" else 2.4) * k_,
                markerfacecolor=INK,
                markeredgecolor=INK,
                markeredgewidth=0.6,
            )
        for fam, x in (("ag5", x_ag), ("pla1", x_pl)):
            v = COPIES[(n, fam)]
            c.text(
                x,
                y + 0.68,
                str(v),
                size=SIZE_SMALL,
                ha="center",
                color=INK if v else "#707070",
                weight="bold" if (v == 0 and TAXA[n]["subfamily"] == "Formicinae") else "normal",
            )
    c.text(
        x_pl + 3.6,
        (fy0 + fy1) / 2,
        "Formicinae",
        size=SIZE_SMALL,
        weight="bold",
        rotation=90,
        ha="center",
        va="center",
    )
    og = [n for n in order if n in OUTGROUPS]
    assert order.index(og[-1]) - order.index(og[0]) == len(og) - 1  # contiguous block
    c.text(
        x_pl + 3.6,
        (ys[og[0]] + ys[og[-1]]) / 2,
        "Outgroups",
        size=SIZE_SMALL - 0.5,
        rotation=90,
        ha="center",
        va="center",
        color=MUTED,
    )

    # legend
    ly = ys[order[-1]] + 5.0
    x = x_root
    for st in ("functional", "reduced", "lost"):
        c.line([x, x + 4.0], [ly - 0.8] * 2, color=STING[st], lw=0.8)
        c.text(x + 5.0, ly, st, size=SIZE_SMALL, color=MUTED)
        x += 5.0 + len(st) * 1.0 + 3.0
    c.line([x, x + 4.0], [ly - 0.8] * 2, color=UNKNOWN, lw=0.8, **EQUIVOCAL)
    c.text(x + 5.0, ly, "equivocal or unknown", size=SIZE_SMALL, color=MUTED)
    x += 5.0 + 21.0
    c.line([x, x + 4.0], [ly - 0.8] * 2, color=OUTCOL, lw=0.5, dashes=(1.4, 0.9))
    c.text(x + 5.0, ly, "outgroup (root)", size=SIZE_SMALL, color=MUTED)
    ly2 = ly + 3.4
    c.rect(x_root, ly2 - 1.55, 2.2, 1.5, facecolor=STING_FILL["functional"], edgecolor=INK, lw=0.4)
    c.text(x_root + 3.2, ly2, "state documented for the species", size=SIZE_SMALL, color=MUTED)
    c.rect(
        x_root + 42.4,
        ly2 - 1.3,
        2.2 * SMALL,
        1.5 * SMALL,
        facecolor=STING_FILL["functional"],
        edgecolor=INK,
        lw=0.4,
    )
    c.text(x_root + 45.2, ly2, "from a congener or the subfamily", size=SIZE_SMALL, color=MUTED)
    ly3 = ly2 + 3.4
    x = x_root
    for ch in ("protein", "formic_acid", "alkaloid", "non_venom_defence"):
        c.marker(
            x + 0.8,
            ly3 - 0.8,
            CHEM[ch],
            2.6,
            markerfacecolor=INK,
            markeredgecolor=INK,
            markeredgewidth=0.6,
        )
        c.text(x + 2.2, ly3, CHEM_LABEL[ch], size=SIZE_SMALL, color=MUTED)
        x += 2.2 + len(CHEM_LABEL[ch]) * 1.0 + 3.0
    return ly3 + 1.0, numbered


# ---------------------------------------------------------------- panel b
SHORT = {
    "Formicinae": "Formicine stem",
    "Dolichoderinae": "Dolichoderine stem",
    "MRCA of Cyphomyrmex costatus + Acromyrmex echinatior": "Fungus-growing ants",
    "MRCA of Monomorium pharaonis + Solenopsis invicta": "*Monomorium* + *Solenopsis*",
}


def change_text(rows):
    out = []
    for r in rows:
        to = r["to"].replace("_", " ").replace("non venom defence", "non-venom defence")
        q = (
            ""
            if r["tier"] == "called"
            else f" ({'most likely' if r['tier'] == 'favoured' else 'equivocal'})"
        )
        out.append(f"{'sting' if r['character'] == 'sting' else 'venom'} → {to}{q}")
    return "; ".join(out)


def species_level(b):
    """(holds, label): the sting state at the end of branch b with species-level codes only."""
    rows = [r for r in CHANGES[b] if r["character"] == "sting"]
    if not rows:
        return None, "–"
    k = branch_key(b)
    if len(k) == 1:
        state, level = TIPS[(next(iter(k)), "sting")]
        return (True, "holds") if level == "species" else (False, "unknown")
    r = NODES["species"].get(k)
    if r["tier"] not in ("called", "favoured"):
        return False, "equivocal"
    if r["top_state"] == rows[0]["to"]:
        return True, "holds"
    return False, r["top_state"]


def events(c, x, y, dups, robust, verified):
    """Signed counts: +duplications, -losses, with the genome verdict of the losses underneath."""
    parts = []
    if dups:
        parts.append((f"+{dups}", DUPLICATION))
    if robust:
        parts.append((f"\u2212{robust}", LOSS))
    if not parts:
        c.text(x, y, "–", size=SIZE_SMALL, color="#b0b0b0")
        return
    xx = x
    for txt, col in parts:
        c.text(xx, y, txt, size=SIZE_TEXT, weight="bold", color=col)
        xx += 1.6 * len(txt) + 1.2
    if robust:
        note = (
            "supported"
            if verified == robust
            else "unresolved"
            if verified == 0
            else f"{verified} supported"
        )
        c.text(x, y + 2.5, note, size=SIZE_SMALL - 1.0, color=MUTED)


def chip(c, x, y, state, called=True):
    """A small sting-state chip: fill = state; smaller when the change is not strongly supported."""
    if state not in STING:
        c.text(x + 1.0, y + 0.75, "?", size=SIZE_SMALL, ha="center", color=MUTED)
        return
    k_ = 1.0 if called else SMALL
    c.rect(
        x + 1.0 * (1 - k_),
        y - 0.8 * k_,
        2.0 * k_,
        1.6 * k_,
        facecolor=STING_FILL[state],
        edgecolor=INK,
        lw=0.4,
    )


def chem(c, x, y, state, called=True):
    if state not in CHEM:
        c.text(x, y + 0.75, "?", size=SIZE_SMALL, ha="center", color=MUTED)
        return
    c.marker(
        x,
        y,
        CHEM[state],
        (2.6 if state != "non_venom_defence" else 2.4) * (1.0 if called else SMALL),
        markerfacecolor=INK,
        markeredgecolor=INK,
        markeredgewidth=0.6,
    )


def arrow(c, x, y):
    c.line([x, x + 1.6], [y, y], color=MUTED, lw=0.5)
    c.poly(
        [(x + 2.1, y), (x + 1.4, y - 0.45), (x + 1.4, y + 0.45)], facecolor=MUTED, edgecolor="none"
    )


SHORT_NAME = {
    "Monomorium pharaonis": "*M. pharaonis*",
    "Dorylus orientalis": "*D. orientalis*",
    "MRCA of Monomorium pharaonis + Solenopsis invicta": "*Monomorium* + *Solenopsis*",
}


def panel_b(c, x0, y0, numbered):
    letter(c, x0 - 3.0, y0, "b")
    xn = x0 + 3.0
    xs, xv = x0 + 24.5, x0 + 34.5  # sting chips start, venom symbol start
    xa, xp = x0 + 41.0, x0 + 50.0  # Ag5, PLA1 events
    hy = y0 + 3.6
    for x, lab, ha in (
        (xs + 3.6, "Sting", "center"),
        (xv + 2.0, "Venom", "center"),
        (xa, "Ag5", "left"),
        (xp, "PLA1", "left"),
    ):
        c.text(x, hy, lab, size=SIZE_SMALL, weight="bold", ha=ha)
    c.line([x0, W - 3.0], [hy + 1.2] * 2, color=INK, lw=0.4)
    row = 5.8
    y = hy + 1.2
    for i, b in enumerate(numbered, 1):
        rows = {r["character"]: r for r in CHANGES[b]}
        r0 = next(iter(rows.values()))
        y += row
        yc = y - 0.8
        if i % 2 == 0:
            c.rect(
                x0 - 1.0, y - 3.1, W - 3.0 - x0 + 1.0, row, facecolor="#f6f6f6", edgecolor="none"
            )
        c.circle(x0 + 0.95, yc, 0.95, facecolor="white", edgecolor=INK, lw=0.5)
        c.text(x0 + 0.95, yc + 0.6, str(i), size=SIZE_SMALL - 1.0, ha="center", weight="bold")
        name = SHORT.get(r0["label"], SHORT_NAME.get(r0["label"], r0["label"]))
        if (
            name.startswith("*") and name.count("*") == 2
        ):  # wholly italic: plain italic avoids mathtext spacing
            c.text(xn, y, name.strip("*"), size=SIZE_SMALL, style="italic")
        else:
            c.text(xn, y, name, size=SIZE_SMALL)
        if "sting" in rows:
            r = rows["sting"]
            chip(c, xs, yc, r["from"])
            arrow(c, xs + 2.3, yc)
            chip(c, xs + 4.8, yc, r["to"], r["tier"] == "called")
            holds, _ = species_level(b)
            if not holds:
                c.text(xs + 7.3, y - 0.2, "†", size=SIZE_SMALL, color=INK)
        else:
            c.text(xs + 3.6, y, "–", size=SIZE_SMALL, ha="center", color="#707070")
        if "chemistry" in rows:
            r = rows["chemistry"]
            chem(c, xv + 0.4, yc, r["from"])
            arrow(c, xv + 1.3, yc)
            chem(
                c, xv + 4.3, yc, r["to"] if r["tier"] != "unresolved" else "", r["tier"] == "called"
            )
        else:
            c.text(xv + 2.0, y, "–", size=SIZE_SMALL, ha="center", color="#707070")
        events(
            c,
            xa,
            y,
            int(r0["ag5_duplications"]),
            int(r0["ag5_robust_losses"]),
            int(r0["ag5_verified_losses"]),
        )
        events(
            c,
            xp,
            y,
            int(r0["pla1_duplications"]),
            int(r0["pla1_robust_losses"]),
            int(r0["pla1_verified_losses"]),
        )
    c.line([x0, W - 3.0], [y + 3.2] * 2, color=INK, lw=0.4)
    # key
    y += 6.6
    c.text(x0, y, "+", size=SIZE_SMALL, weight="bold", color=DUPLICATION)
    c.text(x0 + 1.8, y, "duplications,", size=SIZE_SMALL - 0.5, color=MUTED)
    c.text(x0 + 15.0, y, "\u2212", size=SIZE_SMALL, weight="bold", color=LOSS)
    c.text(
        x0 + 16.8,
        y,
        "losses (robust), with the genome verdict below",
        size=SIZE_SMALL - 0.5,
        color=MUTED,
    )
    y += 3.2
    c.text(
        x0, y, "† not recovered with species-level codes only", size=SIZE_SMALL - 0.5, color=MUTED
    )
    y += 3.2
    c.text(
        x0, y, "smaller: not strongly supported;  ? equivocal", size=SIZE_SMALL - 0.5, color=MUTED
    )
    return y + 1.0


def panel_c(c, x0, y0):
    """Share of internal branches carrying a genome-supported loss, with 95% Wilson intervals (descriptive)."""
    letter(c, x0 - 3.0, y0, "c")
    internal = [r for r in TB if r["character"] == "sting" and len(branch_key(r["branch"])) > 1]
    lab_w = 22.0
    px0, px1 = x0 + lab_w, W - 10.0
    px = lambda v: px0 + v * (px1 - px0)
    y = y0 + 1.0
    for fam, name in (("ag5", "Ag5"), ("pla1", "PLA1")):
        k = sum(int(r[f"{fam}_verified_losses"]) > 0 for r in internal)
        base = BASE[fam]
        n_all, k_all = int(base["total"]), int(base["with_verified_loss"])
        c.text(x0, y + 2.6, name, size=SIZE_SMALL, weight="bold")
        y += 2.0
        for lab, kk, nn, col in (
            ("where the sting changed", k, len(internal), INK),
            ("all internal branches", k_all, n_all, "#6a6a6a"),
        ):
            y += 3.3
            yc = y - 0.8
            lo, hi = wilson(kk, nn)
            c.text(x0 + 1.5, y, lab, size=SIZE_SMALL - 0.5, color=MUTED)
            c.line([px0, px1], [yc, yc], color="#eeeeee", lw=0.4)
            c.line([px(lo), px(hi)], [yc, yc], color=col, lw=1.0)
            c.marker(px(kk / nn), yc, "o", 3.0, color=col, markeredgewidth=0, zorder=5)
            c.text(
                px1 + 1.2,
                y,
                f"{kk}/{nn}",
                size=SIZE_SMALL - 0.5,
                color=INK if col == INK else MUTED,
            )
        y += 1.0
    ya = y + 1.4
    c.line([px0, px1], [ya, ya], color=INK, lw=0.5)
    for v in (0, 0.25, 0.5, 0.75, 1.0):
        c.line([px(v)] * 2, [ya, ya + 0.8], color=INK, lw=0.5)
        c.text(px(v), ya + 3.2, f"{v * 100:.0f}", size=SIZE_SMALL - 0.5, ha="center")
    c.text(
        (px0 + px1) / 2,
        ya + 6.2,
        "branches with a genome-supported loss (%, 95% CI)",
        size=SIZE_SMALL - 0.5,
        ha="center",
    )
    assert sum(int(r["ag5_verified_losses"]) > 0 for r in internal) == 3 and len(internal) == 3
    return ya + 6.2


def panel_d(c, x0, y0):
    letter(c, x0 - 3.0, y0, "d")
    lab_w = 17.0
    px0, px1 = x0 + lab_w, W - 14.0
    vmax = 6.0
    px = lambda v: px0 + v / vmax * (px1 - px0)
    runs = (
        ("sting_main", INK, "all codes"),
        ("sting_species", "#707070", "species-level codes only"),
    )
    # key on one line
    ky = y0 + 3.6
    x = x0
    for run, col, lab in runs:
        c.marker(x + 0.8, ky - 0.8, "o", 3.0, color=col, markeredgewidth=0)
        c.text(x + 2.2, ky, lab, size=SIZE_SMALL - 0.5, color=MUTED)
        x += 2.2 + len(lab) * 0.9 + 3.0
    y = ky + 2.0
    for count, name in (("losses", "Losses"), ("reductions", "Reductions")):
        y += 6.0
        c.text(x0, y - 0.9, name, size=SIZE_SMALL, weight="bold")
        for j, (run, col, _) in enumerate(runs):
            r = COUNTS[(run, count)]
            lo, md, hi = float(r["low"]), float(r["median"]), float(r["high"])
            yy = y - 2.2 + j * 2.6
            c.line([px(lo), px(hi)], [yy, yy], color=col, lw=1.0)
            c.marker(px(md), yy, "o", 3.0, color=col, markeredgewidth=0)
            c.text(
                px1 + 1.2,
                yy + 0.7,
                f"{md:.0f} ({lo:.0f}–{hi:.0f})",
                size=SIZE_SMALL - 0.5,
                color=INK if col == INK else MUTED,
            )
    ya = y + 2.4
    c.line([px0, px1], [ya, ya], color=INK, lw=0.5)
    for v in range(0, 7):
        c.line([px(v)] * 2, [ya, ya + 0.8], color=INK, lw=0.5)
        c.text(px(v), ya + 3.2, str(v), size=SIZE_SMALL - 0.5, ha="center")
    c.text(
        (px0 + px1) / 2,
        ya + 6.2,
        "sting changes (median, 95% interval of 500 maps)",
        size=SIZE_SMALL - 0.5,
        ha="center",
    )
    return ya + 6.2


def render(c):
    ya, numbered = panel_a(c)
    xr = 99.5
    c.line([xr - 4.0] * 2, [2.0, ya], color="#b4b4b4", lw=0.5)
    yb = panel_b(c, xr, 2.0, numbered)
    d_height = 26.2  # panel d's last baseline sits d_height below its top
    c_height = 27.8  # panel c's axis title sits c_height below its top
    y0d = ya - 1.0 - d_height
    y0c = (yb + 3.0 + y0d) / 2 - c_height / 2  # centre c between b and d
    yc = panel_c(c, xr, y0c)
    assert abs(yc - (y0c + c_height)) < 0.01
    assert y0c > yb + 5.0 and y0d > yc + 4.0, "panels b, c and d would collide"
    c.line([xr - 3.0, W - 3.0], [(yb + 3.0 + y0c) / 2 - 1.0] * 2, color="#b4b4b4", lw=0.5)
    c.line([xr - 3.0, W - 3.0], [(yc + y0d) / 2] * 2, color="#b4b4b4", lw=0.5)
    yd = panel_d(c, xr, y0d)
    assert abs(yd - (ya - 1.0)) < 0.01
    return max(ya, yd + 1.0)


def caption():
    m = NODES["main"]
    fs = next(r for r in m.values() if r["branch"] == "B113")
    return (
        "Figure 7. The sting was lost once, on the formicine stem, together with the origin of formic acid and the "
        "loss of Ag5, while PLA1 was kept. (a) Sting states reconstructed on the species tree of the 56 ants "
        "(concatenated genes, branch lengths not drawn). The tree is rooted on the four outgroups, drawn dashed. "
        "Their sting and venom were not scored, so they were excluded from the reconstruction and serve only to "
        "root the tree; their Ag5 and PLA1 copies are shown as for the ants. Each branch takes the most probable "
        "state of the node it leads to under the equal-rates model; dotted branches mark nodes not resolved at probability "
        f"0.95 or above (formicine ancestor: lost, probability {float(fs['probability']):.3f}). Beside each species: "
        "its sting code (black: functional, grey: reduced, white: lost), full size when documented for the species itself and smaller when taken from a congener or "
        "the subfamily (split boxes are codes ambiguous between two states); its venom chemistry, with the same "
        "convention; and its annotated Ag5 and PLA1 copies. Numbered tags mark the branches where the "
        "reconstruction changes the sting or the venom. (b) For each tagged branch, the change in sting state "
        "(chips) and venom chemistry (symbols), drawn smaller when not strongly supported, the robust "
        "duplications and losses of each family with the genome verdicts of Fig. 5, and whether the sting change "
        "holds when only species-level codes are used (†; with them the fungus-growing ancestor is most likely "
        f"functional, probability {float(SP_FUNGUS['probability']):.3f}). (c) Share of branches carrying at least "
        "one genome-supported loss, with 95% Wilson intervals: the internal branches where the sting changed, "
        "against all internal ant branches. No test is given: the comparison is descriptive: the formicine loss lies on the stem because no formicine has an "
        "Ag5 copy, and two of the three reductions rest on genus- or subfamily-level codes. (d) Counts of sting "
        "changes over the stochastic maps, with all codes and with species-level codes only."
    )


if __name__ == "__main__":
    export(render, OUT, W, caption(), "figure-7")
