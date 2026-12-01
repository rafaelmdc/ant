"""Methods figure 2: how many BLAST hits survive each filter of homologue identification.

Read from the step-3 decision log (ant/docs/reports/s03_homologs/gene_sets/<fam>/candidates.tsv), where each hit
carries the first rule it failed. Usage: python draw_methods_2.py
"""

import csv
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "shared"))
from figstyle import GREY_MID, INK, MUTED, export  # noqa: E402

# Sparse figure: larger type than the house minimum, so it stays readable when printed.
SIZE_HEAD, SIZE_TEXT, SIZE_SMALL = 7.5, 7.5, 6.5

OUT = Path(__file__).parent
S03 = Path(__file__).resolve().parents[3] / "docs/reports/s03_homologs"
W = 160.0
GREY = GREY_MID

# filters in the order they are applied; each removes the hits whose status names it
STEPS = [
    ("BLASTp hits, all isoforms", None),
    ("with the family Pfam domain", "excluded:no_domain"),
    ("secreted: signal peptide, or N-terminus incomplete", "excluded:not_secreted"),
    ("one isoform per gene: candidates", "excluded:other_isoform"),
    ("inside the anchored clade: family members", "excluded:outside_clade"),
]
REMOVED = {
    "excluded:no_domain": "no domain",
    "excluded:not_secreted": "not secreted",
    "excluded:other_isoform": "other isoforms",
    "excluded:outside_clade": "outside the clade",
}


def tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def funnel(fam):
    rows = tsv(S03 / f"gene_sets/{fam}/candidates.tsv")
    st = Counter(r["status"] for r in rows)
    assert set(st) == {"included", *[s for _, s in STEPS if s]}, st
    left, out = len(rows), []
    for name, status in STEPS:
        if status:
            left -= st[status]
        out.append((name, left, st[status] if status else 0))
    assert left == st["included"]
    sample = sum(r["role"] in ("ant", "outgroup") for r in rows if r["status"] == "included")
    out.append(("in the 60 sampled species: gene set", sample, left - sample))
    return out


F = {f: funnel(f) for f in ("ag5", "pla1")}
assert [x[1] for x in F["ag5"]] == [1353, 1316, 595, 338, 151, 128]
assert [x[1] for x in F["pla1"]] == [2918, 2911, 1882, 1031, 138, 108]


def render(c):
    lab_w = 58.0
    px0, px1 = 4.0 + lab_w, W - 14.0
    vmax = 3000.0
    px = lambda v: px0 + v / vmax * (px1 - px0)
    y = 4.0
    c.text(px0, y, "Ag5", size=SIZE_SMALL, weight="bold", color=INK)
    c.text(px0 + 8.0, y, "PLA1", size=SIZE_SMALL, weight="bold", color=GREY)
    y += 2.0
    for i in range(len(F["ag5"])):
        name, a, ra = F["ag5"][i]
        _, p, rp = F["pla1"][i]
        if i:
            # what this filter removed, between the rows
            what = (
                REMOVED.get(STEPS[i][1], "RefSeq comparison annotations")
                if i < len(STEPS)
                else "RefSeq comparison annotations"
            )
            c.text(
                px0 - 2.0,
                y + 2.0,
                f"removed, {what}: {ra:,} / {rp:,}",
                size=SIZE_SMALL - 0.5,
                ha="right",
                color=MUTED,
                style="italic",
            )
            y += 3.2
        y += 1.2
        c.text(4.0, y + 2.4, name, size=SIZE_SMALL, weight="bold" if i in (3, 5) else "normal")
        for k, (v, col) in enumerate(((a, INK), (p, GREY))):
            yy = y + k * 2.5
            c.rect(px0, yy, max(px(v) - px0, 0.3), 2.0, facecolor=col, edgecolor="none")
            c.text(px(v) + 1.0, yy + 1.6, f"{v:,}", size=SIZE_SMALL - 0.5, color=INK)
        y += 5.4
    ya = y + 0.6
    c.line([px0, px1], [ya, ya], color=INK, lw=0.5)
    for v in range(0, 3001, 500):
        c.line([px(v)] * 2, [ya, ya + 0.8], color=INK, lw=0.5)
        c.text(px(v), ya + 3.2, f"{v:,}", size=SIZE_SMALL - 0.5, ha="center")
    c.text(
        (px0 + px1) / 2, ya + 6.4, "proteins remaining (number)", size=SIZE_SMALL - 0.5, ha="center"
    )
    return ya + 6.4


def caption():
    a, p = F["ag5"], F["pla1"]
    return (
        "Figure M2. Homologue identification: the proteins remaining after each filter, for Ag5 (black) and PLA1 "
        "(grey). BLASTp searches with Sol i 3 and Sol i 1 were run against all isoforms of the 60 sampled species "
        "and the 13 RefSeq comparison annotations. Filters were applied in the order shown; each protein is "
        "removed at the first filter it fails (step-3 decision log). Proteins without a signal peptide were kept "
        "when their N-terminus was incomplete. The candidates were placed in a tree with the four reference "
        "proteins, and the family is the clade holding both venom allergens and neither human relative "
        f"({a[3][1]} Ag5 and {p[3][1]:,} PLA1 candidates; {a[4][1]} and {p[4][1]} members). The gene sets analysed "
        f"are the members from the 60 sampled species ({a[5][1]} and {p[5][1]})."
    )


if __name__ == "__main__":
    export(render, OUT, W, caption(), "methods-2")
