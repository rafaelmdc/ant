"""Methods figure 1: analysis overview -- the eleven steps in four stages, with counts from the committed ANT
outputs, and the four points where only results on which every alternative agrees are kept.

Usage: python draw_methods_1.py
"""
import csv
import sys
from collections import Counter
from pathlib import Path

from matplotlib.patches import FancyBboxPatch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'shared'))
from figstyle import INK, MUTED, NAVY, SIZE_HEAD, SIZE_SMALL, SIZE_TEXT, export  # noqa: E402
# Sparse figure: larger type than the house minimum, so it stays readable when printed.
SIZE_HEAD, SIZE_TEXT, SIZE_SMALL = 6.5, 6.5, 6.0

OUT = Path(__file__).parent
REP = Path(__file__).resolve().parents[3] / 'docs/reports'
W = 160.0
BOX = '#f3f3f3'


def tsv(path):
    with open(path, newline='') as fh:
        return list(csv.DictReader(fh, delimiter='\t'))


# ---------------------------------------------------------------- numbers, all read from the step outputs
def numbers():
    n = {}
    cn = [r for r in tsv(REP / 's03_homologs/tables/copy_number.tsv')]
    sample = [r for r in cn if r['role'] != 'refseq_comparison']
    n['species'] = len({r['dataset_id'] for r in sample})
    n['ants'] = len({r['dataset_id'] for r in sample if r['role'] == 'ant'})
    n['gaga'] = len({r['dataset_id'] for r in sample if r['source'] == 'gaga'})
    n['refseq_ant'] = len({r['dataset_id'] for r in sample if r['source'] == 'refseq' and r['role'] == 'ant'})
    n['refseq_out'] = len({r['dataset_id'] for r in sample if r['role'] == 'outgroup'})
    n['both'] = len({r['dataset_id'] for r in cn if r['role'] == 'refseq_comparison'})
    taxa = tsv(REP / 's07_species_tree/tables/taxa.tsv')
    n['subfamilies'] = len({r['subfamily'] for r in taxa if r['role'] == 'ant'})
    for fam in ('ag5', 'pla1'):
        c = tsv(REP / f's03_homologs/gene_sets/{fam}/candidates.tsv')
        st = Counter(r['status'] for r in c)
        n[f'{fam}_hits'] = len(c)
        n[f'{fam}_cand'] = st['included'] + st['excluded:outside_clade']
        n[f'{fam}_members'] = st['included']
        n[f'{fam}_copies'] = sum(int(r['members']) for r in sample if r['family'] == fam)
        n[f'{fam}_annot'] = len({r['dataset_id'] + r['source'] for r in c})
        rn = tsv(REP / f's05_gene_trees/tables/{fam}/robust_nodes.tsv')
        n[f'{fam}_robust'] = sum(r['robust'] == 'yes' for r in rn)
        n[f'{fam}_nodes'] = len(rn)
        bv = [r for r in tsv(REP / 's09_loss_verification/tables/branch_verdicts.tsv') if r['family'] == fam]
        n[f'{fam}_verified'] = sum(int(r['verified']) for r in bv if int(r['robust']) > 0)
    for r in tsv(REP / 's08_reconciliation/tables/event_summary.tsv'):
        n[f"{r['family']}_{r['event']}"] = int(r['robust'])
    n['busco_genes'] = sum(1 for _ in open(REP / 's07_species_tree/tables/used.txt'))
    n['concat_genes'] = sum(1 for _ in open(REP / 's07_species_tree/tables/concat_genes.txt'))
    rf = {(r['a'], r['b']): r for r in tsv(REP / 's07_species_tree/tables/comparison.tsv')}
    n['st_branches'] = 57
    n['st_agree'] = 57 - int(rf[('concat', 'astral')]['rf']) // 2
    rv = tsv(REP / 's10_trait_evolution/tables/review.tsv')
    n['sting_known'] = sum(r['character'] == 'sting' and r['after_state'] != 'unknown' for r in rv)
    n['chem_known'] = sum(r['character'] == 'chemistry' and r['after_state'] != 'unknown' for r in rv)
    cc = tsv(REP / 's11_synthesis/tables/conclusions.tsv')
    n['conclusions'], n['hold'] = len(cc), sum(r['holds'] == 'yes' for r in cc)
    n['missed'] = len(tsv(REP / 's09_loss_verification/tables/missed_copies.tsv'))
    # checks against the Methods and Results text
    expect = dict(species=60, ants=56, gaga=50, refseq_ant=6, refseq_out=4, both=13, subfamilies=12, ag5_cand=338,
                  pla1_cand=1031, ag5_copies=128, pla1_copies=108, ag5_robust=40, ag5_nodes=125, pla1_robust=53,
                  pla1_nodes=105, ag5_duplications=48, ag5_losses=31, pla1_duplications=24, pla1_losses=19,
                  ag5_verified=25, pla1_verified=10, busco_genes=1202, concat_genes=200, st_agree=53, sting_known=49,
                  chem_known=25, conclusions=8, hold=5, missed=4, ag5_annot=73, pla1_annot=73)
    for k, v in expect.items():
        assert n[k] == v, (k, n[k], v)
    return n


N = numbers()


# ---------------------------------------------------------------- drawing helpers
def step_box(c, x, y, w, h, num, title, result, uses=None, agree=None):
    c.ax.add_patch(FancyBboxPatch((c.ox + x, c.oy + y), w, h, boxstyle='round,pad=0,rounding_size=1.2',
                                  facecolor=BOX, edgecolor='none'))
    c.circle(x + 3.0, y + 3.4, 1.7, facecolor=INK, edgecolor='none', zorder=4)
    c.text(x + 3.0, y + 4.15, str(num), size=SIZE_SMALL - 0.5, ha='center', color='white', weight='bold', zorder=5)
    c.text(x + 5.6, y + 4.1, title, size=SIZE_SMALL, weight='bold')
    c.text(x + 2.0, y + 8.1, result, size=SIZE_SMALL, color=INK)
    if uses:
        c.text(x + 2.0, y + 10.9, uses, size=SIZE_SMALL - 1.0, color=MUTED)
    if agree:
        tw = len(agree) * 0.9 + 2.2
        c.ax.add_patch(FancyBboxPatch((c.ox + x + w - tw - 1.0, c.oy + y - 1.3), tw, 2.6,
                                      boxstyle='round,pad=0,rounding_size=1.0', facecolor=NAVY, edgecolor='none',
                                      zorder=4))
        c.text(x + w - tw / 2 - 1.0, y + 0.5, agree, size=SIZE_SMALL - 1.0, ha='center', color='white',
               weight='bold', zorder=5)
    return dict(x=x, y=y, w=w, h=h)


def down(c, x, y1, y2):
    c.line([x, x], [y1, y2 - 1.0], color=MUTED, lw=0.6)
    c.poly([(x, y2), (x - 0.6, y2 - 1.1), (x + 0.6, y2 - 1.1)], facecolor=MUTED, edgecolor='none')


def right(c, x1, x2, y):
    c.line([x1, x2 - 1.0], [y, y], color=MUTED, lw=0.6)
    c.poly([(x2, y), (x2 - 1.1, y - 0.6), (x2 - 1.1, y + 0.6)], facecolor=MUTED, edgecolor='none')


# ---------------------------------------------------------------- layout: steps in Methods order, four columns
def render(c):
    n = N
    cols = [
        ('Data and gene families', [
            ('Sample', f"{n['ants']} ants + 4 outgroups ({n['species']})", None, None),
            ('Annotation quality', f"BUSCO; {n['both']} ants in both sources", None, None),
            ('Homologue search', f"{n['ag5_hits']:,} / {n['pla1_hits']:,} hits → {n['ag5_cand']} / "
                                 f"{n['pla1_cand']:,}", 'hits → candidates after filters', None),
            ('Family delimitation', f"anchored tree: {n['ag5_copies']} / {n['pla1_copies']} copies", None, None)]),
        ('Trees', [
            ('Species trees', f"{n['busco_genes']:,} genes; {n['st_agree']}/{n['st_branches']} branches agree",
             'uses 2', None),
            ('Gene trees', f"robust nodes {n['ag5_robust']}/{n['ag5_nodes']}, {n['pla1_robust']}/"
                           f"{n['pla1_nodes']}", 'uses 4; rooting, AU tests', 'all agree'),
            ('Protein or nucleotides', 'all-nucleotide trees chosen', 'uses 5, 6', None)]),
        ('Gene events', [
            ('Reconciliation', f"Ag5 +{n['ag5_duplications']} −{n['ag5_losses']}, PLA1 "
                               f"+{n['pla1_duplications']} −{n['pla1_losses']}", 'uses 5, 7', 'all agree'),
            ('Genome checks', f"supported losses {n['ag5_verified']}/{n['ag5_losses']}, "
                              f"{n['pla1_verified']}/{n['pla1_losses']}", f"uses 8; {n['missed']} missed copies",
             'lowest count')]),
        ('Traits and synthesis', [
            ('Sting and venom', f"codes: sting {n['sting_known']}, venom {n['chem_known']} of {n['ants']}",
             'from the literature', None),
            ('Ancestral states', 'Mk models, 500 stochastic maps', 'uses 5, 10', None),
            ('Synthesis', f"{n['hold']} of {n['conclusions']} conclusions hold", 'uses 1–11', 'all agree')]),
    ]
    x0, gap, bw, bh, vg = 2.0, 4.0, 0.0, 12.6, 4.6
    bw = (W - 2.0 - x0 - gap * 3) / 4
    ytop = 7.0
    num = 0
    for ci, (head, steps) in enumerate(cols):
        x = x0 + ci * (bw + gap)
        c.text(x, 3.6, head, size=SIZE_SMALL, weight='bold', color=MUTED)
        prev = None
        for si, (title, result, uses, agree) in enumerate(steps):
            num += 1
            y = ytop + si * (bh + vg)
            b = step_box(c, x, y, bw, bh, num, title, result, uses, agree)
            if prev:
                down(c, x + bw / 2, prev['y'] + bh, y)
            prev = b
        if ci < 3:   # stage to stage: from the top of this column to the top of the next
            right(c, x + bw + 0.4, x + bw + gap - 0.4, ytop + bh / 2)
    ybot = ytop + 4 * bh + 3 * vg
    ly = ybot + 6.0
    c.ax.add_patch(FancyBboxPatch((c.ox + x0, c.oy + ly - 2.1), 12.0, 2.6, boxstyle='round,pad=0,rounding_size=1.0',
                                  facecolor=NAVY, edgecolor='none'))
    c.text(x0 + 6.0, ly - 0.3, 'all agree', size=SIZE_SMALL - 1.0, ha='center', color='white', weight='bold')
    c.text(x0 + 14.0, ly, 'result kept only where every alternative analysis agrees;  lowest count: the minimum '
           'over the analyses', size=SIZE_SMALL - 0.5, color=MUTED)
    c.text(x0, ly + 3.4, 'Two numbers: Ag5 / PLA1.  + duplications, − losses.  "uses": the steps whose output a step '
           'takes, besides the one above it.', size=SIZE_SMALL - 0.5, color=MUTED)
    return ly + 4.4


def caption():
    return (
        "Figure 1. Overview of the analysis. The twelve steps of the Methods, numbered in order and read down each "
        "column, with each step's main result for Ag5 and PLA1; other steps whose output a step uses are listed under "
        "it. Tags mark the four points where a result is kept only when "
        "every alternative analysis agrees: gene-tree nodes recovered by maximum likelihood, Bayesian and "
        "neighbour-joining trees (robust nodes); duplications and losses inferred by both reconciliation methods on "
        "both species trees under every root (robust events, the minimum over the analyses); losses supported by the "
        "genome in every analysis behind the robust count; and conclusions that hold under every method choice."
    )


if __name__ == '__main__':
    export(render, OUT, W, caption(), 'methods-1')
