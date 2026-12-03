# Homologue search check: how robust each family's boundary is

**Question** (20 November 2026): PLA1's exploratory tree is FastTree with no IQ-TREE reference. On Ag5, fast trees erred at one spot: GAPR-1, an out-anchor, sat just outside the family and flipped inside ([validation](exploratory_tree_method.md#validation-on-ag5)). This check asks whether either family's final tree has such a fragile spot.

**Answer.** Ag5 has one fragile spot: GAPR-1 sits just outside the family, held out only by the defining edge (UFBoot 97). PLA1 has none. Both of its out-anchors are at least two edges away, past a defining edge with SH-like support 1.0, and no RefSeq protein named PLA1 lies near the boundary. Four other fast tree methods give exactly the same 138 PLA1 members. PLA1 still has no full IQ-TREE search, which remains a stated limitation.

**Script and data.** `scripts/s03_homologs/boundary_margin.py`, run on run `20261120T150035Z`'s trees (commands below). Outputs, and the PLA1 tree variants below, are in [`family_boundary/`](family_boundary/).

- For each out-anchor, it reports the edges on the path from the family to that anchor, with their supports, the defining edge first. A tree error would have to cross each of them to draw the anchor into the family.
- For each RefSeq protein outside the family whose product name says it belongs to the family, it reports the smallest group holding that protein and the family. A protein excluded only narrowly would sit in a small group.

## Out-anchors

| Family | Tree | Family (with in-anchors) | Out-anchor | Smallest group with the anchor | Path supports, family first |
| --- | --- | --- | --- | --- | --- |
| Ag5 | IQ-TREE, UFBoot | 153 | GLIPR1 P48060 | 271 | 97; 97; 97; 97 |
| Ag5 | | | GAPR-1 Q9H4G4 | **162** | 97; 100; 100; 99 |
| PLA1 | FastTree, SH-like | 140 | lipoprotein lipase P06858 | 435 | 1.0; 0.887; 0.319 |
| PLA1 | | | pancreatic lipase P16233 | 435 | 1.0; 0.887; 0.964; 0.872; 0.927; 0.526 |

## Named proteins outside the family

| Family | Name pattern | RefSeq proteins outside the family | Smallest group with the family |
| --- | --- | --- | --- |
| Ag5 | `venom allergen` or `antigen 5` | 36 | 199 (14), 270 (22) |
| PLA1 | `phospholipase A1` or `venom` | 35 | 435 (8), 599 (4), 737 (16), 740 (7) |

## Reading

- **Ag5 has the fragile spot.** GAPR-1 sits in a 9-leaf group right beside the family, joining at 162 leaves against the family's 153. Only the defining edge (UFBoot 97) keeps it out, and that is the edge five of the six fast trees got wrong (the sixth left it at SH-like 0.127).
- **PLA1 has no such spot.**
  - Both out-anchors sit inside a 295-leaf group of other lipases. They are at least two edges from the family: the defining edge, at SH-like 1.0, the highest possible, and then 0.887.
  - No named PLA1 lies near the boundary. The closest join the family only at 435 leaves, the level that also brings in the out-anchors.
  - Excluding RefSeq proteins named "phospholipase A1" is expected. RefSeq names insect lipases broadly; the family here is the clade of the venom PLA1s Sol i 1 and Ves v 1.
- **What this does not show.** It shows that PLA1's boundary is far from its out-anchors and its named relatives, in a tree whose defining edge has maximal local support. The cross-method check below adds that four other fast trees agree. There is still no full IQ-TREE search with UFBoot for PLA1.

## PLA1 across fast tree methods

To see whether PLA1's membership depends on the tree method, `scripts/s03_homologs/tree_variants.sh` built four more PLA1 trees from the run's alignments and scored each with `compare_trees.py` against the run's FastTree tree (138 members). The full IQ-TREE search was left out: 83 minutes on Ag5, so hours on PLA1. Results are in [`family_boundary/pla1_variants/variants.tsv`](family_boundary/pla1_variants/variants.tsv).

| Variant | Alignment | Wall time | Members (shared) | Defining support | Agrees |
| --- | --- | --- | --- | --- | --- |
| FastTree `-lg -gamma` | untrimmed (3,880 columns) | 3 min 38 s | 138 (138) | SH-like 1.0 | yes |
| FastTree, slower search (`-spr 4 -mlacc 2 -slownni`) | trimmed (704 columns) | 2 min 17 s | 138 (138) | SH-like 1.0 | yes |
| FastTree, slower search | untrimmed | 6 min 56 s | 138 (138) | SH-like 1.0 | yes |
| IQ-TREE `--fast`, SH-aLRT 1000 (JTT+G4 by BIC) | trimmed | 8 min 7 s | 138 (138) | SH-aLRT 100 | yes |

All four give exactly the run's family: the same 138 proteins, none gained or lost, and a defining split at the top of each support scale. In each tree, the smallest group holding every anchor has 435 leaves, as in the run's tree. On Ag5, the same variants all disagreed with IQ-TREE ([validation](exploratory_tree_method.md#validation-on-ag5)). PLA1's membership is therefore stable across tree methods and alignment trimming, which Ag5's was not.

## Commands

```
A=data/interim/s03_homologs_variants/pla1_alignments  # the run's tree_input*.aln and exploratory.treefile
make tree-variants-s03 FAMILY=pla1 ALIGNMENTS=$A REFERENCE=$A/exploratory.treefile REFERENCE_MIN=0.95 \
  VARIANTS='fasttree_untrimmed fasttree_accurate_trimmed fasttree_accurate_untrimmed iqtree_fast_trimmed'
```

Boundary measurements:

```
R=results/s03_homologs; O=docs/reports/s03_homologs/checks/family_boundary
scripts/s03_homologs/boundary_margin.py --tree $R/pla1/exploratory.treefile --family pla1 \
  --in-anchors ANCHOR__Q68KK0,ANCHOR__P49369 --out-anchors ANCHOR__P16233,ANCHOR__P06858 \
  --names $R/names_vs_homology.tsv --name-pattern 'phospholipase a1|venom' > $O/pla1_boundary_and_names.tsv
scripts/s03_homologs/boundary_margin.py --tree $R/ag5/exploratory.treefile --family ag5 \
  --in-anchors ANCHOR__P35778,ANCHOR__Q05110 --out-anchors ANCHOR__P48060,ANCHOR__Q9H4G4 \
  --names $R/names_vs_homology.tsv --name-pattern 'venom allergen|antigen 5' > $O/ag5_boundary_and_names.tsv
```
