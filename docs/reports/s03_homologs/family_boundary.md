# Step 3: how robust each family's boundary is

**Why** (20 November 2026): PLA1's exploratory tree is FastTree with no IQ-TREE reference. On Ag5, fast trees erred at one spot: GAPR-1, an out-anchor, sat just outside the family and flipped inside ([validation](exploratory_tree_runtime.md#validation-on-ag5)). This check asks whether either family's final tree has such a fragile spot.

**Script:** `scripts/s03_homologs/boundary_margin.py`, run on run `20261120T150035Z`'s trees (commands below). Outputs are in [`family_boundary/`](family_boundary/).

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

- **Ag5 has the fragile spot.** GAPR-1 sits in a 9-leaf group right beside the family, joining at 162 leaves against the family's 153. Only the defining edge (UFBoot 97) keeps it out, and that is the edge the fast trees got wrong.
- **PLA1 has no such spot.**
  - Both out-anchors sit inside a 295-leaf group of other lipases. They are at least two edges from the family: the defining edge, at SH-like 1.0, the highest possible, and then 0.887.
  - No named PLA1 lies near the boundary. The closest join the family only at 435 leaves, the level that also brings in the out-anchors.
  - Excluding RefSeq proteins named "phospholipase A1" is expected. RefSeq names insect lipases broadly; the family here is the clade of the venom PLA1s Sol i 1 and Ves v 1.
- **What this does not show.** It shows that PLA1's boundary is far from its out-anchors and its named relatives, in a tree whose defining edge has maximal local support. It is not a second tree method. The PLA1 tree is still a FastTree tree without an IQ-TREE reference.

## Commands

```
R=results/s03_homologs; O=docs/reports/s03_homologs/family_boundary
scripts/s03_homologs/boundary_margin.py --tree $R/pla1/exploratory.treefile --family pla1 \
  --in-anchors ANCHOR__Q68KK0,ANCHOR__P49369 --out-anchors ANCHOR__P16233,ANCHOR__P06858 \
  --names $R/names_vs_homology.tsv --name-pattern 'phospholipase a1|venom' > $O/pla1_boundary_and_names.tsv
scripts/s03_homologs/boundary_margin.py --tree $R/ag5/exploratory.treefile --family ag5 \
  --in-anchors ANCHOR__P35778,ANCHOR__Q05110 --out-anchors ANCHOR__P48060,ANCHOR__Q9H4G4 \
  --names $R/names_vs_homology.tsv --name-pattern 'venom allergen|antigen 5' > $O/ag5_boundary_and_names.tsv
```
