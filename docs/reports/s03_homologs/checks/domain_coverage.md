# Homologue search check: the complete-domain bar

**Question** (20 November 2026, after run `20261120T144042Z`): does the fragment rule hold for proteins known to be complete? A family member is flagged `fragment` when its best family-domain copy covers less than `min_domain_coverage` (0.8) of the Pfam model. In that run, 118 of PLA1's 138 members were flagged. Most of them are 300–399 aa long, the length of the venom PLA1s. This check applies the same domain call to proteins known to be complete, the family's anchors (reviewed UniProt entries).

**Answer.** It holds for Ag5 and misfires for PLA1. Sol i 1, a complete venom PLA1, covers only 53% of the Pfam Lipase model, so the flat 0.8 bar flagged 118 of PLA1's 138 members. The bar is now 0.8 times the lowest in-anchor coverage: 0.8 for Ag5 and 0.424 for PLA1. With it, 5 PLA1 members are flagged, and the family keeps the same 138 genes. Decided by the user on 20 November 2026.

**Script and data.** `make domain-coverage-s03`, which runs `scripts/s03_homologs/domain_coverage.sh "$PWD/data/cache/s03_homologs/<pfam entry>/Pfam-A.hmm" docs/reports/s03_homologs/checks/domain_coverage`. It runs the step's `hmmscan --cut_ga` on `data/references/anchors/<family>.faa` and scores the hits with `domains.py` through `domain_coverage.py`. Outputs are in [`domain_coverage/`](domain_coverage/).

## Anchors

| Family | Anchor | Role | Coverage | Fragment by the 0.8 rule |
| --- | --- | --- | --- | --- |
| Ag5 (CAP, PF00188, 120 positions) | P35778 Sol i 3 | in | 1.000 | no |
| | Q05110 Ves v 5 | in | 1.000 | no |
| | P48060 GLIPR1 | out | 0.992 | no |
| | Q9H4G4 GAPR-1 | out | 0.992 | no |
| PLA1 (Lipase, PF00151, 336 positions) | Q68KK0 Sol i 1 | in | **0.530** | **yes** |
| | P49369 Ves v 1 | in | 0.890 | no |
| | P06858 lipoprotein lipase | out | 0.917 | no |
| | P16233 pancreatic lipase | out | 1.000 | no |

## Included members by length

| Family | Length (aa) | Members | Flagged fragment | Median coverage |
| --- | --- | --- | --- | --- |
| Ag5 | < 200 | 26 | 7 | 0.867 |
| | 200–299 | 121 | 0 | 1.000 |
| | ≥ 400 | 4 | 0 | 1.000 |
| PLA1 | < 200 | 5 | 5 | 0.375 |
| | 200–299 | 9 | 9 | 0.655 |
| | 300–399 | 117 | 98 | 0.676 |
| | ≥ 400 | 7 | 6 | 0.783 |

## Reading

- **For Ag5 the rule works.** The anchors cover the whole CAP model, the flags fall only on short proteins, and every member of 200 aa or more is unflagged.
- **For PLA1 the rule misfires.** Sol i 1, the fire-ant venom PLA1 and a complete protein, covers only 53% of the Lipase model under the gathering cutoff. PLA1 members of venom-PLA1 length (300–399 aa) cover a median 68%, and 98 of those 117 are flagged. The flag therefore marks the ant PLA1 domain's divergence from the vertebrate-heavy Pfam model, not missing sequence.
- **What the flag affects:** the `fragments` column of `copy_number.tsv`; reason given by the genome check: "fragment in GAGA beside a complete RefSeq copy" (3 PLA1 items); and the choice of one protein per gene, which prefers a complete domain first. Family membership comes from the tree and is not affected.

## Decision

The user decided on 20 November (`77de960`) to measure each family against its own in-anchors. A domain is complete when its best copy covers at least `min_domain_coverage` × the lowest in-anchor coverage: 0.8 × 1.0 = 0.8 for Ag5, and 0.8 × 0.53 = 0.424 for PLA1. The bar is recorded in `family.tsv` (`complete_domain_coverage`), and an in-anchor without the family domain stops the step.

Alternatives considered:

- Judge fragments by length relative to the in-anchors, for example 80% of Sol i 1's 346 aa, which flags 9 PLA1 members. It would change the measure for both families.
- Keep the flat rule and state that PLA1's fragment counts are not meaningful.

## Rerun with the new bar

Run `logs/s03_homologs/20261120T150035Z/` (`77de960`, clean tree) succeeded.

- **Ag5:** unchanged. Its bar is still 0.8 and its tree input is identical, so the IQ-TREE tree was reused from the cache: 151 members, 7 fragments.
  - **The FastTree validation still holds.** The FastTree cache key from the new tree input is `be44edcb…`, the failed third run's. Rerunning FastTree with the same seed on that alignment gives a byte-identical tree, so the result is still GAPR-1 inside the in-anchors' group. The six variants in [the runtime report](exploratory_tree_method.md#validation-on-ag5) used the same alignments, so they are unaffected.
- **PLA1:** 5 members flagged as fragments, down from 118. Six isoforms changed in the tree input, so FastTree rebuilt the tree. The family has the same 138 genes, and only two members are now a different isoform of the same gene ([before and after](domain_coverage/pla1_family_before_after.tsv), from `scripts/s03_homologs/compare_family_genes.py`).
- **The genome check queue:** 51 items, down from 54. The 3 PLA1 "fragment in GAGA beside a complete RefSeq copy" items are gone.
