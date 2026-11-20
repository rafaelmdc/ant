# Step 3: domain coverage of complete proteins against the fragment rule

**Check** (20 November 2026, after run `20261120T144042Z`): a family member is flagged `fragment` when its best family-domain copy covers less than `min_domain_coverage` (0.8) of the Pfam model. In that run, 118 of PLA1's 138 members were flagged. Most of them are 300–399 aa long, the length of the venom PLA1s. This check applies the same domain call to proteins known to be complete, the family's anchors (reviewed UniProt entries).

**Script:** `scripts/s03_homologs/domain_coverage.sh "$PWD/data/cache/s03_homologs/<pfam entry>/Pfam-A.hmm" docs/reports/s03_homologs/domain_coverage`. It runs the step's `hmmscan --cut_ga` on `data/references/anchors/<family>.faa` and scores the hits with `domains.py` through `domain_coverage.py`. Outputs are in [`domain_coverage/`](domain_coverage/).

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
- **What the flag affects:** the `fragments` column of `copy_number.tsv`; the Step 9 reason "fragment in GAGA beside a complete RefSeq copy" (3 PLA1 items); and the choice of one protein per gene, which prefers a complete domain first. Family membership comes from the tree and is not affected.

## Decision

Pending (the user).
