# Protein or nucleotides (report step 7): protein vs nucleotide signal in Ag5 and PLA1

Pipeline step `s06_codon_signal` · In the report: Fig. 7 · [Guide and glossary](../../README.md#glossary)

**Run.** Produced by run `s06_codon_signal/20261122T234812Z` (commit `28c85bf`, clean working tree, status success), from the gene sets of the homologue search, the alignments, the protein gene trees and the species trees. Its provenance record is [logs/s06_codon_signal/20261122T234812Z/provenance.json](../../../logs/s06_codon_signal/20261122T234812Z/provenance.json). The run took 6 min 51 s on the 4-core laptop. An earlier run, `20261122T232436Z` (commit `aa8d6a0`), gave the same trees and counts; it lacked the count of equally parsimonious roots, which the final review asked for. That count, and the change that stops a root on a terminal branch from marking its node unsupported, were added after the earlier run's results had been seen (post hoc). Neither changed a tree, a count or the decision: the columns the two runs share are identical. Pipeline Fig. 4, redrawn as Fig. 7 (`make fig-4`), the [run checks](checks/run_checks.tsv) (`make checks-s06`) and the summary tables (`make summary-s06`) were drawn from it afterwards.

**Method and decisions:** [PDR, rules for protein-or-nucleotide test](../../decision-record.md#protein-or-nucleotide-rules-report-step-7-pipeline-s06) and the [s06 README](../../../scripts/s06_codon_signal/README.md).

## Summary

- **Codon alignments.** 235 of the 236 gene-set proteins have a coding sequence that encodes them, and 231 encode them exactly. One *Polistes* PLA1 model, corrected by NCBI for a frameshift, was left out. Of the 12 codons that encode another residue than the protein, the 7 in the aligned columns kept were set to gaps. The codon alignments have 360 nt for Ag5 (128 copies) and 774 nt for PLA1 (107 copies).
- **Saturation.** Third codon positions are saturated at the depth of the ant subfamilies:
  - Between subfamilies the uncorrected distance at position 3 levels off near 0.5–0.6, and the TN93 distance is undefined for 29% of Ag5 pairs and 19% of PLA1 pairs.
  - With an outgroup it is undefined for 76% (Ag5) and 55% (PLA1).
  - Within subfamilies, only 2–3% of pairs are undefined.
  - Positions 1+2 rise almost linearly and are never undefined (pipeline Fig. 4a).
- **Protein vs nucleotide trees.** The nucleotide trees differ from the protein trees at 42% of their splits for Ag5 and 21% for PLA1. They resolve more nodes than the protein trees (Ag5 61 against 49; PLA1 65 against 55).
- **Agreement with the species tree** (pipeline Fig. 4b), measured as the share of supported gene-tree nodes that are duplications when the gene tree is reconciled with the species tree:
  - Ag5: amino acids 0.559, all nucleotides 0.554, positions 1+2 0.582.
  - PLA1: 0.394, 0.370 and 0.397.
  - The values are the same under the concatenated and the ASTRAL species tree. The all-nucleotide trees also imply fewer duplications and losses in total.
- **Decision.** By the rule set before the run, both families use the all-nucleotide trees downstream: their share is lower than the protein tree's under both species trees. For Ag5 the difference is small, 41 duplications at 74 supported nodes against 38 at 68.

## Methods

**Codon alignments.** Each protein of the gene sets of the homologue search was matched to its own coding sequence: from the full gene set of its GAGA annotation bundle, or from the RefSeq `cds_from_genomic` file by protein ID. The CDS was translated (standard code) and compared with the protein. The alignment's MAFFT alignment of each family was back-translated onto these sequences with PAL2NAL 14.1 (Suyama et al. 2006). The codons of the alignment columns kept by trimAl 1.5.1 `-gappyout` (Capella-Gutiérrez et al. 2009) were retained, so the codon alignments match, column for column, the alignments of the gene-tree step's main protein trees.
- Where a RefSeq protein differs from its genomic CDS (a model corrected by NCBI), the codons that encode another residue were set to gaps.
- A copy whose CDS is not three times the protein length was left out of the nucleotide analysis.

**Saturation.** For every pair of sequences, the uncorrected p-distance was plotted against the TN93 distance (Tamura & Nei 1993), separately for codon positions 1+2 and position 3, with ape 5.8-1 (Paradis & Schliep 2019). The pairs were classed as within one subfamily, between subfamilies, or with an outgroup. A curve that levels off while the corrected distance keeps rising indicates saturation, and an undefined TN93 distance a pair too divergent for the model.

**Nucleotide trees.** For each family, IQ-TREE 2.4.0 (Minh et al. 2020) built two maximum-likelihood trees: one on all codon positions and one on positions 1 and 2 only. Each was partitioned by codon position, with a model chosen for each partition by ModelFinder (Kalyaanamoorthy et al. 2017; Chernomor et al. 2016). Support is 1,000 ultrafast bootstraps (Hoang et al. 2018) and 1,000 SH-aLRT replicates, as for the protein trees of the gene trees, so a node is resolved under the same thresholds (UFBoot ≥ 95, SH-aLRT ≥ 80). The protein tree is the gene-tree step's maximum-likelihood tree on the same columns, not rerun.

**Agreement with the species tree.** Each gene tree was reconciled with each species tree. Each gene-tree node was mapped to the smallest species clade holding the species of its copies, and a node mapped to the same clade as one of its children is a duplication (Page 1994).
- **Root.** Each gene tree was rooted where it implies the fewest duplications, then the fewest losses.
- **Why duplications measure agreement.** These are multi-copy families, so a gene tree cannot be compared with the species tree directly. A gene tree that groups copies against the species tree needs extra duplications to fit it, so the share of supported nodes that are duplications measures how much the data type's tree conflicts with the species tree.
- **Supported nodes.** A node counts as supported when both its child branches are resolved, or lead to a single copy.
- **Deep and shallow.** A node is deep when it maps to a clade spanning more than one subfamily, and shallow otherwise.
- **The protein tree** was first pruned to the copies of the nucleotide trees.

**Decision rule** (set before the run): amino acids stay unless a nucleotide tree has a lower share than the protein tree under both species trees. The rule uses a share, not a count, because the nucleotide trees have three times the sites and resolve more nodes.

## Results

### Codon alignments

| | Ag5 | PLA1 |
| --- | --- | --- |
| Gene-set copies | 128 | 108 |
| CDS encodes the protein exactly | 126 | 105 |
| CDS differs at a few codons (RefSeq models corrected by NCBI) | 2 (*Nasonia vitripennis*: 5 and 1 codons) | 2 (*Polistes canadensis*: 5 codons; *Polyergus mexicanus*: 1 codon) |
| CDS frameshifted against the protein (left out) | 0 | 1 (*Polistes canadensis* `XP_014608407.1`) |
| Codon alignment | 128 copies × 360 nt | 107 copies × 774 nt |
| Codons set to gaps in the kept columns | 5 | 2 |

The per-copy outcome is in [tables/cds_match_ag5.tsv](tables/cds_match_ag5.tsv) and [tables/cds_match_pla1.tsv](tables/cds_match_pla1.tsv), and the check behind it in [checks/cds_match.md](checks/cds_match.md). All 13 run checks pass, and 4 further rows report the decisions ([checks/run_checks.tsv](checks/run_checks.tsv)). The checks include that every kept codon encodes the alignment's residue.

### Saturation

[pipeline Fig. 4a](figures/fig_4/fig_4_saturation.png); medians in [tables/saturation_summary.tsv](tables/saturation_summary.tsv).

| Family | Positions | Pairs | Median p-distance | Median TN93 | TN93 undefined |
| --- | --- | --- | --- | --- | --- |
| Ag5 | 1+2 | within / between subfamilies / with an outgroup | 0.27 / 0.31 / 0.33 | 0.34 / 0.41 / 0.44 | 0% / 0% / 0% |
| Ag5 | 3 | within / between / with an outgroup | 0.36 / 0.50 / 0.62 | 0.54 / 0.93 / 1.35 | 2% / 29% / 76% |
| PLA1 | 1+2 | within / between / with an outgroup | 0.33 / 0.35 / 0.42 | 0.44 / 0.48 / 0.63 | 0% / 0% / 0% |
| PLA1 | 3 | within / between / with an outgroup | 0.47 / 0.54 / 0.68 | 0.82 / 1.14 / 1.82 | 3% / 19% / 55% |

At position 3 the uncorrected distance stops rising near 0.5–0.6 while the corrected distance keeps growing (pipeline Fig. 4a). Pairs within a subfamily lie mostly on the rising part of the curve; pairs between subfamilies and with outgroups lie on the plateau. Positions 1+2 stay close to the diagonal throughout.

### Trees

ModelFinder chose GTR-family models with rate variation for every partition (in the [IQ-TREE reports](trees/)). Each tree took 4.7–6.7 minutes.

| Family | Trees compared | Robinson–Foulds (normalised) | Resolved splits (first / second tree) | Resolved in both |
| --- | --- | --- | --- | --- |
| Ag5 | amino acids / all nucleotides | 0.42 | 49 / 61 | 37 |
| Ag5 | amino acids / positions 1+2 | 0.43 | 49 / 48 | 35 |
| PLA1 | amino acids / all nucleotides | 0.21 | 55 / 65 | 49 |
| PLA1 | amino acids / positions 1+2 | 0.23 | 55 / 55 | 48 |

([tables/tree_distances.tsv](tables/tree_distances.tsv)). Most of the difference between the Ag5 trees lies in unresolved splits. Of the 49 splits the Ag5 protein tree resolves, 37 are also resolved in the all-nucleotide tree.

### Agreement with the species tree

Against the concatenated species tree ([tables/comparison.tsv](tables/comparison.tsv); the ASTRAL tree gives the same shares):

| Family | Data | Duplications (all nodes) | Losses | Supported nodes | Supported duplications | Share | Deep: nodes / duplications | Shallow: nodes / duplications |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Ag5 | amino acids | 83 | 190 | 68 | 38 | 0.559 | 4 / 1 | 64 / 37 |
| Ag5 | all nucleotides | 79 | 170 | 74 | 41 | 0.554 | 7 / 1 | 67 / 40 |
| Ag5 | positions 1+2 | 83 | 235 | 67 | 39 | 0.582 | 2 / 0 | 65 / 39 |
| PLA1 | amino acids | 55 | 128 | 66 | 26 | 0.394 | 3 / 0 | 63 / 26 |
| PLA1 | all nucleotides | 48 | 94 | 73 | 27 | 0.370 | 5 / 1 | 68 / 26 |
| PLA1 | positions 1+2 | 54 | 132 | 63 | 25 | 0.397 | 4 / 0 | 59 / 25 |

Few deep nodes are supported in any tree (2–7), because the deep branches of both gene trees are weakly supported. The comparison therefore rests almost entirely on shallow nodes.

The Ag5 protein tree and the Ag5 positions-1+2 tree each have 11 equally parsimonious roots (the same duplications and losses), which count supported nodes slightly differently. Over them the Ag5 protein share ranges from 0.559 to 0.565 and the positions-1+2 share from 0.582 to 0.588; the table gives the root whose smaller side sorts first. Every PLA1 tree and the Ag5 all-nucleotide tree have a single best root.

### Decision

[tables/decision.tsv](tables/decision.tsv): for both families the all-nucleotide tree has a lower share than the protein tree under both species trees, so the rule gives nucleotides. The decision is the same at every equally parsimonious root. For Ag5 the margin is 0.005, the equivalent of less than one duplication. For PLA1 it is 0.024.

## Interpretation

**Prediction 1, third positions saturated at the depth of the ant crown: supported.** At position 3 the distances between subfamilies and to the outgroups sit on the plateau of pipeline Fig. 4a, and the TN93 distance cannot be computed for 19% (PLA1) to 29% (Ag5) of the pairs between subfamilies. Within subfamilies, position 3 is still informative. Positions 1+2 are not saturated at any depth in this sample.

**Prediction 2, the all-nucleotide tree disagrees more with the species tree at deep nodes: not testable here.** Each tree supports only 2–7 deep nodes, with 0 or 1 duplication among them. The all-nucleotide PLA1 tree has one deep duplication where the protein tree has none. Ag5 has one in both at the reported root, and up to two in the protein tree at other equally parsimonious roots. These counts cannot distinguish the data types.

**Prediction 3, nucleotides resolve shallow nodes better: partly supported.** The all-nucleotide trees resolve more nodes than the protein trees: 61 against 49 splits for Ag5, 65 against 55 for PLA1. Their agreement with the species tree at shallow nodes is about the same, slightly worse for Ag5 (0.60 against 0.58) and slightly better for PLA1 (0.38 against 0.41). The extra resolution therefore does not come with more conflict, but it does not clearly reduce it either. The genera the proposal named (*Temnothorax*, *Camponotus*) were not examined separately.

**The decision.** The rule set before the run gives nucleotides for both families. For PLA1 the nucleotide tree is better by every measure in the table: a lower share, fewer duplications (48 against 55) and fewer losses (94 against 128). For Ag5 the share is lower by less than one duplication's worth. The total duplications and losses favour nucleotides (79 against 83, and 170 against 190), but the two trees agree with the species tree about equally well. That Ag5 result is a tie broken by the rule, not evidence that nucleotides are better for Ag5.

**For reconciliation.** By the rule, reconciliation reconciles the all-nucleotide trees. The gene-tree step's analyses of the gene trees used the protein trees: the robust nodes, the AU tests of subfamily and venom hypotheses, and the two Ag5 roots. They do not carry over to the nucleotide trees as they are. Reconciliation reconciles the nucleotide trees only, not the protein trees, since a rule agreed before a run is applied as written (user decision, 23 November 2026), Ag5's narrow margin included.

### Limitations

- **The share mixes two things.** Real duplications are part of every tree's share. Only the difference between data types reflects conflict with the species tree, so small differences, such as Ag5's, are within what a single misplaced copy can cause. No test of significance was made.
- **Deep nodes are too few to compare.** Prediction 2 could not be tested with these trees.
- **Equally parsimonious roots.** Two Ag5 trees have 11 roots each that fit the species tree equally well; their shares differ by up to 0.006. The decision does not depend on which is taken. This check was added after the first run (post hoc).
- **Reconciliation without rearrangement.** Unsupported branches are counted in the totals of duplications and losses as they are. Reconciliation rearranges weak branches before counting events. The share uses supported nodes only.
- **Short Ag5 alignment.** Ag5's `gappyout` alignment has 120 codons, so all three Ag5 trees rest on few sites.
- **Position 3 in the all-nucleotide trees.** Position 3 is saturated between subfamilies, but has its own partition and model. The trees were not tested with codon models or with position 3 recoded (e.g. RY-coding).
- **One CDS left out.** The frameshifted *Polistes* PLA1 copy is absent from the nucleotide analysis, and from the protein tree used in the comparison. Six PLA1 outgroup copies remain.

## Files

| File | Contents |
| --- | --- |
| [figures/fig_4/fig_4_saturation.png](figures/fig_4/fig_4_saturation.png), [fig_4_comparison.png](figures/fig_4/fig_4_comparison.png), [fig_4.pdf](figures/fig_4/fig_4.pdf) | Pipeline Fig. 4a (saturation) and pipeline Fig. 4b (agreement with the species tree), with the tables drawn from (`saturation_<family>.tsv`, `comparison.tsv`, `taxa.tsv`). |
| [tables/cds_match_ag5.tsv](tables/cds_match_ag5.tsv), [tables/cds_match_pla1.tsv](tables/cds_match_pla1.tsv) | Each copy: whether its CDS encodes the protein exactly, the codons that differ, and whether it was kept. |
| [tables/saturation_summary.tsv](tables/saturation_summary.tsv) | Per family, codon positions and pair class: pairs, median p and TN93 distances, pairs with TN93 undefined. |
| [tables/tree_distances.tsv](tables/tree_distances.tsv) | Robinson–Foulds distances and resolved splits of each pair of trees. |
| [tables/comparison.tsv](tables/comparison.tsv) | Each gene tree against each species tree: root, duplications, losses, supported nodes and duplications, deep and shallow, and the number of equally parsimonious roots with the share range over them. |
| [tables/decision.tsv](tables/decision.tsv) | The data type each family uses downstream. |
| [trees/](trees/) | The nucleotide trees (`<family>_ml_nt.treefile`, `<family>_ml_nt12.treefile`) and their IQ-TREE reports, with support as SH-aLRT/UFBoot. The codon alignments are in `results/s06_codon_signal/<family>/` of the run (`make s06`). |
| [checks/run_checks.tsv](checks/run_checks.tsv), [checks/cds_match.md](checks/cds_match.md) | The checks on the run; the CDS-to-protein check and PAL2NAL's handling of mismatches. |

## Sources

- Capella-Gutiérrez S, Silla-Martínez JM, Gabaldón T (2009). trimAl: a tool for automated alignment trimming in large-scale phylogenetic analyses. *Bioinformatics* 25: 1972–1973.
- Chernomor O, von Haeseler A, Minh BQ (2016). Terrace aware data structure for phylogenomic inference from supermatrices. *Systematic Biology* 65: 997–1008.
- Hoang DT, Chernomor O, von Haeseler A, Minh BQ, Vinh LS (2018). UFBoot2: improving the ultrafast bootstrap approximation. *Molecular Biology and Evolution* 35: 518–522.
- Kalyaanamoorthy S, Minh BQ, Wong TKF, von Haeseler A, Jermiin LS (2017). ModelFinder: fast model selection for accurate phylogenetic estimates. *Nature Methods* 14: 587–589.
- Minh BQ, Schmidt HA, Chernomor O, et al. (2020). IQ-TREE 2: new models and efficient methods for phylogenetic inference in the genomic era. *Molecular Biology and Evolution* 37: 1530–1534.
- Page RDM (1994). Maps between trees and cladistic analysis of historical associations among genes, organisms, and areas. *Systematic Biology* 43: 58–77.
- Paradis E, Schliep K (2019). ape 5.0: an environment for modern phylogenetics and evolutionary analyses in R. *Bioinformatics* 35: 526–528.
- Suyama M, Torrents D, Bork P (2006). PAL2NAL: robust conversion of protein sequence alignments into the corresponding codon alignments. *Nucleic Acids Research* 34: W609–W612.
- Tamura K, Nei M (1993). Estimation of the number of nucleotide substitutions in the control region of mitochondrial DNA in humans and chimpanzees. *Molecular Biology and Evolution* 10: 512–526.
