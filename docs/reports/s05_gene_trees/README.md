# Gene trees (report step 6): Ag5 and PLA1 gene trees

Pipeline step `s05_gene_trees` · In the report: Figs. 6, A5–A6 · [Guide and glossary](../../README.md#glossary)

**Run.** Produced by run `s05_gene_trees/20261121T151041Z` (commit `abc9967`, clean working tree, status success), from the alignments (`s04_alignment/20261120T191238Z`). Its provenance record is [logs/s05_gene_trees/20261121T151041Z/provenance.json](../../../logs/s05_gene_trees/20261121T151041Z/provenance.json). Fig. A5 (pipeline Fig. 2) and Fig. A6 (pipeline Fig. S2) were drawn from it afterwards (`make fig-2`).

**Earlier runs.** The long jobs (IQ-TREE, NJ, MrBayes) were computed by earlier runs and reused from the cache, since their inputs were unchanged:
- `20261120T191409Z` stopped after Ag5 MrBayes. The tree parser could not read the `NA` labels of the NJ tree (fixed in `64de21f`).
- `20261120T224648Z` completed, but its AU hypothesis left 22 GAGA ant copies out of the ant clade (see Methods).
- `20261121T025429Z` used an interim AU rule (`role=ant,refseq_comparison`) that selected the same tips for the wrong reason.
- `20261121T035155Z` repeated it with the fix, entirely from the cache. It tested the placeholder hypothesis only.
- `20261121T040218Z` added the subfamily hypotheses, the constrained Ag5 root and the outgroup placement table.
- `20261121T131849Z` added the Ag5 venom hypothesis (the Sol i 3 lineage).
- This run adds the PLA1 venom hypothesis (the Ves v 1 model in the Sol i 1 lineage), and reads the Ag5 clade from a clade file (the same constraint, reused from the cache). Its trees and tables are identical to those of `20261121T131849Z` except the PLA1 AU table.

**Method and decisions:** [PDR, rules for the alignment and gene trees](../../../PDR.md#alignment-and-gene-tree-rules-report-step-6-pipeline-s04-s05) and the [s05 README](../../../scripts/s05_gene_trees/README.md).

## Summary

- **Trees.** Each family has three ML trees (untrimmed, `gappyout`, `automated1`), an NJ tree and a MrBayes consensus, all on `gappyout` except the ML trees of the other two versions. ModelFinder chose WAG+I+G4 for Ag5 (LG+G4 on `automated1`) and cpREV+I+G4 for PLA1.
- **Robust nodes.** These are nodes resolved in the `gappyout` ML tree (UFBoot ≥ 95, SH-aLRT ≥ 80) and present in the MrBayes and NJ trees: 40 of 125 Ag5 splits and 53 of 105 PLA1 splits.
- **Trimming changes the Ag5 tree a lot.** The normalised Robinson–Foulds distance between Ag5's ML trees is 0.42–0.62, against 0.16–0.35 for PLA1. 78 of Ag5's 125 `gappyout` splits are missing from another version (alignment-sensitive), 7 of them robust; for PLA1, 41 of 105 are, 3 of them robust.
- **MrBayes did not converge.** Both families stopped at their 3-hour cap, with final ASDSF 0.040 (Ag5) and 0.056 (PLA1) against a target of 0.01. Their parameters did converge: minimum ESS 438 and 371, PSRF ≤ 1.002.
- **The runs agree on most robust nodes** ([check](checks/robust_agreement.md)): 33 of 40 for Ag5 and 51 of 53 for PLA1 (between-run SD ≤ 0.01). The other 9 clades are recovered by both runs with a posterior of at least 0.85, but their posteriors are imprecise. No conclusion rests on a Bayesian posterior alone.
- **Rooting.**
  - Ag5: the outgroup copies (six *Nasonia*, one *Vespula*) do not form one side of the tree, so the tree is rooted at its midpoint only.
  - PLA1: the outgroup copies (five *Polistes*, two *Vespula*) form one side, and the outgroup and midpoint roots agree.
- **AU test.**
  - "All ant copies form one clade" is not rejected for either family (p = 0.42 for Ag5, 0.53 for PLA1). For Ag5 the outgroup copies can therefore be made one side without a significantly worse tree, and that constrained tree is rooted on them. This rooting rule was added after the run had shown Ag5's outgroup copies split (post hoc).
  - Of the 11 subfamily hypotheses ("a subfamily's copies form one clade", for each subfamily with at least 3 species), only one is rejected: the Ag5 copies of Dorylinae (p = 0.013). The three doryline species each have a copy in two separate Ag5 lineages, so this points to a duplication before Dorylinae diversified. It would not survive a Bonferroni correction over Ag5's seven hypotheses (0.05/7 = 0.007).
  - **Venom hypotheses**, one per family (user's choices, 21 November 2026). Both were chosen after the trees had been seen (post hoc), so their p-values are descriptive:
    - **Ag5:** the 12 myrmicine copies outside the main myrmicine clade, which hold the Sol i 3 model, form one clade. It is not rejected (p = 0.18). The grouping costs 53.8 log-likelihood units and is consistent with the data, but no robust node supports it.
    - **PLA1:** the Ves v 1 model (*Vespula*) joins lineage A, the 71 ant copies that hold the Sol i 1 model. It is rejected (p = 3 × 10⁻³⁸): it costs 114.7 log-likelihood units and breaks the ant clade (100/100). Ant and wasp venom PLA1 are separate lineages, as Baumann et al. (2018) found for these allergens.
    - **The PLA1 counterpart of the Ag5 test** is the Myrmicinae hypothesis. The Sol i 1 model sits in lineage A, apart from a myrmicine-only lineage B, but joining all myrmicine copies is not rejected (p = 0.34), so the two myrmicine lineages are not significantly separate.
- **Figures.** [Fig. A5](figures/fig_2/fig_2_ag5.png) (Ag5) and [Fig. A6](figures/fig_2/fig_s2_pla1.png) (PLA1) show the rooted ML trees with subfamilies, robust nodes and the copies that model the venom allergens. Tips are labelled by species and copy number (`#1`, `#2`, …); the tips tables give each copy's protein ID.
- **Checks.** 21 of 23 [checks](checks/run_checks.tsv) pass or only report. The 2 failures are the agreement rows above, kept and reported by the user's decision (21 November 2026).

## Methods

The 128 Ag5 and 108 PLA1 sequences of the alignment were used under their safe names, and every tree was written back with the gene-set names. Each family's sequences come from three kinds of annotation (the 13 RefSeq comparison annotations of the homologue search have no members in the gene sets):

| Family | Ant copies, GAGA annotations | Ant copies, RefSeq annotations | Outgroup copies (RefSeq) |
| --- | ---: | ---: | ---: |
| Ag5 | 115 | 6 | 7 |
| PLA1 | 91 | 10 | 7 |

**Maximum likelihood.** IQ-TREE 2.4.0 (Minh et al. 2020) ran on each of the three alignments.
- **Model:** ModelFinder (Kalyaanamoorthy et al. 2017) chose by BIC among the matrices MrBayes can also run: LG, WAG, JTT, Dayhoff, VT, Blosum62, cpREV and rtREV. The rate options were equal rates, invariant sites, gamma, or both, with the matrices' own frequencies.
- **Support:** 1000 ultrafast bootstraps (Hoang et al. 2018) and 1000 SH-aLRT replicates (Guindon et al. 2010). A node is resolved at UFBoot ≥ 95 and SH-aLRT ≥ 80.

**Neighbour-joining.** On `gappyout`, ML distances under ModelFinder's matrix (phangorn 2.12.1; Schliep 2011) gave an NJ tree (ape 5.8-1; Paradis & Schliep 2019), with 1000 bootstrap replicates. Three Ag5 NJ splits were in none of the 1000 bootstrap trees. phangorn labels them `NA`, which is support 0.

**Bayesian inference.** MrBayes 3.2.9 (Ronquist et al. 2012) ran on `gappyout`, within limits the user agreed on 20 November 2026 to fit about 3 hours per family:
- **Model:** ModelFinder's, fixed (WAG+I+G4 and cpREV+I+G4).
- **Chains:** two runs of four chains, all started from the ML tree with 5 perturbations each.
- **Sampling:** every 500 generations, with diagnostics every 5,000 and 25% burn-in.
- **Stopping:** at ASDSF < 0.01, or at a generation cap set from a timed pilot ([pilot](checks/mrbayes_pilot.md)): 700,000 generations for Ag5 and 530,000 for PLA1.
- **Consensus:** every split compatible with the majority, with its posterior.
- **Computing:** the 8 chains ran in parallel (`mb-mpi`), with BEAGLE 3.1.2.

**Comparisons.**
- **Trimming:** the three ML trees of a family were compared by Robinson–Foulds distance. A `gappyout` split missing from the untrimmed or `automated1` tree is alignment-sensitive.
- **Robust nodes:** splits resolved in the `gappyout` ML tree and present in the MrBayes consensus and the NJ tree.
- **Run agreement:** for each robust node, the SD of its frequency between the two MrBayes runs, with a bar of 0.01 (`max_split_sd`; [check](checks/robust_agreement.md)). This check was added after both runs had missed the convergence target; it does not change that they are not called converged.

**AU test.** IQ-TREE found the best `gappyout` tree under each hypothesis's constraint, and compared it with the unconstrained ML tree by the AU test (Shimodaira 2002; 10,000 RELL replicates, rejection at p < 0.05). The hypotheses are in `config/au_hypotheses.tsv`, each a rule over the tips' annotation (`role=` or `subfamily=`) or a list of copies (`tips=`, or `clade_file=` for a file in `config/au_clades/` that also gives each copy's species and Fig. A5 number), all tested in one AU test per family:
- **All ant copies form one clade** (`ant_copies_monophyletic`, `role=ant`), in both families. It also decides the Ag5 root (see Rooting).
- **A subfamily's copies form one clade**, for each subfamily with copies from at least 3 species (`au_min_species = 3`; user decision, 21 November 2026). That is Dolichoderinae, Dorylinae, Myrmicinae, Ponerinae and Pseudomyrmecinae in both families, and Formicinae in PLA1 only (no formicine has an Ag5 copy). With several copies per species, such a clade fails if a duplication predates the subfamily, so rejection means "the subfamily's copies come from more than one lineage", not that the subfamily is not monophyletic.
- **The Sol i 3 lineage forms one clade** (`sol_i_3_lineage_monophyletic`, Ag5 only; user's choice from Fig. A5, 21 November 2026). In the ML tree, most myrmicine copies form one large clade. The Sol i 3 model is outside it, in a clade of 7 myrmicine copies (*Wasmannia* #2, #5, #7, *Temnothorax curvispinosus* #2, *T. longispinosus* #2, *Solenopsis invicta* #3, *Myrmica rubra* #5). Five more myrmicine copies branch off next to it (*Tetramorium bicarinatum* #2, #5, *Vollenhovia emeryi* #5, *Myrmica rubra* #1, #6). The hypothesis is that these 12 copies form one clade, a myrmicine Ag5 lineage apart from the main one. They are listed in [`config/au_clades/sol_i_3_lineage_monophyletic.tsv`](../../../config/au_clades/sol_i_3_lineage_monophyletic.tsv). *Vollenhovia emeryi* #6, a myrmicine copy beside the *Myrmecia* copies, is left out: the ML tree does not place it near the Sol i 3 model. The other hypothesis offered, that the Sol i 3 and Ves v 5 models group apart from the *Nasonia* copies, was not tested. It rests on Ag5's uncertain root.
- **The Ves v 1 model joins the Sol i 1 lineage** (`ves_v_1_in_sol_i_1_lineage`, PLA1 only; user's choice from Fig. A6, 21 November 2026). The PLA1 ant copies form two deep lineages: lineage A (71 copies from all 11 subfamilies, holding the Sol i 1 model) and lineage B (30 myrmicine copies). The hypothesis is that the Ves v 1 model, the *Vespula* venom allergen, forms one clade with lineage A (beside it or within it), apart from the *Polistes* copies and the other *Vespula* copy. That would make ant and wasp venom PLA1 one lineage, older than the split between ants and vespid wasps. The 72 copies are listed in [`config/au_clades/ves_v_1_in_sol_i_1_lineage.tsv`](../../../config/au_clades/ves_v_1_in_sol_i_1_lineage.tsv). A direct counterpart of the Ag5 test ("the Sol i 1 model's lineage forms one clade") would test nothing, because that lineage is already a clade in the ML tree. Its converse, that the two myrmicine lineages are one, is the Myrmicinae hypothesis. This test can be run in PLA1 but not in Ag5 because PLA1's root is stable: the outgroup and midpoint roots agree.

The p-values of an AU test depend on the set of trees compared. So the Ag5 p-values changed when the subfamily trees were added (the placeholder: 0.25 → 0.40; PLA1 0.55 → 0.53), and again when the Ag5 venom tree was added (0.40 → 0.42; the others by at most 0.017). Adding the PLA1 venom tree left the other PLA1 p-values unchanged.

Run `20261120T224648Z` defined that clade with `role=ant`, but it looked up each tip's role by dataset ID alone. The 13 comparison ants have two manifest rows under one ID, a GAGA row (role `ant`) and a RefSeq row (role `refseq_comparison`), and the second row won. So the 22 GAGA copies of those ants counted as non-ant, the constraint forced them out of the ant clade, and it was rejected trivially (p = 7 × 10⁻⁶³ and 2 × 10⁻⁴⁰). Roles are now read for each tip's own annotation (dataset and source).

**Rooting.** The outgroup copies are the members from the outgroup species: *Nasonia* and *Vespula* for Ag5, *Polistes* and *Vespula* for PLA1. *Apis* has neither family, so the proposal's *Apis*/*Nasonia* root is not available. The `gappyout` ML tree was rooted on the outgroup copies when they formed one side of a split, and at the midpoint of its longest path. Both rooted trees go to reconciliation if the two roots differ. When the outgroup copies are not one side of the ML tree, and the AU test does not reject `ant_copies_monophyletic` (`rooting_constraint`), the best tree under that constraint is rooted on the outgroup copies as well (`rooted_outgroup_constrained.treefile`; user decision, 21 November 2026, taken after this run had shown Ag5's outgroup copies split). `outgroup_placement.tsv` says, for each outgroup species, whether its copies form a clade and which ant copies are nearest.

**Figures.** `make fig-2` (`scripts/s05_gene_trees/figure.sh`) draws the `gappyout` ML tree of each family with its first root, in ape. A copy models a venom allergen if it is the best blastp hit (bitscore) of the allergen's anchor in the homologue search among the annotations of the allergen's species: Sol i 3 and Sol i 1 in *Solenopsis invicta*, Ves v 5 and Ves v 1 in *Vespula vulgaris*. The subfamily colours are those of Figs. A1–A2 (pipeline Fig. S1). Tips are labelled by species and, for a species with several copies, a copy number: its copies are numbered `#1`, `#2`, … in protein-ID order. The `copy` and `protein` columns of `<family>_tips.tsv` map one to the other.

## Results

### ML trees

| Family | Alignment | Columns | Parsimony-informative | Model (BIC) | Log-likelihood | Tree length | Time |
| --- | --- | ---: | ---: | --- | ---: | ---: | ---: |
| Ag5 | untrimmed | 1,125 | 227 | WAG+I+G4 | −36,109.2 | 40.2 | 16 min |
| Ag5 | `gappyout` | 120 | 106 | WAG+I+G4 | −16,031.0 | 36.8 | 7 min |
| Ag5 | `automated1` | 78 | 65 | LG+G4 | −7,902.1 | 24.7 | 21 min |
| PLA1 | untrimmed | 1,344 | 392 | cpREV+I+G4 | −47,858.0 | 43.5 | 36 min |
| PLA1 | `gappyout` | 258 | 233 | cpREV+I+G4 | −30,033.5 | 29.3 | 5 min |
| PLA1 | `automated1` | 179 | 153 | cpREV+I+G4 | −17,647.6 | 24.1 | 8 min |

(IQ-TREE reports in [trees/](trees/); log-likelihoods are not comparable across alignments.)

### Trimming sensitivity

Robinson–Foulds distances between the ML trees (normalised over all splits of both trees):

| Family | untrimmed – `gappyout` | untrimmed – `automated1` | `gappyout` – `automated1` |
| --- | ---: | ---: | ---: |
| Ag5 | 106 (0.42) | 154 (0.62) | 134 (0.54) |
| PLA1 | 34 (0.16) | 74 (0.35) | 74 (0.35) |

| Family | `gappyout` splits | Alignment-sensitive | Missing from untrimmed only | `automated1` only | both | Sensitive and resolved | Sensitive and robust |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Ag5 | 125 | 78 | 11 | 25 | 42 | 14 | 7 |
| PLA1 | 105 | 41 | 4 | 24 | 13 | 3 | 3 |

([rf.tsv](tables/ag5/rf.tsv) and [sensitive_splits.tsv](tables/ag5/sensitive_splits.tsv) per family, in `tables/<family>/`.)

### Support across methods

| Family | `gappyout` splits | Resolved in ML | In MrBayes consensus | In NJ tree | Robust |
| --- | ---: | ---: | ---: | ---: | ---: |
| Ag5 | 125 | 49 | 106 | 62 | 40 |
| PLA1 | 105 | 55 | 92 | 71 | 53 |

([robust_nodes.tsv](tables/ag5/robust_nodes.tsv): each split with its SH-aLRT, UFBoot, posterior and NJ bootstrap.)

### MrBayes

| Family | Generations | Stopped by | Time | Final ASDSF | Minimum ESS | Maximum PSRF | Converged |
| --- | ---: | --- | ---: | ---: | ---: | ---: | --- |
| Ag5 | 700,000 | cap | 2 h 39 min | 0.040 | 438 | 1.002 | no |
| PLA1 | 530,000 | cap | 2 h 57 min | 0.056 | 371 | 1.001 | no |

([mrbayes_diagnostics.tsv](tables/ag5/mrbayes_diagnostics.tsv) per family.) Ag5's ASDSF fell from 0.119 at 5,000 generations to 0.055 at 55,000, then levelled off between 0.04 and 0.05.

The robust nodes on which the two runs disagree (SD > 0.01), all recovered by both runs:

| Family | Clade | Posterior (each run) | SD |
| --- | --- | --- | ---: |
| Ag5 | *Pseudomyrmex gracilis* + *P. spinicola* | 0.95 (0.91–1.00) | 0.064 |
| Ag5 | *Stigmatomma* sp., 2 copies | 0.94 (0.91–0.97) | 0.045 |
| Ag5 | *Stictoponera bicolor* + *Typhlomyrmex rogenhoferi*, 6 copies | 0.88 (0.85–0.91) | 0.041 |
| Ag5 | *Leptanilla* sp., 2 copies | 0.89 (0.88–0.90) | 0.015 |
| Ag5 | *Leptanilla* sp., 7 copies | 0.95 (0.94–0.96) | 0.014 |
| Ag5 | *Harpegnathos saltator* + *Megaponera analis* | 0.97 (0.96–0.98) | 0.010 |
| Ag5 | four *Temnothorax* species | 0.97 (0.96–0.97) | 0.010 |
| PLA1 | *Lasius*, *Nylanderia*, *Oecophylla*, *Prenolepis*, 6 copies | 0.96 (0.95–0.97) | 0.015 |
| PLA1 | *Megaponera analis*, 2 copies | 0.99 (0.98–0.99) | 0.012 |

(Supports in the other methods, and the posterior classes, in the [agreement check](checks/robust_agreement.md).)

### AU test

| Family | Tree | Log-likelihood | p-AU | Rejected |
| --- | --- | ---: | ---: | --- |
| Ag5 | ML | −16,030.96 | 0.860 | |
| Ag5 | all ant copies one clade | −16,051.05 | 0.423 | no |
| Ag5 | Dolichoderinae copies one clade | −16,107.75 | 0.073 | no |
| Ag5 | **Dorylinae copies one clade** | −16,128.56 | **0.013** | **yes** |
| Ag5 | Myrmicinae copies one clade | −16,070.08 | 0.165 | no |
| Ag5 | Ponerinae copies one clade | −16,056.45 | 0.390 | no |
| Ag5 | Pseudomyrmecinae copies one clade | −16,087.23 | 0.120 | no |
| Ag5 | Sol i 3 lineage one clade (12 copies) | −16,084.71 | 0.184 | no |
| PLA1 | ML | −30,033.49 | 0.461 | |
| PLA1 | all ant copies one clade | −30,030.12 | 0.530 | no |
| PLA1 | Dolichoderinae copies one clade | −30,032.40 | 0.439 | no |
| PLA1 | Dorylinae copies one clade | −30,035.38 | 0.400 | no |
| PLA1 | Formicinae copies one clade | −30,034.31 | 0.416 | no |
| PLA1 | Myrmicinae copies one clade | −30,038.45 | 0.338 | no |
| PLA1 | Ponerinae copies one clade | −30,028.58 | 0.602 | no |
| PLA1 | Pseudomyrmecinae copies one clade | −30,032.98 | 0.444 | no |
| PLA1 | **Ves v 1 model in the Sol i 1 lineage (72 copies)** | −30,148.16 | **3 × 10⁻³⁸** | **yes** |

([au.tsv](tables/ag5/au.tsv) per family.) For PLA1, the constrained search found a tree 3.4 log-likelihood units better than the unconstrained one. The constraint holds in the ML tree already, so this shows that IQ-TREE's unconstrained search stopped at a local optimum; the difference is not significant. The same happened for PLA1's Ponerinae constraint (5 units better).

Ag5's Dorylinae copies sit in two lineages of the ML tree, and each of the three doryline species (*Ooceraea biroi*, *Dorylus orientalis*, *Cerapachys sulcinodis*) has copies in both ([Fig. A5](figures/fig_2/fig_2_ag5.png)). Joining them costs 97.6 log-likelihood units. PLA1's deep split of the myrmicine copies into two lineages (Fig. A6) is not significant: joining them costs 5.0 units (p = 0.34).

The 12 copies of the Sol i 3 lineage do not form a clade in the ML tree. Joining them costs 53.8 log-likelihood units, and the AU test does not reject it (p = 0.18). The 7-copy clade at its core, around the Sol i 3 model, is resolved in the ML tree (SH-aLRT 91.3, UFBoot 98) and in the MrBayes consensus (PP 0.996). It is missing from the NJ tree, so it is not robust. It is also missing from the untrimmed and `automated1` ML trees, so it is alignment-sensitive.

Placing the Ves v 1 model in lineage A costs 114.7 log-likelihood units against the ML tree (p = 3 × 10⁻³⁸). The ML tree keeps all 101 ant copies in one robust clade (SH-aLRT 100, UFBoot 100, PP 1.00, in the NJ tree), and both *Vespula* copies sit outside it, with the *Polistes* copies. So Ves v 1 is no closer to the Sol i 1 lineage than to any other ant copy. The ant PLA1 lineages, Sol i 1's included, diversified after ants split from vespid wasps, and ant and wasp venom PLA1 do not form one venom lineage.

### Rooting

| Family | Outgroup copies | One side of the tree | Agrees with the midpoint | Rooted trees |
| --- | --- | --- | --- | --- |
| Ag5 | 6 *Nasonia*, 1 *Vespula* | no | — | midpoint; outgroup on the ant-clade tree |
| PLA1 | 5 *Polistes*, 2 *Vespula* | yes | yes | outgroup |

([rooting.tsv](tables/ag5/rooting.tsv) per family.)

Where the outgroup copies sit in the ML tree ([outgroup_placement.tsv](tables/ag5/outgroup_placement.tsv) per family; support as SH-aLRT/UFBoot):

| Family | Species | Copies | Own clade (support) | Nearest clade with other copies (support) |
| --- | --- | ---: | --- | --- |
| Ag5 | *Nasonia vitripennis* | 6 | yes (94/85) | with *Typhlomyrmex rogenhoferi* `Trog_g02637` (6.4/67) |
| Ag5 | *Vespula vulgaris* | 1 | single copy | with 2 *Mystrium camillae* copies (52.4/51) |
| PLA1 | *Polistes canadensis* | 5 | yes (45.2/66) | with *Vespula* `XP_050856744.1` (82.2/74) |
| PLA1 | *Vespula vulgaris* | 2 | no | with the 5 *Polistes* copies (100/100) |

The Ag5 rooted trees are [midpoint](trees/ag5/rooted_midpoint.treefile) (ML tree) and [outgroup, constrained](trees/ag5/rooted_outgroup_constrained.treefile) (the best tree with all ant copies in one clade).

### Figures

| Figure | Family | Tree | Venom-allergen models |
| --- | --- | --- | --- |
| [Fig. A5](figures/fig_2/fig_2_ag5.png) | Ag5 | ML, midpoint-rooted | Sol i 3: *S. invicta* `Sinv_g12585_i2` (98.3% identity); Ves v 5: *V. vulgaris* `XP_050851915.1` (99.6%) |
| [Fig. A6](figures/fig_2/fig_s2_pla1.png) | PLA1 | ML, outgroup-rooted | Sol i 1: *S. invicta* `Sinv_g04017_i3` (100%); Ves v 1: *V. vulgaris* `XP_050856744.1` (99.4%) |

(Both panels in one [PDF](figures/fig_2/fig_2_gene_trees.pdf); the tables drawn from are beside them, in [figures/fig_2/](figures/fig_2/).) Filled dots are robust nodes, open dots robust but alignment-sensitive ones.

- **Ag5.** Most myrmicine copies form one large clade, but the Sol i 3 model sits in a second, smaller myrmicine group (with *Wasmannia*, *Temnothorax*, *Tetramorium*, *Myrmica* and *Vollenhovia* copies), whose deeper nodes are not robust. The Ves v 5 model sits among early-branching ant copies, next to *Mystrium*. Many species have several copies in different parts of the tree, such as the 13 *Leptanilla* copies and the two doryline lineages.
- **PLA1.** The ant copies form two deep lineages. One has 71 copies from all 11 subfamilies, weakly grouped (SH-aLRT 29, UFBoot 59), and holds the Sol i 1 model among its myrmicines. The other has 30 myrmicine copies only, strongly grouped (95/100). The Ves v 1 model sits with the other outgroup copies.

## Interpretation

- **PLA1 gives a stable tree; Ag5 is fragile.** PLA1's ML trees change little with trimming, and half its splits are robust. Ag5's `gappyout` alignment has 106 informative columns for 128 sequences. Its ML trees differ in about half their splits between versions, and only 40 of 125 splits are robust. The protein-or-nucleotide test and reconciliation should read the Ag5 tree from its robust nodes only, and treat alignment-sensitive nodes, robust or not, as provisional.
- **The Bayesian trees are secondary support.** Neither MrBayes analysis converged in 3 hours. The non-convergence comes mostly from the weak splits: on the robust nodes, the two runs agree to within 0.01 for 84 of 93 ([check](checks/robust_agreement.md)). The other 9 clades are recovered by both runs and by the ML and NJ trees, but their posteriors are imprecise. Several are recent duplications within one species, whose branching order 120 columns cannot fix. The report does not call MrBayes converged, and no conclusion rests on a posterior alone.
- **Ag5's root is uncertain.** The six *Nasonia* copies group together (SH-aLRT 94, UFBoot 85). The *Vespula* copy, annotated venom allergen 5, sits among the ant copies, next to two *Mystrium camillae* copies with weak support (SH-aLRT 52, UFBoot 51). The AU test does not reject a tree where all ant copies form one clade, so this placement is not significant. Reconciliation therefore gets two Ag5 rooted trees: the midpoint-rooted ML tree and the outgroup-rooted tree under the ant-clade constraint. The protein-or-nucleotide test later chose the nucleotide trees for reconciliation by its pre-set rule ([report](../s06_codon_signal/README.md)), so these protein-tree roots are not reconciled.
- **The gene trees rarely reject a subfamily grouping.** Only one of 11 subfamily hypotheses is rejected, and that one not after correction for multiple tests. Most of these trees' deep nodes are weak, so copies can be regrouped at little cost. Copy-number histories (Reconciliation) will have to allow for this uncertainty. *Outcome ([reconciliation](../s08_reconciliation/README.md)):* its events were counted after the weak branches were rearranged (Notung), and by GeneRax, which corrects the gene tree.
- **The doryline Ag5 duplication is the strongest signal.** Two Ag5 lineages, each with a copy from all three doryline species, means the duplication happened before these species split (if the copies are not misassembled). The genome check's genome checks can confirm the copies. *Outcome ([the genome check](../s09_loss_verification/README.md)):* the genomes hold an intact locus on every annotated doryline copy except one of the three of *O. biroi* (`Obir_g02315`): its locus has two in-frame stops, and RefSeq labels the gene a pseudogene. That copy is sister to another *O. biroi* copy, so both lineages keep an intact copy in all three species. Misassembly was not tested.
- **A separate myrmicine Sol i 3 lineage is possible but not shown.** The Sol i 3 model sits outside the main myrmicine Ag5 clade, with copies from *Wasmannia*, *Temnothorax*, *Myrmica*, *Tetramorium* and *Vollenhovia*, besides *Solenopsis* (the model itself). The AU test does not reject these 12 copies forming one lineage (p = 0.18). But the ML tree does not group them, and its 7-copy core is neither robust nor stable to trimming. If the lineage is real, a duplication before these genera diverged gave the myrmicines a venom-type Ag5 copy beside the main one, and six genera kept it. The data allow this but do not show it. Reconciliation should treat the grouping as an open hypothesis, not as a clade, and expression evidence for these copies would test it more directly than the tree can. *Outcome ([reconciliation](../s08_reconciliation/README.md)):* it reconciled the nucleotide trees only, without the grouping as a constraint, and did not test it.
- **Venom PLA1 is not one ant–wasp lineage.** The Ves v 1 model cannot join the Sol i 1 lineage (p = 3 × 10⁻³⁸): all ant PLA1 copies form one robust clade that excludes both *Vespula* copies. This matches Baumann et al. (2018), who found the ant and vespid allergens in separate clades. For reconciliation and the trait coding, PLA1's venom association in ants has to be read within the ants, not inherited from the wasp allergen. In the Sol i 1 lineage, the myrmicine clade that holds the Sol i 1 model is robust but alignment-sensitive. The two myrmicine lineages are not significantly separate (Myrmicinae, p = 0.34).
- **Both venom hypotheses are reported either way** (user decision, 21 November 2026). Ag5's is not rejected but unsupported; PLA1's is rejected.
- **Both venom hypotheses are post hoc.** Each was chosen after looking at the trees (Fig. A5, Fig. A6) and tested on the same alignments, so neither p-value is a confirmatory test. The Ag5 grouping was suggested by the tree that then tested it, which makes a non-rejection likely: p = 0.18 means the data do not exclude the Sol i 3 lineage, not that they support it. The PLA1 hypothesis was chosen with the Ves v 1 model already in view outside the ant copies, which makes a rejection likely, so its p-value overstates the evidence too. The rejection still stands, for two reasons. Its cost (114.7 log-likelihood units, breaking an ant clade with 100/100 support) is far larger than the choice of hypothesis can explain. And the hypothesis does not come from the tree alone: it follows from the two allergens' shared venom function, and Baumann et al. (2018) had already placed them in separate clades. Ag5's constrained root is post hoc in the same sense: the rule that produces it was written after Ag5's outgroup copies were found split.

## Files

- [trees/](trees/)`<family>/`: the ML trees (`ml_<version>.treefile`, labels SH-aLRT/UFBoot) with their IQ-TREE reports (`ml_<version>.iqtree`, local paths made relative), the NJ tree (`nj.treefile`, bootstrap percentages), the MrBayes consensus (`bayes.con.tre`, posteriors) and the rooted trees (`rooted_<outgroup|midpoint|outgroup_constrained>.treefile`), all with the gene-set names.
- [tables/](tables/)`<family>/`: `rf.tsv`, `sensitive_splits.tsv`, `robust_nodes.tsv`, `mrbayes_diagnostics.tsv`, `au.tsv`, `rooting.tsv` and `outgroup_placement.tsv`.
- [figures/fig_2/](figures/fig_2/): Fig. A5 (`fig_2_ag5.png`), Fig. A6 (`fig_s2_pla1.png`), both in `fig_2_gene_trees.pdf`, and the tables they were drawn from: `panels.tsv`, `<family>_tips.tsv` (each tip's species, subfamily, source, protein ID, copy number and venom label), `<family>_venom_blast.tsv` and `<family>_venom_models.tsv`.
- [checks/run_checks.tsv](checks/run_checks.tsv): the checks on the run (`scripts/s05_gene_trees/checks.py`).
- [checks/robust_agreement.md](checks/robust_agreement.md): whether the two MrBayes runs agree on the robust nodes, with its data in [checks/robust_agreement/](checks/robust_agreement/).
- [checks/mrbayes_pilot.md](checks/mrbayes_pilot.md): run times of each stage and the MrBayes generation caps, with its data in [checks/mrbayes_pilot/](checks/mrbayes_pilot/).

## Sources

- Baumann K, Dashevsky D, Sunagar K, Fry BG (2018). Scratching the surface of an itch: molecular evolution of Aculeata venom allergens. *J Mol Evol* 86:484–500. [doi:10.1007/s00239-018-9860-x](https://doi.org/10.1007/s00239-018-9860-x)
- Guindon S, Dufayard JF, Lefort V, Anisimova M, Hordijk W, Gascuel O (2010). New algorithms and methods to estimate maximum-likelihood phylogenies: assessing the performance of PhyML 3.0. *Syst Biol* 59:307–321. [doi:10.1093/sysbio/syq010](https://doi.org/10.1093/sysbio/syq010)
- Hoang DT, Chernomor O, von Haeseler A, Minh BQ, Vinh LS (2018). UFBoot2: improving the ultrafast bootstrap approximation. *Mol Biol Evol* 35:518–522. [doi:10.1093/molbev/msx281](https://doi.org/10.1093/molbev/msx281)
- Kalyaanamoorthy S, Minh BQ, Wong TKF, von Haeseler A, Jermiin LS (2017). ModelFinder: fast model selection for accurate phylogenetic estimates. *Nat Methods* 14:587–589. [doi:10.1038/nmeth.4285](https://doi.org/10.1038/nmeth.4285)
- Minh BQ, Schmidt HA, Chernomor O, Schrempf D, Woodhams MD, von Haeseler A, Lanfear R (2020). IQ-TREE 2: new models and efficient methods for phylogenetic inference in the genomic era. *Mol Biol Evol* 37:1530–1534. [doi:10.1093/molbev/msaa015](https://doi.org/10.1093/molbev/msaa015)
- Paradis E, Schliep K (2019). ape 5.0: an environment for modern phylogenetics and evolutionary analyses in R. *Bioinformatics* 35:526–528. [doi:10.1093/bioinformatics/bty633](https://doi.org/10.1093/bioinformatics/bty633)
- Ronquist F, Teslenko M, van der Mark P, Ayres DL, Darling A, Höhna S, Larget B, Liu L, Suchard MA, Huelsenbeck JP (2012). MrBayes 3.2: efficient Bayesian phylogenetic inference and model choice across a large model space. *Syst Biol* 61:539–542. [doi:10.1093/sysbio/sys029](https://doi.org/10.1093/sysbio/sys029)
- Schliep KP (2011). phangorn: phylogenetic analysis in R. *Bioinformatics* 27:592–593. [doi:10.1093/bioinformatics/btq706](https://doi.org/10.1093/bioinformatics/btq706)
- Shimodaira H (2002). An approximately unbiased test of phylogenetic tree selection. *Syst Biol* 51:492–508. [doi:10.1080/10635150290069913](https://doi.org/10.1080/10635150290069913)
