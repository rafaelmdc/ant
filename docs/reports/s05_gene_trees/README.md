# Step 5: Ag5 and PLA1 gene trees

**Run.** Produced by run `s05_gene_trees/20261121T035155Z` (commit `022489e`, clean working tree, status success), from the Step 4 alignments (`s04_alignment/20261120T191238Z`). Its provenance record is [logs/s05_gene_trees/20261121T035155Z/provenance.json](../../../logs/s05_gene_trees/20261121T035155Z/provenance.json).

**Earlier runs.** The long jobs (IQ-TREE, NJ, MrBayes) were computed by earlier runs and reused from the cache, since their inputs were unchanged:
- `20261120T191409Z` stopped after Ag5 MrBayes. The tree parser could not read the `NA` labels of the NJ tree (fixed in `64de21f`).
- `20261120T224648Z` completed, but its AU hypothesis left 22 GAGA ant copies out of the ant clade (see Methods).
- `20261121T025429Z` gave the results reported here with an interim AU rule (`role=ant,refseq_comparison`) that selected the same tips for the wrong reason; this run repeats it with the fix, entirely from the cache, and its tables are identical.

**Method and decisions:** [PDR, Steps 4–5 rules](../../../PDR.md#steps-45-rules) and the [s05 README](../../../scripts/s05_gene_trees/README.md).

## Summary

- **Trees.** Each family has three ML trees (untrimmed, `gappyout`, `automated1`), an NJ tree and a MrBayes consensus, all on `gappyout` except the ML trees of the other two versions. ModelFinder chose WAG+I+G4 for Ag5 (LG+G4 on `automated1`) and cpREV+I+G4 for PLA1.
- **Robust nodes.** These are nodes resolved in the `gappyout` ML tree (UFBoot ≥ 95, SH-aLRT ≥ 80) and present in the MrBayes and NJ trees: 40 of 125 Ag5 splits and 53 of 105 PLA1 splits.
- **Trimming changes the Ag5 tree a lot.** The normalised Robinson–Foulds distance between Ag5's ML trees is 0.42–0.62, against 0.16–0.35 for PLA1. 78 of Ag5's 125 `gappyout` splits are missing from another version (alignment-sensitive), 7 of them robust; for PLA1, 41 of 105 are, 3 of them robust.
- **MrBayes did not converge.** Both families stopped at their 3-hour cap, with final ASDSF 0.040 (Ag5) and 0.056 (PLA1) against a target of 0.01. Their parameters did converge: minimum ESS 438 and 371, PSRF ≤ 1.002.
- **The runs agree on most robust nodes** ([check](checks/robust_agreement.md)): 33 of 40 for Ag5 and 51 of 53 for PLA1 (between-run SD ≤ 0.01). The other 9 clades are recovered by both runs with a posterior of at least 0.85, but their posteriors are imprecise. No conclusion rests on a Bayesian posterior alone.
- **Rooting.**
  - Ag5: the outgroup copies (six *Nasonia*, one *Vespula*) do not form one side of the tree, so the tree is rooted at its midpoint only.
  - PLA1: the outgroup copies (five *Polistes*, two *Vespula*) form one side, and the outgroup and midpoint roots agree.
- **AU test.** "All ant copies form one clade" is not rejected for either family: p = 0.25 for Ag5 and 0.55 for PLA1. For Ag5, the outgroup copies can therefore be made one side without a significantly worse tree. The hypotheses for Steps 6–8 are still to be chosen.
- **Checks.** 21 of 23 [checks](checks/run_checks.tsv) pass or only report. The 2 failures are the agreement rows above, kept and reported by the user's decision (21 November 2026).

## Methods

The 128 Ag5 and 108 PLA1 sequences of Step 4 were used under their safe names, and every tree was written back with the gene-set names. Each family's sequences come from three kinds of annotation (the 13 RefSeq comparison annotations of Step 3 have no members in the gene sets):

| Family | Ant copies, GAGA annotations | Ant copies, RefSeq annotations | Outgroup copies (RefSeq) |
| --- | ---: | ---: | ---: |
| Ag5 | 115 | 6 | 7 |
| PLA1 | 91 | 10 | 7 |

**Maximum likelihood.** IQ-TREE 2.4.0 (Minh et al. 2020) ran on each of the three alignments.
- **Model:** ModelFinder (Kalyaanamoorthy et al. 2017) chose by BIC among the matrices MrBayes can also run: LG, WAG, JTT, Dayhoff, VT, Blosum62, cpREV and rtREV. The rate options were equal rates, invariant sites, gamma, or both, with the matrices' own frequencies.
- **Support:** 1000 ultrafast bootstraps (Hoang et al. 2018) and 1000 SH-aLRT replicates (Guindon et al. 2010). A node is resolved at UFBoot ≥ 95 and SH-aLRT ≥ 80.

**Neighbour-joining.** On `gappyout`, ML distances under ModelFinder's matrix (phangorn 2.12.1; Schliep 2011) gave an NJ tree (ape 5.8.1; Paradis & Schliep 2019), with 1000 bootstrap replicates. Three Ag5 NJ splits were in none of the 1000 bootstrap trees. phangorn labels them `NA`, which is support 0.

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
- **Run agreement:** for each robust node, the SD of its frequency between the two MrBayes runs, with a bar of 0.01 (`max_split_sd`; [check](checks/robust_agreement.md)).

**AU test.** IQ-TREE found the best `gappyout` tree under each hypothesis's constraint, and compared it with the unconstrained ML tree by the AU test (Shimodaira 2002; 10,000 RELL replicates, rejection at p < 0.05). `config/au_hypotheses.tsv` holds one placeholder per family, "all ant copies form one clade", so the step and its checks could run; the hypotheses that Steps 6–8 need are still to be chosen. Run `20261120T224648Z` defined that clade with `role=ant`, but it looked up each tip's role by dataset ID alone. The 13 comparison ants have two manifest rows under one ID, a GAGA row (role `ant`) and a RefSeq row (role `refseq_comparison`), and the second row won. So the 22 GAGA copies of those ants counted as non-ant, the constraint forced them out of the ant clade, and it was rejected trivially (p = 7 × 10⁻⁶³ and 2 × 10⁻⁴⁰). Roles are now read for each tip's own annotation (dataset and source).

**Rooting.** The outgroup copies are the members from the outgroup species: *Nasonia* and *Vespula* for Ag5, *Polistes* and *Vespula* for PLA1. *Apis* has neither family, so the proposal's *Apis*/*Nasonia* root is not available. The `gappyout` ML tree was rooted on the outgroup copies when they formed one side of a split, and at the midpoint of its longest path. Both rooted trees go to Step 8 if the two roots differ.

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
| Ag5 | ML | −16,030.96 | 0.754 | |
| Ag5 | all ant copies one clade | −16,051.05 | 0.246 | no |
| PLA1 | ML | −30,033.49 | 0.446 | |
| PLA1 | all ant copies one clade | −30,030.12 | 0.554 | no |

([au.tsv](tables/ag5/au.tsv) per family.) For PLA1, the constrained search found a tree 3.4 log-likelihood units better than the unconstrained one. The constraint holds in the ML tree already, so this shows that IQ-TREE's unconstrained search stopped at a local optimum; the difference is not significant.

### Rooting

| Family | Outgroup copies | One side of the tree | Agrees with the midpoint | Rooted trees |
| --- | --- | --- | --- | --- |
| Ag5 | 6 *Nasonia*, 1 *Vespula* | no | — | midpoint |
| PLA1 | 5 *Polistes*, 2 *Vespula* | yes | yes | outgroup |

([rooting.tsv](tables/ag5/rooting.tsv) per family.)

## Interpretation

- **PLA1 gives a stable tree; Ag5 is fragile.** PLA1's ML trees change little with trimming, and half its splits are robust. Ag5's `gappyout` alignment has 106 informative columns for 128 sequences. Its ML trees differ in about half their splits between versions, and only 40 of 125 splits are robust. Steps 6–8 should read the Ag5 tree from its robust nodes only, and treat alignment-sensitive nodes, robust or not, as provisional.
- **The Bayesian trees are secondary support.** Neither MrBayes analysis converged in 3 hours. The non-convergence comes from the weak splits: on the robust nodes, the two runs agree to within 0.01 for 84 of 93 ([check](checks/robust_agreement.md)). The other 9 are real clades, recovered by both runs and by the ML and NJ trees, with imprecise posteriors. Several are recent duplications within one species, whose branching order 120 columns cannot fix. The report does not call MrBayes converged, and no conclusion rests on a posterior alone.
- **Ag5's root is uncertain.** The six *Nasonia* copies group together (SH-aLRT 94, UFBoot 85). The *Vespula* copy, annotated venom allergen 5, sits among the ant copies, next to two *Mystrium camillae* copies with weak support (SH-aLRT 52, UFBoot 51; [ML tree](trees/ag5/ml_gappyout.treefile)). The AU test does not reject a tree where all ant copies form one clade, so this placement is not significant. Step 8 has only the midpoint-rooted Ag5 tree from this step; a tree rooted on the outgroup copies under the ant-clade constraint is an alternative it may need.
- **The AU hypotheses are still to be chosen.** The placeholder "all ant copies form one clade" is not rejected for either family, which says little. Steps 6–8 need specific hypotheses, such as the monophyly of the venom copies or of a subfamily's copies. They go in `config/au_hypotheses.tsv` (rules over `role=` or `subfamily=`), and the cached trees make a rerun take minutes.

## Files

- [trees/](trees/)`<family>/`: the ML trees (`ml_<version>.treefile`, labels SH-aLRT/UFBoot) with their IQ-TREE reports (`ml_<version>.iqtree`, local paths made relative), the NJ tree (`nj.treefile`, bootstrap percentages), the MrBayes consensus (`bayes.con.tre`, posteriors) and the rooted trees (`rooted_<outgroup|midpoint>.treefile`), all with the gene-set names.
- [tables/](tables/)`<family>/`: `rf.tsv`, `sensitive_splits.tsv`, `robust_nodes.tsv`, `mrbayes_diagnostics.tsv`, `au.tsv` and `rooting.tsv`.
- [checks/run_checks.tsv](checks/run_checks.tsv): the checks on the run (`scripts/s05_gene_trees/checks.py`).
- [checks/robust_agreement.md](checks/robust_agreement.md): whether the two MrBayes runs agree on the robust nodes, with its data in [checks/robust_agreement/](checks/robust_agreement/).
- [checks/mrbayes_pilot.md](checks/mrbayes_pilot.md): run times of each stage and the MrBayes generation caps, with its data in [checks/mrbayes_pilot/](checks/mrbayes_pilot/).

## Sources

- Guindon S, Dufayard JF, Lefort V, Anisimova M, Hordijk W, Gascuel O (2010). New algorithms and methods to estimate maximum-likelihood phylogenies: assessing the performance of PhyML 3.0. *Syst Biol* 59:307–321. [doi:10.1093/sysbio/syq010](https://doi.org/10.1093/sysbio/syq010)
- Hoang DT, Chernomor O, von Haeseler A, Minh BQ, Vinh LS (2018). UFBoot2: improving the ultrafast bootstrap approximation. *Mol Biol Evol* 35:518–522. [doi:10.1093/molbev/msx281](https://doi.org/10.1093/molbev/msx281)
- Kalyaanamoorthy S, Minh BQ, Wong TKF, von Haeseler A, Jermiin LS (2017). ModelFinder: fast model selection for accurate phylogenetic estimates. *Nat Methods* 14:587–589. [doi:10.1038/nmeth.4285](https://doi.org/10.1038/nmeth.4285)
- Minh BQ, Schmidt HA, Chernomor O, Schrempf D, Woodhams MD, von Haeseler A, Lanfear R (2020). IQ-TREE 2: new models and efficient methods for phylogenetic inference in the genomic era. *Mol Biol Evol* 37:1530–1534. [doi:10.1093/molbev/msaa015](https://doi.org/10.1093/molbev/msaa015)
- Paradis E, Schliep K (2019). ape 5.0: an environment for modern phylogenetics and evolutionary analyses in R. *Bioinformatics* 35:526–528. [doi:10.1093/bioinformatics/bty633](https://doi.org/10.1093/bioinformatics/bty633)
- Ronquist F, Teslenko M, van der Mark P, Ayres DL, Darling A, Höhna S, Larget B, Liu L, Suchard MA, Huelsenbeck JP (2012). MrBayes 3.2: efficient Bayesian phylogenetic inference and model choice across a large model space. *Syst Biol* 61:539–542. [doi:10.1093/sysbio/sys029](https://doi.org/10.1093/sysbio/sys029)
- Schliep KP (2011). phangorn: phylogenetic analysis in R. *Bioinformatics* 27:592–593. [doi:10.1093/bioinformatics/btq706](https://doi.org/10.1093/bioinformatics/btq706)
- Shimodaira H (2002). An approximately unbiased test of phylogenetic tree selection. *Syst Biol* 51:492–508. [doi:10.1080/10635150290069913](https://doi.org/10.1080/10635150290069913)
