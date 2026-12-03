# Species trees (report step 5): the BUSCO species trees

Pipeline step `s07_species_tree` · In the report: Figs. 5, A3–A4 · [Guide and glossary](../../README.md#glossary)

**Run.** Produced by run `s07_species_tree/20261122T172112Z` (commit `07ab68b`, clean working tree, status success), from the BUSCO runs of the BUSCO check. Its provenance record is [logs/s07_species_tree/20261122T172112Z/provenance.json](../../../logs/s07_species_tree/20261122T172112Z/provenance.json). Figs. A3–A4 (pipeline Fig. 1) was drawn from it afterwards (`make fig-1`), and so was the [tree-differences check](checks/tree_differences.md) (`make differences-s07`).

**Earlier runs.** The computing was done by run `20261122T134945Z` (commit `95dfb09`, clean, status success, 3 h 17 min). The run above repeats it entirely from the cache, so its trees are the same.
- `20261122T171102Z` (commit `aec7933`) added the discordance columns of `conflicts.tsv`.
- This run declares the BUSCO check's BUSCO checksum manifest instead of its ~420,000 files.

The provenance records of the two earlier runs are 85 MB each, because they list every one of those files. They are kept locally but not committed.

**Method and decisions:** [PDR, rules for species trees](../../decision-record.md#species-tree-rules-report-step-5-pipeline-s07) and the [s07 README](../../../scripts/s07_species_tree/README.md). The analysis is the smallest one the user judged scientifically acceptable on the only machine available, a 4-core laptop (22 November 2026). The run times behind each choice are in [checks/pilot.md](checks/pilot.md).

## Summary

- **Genes.** 1,202 of the 5,991 BUSCO genes of `hymenoptera_odb10` are single-copy in all 56 ants and 4 outgroups. All 1,202 passed the trimming check (at least 50 columns and 4 sequences); none was excluded.
- **Two species trees.**
  - The **concatenated tree** is a maximum-likelihood tree from a seeded sample of 200 of the genes (148,363 amino-acid columns).
  - The **ASTRAL tree** summarises all 1,202 gene trees under the multispecies coalescent. 80% of the gene-tree quartets agree with it (normalised quartet score 0.80).
- **The two trees almost agree.** They differ by 4 of their 57 internal branches (Robinson–Foulds distance 8, normalised 0.07), in two places: the relationships among the poneroid subfamilies, and the base of Myrmicinae.
- **Both trees are close to the published GAGA tree** (Vizueta et al. 2025). On the 50 ants they share, each differs from it by 2 branches (RF 4, normalised 0.04). ASTRAL agrees with GAGA on the poneroids and the concatenated tree agrees with it on the Myrmicinae. Each of the three trees resolves these two regions in its own way, and no clade outside them is disputed ([check](checks/tree_differences.md)).
- **The disputed branches carry little signal.** Each disputed clade is in 12–27% of the gene trees (gCF). In the poneroids, the sites split about equally between the three possible arrangements (31–35% each, near the 33% expected with no signal). At the base of Myrmicinae, the sites at one branch favour ASTRAL's arrangement (42.5% against about 29%), while the genes slightly favour the concatenated one.
- **Pseudomyrmecinae** (3 species) is a clade in both trees, sister to Myrmeciinae (2 *Myrmecia*).
- **Decision for reconciliation** (issue #18): the topologies differ, so the reconciliation runs on both trees.
- **Run time.** 3 h 17 min on the laptop, 3 h 04 min of it the per-gene alignments and gene trees.
- **Checks.** All 15 [run checks](checks/run_checks.tsv) pass or only report. Every tree holds the 60 taxa; both are rooted with the 4 outgroups on one side; selected genes = used + excluded; the concatenation used 200 genes.

## Methods

**Genes and taxa.** The single-copy BUSCO sequences of the BUSCO check (`hymenoptera_odb10`) were collected for the 60 sample datasets: 56 ants and the outgroups *Apis mellifera*, *Polistes canadensis*, *Vespula vulgaris* and *Nasonia vitripennis*. Only genes single-copy in all 60 were kept (`min_taxon_occupancy = 1.0`), so no alignment has missing taxa.

**Gene trees.** Each gene was processed separately:
1. It was aligned with MAFFT 7.525 L-INS-i (Katoh & Standley 2013) and trimmed with trimAl 1.5.1 `-gappyout` (Capella-Gutiérrez et al. 2009), as for Ag5 and PLA1 in the alignment.
2. A gene with fewer than 50 columns or 4 sequences after trimming would have been excluded.
3. Each gene tree was estimated with IQ-TREE 2.4.0 (Minh et al. 2020a) under one fixed model, LG+G4, with the fast tree search and no support values.

**Concatenated tree.** 200 genes were drawn at random (seed 20261117) and concatenated. IQ-TREE estimated one maximum-likelihood tree on this supermatrix under one LG+F+G4 model, unpartitioned, with the fast search. Support is the SH-like approximate likelihood-ratio test (SH-aLRT, 1,000 replicates; Guindon et al. 2010). A branch with SH-aLRT ≥ 80 is usually taken as supported.

**ASTRAL tree.** ASTRAL-III 5.7.8 (Zhang et al. 2018) summarised the 1,202 gene trees. Support is its local posterior probability (Sayyari & Mirarab 2016). A branch with a local PP ≥ 0.95 is usually taken as supported.

**Concordance factors** (Minh et al. 2020b), computed by IQ-TREE on each species tree, with the topology fixed:
- the **gene concordance factor (gCF)** is the percentage of the 1,202 gene trees that contain a branch;
- the **site concordance factor (sCF)** is the percentage of informative sites that favour the branch over its two alternative arrangements. It was computed by parsimony, from 100 random quartets per branch, on the 200-gene supermatrix.

Each branch also has the matching discordance factors:
- gDF1 and gDF2, the gene trees with each of the two alternatives;
- gDFP, the gene trees with none of the three;
- sDF1 and sDF2, the sites for each alternative.

Under incomplete lineage sorting (ILS) alone, the two alternatives are about equally frequent.

**Comparison.** Both trees were rooted with the 4 outgroups on one side. Each pair of trees (concatenated, ASTRAL, GAGA) was pruned to the taxa it shares and compared, unrooted, by Robinson–Foulds distance. The GAGA tree has 50 of our 56 ants and no outgroups. The six ants missing from it are *Pseudomyrmex gracilis*, *Temnothorax curvispinosus*, *Cataglyphis hispanica*, *Camponotus vicinus*, *Prenolepis imparis* and *Polyergus mexicanus*. Issue #18 sets the decision rule: one tree for reconciliation if the two topologies agree, both if they differ.

**What was not done**, by the user's decision of 22 November 2026, because of run time:
- the genes present in 90–99% of taxa;
- model selection and partitioned or mixture models;
- ultrafast bootstrap;
- support values on the gene trees, and collapsing their weak branches before ASTRAL;
- dating.

## Results

### The trees

[Fig. A3](figures/fig_1/fig_1_concat.png) shows the concatenated tree with branch lengths. [Fig. A4 (pipeline Fig. 1b)](figures/fig_1/fig_1_astral.png) shows the ASTRAL topology. Its branch lengths, in coalescent units, are not drawn: ASTRAL gives the terminal branches none, and the concordance run keeps the input lengths, so every branch is drawn the same length. Both panels give support/gCF/sCF beside each node. They also give the sting state of each ant: functional, reduced, lost or unknown, as coded from the literature for the ancestral-state reconstruction of the sting ([the trait coding](../s10_trait_evolution/README.md)). Figs. A3–A4 were redrawn on 26 November 2026 with the states after the user's review; the trees are unchanged.

| Tree | Data | Internal branches | Weak support | gCF median (range) | Branches with gCF < 50% |
|---|---|---|---|---|---|
| Concatenated | 200 genes, 148,363 columns | 57 | 3 with SH-aLRT < 80 (14.8–74.4) | 62% (12–97) | 26 |
| ASTRAL | 1,202 gene trees | 57 | 6 with local PP < 0.95 (0.42–0.93) | 62% (12–97) | 26 |

Support is high almost everywhere: SH-aLRT is 100 on 48 of the 57 branches, and the local PP is 1 on 49. Concordance is much lower. Nearly half of the branches are in fewer than half of the gene trees, so high support does not mean that the genes agree. Most of the weakly concordant branches are along the backbone of the formicoid subfamilies and inside Myrmicinae and Formicinae. Some examples (concatenated tree):
- Dolichoderinae with Myrmeciinae + Pseudomyrmecinae: gCF 16%;
- Myrmeciinae with Pseudomyrmecinae: 22%;
- Formicinae with Myrmicinae + Ectatomminae: 26%;
- Myrmicinae with Ectatomminae: 24%.

These branches are the same in both trees.

### Where the trees differ

| Tree | Clade (found only in this tree) | Support | gCF | gDF1 | gDF2 | gDFP | sCF | sDF1 | sDF2 |
|---|---|---|---|---|---|---|---|---|---|
| Concatenated | *Myrmica* + *Pogonomyrmex* | 96.5 | 26.9 | 14.1 | 22.6 | 36.4 | 35.5 | 28.6 | 35.9 |
| Concatenated | *Cardiocondyla* + *Tetramorium* | 100 | 16.4 | 13.6 | 7.2 | 62.8 | 28.9 | 42.6 | 28.5 |
| Concatenated | Proceratiinae + Amblyoponinae | 100 | 15.1 | 11.2 | 9.4 | 64.3 | 35.0 | 33.4 | 31.6 |
| Concatenated | Ponerinae + *Paraponera* | 81.2 | 13.6 | 12.2 | 12.2 | 62.0 | 34.1 | 31.8 | 34.1 |
| ASTRAL | Amblyoponinae + *Paraponera* | 0.88 | 17.6 | 12.1 | 15.1 | 55.2 | 35.2 | 31.3 | 33.5 |
| ASTRAL | Amblyoponinae + *Paraponera* + Proceratiinae | 0.85 | 12.2 | 12.3 | 11.2 | 64.2 | 34.6 | 31.6 | 33.8 |
| ASTRAL | *Tetramorium* + *Vollenhovia* + *Temnothorax* | 1 | 13.6 | 16.4 | 7.2 | 62.8 | 42.5 | 29.1 | 28.5 |
| ASTRAL | Myrmicinae without *Pogonomyrmex* | 0.55 | 22.6 | 26.9 | 14.1 | 36.4 | 36.5 | 35.0 | 28.5 |

All values are percentages except support, which is SH-aLRT for the concatenated tree and local PP for ASTRAL. The full table is [tables/conflicts.tsv](tables/conflicts.tsv), with the clades as dataset IDs.

- **Poneroids.**
  - The concatenated tree joins Ponerinae with *Paraponera*, and Proceratiinae with Amblyoponinae.
  - ASTRAL, like GAGA, joins *Paraponera* with Amblyoponinae, then Proceratiinae, with Ponerinae sister to all three.
  - Every arrangement here is in 9–18% of the gene trees. Most gene trees (55–64%, gDFP) contain none of the three arrangements, and the sites split about equally between them (sCF and sDF 31–35%).
- **Base of Myrmicinae.**
  - The concatenated tree, like GAGA, joins *Myrmica* with *Pogonomyrmex*, and *Cardiocondyla* with *Tetramorium*.
  - ASTRAL makes *Pogonomyrmex*, then *Myrmica*, successive sisters to the other myrmicines, and puts *Tetramorium* with *Vollenhovia* and *Temnothorax*.
  - At the first of these branches, the genes divide mainly between the two trees' arrangements: 27% of gene trees have the concatenated one and 23% the ASTRAL one. At the second, the genes slightly favour the concatenated arrangement (16% against 14%), but the sites favour ASTRAL's (sCF 42.5% against 28.9%).

### Pseudomyrmecinae

In both trees the three pseudomyrmecines (*Pseudomyrmex gracilis*, *P. spinicola*, *Tetraponera rufonigra*) form a clade, with gCF 96% and sCF 85–86%. That clade is sister to Myrmeciinae (*Myrmecia croslandi*, *M. pilosula*), with SH-aLRT 100 and local PP 1 but only 22% of the gene trees. In the literature, both groups have a functional sting (Figs. A3–A4). The placement is in [tables/pseudomyrmecinae.tsv](tables/pseudomyrmecinae.tsv).

### Outgroups

The trees put *Apis* with the two vespid wasps, with weak concordance (SH-aLRT 73.4, local PP 0.95, gCF 38%, sCF 35%). Published aculeate phylogenomics places the bees (Apoidea) as the sister group of the ants instead (Branstetter et al. 2017). This does not affect the ant tree: the ants form a clade in both trees, and in 84% of the gene trees, and the edge that joins them to the outgroups is the same for either arrangement of the outgroups.

## Interpretation

- **The species tree is settled where it matters for most of the project.** The two trees agree on 53 of 57 branches, including the relationships among the formicoid subfamilies and the placement of Pseudomyrmecinae. Each differs from the published GAGA tree by 2 branches. For reconciling the Ag5 and PLA1 gene trees with the species tree (reconciliation), the subfamily relationships and most genus relationships are therefore the same whichever tree is used.
- **The disputed branches are weakly resolved by these data, and the data disagree on them.** Their gCF is 12–27%. In the poneroids the sites divide about equally among the three possible arrangements; at the base of Myrmicinae, genes and sites prefer different arrangements.
  - In the poneroids, the two alternatives of each disputed branch are about equally frequent among genes (gDF1 ≈ gDF2) and among sites (sDF1 ≈ sDF2). This is the pattern expected under ILS, but it is also what no information looks like. The large share of gene trees with none of the three arrangements (gDFP 55–64%) favours weak signal: single-gene trees from fast searches are noisy on short branches.
  - At the base of Myrmicinae, the alternatives are unequal: gDF1 14.1 against gDF2 22.6 at the *Myrmica* + *Pogonomyrmex* branch, and sDF1 42.6 against sDF2 28.5 at the *Cardiocondyla* + *Tetramorium* branch. ILS alone does not predict this. Gene-tree error, model misspecification (one LG+F+G4 model for 200 genes) or gene flow could each produce it, and these data cannot tell them apart.
  - Each method's resolution of these branches should be read as one of two near-equal answers. GAGA's tree, built from more genes and more taxa, takes the ASTRAL answer for the poneroids and the concatenated answer for the Myrmicinae.
- **High support is not agreement among genes.** Many branches have SH-aLRT 100 or local PP 1 with gCF below 30%. Both measures grow with the amount of data, so with hundreds of genes they are high even when genes conflict (Minh et al. 2020b). Statements in the manuscript about the order of formicoid subfamilies should cite the gCF and sCF, not the support alone.
- **For reconciliation and the ancestral-state reconstruction of the sting.** The reconciliation step reconciles each gene tree with both species trees (#18). A gene duplication or loss inferred on one tree only, at the poneroid or basal-myrmicine branches, is an artefact of the species-tree uncertainty and should be reported as such. The sting-loss lineages (Formicinae, and the dolichoderine and myrmicine stings the literature describes as reduced or lost) are placed the same way in both trees.

### Limitations

Each choice was made for run time on the 4-core laptop (decided by the user, 22 November 2026; times in [checks/pilot.md](checks/pilot.md)).
- **Genes in all 60 taxa only** (1,202), not the 4,574 more genes present in 90–99% of taxa. These would have added about 9 h. More genes would add signal on the short branches, but would not remove the conflict if it reflects ILS.
- **One fixed model and the fast search for the gene trees.** Model selection or the full search costs 50–100× more per gene (5–28 min against 4–15 s). On 8 test genes, the fast and full searches differed by a normalised RF of 0.02–0.64 (median 0.19). ASTRAL's accuracy falls as gene-tree error rises, mostly on short branches, and noisier gene trees also lower the gCF.
- **No support on the gene trees, and no collapsing of weak branches before ASTRAL.** Collapsing branches with very low support improves ASTRAL on noisy gene trees (Zhang et al. 2018); it would need a bootstrap per gene.
- **The concatenation uses 200 of the 1,202 genes, one unpartitioned LG+F+G4 model, the fast search and SH-aLRT.** The alternatives would have needed far more time or memory:
  - all 1,202 genes would need about 18 GB of memory (the laptop has 9 GB);
  - partition merging took 2.5 h at only 25 genes;
  - UFBoot needs the full search, about 16 h at 200 genes.

  On 25 genes, the fast and full searches found the same tree with the same likelihood. An unpartitioned model can mislead on short branches, which is one possible cause of the unequal discordance at the base of Myrmicinae.
- **Parsimony sCF**, not the likelihood version, which would take hours rather than seconds.
- **Four outgroups.** They root the ants securely, but their own arrangement (*Apis* with the vespids) disagrees with published aculeate trees. No outgroup is closer to the ants than *Apis*.
- **No dated tree.** The ancestral-state reconstruction of the sting will need branch lengths in time or substitutions. The concatenated tree supplies substitutions; dating was not attempted.
- **The comparison with GAGA is unrooted and covers 50 of the 56 ants.** It does not test the root of the ants or the placement of the 6 ants missing from GAGA.

## Files

| File | Contents |
|---|---|
| [figures/fig_1/fig_1_concat.png](figures/fig_1/fig_1_concat.png), [fig_1_astral.png](figures/fig_1/fig_1_astral.png), [fig_1_species_trees.pdf](figures/fig_1/fig_1_species_trees.pdf) | Fig. A3 and Fig. A4. The folder also holds the labelled trees and tips table drawn from (`concat.tre`, `astral.tre`, `tips.tsv`, `panels.tsv`), and each panel's layout (`fig_1_*_layout.tsv`), from which a test checks that no node label touches a branch or another label. |
| [trees/concat.treefile](trees/concat.treefile), [trees/astral.tre](trees/astral.tre) | The two species trees, unrooted, with SH-aLRT or local PP. ASTRAL's lengths are in coalescent units. |
| [trees/concat_rooted.tre](trees/concat_rooted.tre), [trees/astral_rooted.tre](trees/astral_rooted.tre) | The same trees rooted on the outgroups, for reconciliation. |
| [trees/concat_cf.tre](trees/concat_cf.tre), [trees/astral_cf.tre](trees/astral_cf.tre) | The trees labelled `support/gCF/sCF`. |
| [trees/concat_cf_branch_ids.tre](trees/concat_cf_branch_ids.tre), [trees/astral_cf_branch_ids.tre](trees/astral_cf_branch_ids.tre) | The trees labelled with the branch IDs of the concordance tables. |
| [tables/concordance_concat.tsv](tables/concordance_concat.tsv), [tables/concordance_astral.tsv](tables/concordance_astral.tsv) | IQ-TREE's concordance tables (`.cf.stat`): gCF, gDF1, gDF2, gDFP, sCF, sDF1 and sDF2 per branch ID, with `Label` the support. |
| [tables/comparison.tsv](tables/comparison.tsv) | RF distances between each pair of trees, on their shared taxa. |
| [tables/conflicts.tsv](tables/conflicts.tsv) | The splits found in only one of our trees, with support and concordance and discordance factors. |
| [tables/decision.tsv](tables/decision.tsv) | The #18 decision: the trees reconciliation uses. |
| [tables/pseudomyrmecinae.tsv](tables/pseudomyrmecinae.tsv), [tables/rooting.tsv](tables/rooting.tsv) | Pseudomyrmecinae monophyly and sister group; the rooting check. |
| [tables/taxa.tsv](tables/taxa.tsv) | The 60 taxa: dataset ID, species, subfamily, role and number of selected genes. |
| [tables/used.txt](tables/used.txt), [tables/excluded.tsv](tables/excluded.tsv), [tables/concat_genes.txt](tables/concat_genes.txt) | The genes used (1,202) and excluded (none), and the 200 in the concatenation. |
| [checks/run_checks.tsv](checks/run_checks.tsv) | The checks on the run. |
| [checks/tree_differences.md](checks/tree_differences.md) | Where the concatenated, ASTRAL and GAGA trees differ. |
| [checks/pilot.md](checks/pilot.md) | The run times behind each method choice, and the full run against them. |

The gene trees (`genetrees.nwk`), trimmed alignments and supermatrix stay in `results/s07_species_tree/` and the cache, and `make s07` rebuilds them.

## Sources

- Branstetter MG, Danforth BN, Pitts JP, Faircloth BC, Ward PS, Buffington ML, Gates MW, Kula RR, Brady SG (2017). Phylogenomic insights into the evolution of stinging wasps and the origins of ants and bees. *Curr Biol* 27:1019–1025. [doi:10.1016/j.cub.2017.03.027](https://doi.org/10.1016/j.cub.2017.03.027)
- Capella-Gutiérrez S, Silla-Martínez JM, Gabaldón T (2009). trimAl: a tool for automated alignment trimming in large-scale phylogenetic analyses. *Bioinformatics* 25:1972–1973. [doi:10.1093/bioinformatics/btp348](https://doi.org/10.1093/bioinformatics/btp348)
- Guindon S, Dufayard JF, Lefort V, Anisimova M, Hordijk W, Gascuel O (2010). New algorithms and methods to estimate maximum-likelihood phylogenies: assessing the performance of PhyML 3.0. *Syst Biol* 59:307–321. [doi:10.1093/sysbio/syq010](https://doi.org/10.1093/sysbio/syq010)
- Katoh K, Standley DM (2013). MAFFT multiple sequence alignment software version 7: improvements in performance and usability. *Mol Biol Evol* 30:772–780. [doi:10.1093/molbev/mst010](https://doi.org/10.1093/molbev/mst010)
- Minh BQ, Schmidt HA, Chernomor O, Schrempf D, Woodhams MD, von Haeseler A, Lanfear R (2020a). IQ-TREE 2: new models and efficient methods for phylogenetic inference in the genomic era. *Mol Biol Evol* 37:1530–1534. [doi:10.1093/molbev/msaa015](https://doi.org/10.1093/molbev/msaa015)
- Minh BQ, Hahn MW, Lanfear R (2020b). New methods to calculate concordance factors for phylogenomic datasets. *Mol Biol Evol* 37:2727–2733. [doi:10.1093/molbev/msaa106](https://doi.org/10.1093/molbev/msaa106)
- Sayyari E, Mirarab S (2016). Fast coalescent-based computation of local branch support from quartet frequencies. *Mol Biol Evol* 33:1654–1668. [doi:10.1093/molbev/msw079](https://doi.org/10.1093/molbev/msw079)
- Vizueta J et al. (2025). Adaptive radiation and social evolution of the ants. [PubMed 40527318](https://pubmed.ncbi.nlm.nih.gov/40527318/). The GAGA reference tree, `data/sources/gaga/reference_tree.tre`.
- Zhang C, Rabiee M, Sayyari E, Mirarab S (2018). ASTRAL-III: polynomial time species tree reconstruction from partially resolved gene trees. *BMC Bioinformatics* 19(Suppl 6):153. [doi:10.1186/s12859-018-2129-y](https://doi.org/10.1186/s12859-018-2129-y)
