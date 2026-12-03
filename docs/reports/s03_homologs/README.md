# Homologue search and family delimitation (report steps 3–4): the Ag5 and PLA1 gene sets

Pipeline step `s03_homologs` · In the report: Figs. 2, 4, A1–A2; Tables 2, S3, S4, S5, S12 · [Guide and glossary](../../README.md#glossary)

Produced by run `s03_homologs/20261120T150035Z` (commit `77de960`, clean working tree, status success). Its provenance record is [logs/s03_homologs/20261120T150035Z/provenance.json](../../../logs/s03_homologs/20261120T150035Z/provenance.json). All 34 [checks](checks/run_checks.tsv) pass (`scripts/s03_homologs/checks.py`).

Four earlier runs led to it, each with a committed provenance record:

- `20261119T173357Z` built the Ag5 IQ-TREE tree that is still used, and was stopped during the PLA1 tree.
- `20261120T100125Z` was stopped.
- `20261120T103611Z` stopped at the family rule: its FastTree Ag5 tree failed the validation.
- `20261120T144042Z` ran with the per-family trees and the flat 0.8 domain rule.

The [exploratory tree report](checks/exploratory_tree_method.md) and the [domain coverage report](checks/domain_coverage.md) give the reasons. Method and decisions: [rules for the homologue search](../../decision-record.md#homologue-search-and-family-delimitation-rules-report-steps-34-pipeline-s03) and the [s03 README](../../../scripts/s03_homologs/README.md).

## Summary

- **Gene sets.** 128 Ag5 members (121 in 44 of 56 ants, 7 in outgroups) and 108 PLA1 members (101 in 54 of 56 ants, 7 in outgroups), one protein per gene, from the 60 sample datasets.
- **Family membership** was decided by position in a tree of all candidates, relative to two venom references and two non-venom relatives. The defining split has UFBoot 97 for Ag5 (IQ-TREE) and SH-like support 1.0 for PLA1 (FastTree). No member is uncertain.
- **Annotation noise.** In the ten ants whose GAGA and RefSeq annotations share one assembly, 15 of 41 loci (37%) differ between the two; 18 of the 26 ant × family counts agree.
- **Absences from the annotations.**
  - Ag5: all 11 Formicinae and *Leptogenys diminuta*; outgroups *Polistes canadensis* and *Apis mellifera*.
  - PLA1: *Paraponera clavata* and *Harpegnathos saltator*; outgroups *Apis mellifera* and *Nasonia vitripennis*.
  - Every one of these datasets is at least 95.4% BUSCO-complete. Each absence stays an annotation absence until the genome search of the genome check ([outcome](../s09_loss_verification/README.md#absences-table-s13-in-the-report)).
- **Names do not track homology.** Of the RefSeq proteins named for a family, 66% (Ag5) and 60% (PLA1) fall outside it.
- **The genome check** receives 51 items to check in the genomes ([outcome](../s09_loss_verification/README.md#comparison-ants-and-the-homologue-searchs-queue)).
- All 34 checks on the run pass.

## Methods

Every keep or drop follows a rule written before the run, and is logged with that rule ([PDR](../../decision-record.md#homologue-search-and-family-delimitation-rules-report-steps-34-pipeline-s03)). No case was decided by hand.

1. **Search.** BLASTp 2.17.0 (Camacho et al. 2009) of Sol i 3 (P35778) for Ag5 and Sol i 1 (Q68KK0) for PLA1. It ran against all 73 proteomes of the download: the 60 sample datasets and the RefSeq annotations of the 13 comparison ants. Settings: E ≤ 1e-5, every protein of every gene model, no low-complexity filter, one thread.
2. **Domains.** HMMER 3.4 `hmmscan --cut_ga` (Eddy 2011) against Pfam 39.0 (Mistry et al. 2021).
   - A candidate needs the family's domain: CAP PF00188 for Ag5, Lipase PF00151 for PLA1.
   - A domain is complete when it covers at least 0.8 times the lowest coverage among the family's in-anchors, scanned the same way. This gives 0.8 for Ag5 and 0.424 for PLA1, because Sol i 1 covers only 53% of the Lipase model ([check](checks/domain_coverage.md)).
   - Hits outside the family's clan and away from its domain count as extra domains. Two non-overlapping family-domain copies mark a repeated domain.
3. **Secretion.** SignalP 6.0h (Teufel et al. 2022), eukarya, fast mode. A protein without a signal peptide was excluded, unless its gene model is truncated at the N-terminus. Such proteins were kept and flagged.
4. **One protein per gene.** The gene is the GAGA `Parent` or the RefSeq GeneID. The protein kept has a complete domain, then no extra domain, then the best BLAST score, then the greatest length, then the earliest place in the file. The extra-domain criterion decided 13 PLA1 isoforms of nine genes, none of them in the family, and no Ag5 isoform.
5. **Family.** The kept proteins and four anchors were aligned with MAFFT 7.525 `--auto` (Katoh & Standley 2013). The family is the smallest group of the tree holding both in-anchors and neither out-anchor.
   - Ag5: in-anchors Sol i 3 and Ves v 5; out-anchors human GLIPR1 and GAPR-1.
   - PLA1: in-anchors Sol i 1 and Ves v 1; out-anchors human pancreatic lipase and lipoprotein lipase.
   - **Ag5 tree:** IQ-TREE 2 (Minh et al. 2020) with ModelFinder (Kalyaanamoorthy et al. 2017), limited to LG, WAG and JTT with gamma rates, and 1000 ultrafast bootstraps (Hoang et al. 2018). The defining split needs UFBoot ≥ 95.
   - **PLA1 tree:** FastTree 2 (Price et al. 2010), LG + gamma, after trimAl `-gt 0.1` (Capella-Gutiérrez et al. 2009). The defining split needs SH-like support ≥ 0.95.
   - The reason for using two methods, and the checks on the PLA1 tree, are in the [exploratory tree report](checks/exploratory_tree_method.md) and the [family boundary report](checks/family_boundary.md).
6. **Single-domain rule.** A family member with an extra domain is left out of the analysed set but counted and queued for the genome check.

Only the 60 sample datasets enter the gene sets. The RefSeq annotations of the 13 comparison ants are used only to measure how much the annotation method changes the counts.

### Why a tree decides family membership

The search cannot separate a family from its relatives on its own.

- BLAST with a venom Ag5 or PLA1 also finds its relatives that share the domain. For Ag5 that is the CAP superfamily, to which non-venom proteins such as human GLIPR1 and GAPR-1 also belong. For PLA1 it is the lipase family, to which pancreatic and lipoprotein lipases also belong.
- The domain and secretion filters keep all of these. After them, 338 Ag5 candidates and 1,031 PLA1 candidates remain in the 73 proteomes. Of these, 187 (55%) and 893 (87%) fall outside the family.
- The names do not settle it either: 60–66% of the RefSeq proteins named for a family fall outside it ([names against homology](#names-against-homology)).

The exploratory tree settles it by ancestry. It holds every candidate from all 73 proteomes in one tree, with four reference proteins of known identity:

- two venom references (the in-anchors);
- two non-venom relatives (the out-anchors).

The family is the smallest clade that holds both venom references and neither non-venom relative. Each candidate is then in or out by where it sits, and one rule decides all of them at once. The support of the edge that defines the family measures how sure that boundary is.

The tree has no other use. It is not the gene tree analysed later. The alignment and gene trees align the family members of the 60 sample datasets again, alone and with MAFFT L-INS-i, and build the gene trees from that alignment ([PDR](../../decision-record.md)).

## Results

### GAGA against RefSeq in the 13 comparison ants

Family members per annotation ([annotation_comparison.tsv](tables/annotation_comparison.tsv)). Ten ants share the genome assembly between the two sources; *Linepithema humile*, *Solenopsis invicta* and *Pogonomyrmex barbatus* do not.

| Family | GAGA members | RefSeq members | Ants with equal counts: same assembly | Ants with equal counts: different assembly |
| --- | --- | --- | --- | --- |
| Ag5 | 22 | 23 | 7 of 10 | 3 of 3 |
| PLA1 | 22 | 30 | 7 of 10 | 1 of 3 |

Of the 26 ant × family counts, 18 agree.

- **Same assembly.** 6 of 20 counts differ. RefSeq has more in 4 of them: *Formica exsecta* PLA1 (+1), *Wasmannia auropunctata* Ag5 (+3) and PLA1 (+2), and *Acromyrmex echinatior* PLA1 (+1). GAGA has more in 2: *Harpegnathos saltator* Ag5 and *Ooceraea biroi* Ag5 (+1 each).
- **Different assembly.** *S. invicta* (3 against 5) and *P. barbatus* (1 against 3) differ for PLA1.

In the ten shared-assembly ants, the members were also paired by genomic locus ([locus_comparison.tsv](tables/locus_comparison.tsv)):

| Family | Loci | Match | RefSeq only | GAGA only | Merged in GAGA | Split in GAGA |
| --- | --- | --- | --- | --- | --- | --- |
| Ag5 | 19 | 10 | 4 | 3 | 1 | 1 |
| PLA1 | 22 | 16 | 5 | 1 | 0 | 0 |
| Both | 41 | 26 (63%) | 9 | 4 | 1 | 1 |

So **37% of loci (15 of 41) differ between the two annotations of the same genome.** Most of these are a copy that only one annotation has: 9 in RefSeq only and 4 in GAGA only. Equal counts can hide this: an ant can have the same count in both annotations with different loci. As decided, GAGA remains the annotation analysed for all 13 ants ([PDR](../../decision-record.md#data-and-annotation)). The RefSeq-only loci (9) and the RefSeq surplus in the different-assembly ants (8 PLA1 members) are queued for the genome search of the genome check.

The *S. invicta* checks confirm the isoform rule. In both annotations, the venom references' own genes were kept with full-length models: Sol i 3 as `Sinv_g12585_i2` and NP_001291520.1 (234 aa), and Sol i 1 as `Sinv_g04017_i3` and NP_001291510.1 (346 aa). GAGA's representative-protein file would have given a 198-aa Ag5 and a 577-aa PLA1 model ([checks](checks/run_checks.tsv)).

### Gene sets

The 60 sample datasets are 56 ants and 4 outgroups ([copy_number.tsv](tables/copy_number.tsv)).

| Family | Members | Ants with members | Median per dataset | Most | Fragments | Uncertain | Repeated domain | Extra-domain members |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Ag5 | 128 (121 ant, 7 outgroup) | 44 of 56 | 2 | 13 (*Leptanilla* sp.) | 4 | 0 | 3 | 0 |
| PLA1 | 108 (101 ant, 7 outgroup) | 54 of 56 | 1 | 6 (*Vollenhovia emeryi*) | 0 | 0 | 6 | 0 |

- **Membership is not in doubt.** No member joins its family only through weakly supported branches. Ag5's defining split has UFBoot 97; PLA1's has SH-like support 1.0.
- **Ag5 is absent from all 11 Formicinae** in their annotations (GAGA and RefSeq alike), and from *Leptogenys diminuta*.
  - Among the outgroups, Ag5 is absent from *Polistes canadensis* and *Apis mellifera*.
  - The formicine BLAST hits do not fail on score: the best reach bitscore 139, and included ant members go down to 87. They fail because they fall outside the anchored clade, lack a signal peptide or lack the CAP domain.
- **PLA1 is absent from *Paraponera clavata* and *Harpegnathos saltator*** (both annotations for *H. saltator*). Among the outgroups, it is absent from *Apis mellifera* and *Nasonia vitripennis*.
- **None of these datasets is below the BUSCO threshold:** all are at 95.4–99.4% complete. Every absence goes to the genome check as an annotation absence to be checked in the genome, not as a loss.
- **Annotation status within the family:**
  - Fragments, with a domain below the completeness bar, occur only in Ag5: 4 members in the sample.
  - Repeated-domain members, possible merges of neighbouring copies, number 3 for Ag5 and 6 for PLA1.
  - No family member carries an extra domain.

### Names against homology

RefSeq product names, crossed with family membership ([names_vs_homology.tsv](tables/names_vs_homology.tsv)). GAGA proteins carry no names.

| Family | RefSeq hits | Name says the family (pattern) | Named and in the family | Named but not in the family | In the family without such a name |
| --- | --- | --- | --- | --- | --- |
| Ag5 | 383 | "venom allergen" or "antigen 5" | 34 | 66 (36 outside the clade, 20 not secreted, 10 other isoforms) | 2 ("uncharacterized") |
| PLA1 | 645 | "phospholipase A1" | 46 | 69 (35 outside the clade, 15 not secreted, 19 other isoforms) | 1 ("uncharacterized") |

**Names do not track homology.** Of the RefSeq proteins named for the family, 66% (Ag5) and 60% (PLA1) fall outside it by the step's rules. Most sit elsewhere in the tree; the rest are not secreted or are other isoforms of a kept gene. A few family members are only "uncharacterized". The [family boundary report](checks/family_boundary.md) shows that the named PLA1s left out are not near the family boundary.

### Queue for the genome check

51 items ([step9_queue.tsv](tables/step9_queue.tsv); their verdicts are in the [genome-check report](../s09_loss_verification/README.md#comparison-ants-and-the-homologue-searchs-queue)):

| Family | Absent | RefSeq-only locus | RefSeq surplus (different assembly) | Repeated domain | Total |
| --- | --- | --- | --- | --- | --- |
| Ag5 | 18 | 4 | 0 | 4 | 26 |
| PLA1 | 5 | 5 | 8 | 7 | 25 |

"Absent" counts a dataset without members, including the RefSeq annotations of the comparison ants (for example the three formicines among the 13). The repeated-domain items include those in the comparison annotations.

### Appendix Figs. A1–A2 (pipeline Fig. S1)

![Fig. A1. Ag5 exploratory tree](figures/fig_s1/fig_s1a_ag5.png)

![Fig. A2. PLA1 exploratory tree](figures/fig_s1/fig_s1b_pla1.png)

**Figs. A1–A2. The exploratory trees that define the Ag5 and PLA1 families.**

- **(A) Ag5:** IQ-TREE (LG/WAG/JTT + G by ModelFinder, 1000 ultrafast bootstraps) on 338 candidates and 4 anchors.
- **(B) PLA1:** FastTree (LG + gamma) on 1,031 candidates and 4 anchors, after removing alignment columns with residues in fewer than 10% of sequences.

How to read each panel:

- The tree is drawn as a fan without tip labels and rooted on the edge that defines the family. The family is therefore one wedge, shaded blue, with blue branches. Grey branches are candidates outside the family.
- Labelled symbols mark the reference proteins: blue circles for the venom references (in-anchors) and orange triangles for the non-venom relatives (out-anchors).
- The black diamond is the family's root, and its label gives the support of the defining split.
- Branch lengths are in substitutions per site (scale bar).
- The ring round the tips gives the species of each protein, coloured by ant subfamily, with outgroups in black. The six subfamilies with one or two datasets share one colour. Paler segments are the RefSeq comparison annotations of 13 ants that are already in the sample, so the same gene can appear twice.

Reading the two together: each tip is one protein from one species, so a species appears once per gene it has, and a gene lineage appears once per species that has it.

- A clade whose ring holds many subfamilies is one gene lineage shared across the ants: these are paralog groups, separated by old duplications.
- Within a lineage, a run of the same colour is several copies from related species or from one species.
- A colour missing from a lineage's ring is a group without that gene in its annotation.
- In panel A, the Ag5 wedge holds no Formicinae (no magenta), the absence reported above.
- In panel B, the PLA1 wedge holds every ring colour. Of the 12 ant subfamilies, only Paraponerinae is missing, which is the *Paraponera* absence reported above. Myrmicinae, with 20 of the 56 ants, give 74 of its 138 proteins (comparison copies included).

The trees, and the member counts in the legends (151 and 138), include the RefSeq annotations of the 13 comparison ants. The gene sets above count only the 60 sample datasets (128 and 108).

The figure was drawn with ape 5.8-1 (Paradis & Schliep 2019) by `scripts/s03_homologs/figure.sh` ([PDF](figures/fig_s1/fig_s1_exploratory_trees.pdf), one panel per page).

## Interpretation

- These gene sets are homologs by sequence, domain, secretion signal and tree position. **A retained gene is not evidence that its protein is in venom or active there.** An absence here is an absence from an annotation, not a gene loss, until the genome check has searched the genome. *Outcome ([the genome check](../s09_loss_verification/README.md)):* of the 18 absences in the sample, 11 are deletions, one is a pseudogene and six are unresolved.
- **The annotation method changes the counts.** In the same genome, GAGA and RefSeq disagree on about a third of loci. Copy-number differences between species of this size must therefore be read against annotation error, which is why the comparison is reported first.
- **The Formicinae pattern needs the genome check before any reading.** No formicine annotation has an Ag5 member, in eleven species from both sources. The pattern is consistent across sources and well-assembled genomes, but it is only an annotation pattern until then. *Outcome ([the genome check](../s09_loss_verification/README.md)):* nine of the 11 formicine genomes hold no locus that could be Ag5, and two (*Nylanderia fulva* and *Camponotus vicinus*) hold an undetermined one.
- **Ag5 copy number varies more than PLA1** (0–13 against 0–6). The 13 Ag5 copies of *Leptanilla* sp., from a fragmented genome, are a case for checking merged or split models in the genome check before reading them as duplications. *Outcome ([the genome check](../s09_loss_verification/README.md)):* each of the 13 has its own locus in the genome, ten intact and three with one in-frame stop, and five lie in two tandem clusters. Unmerged haplotypes and split gene models were not tested: a locus counts as intact against its own copy, however short.

## Files

- [gene_sets/](gene_sets/): the step's deliverable, one folder per family ([ag5/](gene_sets/ag5/), [pla1/](gene_sets/pla1/)):
  - `<family>.faa`: the curated gene set, one protein per gene, for the 60 sample datasets;
  - `candidates.tsv`: the decision log, one row per BLAST hit with its status and the rule that set it;
  - `family.tsv`: membership summary and support;
  - `exploratory.treefile`: the tree that defined the family.
- [tables/](tables/): the result tables cited above.
  - [copy_number.tsv](tables/copy_number.tsv): members per dataset and family.
  - [annotation_comparison.tsv](tables/annotation_comparison.tsv) and [locus_comparison.tsv](tables/locus_comparison.tsv): GAGA against RefSeq in the 13 comparison ants.
  - [names_vs_homology.tsv](tables/names_vs_homology.tsv): RefSeq product names against family status.
  - [step9_queue.tsv](tables/step9_queue.tsv): what the genome search must check.
- [figures/fig_s1/](figures/fig_s1/): supplementary Figs. A1–A2 (one PNG per panel, a PDF with both) and the tables it was drawn from.
- [checks/](checks/): the checks on the run and on the method, each with its data in a folder of the same name.
  - [run_checks.tsv](checks/run_checks.tsv): the 34 checks on this run (`checks.py`).
  - [exploratory_tree_method.md](checks/exploratory_tree_method.md): why Ag5 uses IQ-TREE and PLA1 FastTree, with runtimes and the tree variants.
  - [domain_coverage.md](checks/domain_coverage.md): why the complete-domain bar is calibrated on the anchors.
  - [family_boundary.md](checks/family_boundary.md): how far the non-venom relatives and the named proteins sit from each family.

## Sources

- Camacho C et al. (2009). BLAST+: architecture and applications. *BMC Bioinformatics* 10:421. [doi:10.1186/1471-2105-10-421](https://doi.org/10.1186/1471-2105-10-421)
- Capella-Gutiérrez S, Silla-Martínez JM, Gabaldón T (2009). trimAl: a tool for automated alignment trimming in large-scale phylogenetic analyses. *Bioinformatics* 25:1972–1973. [doi:10.1093/bioinformatics/btp348](https://doi.org/10.1093/bioinformatics/btp348)
- Eddy SR (2011). Accelerated profile HMM searches. *PLoS Comput Biol* 7:e1002195. [doi:10.1371/journal.pcbi.1002195](https://doi.org/10.1371/journal.pcbi.1002195)
- Hoang DT, Chernomor O, von Haeseler A, Minh BQ, Vinh LS (2018). UFBoot2: improving the ultrafast bootstrap approximation. *Mol Biol Evol* 35:518–522. [doi:10.1093/molbev/msx281](https://doi.org/10.1093/molbev/msx281)
- Kalyaanamoorthy S, Minh BQ, Wong TKF, von Haeseler A, Jermiin LS (2017). ModelFinder: fast model selection for accurate phylogenetic estimates. *Nat Methods* 14:587–589. [doi:10.1038/nmeth.4285](https://doi.org/10.1038/nmeth.4285)
- Katoh K, Standley DM (2013). MAFFT multiple sequence alignment software version 7: improvements in performance and usability. *Mol Biol Evol* 30:772–780. [doi:10.1093/molbev/mst010](https://doi.org/10.1093/molbev/mst010)
- Minh BQ et al. (2020). IQ-TREE 2: new models and efficient methods for phylogenetic inference in the genomic era. *Mol Biol Evol* 37:1530–1534. [doi:10.1093/molbev/msaa015](https://doi.org/10.1093/molbev/msaa015)
- Mistry J et al. (2021). Pfam: the protein families database in 2021. *Nucleic Acids Res* 49:D412–D419. [doi:10.1093/nar/gkaa913](https://doi.org/10.1093/nar/gkaa913)
- Paradis E, Schliep K (2019). ape 5.0: an environment for modern phylogenetics and evolutionary analyses in R. *Bioinformatics* 35:526–528. [doi:10.1093/bioinformatics/bty633](https://doi.org/10.1093/bioinformatics/bty633)
- Price MN, Dehal PS, Arkin AP (2010). FastTree 2 – approximately maximum-likelihood trees for large alignments. *PLoS ONE* 5:e9490. [doi:10.1371/journal.pone.0009490](https://doi.org/10.1371/journal.pone.0009490)
- Teufel F et al. (2022). SignalP 6.0 predicts all five types of signal peptides using protein language models. *Nat Biotechnol* 40:1023–1025. [doi:10.1038/s41587-021-01156-3](https://doi.org/10.1038/s41587-021-01156-3)
