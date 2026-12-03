# Genome checks (report step 9): are the inferred losses real?

Pipeline step `s09_loss_verification` · In the report: Figs. 3, 9, A11–A14; Table S13 · [Guide and glossary](../../README.md#glossary)

**Run.** Produced by run `s09_loss_verification/20261124T002121Z` (commit `2608fae`, clean working tree, status success). The genome searches took 90 minutes on the laptop; this run reused them. The triggered rerun of the gene trees and reconciliation is `s09_loss_verification_rerun/20261124T003520Z` (commit `657228a`, clean, success, 10 minutes).

**Earlier runs, not used.**
- `20261123T210236Z`: the sensitivity control kept a species' own hits when it opened the search regions.
- `20261123T224633Z`: the control was corrected, and it reported 44 of 50 robust losses as supported. The final review, after these results were read, found that the code departed from what was set before the run. It ignored undetermined loci on annotated genes, and it let one model stand for two neighbouring genes. Both were corrected; no rule changed ([PDR](../../decision-record.md#genome-check-rules-report-step-9-pipeline-s09)).
- `s09_loss_verification_rerun/20261123T231623Z`: the rerun with three missed copies. The corrected search finds four, and the rerun was to hold all of them, so it was redone.

**Method and decisions:** [PDR, rules for genome check](../../decision-record.md#genome-check-rules-report-step-9-pipeline-s09), set before any search result was read, and the [s09 README](../../../scripts/s09_loss_verification/README.md).

## Summary

- **The genomes support 35 of the 50 robust losses of reconciliation:** 25 of 31 in Ag5 and 10 of 19 in PLA1. Fifteen are unresolved. By the rules none is refuted.
- **Three losses are doubtful on other evidence.** One *supported* Ag5 loss, in *Tetraponera*, is contradicted by the rerun: the missed copy found there is sister to the copies whose counterpart was counted as lost, although its best hit is another copy. Two of the *unresolved* PLA1 losses (*Trachymyrmex cornetzi* to *Acromyrmex*, and *Cyphomyrmex*) would be refuted by intact models hidden behind a broken one (post hoc).
- **The search finds known copies.** Queries of other species find 127 of 128 annotated Ag5 copies and all 108 of PLA1. Their classification is weaker: 8% of the loci on annotated copies are called broken.
- **Formicinae.** No formicine genome holds a locus that the rules identify as Ag5. Two of the three robust losses on their branch are supported and one is unresolved, because *Nylanderia fulva* and *Camponotus vicinus* each hold an undetermined locus.
- **Four intact copies were missed by the annotations:** Ag5 in *Leptanilla* and *Tetraponera*, PLA1 in *Stictoponera* and *Vollenhovia*. They triggered the one planned rerun.
- **The number of events depends on the gene trees.** With the four copies, robust Ag5 losses go from 31 to 38 and duplications from 48 to 54, and PLA1's from 19 to 21 and from 24 to 30. The formicine branch keeps three robust losses (highest four).

## Methods

**Genomes and search.** The genomes of the 60 sample datasets, and the RefSeq assemblies of three comparison ants that GAGA did not use (*Solenopsis invicta*, *Linepithema humile*, *Pogonomyrmex barbatus*), were searched with the 236 gene-set proteins: tblastn (BLAST+ 2.17.0, Camacho et al. 2009; E ≤ 10⁻⁵), then protein-to-genome alignment with miniprot 0.18 (Li 2023) in the regions hit. Overlapping models on one strand are one locus.

**Loci.** A model with two or more separate whole models inside it (each at least 80% of its query) is set aside, so that neighbouring genes are separate loci. A locus belongs to the family when the best BLASTp hit of its protein is a gene-set member and not a sequence that the homologue search had rejected. Without an annotated gene, a family locus is *intact* (no frameshift or in-frame stop, at least 80% of the query), *broken* (a frameshift or in-frame stop) or *unresolved* (incomplete without a defect, or incomplete within 1 kb of a scaffold end or of a run of 10 or more N; 21 loci of the sample have a defect and are unresolved for this reason).

**Losses.** Each loss was tested by its lineage: the copies sister to the lost one in the gene tree it was inferred from. In every species below the branch, a locus bears on the loss only when its nearest copy is in that lineage. An intact locus *refutes* the loss; otherwise an incomplete, tied or undetermined one, or one on an annotated gene outside the family, leaves it *unresolved* (broken ones count as pseudogenes); otherwise it is *verified*, whether the species has a broken copy or none. "Supported" below means verified. The verified count of a branch is the lowest over the analyses behind the robust count.

**Control.** Every annotated copy had to be found in its own genome by queries of other species alone, in both searches. A family whose recovery falls below 90% would have its absences labelled low confidence.

**Other evidence.** The 15 loci on which GAGA and RefSeq disagree, and the 51 items queued by the homologue search, were given a verdict from the loci at them. They change no count. Copies with at most five annotated genes between them on a scaffold are a tandem cluster.

**The rerun.** Decided before any result: if a sample genome holds an intact copy that no annotation has, all such copies are added to the gene sets, and the alignment, the codon alignment, the all-nucleotide tree and reconciliation are run once, with those steps' own settings. It stands beside the main result and replaces nothing. Its losses were not checked in the genomes.

## Results

### How well the search finds known copies

| Family | Annotated copies | Found by other species' queries | Rate |
| --- | --- | --- | --- |
| Ag5 | 128 | 127 | 99.2% |
| PLA1 | 108 | 108 | 100% |

Both pass the 90% bar ([sensitivity.tsv](tables/sensitivity.tsv)). The copy not counted is `Tnyl_g05068` (*Temnothorax nylanderi*): other species' queries hit it, but their models join it to an exon about 20 kb upstream and so leave the region those hits open. It may be a slight underestimate.

The control tests the search, not the classification. Of the 279 loci on annotated copies, 21 (8%) are called broken and 8 undetermined. It also asks only that a model share coding sequence with the copy, and only for copies that the annotation holds.

### The losses before and after the check

Figs. A7–A10 (pipeline Fig. S3) of reconciliation shows the inferred losses as open circles; [Figs. A11–A14 (pipeline Fig. S4)](figures/fig_s4/fig_s4_losses.pdf) shows the same losses after the check, on the same trees.

| Robust losses | Inferred (before) | Supported | Unresolved | Refuted by the rules |
| --- | --- | --- | --- | --- |
| Ag5 | 31 | 25 | 6 | 0 |
| PLA1 | 19 | 10 | 9 | 0 |
| Both | 50 | 35 | 15 | 0 |

- **Unresolved** ([branch_verdicts.tsv](tables/branch_verdicts.tsv)). Ag5, one loss each: Formicinae, Myrmicinae, Ectatomminae, *Monomorium*, *Pseudomyrmex spinicola*, and *Acromyrmex* with *Atta*. PLA1: both losses of *Atta*, one of two on *Cyphomyrmex*, *Trachymyrmex zeteki* and *T. cornetzi* to *Acromyrmex*, and the single losses of *Apis*, *Nasonia*, *Pogonomyrmex* and the formicoids except Dorylinae.
- **Per analysis** ([surviving.tsv](tables/surviving.tsv)): 31–50 Ag5 losses are verified of the 38–60 each analysis infers, with 7–10 unresolved; 17–22 of 26–31 in PLA1, with 9 unresolved. Seven Ag5 branches get different verdicts in different analyses, four of them with a robust loss.
- **How the losses are supported.** Nearly all rest on finding no locus of the lineage. Two robust ones rest on a broken copy: *Myrmecia pilosula* Ag5 and *Trachymyrmex zeteki* PLA1.
- **Formicinae.** Nine of the 11 genomes have only relatives that the homologue search had placed outside the family or without the domain. *Nylanderia fulva* and *Camponotus vicinus* each also have an undetermined locus, on a gene the homologue search found not secreted, whose tied nearest copies include one of a lost lineage.

### Losses that other evidence puts in doubt

- ***Tetraponera* Ag5** (supported by the rules, in all six analyses). The lost lineage is one *Pseudomyrmex spinicola* and one *P. gracilis* copy. The genome holds an intact copy that the annotation missed. Its best hit is a two-domain copy of *Tetraponera* itself, so by the rules it does not bear on the loss. In the rerun's tree it is sister to exactly those two *Pseudomyrmex* copies (SH-aLRT and UFBoot 100), and the loss is no longer inferred.
- ***Trachymyrmex cornetzi* to *Acromyrmex*, and *Cyphomyrmex*, PLA1** (one of two losses each, unresolved by the rules). Intact models of the lost lineage are hidden behind a broken best-scoring one ([post hoc check](checks/hidden_models.md)).

### Absences (Table S13 in the report)

Eighteen absences of a whole family ([absences.tsv](tables/absences.tsv)). All are in species with a complete proteome by the BUSCO check bar.

| Class | Ag5 | PLA1 |
| --- | --- | --- |
| Deleted (no locus that could be the family) | 11 | 0 |
| Pseudogene | 0 | 1 |
| Unresolved | 3 | 3 |

The 11 deletions are nine formicines, *Leptogenys* and *Polistes*. The pseudogene is *Paraponera* PLA1, with four defects and about half the query. The unresolved ones have undetermined loci, on genes that the homologue search left out of the family: one each in *Nylanderia*, *Camponotus vicinus* and *Apis* for Ag5, and in *Apis* and *Nasonia* for PLA1, and five in *Harpegnathos* PLA1.

An absence asks whether the whole family is gone, and a loss whether one lineage is, so the two can differ. *Harpegnathos* PLA1 and *Apis* Ag5 are unresolved here, but their losses are supported (Figs. A11–A14): the nearest copies of their undetermined loci are outside the lost lineage.

### Missed copies

Four intact family loci in sample genomes have no annotated gene ([missed_copies.tsv](tables/missed_copies.tsv)): *Leptanilla* Ag5 (155 residues, about the length of the short model it is nearest to, within 1 kb of a scaffold end), *Tetraponera* Ag5 (full length; it was hidden by a model over two genes until that was corrected), *Stictoponera* PLA1 (full length) and *Vollenhovia* PLA1 (within 1 kb of a scaffold end). Another 160 unannotated family loci are incomplete and 56 broken; they were not added to the gene sets.

**Merged models.** 2,679 models, in 45 of the 63 genomes, were set aside because several whole genes lie inside them ([merged_models.tsv](tables/merged_models.tsv)).

### The triggered rerun

| | Main | Rerun |
| --- | --- | --- |
| Ag5 copies | 128 | 130 |
| Ag5 roots | midpoint, ant clade | outgroup |
| Ag5 robust duplications | 48 | 54 |
| Ag5 robust losses | 31 | 38 |
| Ag5 losses on the formicine branch, robust/highest | 3/4 | 3/4 |
| PLA1 copies | 107 | 109 |
| PLA1 roots | outgroup | outgroup |
| PLA1 robust duplications | 24 | 30 |
| PLA1 robust losses | 19 | 21 |

([comparison.tsv](tables/rerun/comparison.tsv), [branch_changes.tsv](tables/rerun/branch_changes.tsv))

- **Expected:** the *Leptanilla*, *Stictoponera* and *Vollenhovia* copies are each sister to a copy of their own species, and the robust duplications of those species each rise by one. The *Tetraponera* copy removes that species' loss (above).
- **Not explained by the new copies:** robust counts also change on eight other Ag5 and four other PLA1 branches for duplications, and on twelve other Ag5 and four PLA1 branches for losses.
- **The set of Ag5 roots changes too.** The outgroup and midpoint roots now agree, so one root is used instead of two. The robust count is the lowest over the analyses, so fewer roots can raise it.
- **The cause was not studied.** The alignments and trees were rebuilt with the new copies, and nothing else was changed.
- The replaced rerun, with three copies, gave 28 robust Ag5 losses and 2 on the formicine branch (highest 3); it is another sign that the counts are not stable.

### Comparison ants and the homologue search's queue

- **GAGA against RefSeq** ([comparison.tsv](tables/comparison.tsv)): of the 15 disagreements, the genome agrees with GAGA in 6 and with RefSeq in 1, and 8 are unresolved. GAGA is therefore wrong at 1 to 9 of the 41 loci compared in the homologue search, and RefSeq at 6 to 14. Nine of the 15 are in *Wasmannia*.
- **Queue** ([queue.tsv](tables/queue.tsv)): of 23 absences, 13 are deletions, 1 a pseudogene and 9 unresolved. Of the 9 RefSeq-only loci, 1 is right for GAGA and 8 are unresolved. Of the 8 extra RefSeq PLA1 copies, 4 are annotated in GAGA and 4 are not in GAGA's genome. Of 11 proteins with a repeated domain, 5 are one locus and 6 are two or more.

### Gene positions

Ag5 is strongly clustered and PLA1 less so: 82 of 128 Ag5 copies lie in 28 tandem clusters, and 33 of 108 PLA1 copies in 13 ([clusters.tsv](tables/clusters.tsv), [positions.tsv](tables/positions.tsv)). Few neighbours are each other's sister copies: 14 of 54 neighbouring pairs in Ag5 and 5 of 20 in PLA1. The assemblies differ in how well they can show this: scaffold N50 ranges from 18 kb to 30 Mb, and *Leptanilla*, with the most Ag5 copies (13, five of them in two clusters), has an N50 of 129 kb.

### Post hoc checks

Added after the results were seen (user decisions); no rule, class or verdict changed.

- **Broken loci and splice boundaries** ([check](checks/splice_stops.md)). Three of 44 broken Ag5 loci and none of 12 broken PLA1 loci have every in-frame stop within two codons of an intron boundary, where the gene model can misplace it. Two, in *Leptanilla*, would otherwise be further missed copies; the third would leave one non-robust loss unresolved.
- **Hidden models** ([check](checks/hidden_models.md)). Thirteen unannotated loci that are broken or incomplete hide a model that reads the place as whole. Two unresolved robust PLA1 losses would be refuted if those models are right.

## Interpretation

- **About two thirds of the robust losses are supported.** Most of the rest cannot be decided, because the genomes hold loci that the rules cannot place. Three are doubtful on other evidence, one of them among the supported ones.
- **The rules are cautious in one direction only.** They call a loss unresolved when a locus is unclear, but a best hit to the wrong copy can hide a surviving lineage, as in *Tetraponera*. Supported means that no intact copy was recognised, not that none exists.
- **How many losses there are depends on the gene trees.** With four more copies, robust counts change in both families, mostly on branches other than those of the new copies.
- **Formicines have no annotated Ag5 gene, and no working copy was recognised in their genomes.** Nine genomes are classed as deletions and two as unresolved. The number of copies lost on their branch is three or four in the main result and in the rerun.
- **The deepest Ag5 duplications remain open.** They are still counted as robust in the rerun, but reconciliation's post hoc check had found that the analyses do not mean the same duplication, and that was not repeated.
- **Tandem copies.** Most Ag5 copies lie in tandem clusters, which fits local duplication. That few neighbours are sister copies is not direct evidence for or against recent duplication.

### Limitations

- **The map no longer adds up.** Gene sets, trees and reconciliation's counts are unchanged. Missed copies are not in the main trees, so ancestral copy numbers stay reconciliation's.
- **Verified means not found.** A deletion and a sequence too divergent for the search look alike; the control bounds this only for copies like the annotated ones.
- **Best hit is not a tree.** A locus is placed by its best hit among the copies known, and the lineage test depends on the gene tree of each analysis. The *Tetraponera* copy is a case where the two disagree.
- **Rejected isoforms.** A best hit on an isoform that the homologue search rejected leaves a locus undetermined even when another isoform of the same gene is in the family.
- **Hits without a gene model.** A genome region with a tblastn hit in which the gene-model program finds nothing gives no locus, and counts as nothing found. How many such regions there are was not tabulated.
- **Splitting merged models** would also split a real gene with two copies of the domain.
- **One-defect pseudogenes** (35 of 44 broken Ag5 loci, 5 of 12 in PLA1) may be sequencing errors or alignment errors.
- **Fragmented assemblies.** Incomplete loci near scaffold ends are unresolved rather than absent, and limit the gene positions.
- **A recovered copy shares any coding sequence** with a model; the control does not ask that the whole gene be recovered.
- **Incomplete proteomes.** The supported PLA1 loss of Proceratiinae rests on the two sample datasets below the BUSCO bar of the BUSCO check (*Proceratium* 83.0% and *Probolomyrmex* 80.7% complete). Both genomes were searched and hold no locus of the lost lineage.
- **Three comparison ants** differ in assembly as well as annotation, so their surplus copies mix the two.
- **The rerun** was one run from one starting tree per family, as planned, and its losses were not checked.
- ***Polistes*.** Figs. A7–A10 counts the copies in the gene trees and leaves out one *Polistes* PLA1 copy; Figs. A11–A14 counts the gene set, so it shows 5 against 4.

## Files

| File | Content |
| --- | --- |
| [tables/summary.tsv](tables/summary.tsv) | The numbers of this report (`make summary-s09`). |
| [tables/losses.tsv](tables/losses.tsv), [tables/branch_verdicts.tsv](tables/branch_verdicts.tsv), [tables/surviving.tsv](tables/surviving.tsv) | Verdicts per loss, branch and analysis. |
| [tables/absences.tsv](tables/absences.tsv) | Table S13: the absences and their class. |
| [tables/loci.tsv](tables/loci.tsv), [tables/missed_copies.tsv](tables/missed_copies.tsv) | Every locus; intact copies that no annotation has. |
| [tables/sensitivity.tsv](tables/sensitivity.tsv), [tables/sensitivity_rates.tsv](tables/sensitivity_rates.tsv) | The sensitivity control. |
| [tables/comparison.tsv](tables/comparison.tsv), [tables/queue.tsv](tables/queue.tsv) | GAGA against RefSeq; the homologue search's queue. |
| [tables/positions.tsv](tables/positions.tsv), [tables/clusters.tsv](tables/clusters.tsv) | Gene positions and tandem clusters. |
| [tables/rerun/](tables/rerun/) | The rerun: copies added, comparison with the main result, branches that changed, robust counts, totals and roots. |
| [figures/fig_s4/](figures/fig_s4/) | Figs. A11–A14, and the tables it was drawn from. |
| [tables/merged_models.tsv](tables/merged_models.tsv) | Models set aside because several whole genes lie inside them. |
| [checks/splice_stops.md](checks/splice_stops.md), [checks/hidden_models.md](checks/hidden_models.md) | Post hoc: broken loci and splice boundaries; intact models hidden behind a locus. |
| [checks/run_checks.tsv](checks/run_checks.tsv), [checks/rerun_checks.tsv](checks/rerun_checks.tsv) | Checks on the run and on the rerun. |

## Sources

- Camacho C et al. (2009). BLAST+: architecture and applications. *BMC Bioinformatics* 10:421. [doi:10.1186/1471-2105-10-421](https://doi.org/10.1186/1471-2105-10-421)
- Li H (2023). Protein-to-genome alignment with miniprot. *Bioinformatics* 39:btad014. [doi:10.1093/bioinformatics/btad014](https://doi.org/10.1093/bioinformatics/btad014)
