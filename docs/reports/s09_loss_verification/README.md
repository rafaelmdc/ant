# Step 9: are the inferred losses real?

**Run.** Produced by run `s09_loss_verification/20261123T224633Z` (commit `b2061de`, clean working tree, status success). The genome searches took 90 minutes on the laptop; this run reused them. It replaces `20261123T210236Z`, whose sensitivity control did not follow its own rule ([below](#how-well-the-search-finds-known-copies)); every other table is identical in the two runs. The triggered rerun of the gene trees and Step 8 is `s09_loss_verification_rerun/20261123T231623Z` (commit `4df713a`, clean, success, 12 minutes).

**Method and decisions:** [PDR, Step 9 rules](../../../PDR.md#step-9-rules), set before any search result was read, and the [s09 README](../../../scripts/s09_loss_verification/README.md).

## Summary

- **The genomes contradict none of the 50 robust losses of Step 8, and support 44:** 29 of 31 in Ag5 and 15 of 19 in PLA1. Six are unresolved. No loss is refuted in any analysis.
- **The search is sensitive to known copies.** Queries of other species find 127 of 128 annotated Ag5 copies and all 108 of PLA1. This tests intact, annotated copies, not degraded or very divergent ones.
- **Formicinae.** None of the 11 formicine genomes holds an Ag5 copy that the search can identify, and the three robust losses on the branch leading to them are supported.
- **Three intact copies were missed by the annotations,** one Ag5 (*Leptanilla*) and two PLA1 (*Stictoponera*, *Vollenhovia*). Each is closest to another copy of its own species, so none refutes a loss.
- **They triggered the one planned rerun, and the number of events changed beyond what three copies explain.** Robust Ag5 losses go from 31 to 28, with 2 instead of 3 on the formicine branch (highest count 3 instead of 4); PLA1 duplications go from 24 to 30 and losses from 19 to 21. The genome check supports the losses that were listed. It does not make the list stable.
- **Post hoc:** 7 annotated copies, and 2 of 53 unannotated broken loci, owe their stop to a misplaced intron boundary. No robust verdict depends on it.

## Methods

**Genomes and search.** The genomes of the 60 sample datasets, and the RefSeq assemblies of three comparison ants that GAGA did not use (*Solenopsis invicta*, *Linepithema humile*, *Pogonomyrmex barbatus*), were searched with the 236 gene-set proteins: tblastn (BLAST+ 2.17.0, Camacho et al. 2009; E ≤ 10⁻⁵), then protein-to-genome alignment with miniprot 0.18 (Li 2023) in the regions hit. Overlapping models on one strand are one locus.

**Loci.** A locus belongs to the family when the best BLASTp hit of its protein is a gene-set member and not a sequence that Step 3 had rejected. Without an annotated gene, a family locus is *intact* (no frameshift or in-frame stop, at least 80% of the query), *broken* (a frameshift or in-frame stop) or *unresolved* (incomplete).

**Losses.** Each loss was tested by its lineage: the copies sister to the lost one in the gene tree it was inferred from. In every species below the branch, a locus bears on the loss only when its nearest copy is in that lineage. An intact locus *refutes* the loss; otherwise an incomplete or ambiguous one leaves it *unresolved*; otherwise it is *verified*, whether the species has a broken copy or none. "Supported" below means verified. The verified count of a branch is the lowest over the analyses behind the robust count.

**Control.** Every annotated copy had to be found in its own genome by queries of other species alone, in both searches. A family whose recovery falls below 90% would have its absences labelled low confidence.

**Other evidence.** The 15 loci on which GAGA and RefSeq disagree, and the 51 items queued by Step 3, were given a verdict from the loci at them. They change no count. Copies with at most five annotated genes between them on a scaffold are a tandem cluster.

**The rerun.** Decided before any result: if a sample genome holds an intact copy that no annotation has, all such copies are added to the gene sets, and the alignment, the codon alignment, the all-nucleotide tree and Step 8 are run once, with those steps' own settings. It stands beside the main result and replaces nothing. Its losses were not checked in the genomes.

## Results

### How well the search finds known copies

| Family | Annotated copies | Found by other species' queries | Rate |
| --- | --- | --- | --- |
| Ag5 | 128 | 127 | 99.2% |
| PLA1 | 108 | 108 | 100% |

Both pass the 90% bar ([sensitivity.tsv](tables/sensitivity.tsv)). The copy not counted is `Tnyl_g05068` (*Temnothorax nylanderi*): other species' queries hit it, but their models join it to an exon about 20 kb upstream and so leave the region those hits open. It may be a slight underestimate.

The first run removed a species' own queries from the gene models but not from the hits that open the regions, so it did not test what the rule says and gave 128 of 128. This was found on reading the result, and corrected. The rule did not change.

### The losses before and after the check

Fig. S3 of Step 8 shows the inferred losses as open circles; [Fig. S4](figures/fig_s4/fig_s4_losses.pdf) shows the same losses after the check, on the same trees.

| Robust losses | Inferred (before) | Supported | Unresolved | Refuted |
| --- | --- | --- | --- | --- |
| Ag5 | 31 | 29 | 2 | 0 |
| PLA1 | 19 | 15 | 4 | 0 |
| Both | 50 | 44 | 6 | 0 |

- **Unresolved** ([branch_verdicts.tsv](tables/branch_verdicts.tsv)): in Ag5, *Monomorium pharaonis* and the branch of *Acromyrmex* with *Atta*; in PLA1, one of two losses each on *Cyphomyrmex*, *Trachymyrmex zeteki*, *Atta*, and *Trachymyrmex cornetzi* to *Acromyrmex*. All six are in Myrmicinae, five of them in fungus-growing ants.
- **Per analysis** ([surviving.tsv](tables/surviving.tsv)): 36–57 Ag5 losses are verified of the 38–60 each analysis infers, with 2–4 unresolved; 22–27 of 26–31 in PLA1, with 4 unresolved. Two Ag5 branches, neither with a robust loss, get different verdicts in different analyses.
- **How the losses are supported.** Nearly all rest on finding no locus of the lineage. Few rest on a broken copy: none of the robust Ag5 losses, and one PLA1 loss (*Trachymyrmex zeteki*).
- **Formicinae.** All three robust Ag5 losses on their branch are verified, as is the highest count of four. The loci found in the 11 genomes lie on genes that Step 3 had placed outside the family or without the domain; *Nylanderia fulva* and *Camponotus vicinus* each also have one undetermined locus, on a gene Step 3 found not secreted. None is nearest to a lost lineage.

### Absences (Table 1)

Eighteen absences of a whole family ([absences.tsv](tables/absences.tsv)). All are in species with a complete proteome by the Step 2 bar.

| Class | Ag5 | PLA1 |
| --- | --- | --- |
| Deleted (no locus of the family) | 14 | 3 |
| Pseudogene | 0 | 1 |

The pseudogene is *Paraponera* PLA1, with four defects and about half the query. Of the 14 Ag5 absences, 11 are formicines; the others are *Leptogenys*, *Polistes* and *Apis*. The PLA1 deletions are *Harpegnathos*, *Apis* and *Nasonia*. *Harpegnathos* has five undetermined loci, all on genes that Step 3 left out of the family (outside the clade, or not secreted): under the rules they are not missed copies, but a family member among them cannot be excluded by the best hit alone.

### Missed copies

Three intact family loci in sample genomes have no annotated gene ([missed_copies.tsv](tables/missed_copies.tsv)): *Leptanilla* Ag5 (156 residues, the same length as the short model it is nearest to, within 1 kb of a scaffold end), *Stictoponera* PLA1 (full length) and *Vollenhovia* PLA1 (within 1 kb of a scaffold end). Another 160 unannotated family loci are incomplete and 53 broken; they were not added to the gene sets.

### The triggered rerun

| | Main | Rerun |
| --- | --- | --- |
| Ag5 copies | 128 | 129 |
| Ag5 roots | midpoint, ant clade | outgroup, midpoint |
| Ag5 robust duplications | 48 | 48 |
| Ag5 robust losses | 31 | 28 |
| Ag5 losses on the formicine branch, robust/highest | 3/4 | 2/3 |
| PLA1 copies | 107 | 109 |
| PLA1 roots | outgroup | outgroup |
| PLA1 robust duplications | 24 | 30 |
| PLA1 robust losses | 19 | 21 |

([comparison.tsv](tables/rerun/comparison.tsv), [branch_changes.tsv](tables/rerun/branch_changes.tsv))

- **Expected:** each new copy is sister to a copy of its own species in the new tree, and the robust duplications of *Leptanilla*, *Stictoponera* and *Vollenhovia* each rise by one.
- **Not explained by the new copies:** robust counts also change on three other Ag5 and four other PLA1 branches for duplications, and on seven Ag5 and four PLA1 branches for losses. The two deepest robust Ag5 duplications (all ants except *Leptanilla*; formicoids except Dorylinae), which a post hoc check of Step 8 had found not to be the same duplication in every analysis, are no longer robust. In the Ag5 tree the outgroup copies now form one side of a split.
- **The cause was not studied.** Realigning and rebuilding the trees is the only thing that changed besides the copies.

### Comparison ants and Step 3's queue

- **GAGA against RefSeq** ([comparison.tsv](tables/comparison.tsv)): of the 15 disagreements, the genome agrees with GAGA in 5 and with RefSeq in 3, and 7 are unresolved. GAGA is therefore wrong at 3 to 10 of the 41 loci compared in Step 3, and RefSeq at 5 to 12. Nine of the 15 are in *Wasmannia*.
- **Queue** ([queue.tsv](tables/queue.tsv)): of 23 absences, 21 are deletions, 1 a pseudogene and 1 unresolved (*Harpegnathos* RefSeq Ag5). Of the 9 RefSeq-only loci, 1 is right for GAGA, 1 for RefSeq and 7 are unresolved. Of the 8 extra RefSeq PLA1 copies, 4 are annotated in GAGA and 4 are not in GAGA's genome. Of 11 proteins with a repeated domain, 9 are one locus and 2 are two or more.

### Gene positions

Ag5 is strongly clustered and PLA1 less so: 82 of 128 Ag5 copies lie in 28 tandem clusters, and 33 of 108 PLA1 copies in 13 ([clusters.tsv](tables/clusters.tsv), [positions.tsv](tables/positions.tsv)). Few neighbours are each other's sister copies: 14 of 54 neighbouring pairs in Ag5 and 5 of 20 in PLA1. The assemblies differ in how well they can show this: scaffold N50 ranges from 18 kb to 30 Mb, and *Leptanilla*, with the most Ag5 copies (13, five of them in two clusters), has an N50 of 129 kb.

### Broken loci and splice boundaries (post hoc)

Added after the results were seen (user decision); no rule, class or verdict changed ([check](checks/splice_stops.md)). Two of 42 broken Ag5 loci and none of 11 broken PLA1 loci have every in-frame stop within two codons of an intron boundary, where the gene model can misplace it. Without the stop, a *Leptanilla* locus would be a fourth missed copy, and a *Myrmica rubra* fragment would leave one non-robust loss unresolved. More generally, 25 of the 269 loci on annotated copies (9%) are called broken, so one defect does not by itself prove a pseudogene.

## Interpretation

- **As far as the search can see, the listed losses are not copies that the annotations missed.** No intact copy was found in a lineage where Step 8 inferred a loss. Six losses could not be decided, and copies too divergent for the search would be missed.
- **How many losses there are still depends on the gene trees.** With three more copies, robust losses change in both families, mostly on branches other than those of the species with the new copies. Verified losses should be read as "no copy of this lineage in these species", not as a count of independent events.
- **Formicines lack Ag5, but the number of copies lost is uncertain.** The absence is seen in all 11 genomes. The number lost on their branch is two to four across both runs.
- **The deepest Ag5 duplications remain open.** They were not established by Step 8, and the rerun drops them from the robust list.
- **Tandem copies.** Most Ag5 copies lie in tandem clusters, which fits local duplication. That few neighbours are sister copies is not direct evidence for or against recent duplication.

### Limitations

- **The map no longer adds up.** Gene sets, trees and Step 8's counts are unchanged. Missed copies are not in the main trees, so ancestral copy numbers stay Step 8's.
- **Verified means not found.** A deletion and a sequence too divergent for the search look alike; the control bounds this only for copies like the annotated ones.
- **Best hit is not a tree.** A locus is placed by its best hit among the copies known, and the lineage test depends on the gene tree of each analysis.
- **One-defect pseudogenes** (34 of 42 broken Ag5 loci, 4 of 11 in PLA1) may be sequencing errors or alignment errors.
- **Fragmented assemblies.** Incomplete loci near scaffold ends are unresolved rather than absent, and limit the gene positions.
- **A recovered copy shares any coding sequence** with a model; the control does not ask that the whole gene be recovered.
- **Three comparison ants** differ in assembly as well as annotation, so their surplus copies mix the two.
- **The rerun** was one run from one starting tree per family, as planned, and its losses were not checked.
- ***Polistes*.** Fig. S3 counts the copies in the gene trees and leaves out one *Polistes* PLA1 copy; Fig. S4 counts the gene set, so it shows 5 against 4.

## Files

| File | Content |
| --- | --- |
| [tables/summary.tsv](tables/summary.tsv) | The numbers of this report (`make summary-s09`). |
| [tables/losses.tsv](tables/losses.tsv), [tables/branch_verdicts.tsv](tables/branch_verdicts.tsv), [tables/surviving.tsv](tables/surviving.tsv) | Verdicts per loss, branch and analysis. |
| [tables/absences.tsv](tables/absences.tsv) | Table 1: the absences and their class. |
| [tables/loci.tsv](tables/loci.tsv), [tables/missed_copies.tsv](tables/missed_copies.tsv) | Every locus; intact copies that no annotation has. |
| [tables/sensitivity.tsv](tables/sensitivity.tsv), [tables/sensitivity_rates.tsv](tables/sensitivity_rates.tsv) | The sensitivity control. |
| [tables/comparison.tsv](tables/comparison.tsv), [tables/queue.tsv](tables/queue.tsv) | GAGA against RefSeq; Step 3's queue. |
| [tables/positions.tsv](tables/positions.tsv), [tables/clusters.tsv](tables/clusters.tsv) | Gene positions and tandem clusters. |
| [tables/rerun/](tables/rerun/) | The rerun: copies added, comparison with the main result, branches that changed, robust counts, totals and roots. |
| [figures/fig_s4/](figures/fig_s4/) | Fig. S4, and the tables it was drawn from. |
| [checks/splice_stops.md](checks/splice_stops.md) | Post hoc: broken loci and splice boundaries. |
| [checks/run_checks.tsv](checks/run_checks.tsv), [checks/rerun_checks.tsv](checks/rerun_checks.tsv) | Checks on the run and on the rerun. |

## Sources

- Camacho C et al. (2009). BLAST+: architecture and applications. *BMC Bioinformatics* 10:421. [doi:10.1186/1471-2105-10-421](https://doi.org/10.1186/1471-2105-10-421)
- Li H (2023). Protein-to-genome alignment with miniprot. *Bioinformatics* 39:btad014. [doi:10.1093/bioinformatics/btad014](https://doi.org/10.1093/bioinformatics/btad014)
