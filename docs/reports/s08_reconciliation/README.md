# Reconciliation (report step 8): duplications and losses of Ag5 and PLA1 on the species trees

Pipeline step `s08_reconciliation` · In the report: Figs. 8, A7–A10; Table S7 · [Guide and glossary](../../README.md#glossary)

**Run.** Produced by run `s08_reconciliation/20261123T193704Z` (commit `a164249`, clean working tree, status success), from the gene trees chosen by the protein-or-nucleotide test and the species trees. It took 7 minutes on the laptop. An earlier attempt (`20261123T192753Z`) stopped while reading GeneRax's tables, which leave out branches that no gene copy reaches. Only the reading was corrected; no rule changed.

**Method and decisions:** [PDR, rules for reconciliation](../../decision-record.md#reconciliation-rules-report-step-8-pipeline-s08), set before any run on the real families, and the [s08 README](../../../scripts/s08_reconciliation/README.md).

**The losses below are as inferred by this step, before the genomes were checked.** [The genome check](../s09_loss_verification/README.md) checked them: 35 of the 50 robust losses are supported and 15 unresolved; by the rules none is refuted, but three are doubtful on other evidence. The genome check's rerun with four more copies changes several robust counts.

## Summary

- **Robust events** are counts per branch that both methods reach, under both species trees and every root. Equal counts need not be the same event: in a post hoc comparison, 38 of Ag5's 48 and all 24 of PLA1's robust duplications have the same copies in every analysis. Ag5 has 48 robust duplications and 31 robust losses; PLA1 has 24 and 19.
- **Most robust duplications are on terminal branches:** 42 of the 48 in Ag5 and 19 of the 24 in PLA1. *Leptanilla* alone has 12 of Ag5's, and *Nasonia* 5.
- **Formicinae.** No formicine has an Ag5 copy. After rearrangement, and in GeneRax, three copies are lost on the branch leading to them, or four with the midpoint root. PLA1 keeps one copy there, and no loss is inferred.
- **Deep events.** All analyses count at least one Ag5 duplication in the ancestor of all ants except *Leptanilla*, one in the ancestor of the formicoids except Dorylinae, and one PLA1 loss on that second branch. A post hoc comparison shows that the two Ag5 duplications are not the same duplication in all analyses, so neither is established; whether the loss is the same was not compared.
- **Rearranging weak gene-tree branches** removes 28–33% of the duplications and 66–78% of the losses.
- **Ag5's root is unresolved.** The tree in which the ant copies form one clade is not rejected (AU p = 0.498) and is 0.6 log-likelihood units worse than the ML tree.
- **For the genome check:** 87 branches with a loss, which concern 117 pairs of species and family. Most rows are for species that still have copies (316 of 365).

## Methods

**Gene trees and species trees.** The all-nucleotide maximum-likelihood tree of each family (128 Ag5 and 107 PLA1 copies; the protein-or-nucleotide test) was reconciled with the concatenated and the ASTRAL species tree (the species-tree step).

**Roots.** Each gene tree was rooted on the copies of the outgroup species (*Vespula*, *Polistes*, *Nasonia*) when they formed one side of a split, and at the midpoint when that differed or the outgroup copies were split. For a split outgroup, the best tree in which all ant copies form one clade was inferred with IQ-TREE 2.4.0 (Minh et al. 2020) and compared with the ML tree by the approximately unbiased test (Shimodaira 2002). If it was not rejected at p < 0.05, it was rooted on the outgroup copies and used as well.

**Parsimony.** Notung 2.9.1.5 (Chen et al. 2000; Stolzer et al. 2012) reconciled each rooted tree as it was, and after rearranging the branches below UFBoot 95 or SH-aLRT 80 to the arrangement that costs least (duplication 1.5, loss 1). The root's own branch was never rearranged, so that the root did not depend on the events counted.

**Likelihood.** GeneRax 2.1.3 (Morel et al. 2020) corrected and reconciled each family under the UndatedDL model, with one GTR+G model for all sites. It chose its own root.

**Counting.** Duplications and losses were counted on each branch of the species tree. A branch is the same in both species trees when the same species descend from it. Its robust count is the lowest over Notung with rearrangement and GeneRax, under both species trees and every root. A branch found in only one species tree has a robust count of 0. Where the highest count is above the robust one, the difference is labelled by what it depends on: the method, the species tree or the root.

## Results

**Roots** ([roots](tables/roots_ag5.tsv), [AU test](tables/au_ag5.tsv)). The Ag5 outgroup copies are not one side of any split. The ML tree was therefore rooted at its midpoint, and the tree with an ant clade, which the AU test does not reject (p = 0.498; log-likelihood −25,290.1 against −25,289.5), was rooted on the outgroup copies. In PLA1 the outgroup copies form one side of a split and the outgroup and midpoint roots agree, so there is one root.

**(i) Raw against rearranged gene trees** ([totals](tables/totals.tsv)). Weak branches account for 28–33% of the duplications and 66–78% of the losses ([rearrangement.tsv](tables/rearrangement.tsv)).

| Family | Root | Species tree | Duplications, raw → rearranged | Losses, raw → rearranged |
| --- | --- | --- | --- | --- |
| Ag5 | midpoint | concatenated | 80 → 56 | 175 → 50 |
| Ag5 | midpoint | ASTRAL | 81 → 57 | 185 → 49 |
| Ag5 | ant clade | concatenated | 79 → 56 | 166 → 39 |
| Ag5 | ant clade | ASTRAL | 79 → 57 | 172 → 38 |
| PLA1 | outgroup | concatenated | 48 → 32 | 94 → 31 |
| PLA1 | outgroup | ASTRAL | 47 → 32 | 91 → 31 |

**(ii) Notung against GeneRax** ([event_summary.tsv](tables/event_summary.tsv))**.** GeneRax infers 60–61 duplications and 58–60 losses in Ag5, and 32 and 26 in PLA1. Duplications are close to Notung's (56–57 and 32). Losses are above Notung's in Ag5 (38–50) and below them in PLA1 (31). The method is the most frequent reason for a count that is not robust; for Ag5 losses, the species tree is as frequent.

| | Robust events | Branches with any event | Branches where all analyses agree | Sum of each branch's highest count |
| --- | --- | --- | --- | --- |
| Ag5 duplications | 48 | 37 | 16 | 71 |
| Ag5 losses | 31 | 54 | 18 | 79 |
| PLA1 duplications | 24 | 30 | 13 | 41 |
| PLA1 losses | 19 | 33 | 13 | 39 |

No single analysis infers as many events as the last column, which adds the highest counts of different analyses.

**(iii) Concatenated against ASTRAL.** Each species tree has four branches that the other lacks, all among the poneroids and at the base of Myrmicinae (the species-tree step); their events are never robust. Between the two trees, totals differ by at most one duplication, and by up to ten losses on the raw gene trees and two otherwise.

**(iv) Roots (Ag5, Notung only).** Both roots give the same number of duplications after rearrangement. The ant-clade root gives 11 fewer losses. The midpoint root puts four copies lost on the formicine branch, the ant-clade root three, as GeneRax does (eight on the trees before rearrangement, at either root). GeneRax, which chooses its own root, puts it between the outgroup copies and the ant copies in both Ag5 runs, like the ant-clade root. The ancestor of all ants has one copy with the ant-clade root and by GeneRax on the ASTRAL tree, and two with the midpoint root and by GeneRax on the concatenated tree.

**Where the robust events are** ([Figs. A7–A10 (pipeline Fig. S3)](figures/fig_s3/fig_s3_events.pdf); [robust.tsv](tables/robust.tsv)).
The counts below are the lowest over the analyses.
- **Ag5 duplications.** On terminal branches: *Leptanilla* 12, *Nasonia* 5, *Wasmannia* 4, *Myrmica*, *Tetramorium* and *Stictoponera* 3 each, and one or two in nine other species. On internal branches: Myrmeciinae 2, and one each in the fungus-growing ants (*Cyphomyrmex* to *Acromyrmex*), *Tapinoma* with *Liometopum*, the formicoids except Dorylinae, and all ants except *Leptanilla*.
- **Ag5 losses.** On internal branches: Formicinae 3, and one each on the branches to Myrmicinae, Dolichoderinae, Ectatomminae, Pseudomyrmecinae with Myrmeciinae, *Temnothorax*, the myrmicine clade from *Monomorium* to *Acromyrmex*, and three nested groups of fungus-growing ants. The other 19 are on terminal branches.
- **PLA1 duplications.** On terminal branches: *Vollenhovia* 4, *Polistes*, *Lasius*, *Pheidole* and *Tetramorium* 2 each, and one in seven other species. On internal branches: 2 in the fungus-growing ants, and one each in Myrmeciinae, Pseudomyrmecinae and *Cataglyphis*.
- **PLA1 losses.** On internal branches: 2 in five of the fungus-growing ants (*Trachymyrmex cornetzi* to *Acromyrmex*) and 2 in *Atta*; one in the formicoids except Dorylinae, and one in Proceratiinae. The other 13 are on terminal branches, among them *Paraponera*, *Harpegnathos*, *Apis* and *Nasonia*, which have no copy.

**Do the analyses duplicate the same copies? (post hoc)** ([check](checks/duplication_identity.md)). This comparison was added after the results were seen; it changes no count. All 24 robust PLA1 duplications, and 38 of 48 in Ag5, have the same copies below them in every analysis. Eight of the other ten in Ag5 are on terminal branches (*Leptanilla*, *Nasonia*, *Vollenhovia*, *Wasmannia*), where only the pairing of one species' copies differs. The last two are the deepest: the duplications counted in all ants except *Leptanilla*, and in the formicoids except Dorylinae, involve different copies in Notung and GeneRax, and the first also differs between roots and species trees. Losses were not compared.

**Losses sent to the genome check** ([losses_to_verify.tsv](tables/losses_to_verify.tsv)). The list has 365 rows, one per species below a branch with a loss; 151 of them rest on a robust loss ([queue_summary.tsv](tables/queue_summary.tsv)). In 49 the species has no copy of the family; in the other 316 it still has some, and the table does not say which copy was lost; the genome check found it from the gene trees. In 92, the homologue search had already queued the species for that family. A loss on an internal branch sends every species below it, so all 60 species are listed for Ag5 and 57 for PLA1.

## Interpretation

- **Where Ag5 was lost.** Since no formicine has an Ag5 copy, reconciliation places the whole loss on the single branch leading to them. That the analyses agree on the branch is therefore not extra evidence; they differ in how many copies were lost (three or four, or eight on the trees before rearrangement). Ten of the 11 are coded as having lost the sting (the draft trait coding); whether the two changes fall on the same branch depends on the reconstruction of the sting, which is not done. The same branch would not show that one caused the other. The absence itself was not verified in this step. *Outcome ([the genome check](../s09_loss_verification/README.md)):* nine of the 11 formicine genomes hold no locus that could be Ag5, and two hold an undetermined one; of the three robust losses on this branch, two are supported and one is unresolved.
- **The two families differ in Formicinae.** PLA1 is kept there as one copy, with no loss inferred after rearrangement or by GeneRax (on the raw trees: two duplications and two losses).
- **Most duplications are specific to one lineage.** They are on terminal branches, which are not dated and need not be recent: *Leptanilla* is sister to all the other sampled ants, so its branch is as old as their split. The 12 robust duplications of *Leptanilla* are on its own branch, so its 13 Ag5 copies arose within that lineage, if they are 13 genes. Tandem copies, unmerged haplotypes and split gene models cannot be told apart here. *Outcome ([the genome check](../s09_loss_verification/README.md)):* each of the 13 has its own locus in the genome, ten intact and three with one in-frame stop, and five lie in two tandem clusters. Unmerged haplotypes and split gene models were not tested: a locus counts as intact against its own copy, however short.
- **Ag5 in the ancestor of ants.** One or two copies, depending on the root, the method and the species tree.
- **Losses are the weaker evidence.** Most of those on the raw trees disappear once weak branches may move. Of the branches with a loss, all analyses agree on 18 of 54 in Ag5 and 13 of 33 in PLA1 (duplications: 16 of 37 and 13 of 30). They were candidates until checked. *Outcome ([the genome check](../s09_loss_verification/README.md)):* 35 of the 50 robust ones are supported and 15 are unresolved.

### Limitations

- **Unpartitioned likelihood model.** GeneRax used one GTR+G model for all sites, so the saturated third positions are not modelled separately, as they are in the starting trees.
- **GeneRax's own root.** It cannot be given a root, so the comparison of roots is Notung's alone.
- **Equal counts do not prove the same event.** Two methods can agree on the number of events on a branch and differ on which copies were duplicated or lost. The robust rule compares counts only. For Ag5's two deepest robust duplications they do differ ([check](checks/duplication_identity.md), post hoc).
- **Wrong but well-supported branches stay.** Rearrangement moves weak branches only, and the root's branch not at all. Ag5's signal comes from 120 codons.
- **Tied rearrangements.** Notung reported one optimum in every run. Its count may merge arrangements that differ only in which copies of one species are paired.
- **One starting tree.** GeneRax searched only from the nucleotide ML tree chosen by the protein-or-nucleotide test, and its uncertainty was not sampled.
- **No incomplete lineage sorting.** Neither method models it, so gene-tree discordance becomes duplications and losses.
- **A *Polistes* copy is missing.** The protein-or-nucleotide test left out one frameshift-corrected *Polistes* PLA1 model, so PLA1 has 107 copies here against 108 in the gene set, and the *Polistes* counts in the tables and Figs. A7–A10 do not include it.
- **Annotations.** A copy missing from an annotation counts as a loss. GAGA and RefSeq disagree on 15 of 41 loci in the shared assemblies (the homologue search), which bounds how far copy numbers can be read.

## Files

| File | Content |
| --- | --- |
| [tables/totals.tsv](tables/totals.tsv) | Duplications and losses per analysis. |
| [tables/event_summary.tsv](tables/event_summary.tsv), [tables/rearrangement.tsv](tables/rearrangement.tsv), [tables/queue_summary.tsv](tables/queue_summary.tsv) | The summary numbers of this report (`make summary-s08`). |
| [tables/robust.tsv](tables/robust.tsv) | Per branch, the robust and highest counts and what they depend on. |
| [tables/copy_numbers.tsv](tables/copy_numbers.tsv) | Copy number at the end of each branch, lowest and highest. |
| [tables/events.tsv](tables/events.tsv) | Every analysis, branch by branch. |
| [tables/branches.tsv](tables/branches.tsv) | The branches: label, trees and species below. |
| [tables/losses_to_verify.tsv](tables/losses_to_verify.tsv) | The losses for the genome check. |
| [tables/roots_ag5.tsv](tables/roots_ag5.tsv), [tables/roots_pla1.tsv](tables/roots_pla1.tsv), [tables/au_ag5.tsv](tables/au_ag5.tsv) | Roots and the AU test. |
| [trees/](trees/) | Rooted, rearranged and GeneRax gene trees, and the constrained Ag5 tree. |
| [figures/fig_s3/](figures/fig_s3/) | Figs. A7–A10, the robust events on the species trees before the genome check, and the tables it was drawn from. Redrawn on 23 November 2026 (the numbers are the same; highest counts are in robust.tsv). |
| [checks/generax_build.md](checks/generax_build.md) | The GeneRax build, its models and its root. |
| [checks/duplication_identity.md](checks/duplication_identity.md) | Post hoc: whether the analyses duplicate the same copies. |
| [checks/run_checks.tsv](checks/run_checks.tsv) | Checks on the run. |

## Sources

- Chen K, Durand D, Farach-Colton M (2000). NOTUNG: a program for dating gene duplications and optimizing gene family trees. *J Comput Biol* 7:429–447. [doi:10.1089/106652700750050871](https://doi.org/10.1089/106652700750050871)
- Minh BQ et al. (2020). IQ-TREE 2. *Mol Biol Evol* 37:1530–1534. [doi:10.1093/molbev/msaa015](https://doi.org/10.1093/molbev/msaa015)
- Morel B, Kozlov AM, Stamatakis A, Szöllősi GJ (2020). GeneRax. *Mol Biol Evol* 37:2763–2774. [doi:10.1093/molbev/msaa141](https://doi.org/10.1093/molbev/msaa141)
- Shimodaira H (2002). An approximately unbiased test of phylogenetic tree selection. *Syst Biol* 51:492–508. [doi:10.1080/10635150290069913](https://doi.org/10.1080/10635150290069913)
- Stolzer M et al. (2012). Inferring duplications, losses, transfers and incomplete lineage sorting with nonbinary species trees. *Bioinformatics* 28:i409–i415. [doi:10.1093/bioinformatics/bts386](https://doi.org/10.1093/bioinformatics/bts386)
