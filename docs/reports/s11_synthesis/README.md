# Synthesis (report step 12): Ag5 against PLA1, and which conclusions hold

Pipeline step `s11_synthesis` · In the report: Tables 4, 5, S9, S10, S11a, S11b · [Guide and glossary](../../README.md#glossary)

**Run.** Produced by run `s11_synthesis/20261129T165456Z` (commit `53bb1f4`, clean working tree, status success), from the results of the species trees, reconciliation, the genome check, the trait coding and the ancestral-state reconstruction. Its provenance record is [logs/s11_synthesis/20261129T165456Z/provenance.json](../../../logs/s11_synthesis/20261129T165456Z/provenance.json). No new analysis was run.

**Earlier runs, not used.**
- `20261126T230732Z` (commit `7d30795`; [provenance record](../../../logs/s11_synthesis/20261126T230732Z/provenance.json)) used the ancestral-state reconstruction's old tier names (*called*, *favoured*, *unresolved*). Its tables are otherwise identical to this run's.
- `20261126T224248Z` (commit `32ba113`; [provenance record](../../../logs/s11_synthesis/20261126T224248Z/provenance.json)). A final review found that some of its conclusions said more than the genome check and the ancestral-state reconstruction support. With the user's approval, C4 was reworded and marked *depends*, and C7 was split in two. The baseline of ant branches is now computed, and a change takes the weaker tier of its two ends.

**Method:** the [s11 README](../../../scripts/s11_synthesis/README.md). The design was agreed with the user on 26 November 2026; the extension to hyaluronidase and DPP-IV is deferred ([PDR, gene-family scope](../../../PDR.md#gene-family-scope)).

## Summary

- **The two families differ.** The proposal asked whether Ag5 and PLA1 are lost in the same stingless lineages, which would point to a change of the whole venom system, or differ, which would make each gene's fate depend on its family (proposal, the synthesis). They differ:
  - In Formicinae, where the sting was lost and formic acid replaced a protein venom, Ag5 was lost on the stem. No formicine has an annotated Ag5 copy, and none was recognised in their genomes, though 2 of 11 hold an undetermined locus. Every formicine keeps 1–3 PLA1 copies.
- **Ag5 losses on the branches where the sting changed.**
  - The reconstruction places three sting changes on inner branches: the stems of Formicinae (lost), Dolichoderinae (reduced) and the attines (reduced). Each carries a verified Ag5 loss.
  - For comparison, 7 of the 54 inner ant branches carry one.
  - Neither sting change on a tip (*M. pharaonis*, *Dorylus*) has a verified Ag5 loss. PLA1 has one, on *Dorylus*.
  - This is a description, not a test. The formicine placement follows from the absence of Ag5 in every formicine, and two of the three inner reductions rest on genus- or subfamily-level codes.
- **Shared losses are few.** Five branches carry a verified loss in both families: three in the attines, and *Temnothorax americanus* and *Cardiocondyla obscurior*.
- **Tables 4 and 5 of the report (pipeline Table 2).** Five of the eight conclusions hold under every method choice the project ran. Three depend on a choice:
  - That most losses are supported by the genomes depends on the gene set, because the triggered rerun's added losses were not checked. It is also close for PLA1: 10 of 19.
  - The number of sting reductions depends on the evidence level: with species-level tips only it drops from about four to two. The single loss holds in every check, though with species-level tips only its median is two.
  - So does the link between the shared attine losses and sting reduction.

## Methods

Events are reconciliation's robust duplications (the lowest count over Notung and GeneRax, both species trees and every root) and the genome check's verified losses. Only verified losses are interpreted, by the proposal's decision rule.

A branch counts as a change of the sting or of venom chemistry when the state at its end in the ancestral-state reconstruction's main run differs from the state at its start. At a tip, the coded state is used, and only when it is a single state. Each change is given with its end node's tier (strongly supported, most likely, equivocal; named called, favoured and unresolved until 29 November 2026). The comparison is descriptive: the sample holds one loss and about four reductions of the sting, too few for a test (PDR, interpretation limits).

A conclusion *holds* when it is true under every analysis the project ran: both gene-tree roots, both reconciliation methods, both species trees, the genome check with its triggered rerun, and the ancestral-state reconstruction's checks. Otherwise it *depends* on the named choice. The rerun's added losses were not checked against the genomes, so no conclusion on verified losses can hold across both gene sets. A change counts at a tip only when the tip has one coded state; the two-state tips (*Linepithema*, *Tapinoma*, *Acromyrmex*) are left out. Each change takes the weaker tier of its two ends.

## Results

### The two families

From [totals.tsv](tables/totals.tsv):

| Family | Robust duplications | Robust losses | Verified | Refuted | Unresolved |
| --- | ---: | ---: | ---: | ---: | ---: |
| Ag5 | 48 | 31 | 25 | 0 | 6 |
| PLA1 | 24 | 19 | 10 | 0 | 9 |

Ag5 has twice as many robust duplications as PLA1, and a larger share of its robust losses is supported by the genomes. These are counts on one tree, not rates. With the four copies the annotations missed (The genome check's triggered rerun), robust losses rise to 38 for Ag5 and 21 for PLA1, and those added losses were not checked.

**Formicinae** ([formicine_copies.tsv](tables/formicine_copies.tsv)). All 11 formicines have no annotated Ag5 copy and 1–3 PLA1 copies. In the genomes no working Ag5 copy was recognised, but *Camponotus vicinus* and *Nylanderia fulva* each hold an undetermined locus, which leaves one of the three formicine losses unresolved (The genome check).

### Events where the sting or venom changed

From [trait_branches.tsv](tables/trait_branches.tsv); these are the branches of Figs. A15–A16 (pipeline Figs. S6) and S7 ([the ancestral-state reconstruction](../s10b_ancestral_states/README.md)) where the state changes.

| Character | Branch | Change | Tier | Ag5 duplications | Ag5 losses (robust/verified) | PLA1 duplications | PLA1 losses (robust/verified) |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: |
| Sting | Formicinae stem | functional → lost | strongly supported | 0 | 3/2 | 0 | 0/0 |
| Sting | Attine stem (*Cyphomyrmex* + *Acromyrmex*) | functional → reduced | strongly supported | 1 | 1/1 | 2 | 0/0 |
| Sting | Dolichoderinae stem | functional → reduced | strongly supported | 0 | 1/1 | 0 | 0/0 |
| Sting | *Monomorium pharaonis* | functional → reduced | strongly supported | 0 | 1/0 | 0 | 0/0 |
| Sting | *Dorylus orientalis* | functional → reduced | strongly supported | 0 | 0/0 | 0 | 1/1 |
| Chemistry | Formicinae stem | protein → formic acid | strongly supported | 0 | 3/2 | 0 | 0/0 |
| Chemistry | Dolichoderinae stem | protein → non-venom defence | equivocal | 0 | 1/1 | 0 | 0/0 |
| Chemistry | *Monomorium* + *Solenopsis* | protein → alkaloid | most likely | 0 | 0/0 | 0 | 0/0 |

The dolichoderine chemistry change ends in an equivocal node, so it is only the reconstruction's most likely state there. *Dorylus*'s reduction is coded at genus level and becomes `unknown` with species-level tips only (The ancestral-state reconstruction). *M. pharaonis* has one robust Ag5 loss that the genomes leave unresolved.

**Baseline** ([baseline.tsv](tables/baseline.tsv)). Of the 110 ant branches of the tree (54 inner, 56 tips), Ag5 has a verified loss on 20: 7 inner and 13 tips. PLA1 has one on 10: 2 inner and 8 tips.

### Losses in both families

From [shared_losses.tsv](tables/shared_losses.tsv): *Temnothorax americanus*, *Cardiocondyla obscurior*, *Cyphomyrmex costatus*, *Trachymyrmex zeteki*, and the ancestor of *Trachymyrmex cornetzi* and *Acromyrmex*. Each has one verified PLA1 loss and one or two verified Ag5 losses. Three are in the attines, whose sting is `reduced` in the main run. The genome check notes that two *unresolved* PLA1 losses in the attines might be refuted by intact gene models hidden behind a broken one (post hoc). Unresolved losses are not counted here.

### Table 4 (pipeline Table 2A): where methods could disagree

The proposal's method comparisons (§6), with what each step found ([table2_methods.tsv](tables/table2_methods.tsv)):

| Step | Comparison | Decision rule | Finding |
| --- | --- | --- | --- |
| 3 | Gene names vs. homology | Use homology + tree-defined clade | The gene sets (128 Ag5, 108 PLA1 copies) are defined by homology and by the clade around the venom references, not by annotation names. GAGA and RefSeq disagree on 15 of 41 loci in shared assemblies, and no formicine annotation has an Ag5 member. |
| 4 | Untrimmed vs. two trimming settings | Flag; don't interpret alone | Trimming is severe: gappyout keeps 120 Ag5 and 258 PLA1 columns, automated1 78 and 179. Ag5 trees rest on few columns, so its weak nodes are flagged and not interpreted alone. |
| 5 | ML vs. Bayesian vs. NJ | Only nodes recovered by all three are robust | 40 of 125 Ag5 splits and 53 of 105 PLA1 splits are robust. MrBayes did not converge in its 3-hour caps, but its runs agree on 84 of the 93 robust nodes; no conclusion rests on a posterior alone. |
| 5 | ML tree vs. constrained tree (AU) | p < 0.05 rejects the constraint | Of 11 subfamily hypotheses only Ag5 Dorylinae is rejected (p = 0.013). The Ag5 venom lineage is not rejected (p = 0.18) but has no robust node; the PLA1 venom hypothesis is rejected (p = 3 × 10⁻³⁸). |
| 5 | Outgroup vs. midpoint root | Carry both roots into reconciliation | Ag5 is carried with two roots (midpoint and ant-clade). After rearrangement both give the same duplications; the ant-clade root gives 11 fewer losses, and the formicine branch has 3 or 4 Ag5 losses depending on the root. |
| 6 | Amino acids vs. nucleotides (± 3rd positions) | Use saturation plot + species-tree fit | Third positions are saturated between subfamilies, not within them. By the rule both families use the all-nucleotide trees downstream: PLA1 clearly, Ag5 by less than one duplication. |
| 7 | Concatenation vs. ASTRAL vs. published | Inspect gCF/sCF; reconcile on both | The two species trees differ by 4 of 57 branches (RF 8), among the poneroids and at the base of Myrmicinae (gCF 12–27%); each differs from the GAGA tree by 2 branches. Everything downstream was run on both; events on the disputed branches are never robust. |
| 8 | Raw vs. rearranged gene tree | Report events after rearrangement | Rearranging weak branches removes most events from gene-tree error: Ag5 80 → 56 duplications and 175 → 50 losses (midpoint root, concatenated tree); PLA1 48 → 32 and 94 → 31. |
| 8 | Notung vs. GeneRax | Robust = inferred by both | Robust events, the lowest count over both methods, both species trees and every root: Ag5 48 duplications and 31 losses, PLA1 24 and 19. The method is the most frequent reason a count is not robust. |
| 9 | Annotation losses vs. genome-verified | Only verified losses are interpreted | The genomes support 25 of 31 Ag5 and 10 of 19 PLA1 robust losses; none is refuted, 15 are unresolved. Four intact copies missed by the annotations triggered one rerun, which raises the event counts but keeps the formicine branch at three robust Ag5 losses. |
| 10 | Parsimony vs. ML; ER vs. ARD | AIC + stochastic-map frequencies | ER is selected in every run; the ordered model fits almost as well for the sting (ΔAIC 0.08). Parsimony gives the strongly supported or most likely state at every sting node. The root and the species tree change nothing; species-level tips alone remove the dolichoderine and attine reductions. |
| 11 | Ag5 vs. PLA1 | Interpret biologically (both outcomes valid) | The patterns differ: Ag5 is lost on the formicine stem, where the sting was lost and formic acid arose, and has verified losses on the dolichoderine and attine stems; PLA1 is kept in every formicine. Verified losses in both families fall on 5 branches, 3 of them attine. |

### Table 5 (pipeline Table 2B): which conclusions hold

From [conclusions.tsv](tables/conclusions.tsv):

| | Question | Conclusion | Holds | Depends on | Evidence |
| --- | --- | --- | --- | --- | --- |
| C1 | Q1 | Ag5 is a multi-copy family that duplicated repeatedly | yes |  | 48 robust duplications: the lowest count over both methods, both species trees and every root |
| C2 | Q1 | Ag5 was lost on the formicine stem, and no formicine has an annotated Ag5 copy | yes |  | 3 robust losses on the formicine stem (4 at most, depending on the root), 2 supported by the genomes; no working copy was recognised in any formicine genome, but 2 of 11 hold an undetermined locus (Camponotus vicinus, Nylanderia fulva) |
| C3 | Q1 | PLA1 is kept in every formicine | yes |  | 1–3 PLA1 copies in each of the 11 formicines |
| C4 | Q2 | Most robust losses are supported by the genomes | depends | the gene set (the rerun's added losses were not checked); close for PLA1 | supported: Ag5 25 of 31, PLA1 10 of 19 (a majority by 1 loss); refuted: Ag5 0, PLA1 0; with the missed copies, robust losses go Ag5 31 → 38; PLA1 19 → 21 |
| C5 | Q3 | The sting was lost once and reduced about four times in the sample | depends | the evidence level of the trait codes, for the reductions | losses: every check agrees by the rule (the main median inside the check's interval); with species-level tips only the median is 2 (1–3) against 1 (1–2). Reductions: 2 (1–3) with species-level tips only, against 4 (3–5) |
| C6 | Q3 | Ag5's formicine loss, the sting loss and the switch to formic acid fall on the same branch | yes |  | The ancestral-state reconstruction changes the formicine stem to lost and to formic acid, and every check agrees on that node; C2 holds. The order of the three along the branch is not known |
| C7a | Q3 | Ag5 and PLA1 have verified losses on the same 5 branches | yes |  | Temnothorax americanus; Cardiocondyla obscurior; Cyphomyrmex costatus; Trachymyrmex zeteki; MRCA of Trachymyrmex cornetzi + Acromyrmex echinatior |
| C7b | Q3 | 3 of them are in the attines, whose sting is reduced | depends | the evidence level of the trait codes (the attine nodes are `reduced` only with genus-level tips) | Cyphomyrmex costatus; Trachymyrmex zeteki; MRCA of Trachymyrmex cornetzi + Acromyrmex echinatior |

## Interpretation

- **Q3: the Ag5 pattern is not shared by PLA1.** In the one stingless lineage of the sample, Ag5 is gone and PLA1 is kept. That the sting was lost only once holds in every check; with species-level tips only, the median is two losses. By the proposal's reading, the fate of each gene depends on its family rather than on the venom system as a whole. The proposal's example of why they might differ is that PLA1 also has digestive roles outside venom. We did not test this.
- **Ag5 losses on the branches where the sting changed.**
  - Ag5 has a verified loss on each of the three inner branches where the reconstruction changes the sting: Formicinae (lost), Dolichoderinae and the attines (reduced). By comparison, 7 of 54 inner ant branches carry one.
  - This is worth stating, but it is not evidence of a link. Three events cannot support a test.
  - The formicine loss sits on that stem because no formicine has a copy, so it is not independent of the formicine sting loss.
  - Two of the reductions rest on genus- or subfamily-level codes (The ancestral-state reconstruction).
- **Sting loss and formic acid cannot be separated here.** Both changes fall on the formicine stem, together with the Ag5 loss. Which of them, if either, matters for Ag5 needs lineages where they occur apart.
- **The core results are robust.** Ag5's duplications, its formicine loss, the retention of PLA1 in formicines and the coincidence on the formicine stem hold under every method choice.
  - The number of losses depends on the gene trees: the triggered rerun adds losses. That most losses are supported therefore depends on the gene set, and it is close for PLA1.
  - The number of sting reductions and the attine link depend on the evidence level of the trait codes.

### Limitations

- A gene that is present is not shown to be expressed in venom; silencing without deletion is invisible here (proposal, limitations).
- Few independent changes of the sting: the comparison stays descriptive.
- Two more venom families were planned and deferred (hyaluronidase and DPP-IV, #33); with four families, "family-specific" could be tested more broadly.

## Files

| File | Contents |
| --- | --- |
| [tables/totals.tsv](tables/totals.tsv) | Duplications and losses per family |
| [tables/baseline.tsv](tables/baseline.tsv) | Ant branches, inner and tips, with a verified loss of each family |
| [tables/trait_branches.tsv](tables/trait_branches.tsv) | Branches where the sting or chemistry changes, with the Ag5 and PLA1 events |
| [tables/shared_losses.tsv](tables/shared_losses.tsv) | Branches with a verified loss in both families |
| [tables/formicine_copies.tsv](tables/formicine_copies.tsv) | Ag5 and PLA1 copies in each formicine |
| [tables/table2_methods.tsv](tables/table2_methods.tsv) | Table 4: the method comparisons and their findings |
| [tables/conclusions.tsv](tables/conclusions.tsv) | Table 5: the conclusions, whether they hold, and their evidence |
