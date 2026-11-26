# Step 11: Ag5 against PLA1, and which conclusions hold (Table 2)

**Run.** Produced by run `s11_synthesis/20261126T224248Z` (commit `32ba113`, clean working tree, status success), from the results of Steps 7–10b. Its provenance record is [logs/s11_synthesis/20261126T224248Z/provenance.json](../../../logs/s11_synthesis/20261126T224248Z/provenance.json). No new analysis was run.

**Method:** the [s11 README](../../../scripts/s11_synthesis/README.md). The design was agreed with the user on 26 November 2026; the extension to hyaluronidase and DPP-IV is deferred ([PDR, gene-family scope](../../../PDR.md#gene-family-scope)).

## Summary

- **The two families differ.** The proposal asked whether Ag5 and PLA1 are lost in the same stingless lineages, which would point to a change of the whole venom system, or differ, which would make each gene's fate depend on its family (proposal, Step 11). They differ:
  - In Formicinae, where the sting was lost and formic acid replaced a protein venom, Ag5 was lost on the stem and no formicine keeps a copy. Every formicine keeps 1–3 PLA1 copies.
- **Ag5 losses fall where the sting changed.** Of the five branches where the sting changes in the reconstruction, three carry a verified Ag5 loss: the stems of Formicinae (lost), Dolichoderinae (reduced) and the attines (reduced). PLA1 has a verified loss on one, *Dorylus*. Ag5 has verified losses on 22 of the 119 branches of the tree in all, so this is a pattern to describe, not a test.
- **Shared losses are few.** Five branches carry a verified loss in both families: three in the attines, and *Temnothorax americanus* and *Cardiocondyla obscurior*.
- **Table 2.**
  - Five of the seven conclusions hold under every method choice the project ran.
  - The number of sting reductions depends on the evidence level: with species-level tips only it drops from about four to two.
  - So does the link between the shared attine losses and sting reduction.

## Methods

Events are Step 8's robust duplications (the lowest count over Notung and GeneRax, both species trees and every root) and Step 9's verified losses. Only verified losses are interpreted, by the proposal's decision rule.

A branch counts as a change of the sting or of venom chemistry when the state at its end in Step 10b's main run differs from the state at its start. At a tip, the coded state is used, and only when it is a single state. Each change is given with its end node's tier (called, favoured, unresolved). The comparison is descriptive: the sample holds one loss and about four reductions of the sting, too few for a test (PDR, interpretation limits).

A conclusion *holds* when it is true under every analysis the project ran: both gene-tree roots, both reconciliation methods, both species trees, the genome check, and Step 10b's checks. Otherwise it *depends* on the named choice.

## Results

### The two families

From [totals.tsv](tables/totals.tsv):

| Family | Robust duplications | Robust losses | Verified | Refuted | Unresolved |
| --- | ---: | ---: | ---: | ---: | ---: |
| Ag5 | 48 | 31 | 25 | 0 | 6 |
| PLA1 | 24 | 19 | 10 | 0 | 9 |

Ag5 duplicated twice as often as PLA1, and more of its losses are verified.

**Formicinae** ([formicine_copies.tsv](tables/formicine_copies.tsv)). All 11 formicines have no Ag5 copy and 1–3 PLA1 copies.

### Events where the sting or venom changed

From [trait_branches.tsv](tables/trait_branches.tsv); these are the branches of Figs. S6 and S7 ([Step 10b](../s10b_ancestral_states/README.md)) where the state changes.

| Character | Branch | Change | Tier | Ag5 duplications | Ag5 verified losses | PLA1 duplications | PLA1 verified losses |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: |
| Sting | Formicinae stem | functional → lost | called | 0 | 2 | 0 | 0 |
| Sting | Attine stem (*Cyphomyrmex* + *Acromyrmex*) | functional → reduced | called | 1 | 1 | 2 | 0 |
| Sting | Dolichoderinae stem | functional → reduced | called | 0 | 1 | 0 | 0 |
| Sting | *Monomorium pharaonis* | functional → reduced | coded | 0 | 0 | 0 | 0 |
| Sting | *Dorylus orientalis* | functional → reduced | coded | 0 | 0 | 0 | 1 |
| Chemistry | Formicinae stem | protein → formic acid | called | 0 | 2 | 0 | 0 |
| Chemistry | Dolichoderinae stem | protein → non-venom defence | unresolved | 0 | 1 | 0 | 0 |
| Chemistry | *Monomorium* + *Solenopsis* | protein → alkaloid | favoured | 0 | 0 | 0 | 0 |

The dolichoderine chemistry change ends in an unresolved node, so it is only the reconstruction's most likely state there.

### Losses in both families

From [shared_losses.tsv](tables/shared_losses.tsv): *Temnothorax americanus*, *Cardiocondyla obscurior*, *Cyphomyrmex costatus*, *Trachymyrmex zeteki*, and the ancestor of *Trachymyrmex cornetzi* and *Acromyrmex*. Each has one verified loss in each family. Three are in the attines, whose sting is `reduced` in the main run. Step 9 notes that two *unresolved* PLA1 losses in the attines might be refuted by intact gene models hidden behind a broken one (post hoc). Unresolved losses are not counted here.

### Table 2A: where methods could disagree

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
| 10 | Parsimony vs. ML; ER vs. ARD | AIC + stochastic-map frequencies | ER is selected in every run; the ordered model fits almost as well for the sting (ΔAIC 0.08). Parsimony gives the called or favoured state at every sting node. The root and the species tree change nothing; species-level tips alone remove the dolichoderine and attine reductions. |
| 11 | Ag5 vs. PLA1 | Interpret biologically (both outcomes valid) | The patterns differ: Ag5 is lost on the formicine stem, where the sting was lost and formic acid arose, and has verified losses on the dolichoderine and attine stems; PLA1 is kept in every formicine. Verified losses in both families fall on 5 branches, 3 of them attine. |

### Table 2B: which conclusions hold

From [conclusions.tsv](tables/conclusions.tsv):

| | Question | Conclusion | Holds | Depends on | Evidence |
| --- | --- | --- | --- | --- | --- |
| C1 | Q1 | Ag5 is a multi-copy family that duplicated repeatedly in ants | yes | | 48 robust duplications: the lowest count over both methods, both species trees and every root |
| C2 | Q1 | Ag5 was lost on the formicine stem, and no formicine keeps a copy | yes | | 3 robust losses on the formicine stem (4 at most; the count depends on the root), 2 verified; 0 Ag5 copies in all 11 formicines |
| C3 | Q1 | PLA1 is kept in every formicine | yes | | 1–3 PLA1 copies in each of the 11 formicines |
| C4 | Q2 | Most inferred losses are real: the genomes support them | yes | | verified: Ag5 25 of 31, PLA1 10 of 19; refuted: Ag5 0, PLA1 0 |
| C5 | Q3 | The sting was lost once and reduced about four times in the sample | depends | the evidence level, for the reductions (lost once holds in every check) | loss count agrees in sting_astral, sting_root, sting_species; reductions disagree in sting_species |
| C6 | Q3 | Ag5's formicine loss coincides with the sting loss and the switch to formic acid, on one branch | yes | | Step 10b changes the formicine stem to lost and to formic acid, and every check agrees on that node; C2 holds |
| C7 | Q3 | Ag5 and PLA1 share verified losses only in the attines and in *Temnothorax americanus* and *Cardiocondyla obscurior* | depends | the evidence level, for the link to sting reduction (the attine nodes are `reduced` only with genus-level tips) | 5 branches: Temnothorax americanus; Cardiocondyla obscurior; Cyphomyrmex costatus; Trachymyrmex zeteki; MRCA of Trachymyrmex cornetzi + Acromyrmex echinatior |

## Interpretation

- **Q3: the Ag5 pattern is not shared by PLA1.** In the one stingless lineage, Ag5 is gone and PLA1 is kept. By the proposal's reading, the fate of each gene depends on its family rather than on the venom system as a whole. The proposal's example of why they might differ is that PLA1 also has digestive roles outside venom. We did not test this.
- **Ag5 losses track changes of the sting.** Ag5 is lost on the stem of every lineage where the reconstruction calls a change of the sting at an inner node: Formicinae (lost), Dolichoderinae and the attines (reduced). Three branches out of the 22 with an Ag5 loss is a pattern worth stating, not a correlation: the changes are few, and two of the reductions rest on genus- or subfamily-level codes (Step 10b).
- **Sting loss and formic acid cannot be separated here.** Both changes fall on the formicine stem, together with the Ag5 loss. Which of them, if either, matters for Ag5 needs lineages where they occur apart.
- **The core results are robust.** The family's duplications, the formicine loss, the retention of PLA1 and the reality of most losses hold under every method choice. What depends on a choice is the number of sting reductions and the attine link, both through the evidence level of the trait codes, not through the gene methods.

### Limitations

- A gene that is present is not shown to be expressed in venom; silencing without deletion is invisible here (proposal, limitations).
- Few independent changes of the sting: the comparison stays descriptive.
- Two more venom families were planned and deferred (hyaluronidase and DPP-IV, #33); with four families, "family-specific" could be tested more broadly.

## Files

| File | Contents |
| --- | --- |
| [tables/totals.tsv](tables/totals.tsv) | Duplications and losses per family |
| [tables/trait_branches.tsv](tables/trait_branches.tsv) | Branches where the sting or chemistry changes, with the Ag5 and PLA1 events |
| [tables/shared_losses.tsv](tables/shared_losses.tsv) | Branches with a verified loss in both families |
| [tables/formicine_copies.tsv](tables/formicine_copies.tsv) | Ag5 and PLA1 copies in each formicine |
| [tables/table2_methods.tsv](tables/table2_methods.tsv) | Table 2A: the method comparisons and their findings |
| [tables/conclusions.tsv](tables/conclusions.tsv) | Table 2B: the conclusions, whether they hold, and their evidence |
