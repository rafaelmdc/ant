# Changelog

Project-level record of decisions, data work and documentation changes. Newest entries first. Commit hashes link each entry to the Git history; the [decision record](decision-record.md) and [issue tree](https://github.com/rafaelmdc/ant/issues/1) hold the detail.

## 2026-12-01

### Report submitted, and the repository organised around it
- **Submission:** the report as submitted is tagged `v1.0-submitted` (commit `4194edf`) and its PDF and supplementary archive are attached to the [release](https://github.com/rafaelmdc/ant/releases/tag/v1.0-submitted); `paper/` is frozen at that state.
- **Front page and guide:** a short [README](../README.md) and a [guide to the repository](README.md) that follows the report's twelve Methods steps, mapping each to its figures and tables, detailed report, code and runs, with a glossary of the report's terms. Working documents moved to [docs/development/](development/README.md).
- **Wording:** the step reports, methods READMEs and decision-record headings use the report's step names and figure and table numbers; pipeline labels are kept at first mention. Report figures carry no pipeline number in their drawn titles.
- **LaTeX kept locally:** the report's LaTeX source (`main.tex`, `sections/`, `floats/`, `references.bib`, the OUP template, its Makefile and tools) is no longer tracked; the figure scripts, figure PDFs, captions and supplementary tables stay in `paper/`.
- **Figures:** one colour-blind-safe palette for the main and supplementary figures, and a robustness box in the overview figure (PR #64).

## 2026-11-29

### Ancestral-state tiers renamed (`s10b_ancestral_states/20261129T163044Z`, `s11_synthesis/20261129T165456Z`)
- **Decision** (the user, 29 November 2026): the Step 10b tiers *called*, *favoured* and *unresolved* become *strongly supported* (probability ≥ 0.95), *most likely* (0.70 to < 0.95) and *equivocal* (< 0.70), the terms evolutionary biologists use for ancestral states. Thresholds unchanged. *Equivocal* also stops an ancestral state sharing "unresolved" with Step 9's loss verdicts. [PDR, Step 10b rules](decision-record.md#ancestral-state-rules-report-step-11-pipeline-s10b).
- **Code:** `nodes.py` and `synthesis.py` write the new labels; `params.toml` keys `call`/`favour` become `strong`/`likely`; Table 2 row 10 (`config/table2_methods.tsv`) reworded. Tests updated.
- **Reruns:** s10b and s11. Every model, probability, count and table value is identical to the previous runs (`20261126T213417Z`, `20261126T230732Z`); only the tier labels differ. A first s10b rerun (`20261129T161505Z`) was stopped from outside (exit 143) when the editor closed; its provenance record is kept.
- **Reports:** the s10b and s11 reports, their tables and the reports index use the new terms and runs.

## 2026-11-26

### Step 11: Ag5 against PLA1, and Table 2 (`s11_synthesis/20261126T230732Z`)
- **Design agreed with the user** (26 November 2026): no new analysis; robust duplications and verified losses only; events on the branches where the sting or chemistry changes; Table 2 as the proposal's method comparisons with their findings (`config/table2_methods.tsv`) and seven conclusions marked *holds* or *depends on*.
- **Results:** the families differ. Ag5 is lost in Formicinae and PLA1 kept; Ag5 has verified losses on the three stems where the sting changes (Formicinae, Dolichoderinae, attines), PLA1 on *Dorylus*. Five branches have verified losses in both (three attine). Five of eight conclusions hold under every method choice; that most losses are supported depends on the gene set (the rerun's losses were not checked; PLA1 is 10 of 19), and the number of sting reductions and the attine link depend on the evidence level.
- **Final review** (a fresh reviewer): one false sentence corrected (shared branches have one or two Ag5 losses); C4 reworded and marked *depends*, C7 split into C7a (holds) and C7b (depends), both with the user's approval; close results stated (PLA1 10 of 19; the species-only sting-loss median of two); the ants-only baseline computed (20 of 110 branches) instead of 22 of 119; and the formicine statement limited to annotated copies. The earlier run `20261126T224248Z` is kept.
- **Correction:** of the five shared-loss branches, three are attine, not four as said when the design was approved; the fifth is *Cardiocondyla obscurior*.

### Extension deferred
- **Hyaluronidase and DPP-IV** (#33) are deferred to future work (the user's decision): the report is due on 1 December 2026, and Steps 3–9 for two more families would take more than a week. [PDR, gene-family scope](decision-record.md#gene-family-scope).

### Step 10b: ancestral states of the sting and venom chemistry (`s10b_ancestral_states/20261126T213417Z`)
- **Rules set before the run** (the user, 26 November 2026; [PDR, Step 10b rules](decision-record.md#ancestral-state-rules-report-step-11-pipeline-s10b)): ER, ARD and an ordered model for the sting (ER and ARD for chemistry), chosen by AIC; an open root, with the root fixed as `functional` as a check; nodes called at a state probability ≥ 0.95 and favoured at 0.70–0.95, from the exact marginals; changes counted over 500 stochastic maps, leaving out branches to tips without one known state; checks with species-level tips only and on the ASTRAL tree. A separate design check led to four of these rules.
- **New step folder** `scripts/s10b_ancestral_states/` (`make s10b`, `make checks-s10b`, `make fig-3`): a lettered folder within proposal Step 10. `run_step.sh`, the layout tests and the Makefile accept lettered steps, and the design system names it. `stochastic_maps` moved to `[s10b_ancestral_states]`.
- **Results:** ER in every run. The ancestral ant had a functional sting. One loss (Formicinae) and about four reductions (Dolichoderinae, attines, *Dorylus*, *M. pharaonis*); three of the four reductions rest on genus- or subfamily-level evidence. Protein venom is ancestral and formic acid arose once (both called); most maps place one origin of alkaloids, whose node is only favoured. Node tables name the state probability `probability`, not `p` (the user's decision: it is not a p-value).
- **Figures:** Fig. 3 (the sting reconstruction on the species tree alone), Fig. S5 (chemistry) Fig. S6 (the sting with the Ag5 and PLA1 duplications and losses, side by side; the user's layout) and Fig. S7 (the same for venom chemistry; the user's request). `scripts/lib/event_tree.R` draws node pies and coded tip states when a panel gives them; Figs. S3 and S4 are unchanged.
- **Final review** (a fresh reviewer): the fitted rates are recorded, the fits' random starts seeded, the excluded line is no longer graded as a count, and the report's statements on stepping stones (12 of 500 maps, not none), *Tapinoma* (`reduced|lost`) and the origin of alkaloids (favoured, not called) were corrected. The step was rerun; the first run `20261126T195252Z` gives the same models, probabilities and tiers, and is kept as an earlier run. The report adds the hemiplasy caveat.
- **Reports index:** the Step 10 row now names its last run, `20261126T010413Z` (it named `20261126T001754Z`).

### Step 10: the user's review of the sting and venom coding (`s10_trait_evolution/20261126T010413Z`)
- **Review** (the user, 24–26 November 2026): all 112 judgements (sting and chemistry of 56 ants) were checked against their sources in a review sheet: 70 agreed, 26 fixes, 16 unsure. All 56 rows are now `reviewed`. The reruns `20261126T001754Z` and `20261126T004940Z` had 9 and 2 draft rows; the user then supplied the papers, or decided (*Liometopum* chemistry and *Stictoponera* sting stay `unknown`).
- **Sources opened before coding.** Each proposed source was read before use; the user supplied the papers that could not be reached online. Only text found in a source is quoted.
- **Changes:** `functional` stings in *Leptanilla* (Masuko 1990), *Probolomyrmex* (Hita Garcia & Fisher 2014), *Mystrium camillae* (Eguchi et al. 2014), *Cerapachys* (General & Alpert 2012), *Cardiocondyla* (MacGown 2016), *Typhlomyrmex* (Lacau et al. 2008) and *Proceratium* (Staab et al. 2018); `functional|reduced` in *Acromyrmex* (Camargo et al. 2007); `lost` in *Polyergus* (Trager 2013); `protein` venom in *Leptanilla* (Billen et al. 2022); a `reduced` sting in *Monomorium pharaonis* (Legakis 1979), whose `alkaloid` chemistry moves to species level; *Tapinoma* chemistry becomes `unknown`, so Tomalski et al. (1987) and Billen & Taylor (1993) are no longer cited. 69 sources. *Harpegnathos*, *Iridomyrmex* and *Liometopum* chemistry stay `unknown` (the sources did not support a state; *Liometopum* by the user's decision).
- **Rules applied as written, with the user's decisions (25 November 2026):** poison-gland trail pheromones do not code chemistry; another gland's chemicals code `non_venom_defence` only where the venom gland is shown reduced; subfamily-wide venom statements do not code a tip. A well-developed sting in a taxonomic description is read as `functional` (post hoc). [PDR, Step 10 rules](decision-record.md#sting-and-venom-coding-rules-report-step-10-pipeline-s10).
- **Fig. 1** redrawn with the reviewed sting states (ten tips changed); its key no longer says "draft". The trees are unchanged.
- **Tests:** the Step 10 report test checks the review status against the table.

## 2026-11-24

### Documentation of Steps 1–10 checked against the data
- **Checked** (requested by the user): the Methods and Results of the ten step reports and of their method checks, the script READMEs, the PDR, the data guides and the environment tables, against the committed tables, the code, the parameters, the lock files and the run records. No result, table or figure changed.
- **Tests:** `tests/<step>/test_report.py`, one per step and one for Step 0 and the data guides, recomputes a report's numbers from its committed tables; `tests/layout/test_docs_links.py` also checks that the heading a link names exists.
- **Numbers corrected:**
  - Step 2: the record of run `20261118T201132Z` is under 3 KB (was 4 KB).
  - Step 4: the Ag5 sequences lacking a conserved cysteine have a median of 186 aa (was 189).
  - Step 5: 11 subfamily hypotheses were tested (was 13; also in the PDR). The MrBayes row of the [pilot](reports/s05_gene_trees/checks/mrbayes_pilot.md) is MrBayes's own time; the stage's wall time is 769 and 1,013 s.
  - Step 6: the trees took 4.7–6.7 minutes (was 4.6).
  - Step 7: the two records kept locally are 85 MB each (was 83).
  - Step 10: `touchard_2016` is also a source of the chemistry of *Tetraponera rufonigra* (the table of the report left it out; `config/sting_traits.tsv` has it).
  - Data guides: 75 rows in the download manifest (was 73), 180 endpoints (was 177), ten comparison ants that share the RefSeq assembly (was eight), 16 reference records (was 11). The Step 0 report keeps the numbers of its run and says what was added since.
- **Statements corrected:**
  - Step 3: of the six faster trees tried for Ag5, five put GAPR-1 inside the in-anchors' group; the sixth left the defining split at SH-like 0.127 (the report of the check, the PDR and the s03 README said all six did the first). The choice of one protein per gene also prefers a protein without an extra domain, as the code does; that decided 13 PLA1 isoforms of nine genes, none in the family, and no Ag5 isoform.
  - Step 4: Step 9 did not examine the missing cysteines, and whether another trimming suits MrBayes better was not tested.
  - Step 5: *Cerapachys sulcinodis* (was *sulcinodus*). Step 8: its losses are described as inferred before the genome check.
  - PDR: what the record says about analyses being run, MrBayes's run time, and the state of Fig. 3. README: the steps that have been run, and the 56 ants of the inventory tables.
  - [Environments](environments.md) and [design system](design_system.md): which step uses which environment, the two tools no step uses (NCBI Datasets CLI, SeqKit), PAL2NAL 14.1, ape 5.8-1. The machine has 4 cores and 8 hardware threads (was "8-core").
  - A link of the 16 November entry pointed to a section that moved to CONTRIBUTING.md; the pull request template has the checklist line of CONTRIBUTING.md that it lacked.
- **Outcomes added** where the reports of Steps 2, 3, 5 and 8 pointed to a later step. *Leptanilla*'s 13 Ag5 copies each have a locus of their own in the genome, ten intact and three with one in-frame stop; haplotypes and split models were not tested.
- **Found by the review of this entry's changes** and corrected:
  - Step 5: the Sol i 3 lineage holds copies of six genera (was five, without *Solenopsis*); the PDR names the run the report uses; the rule on a split outgroup is described as the code applies it (midpoint root, and the constrained tree's outgroup root).
  - Step 9: the report describes the incomplete loci near scaffold ends that have a defect (unresolved, not broken), why *Harpegnathos* PLA1 and *Apis* Ag5 are unresolved absences with supported losses, and that the supported PLA1 loss of Proceratiinae rests on the two least complete proteomes.
  - Steps 1, 3, 6, 7 and 10: disk space (19 GB with BUSCO and Pfam), the list of fast trees, the inputs of Step 6, a run time (4 min 32 s), and three sting and four chemistry states.
  - The MrBayes pilot's open questions have their outcome; the index of reports, the reference guide's dates and the design system's list of tests are complete.
- **Methods added** to the script READMEs: Step 5's two venom hypotheses, Step 9's triggered rerun and post hoc checks.
- **Earlier entries keep their wording.** Three repeat a statement corrected here: the entry on the exploratory trees ("failed the same way"), the Step 7 entry (83 MB) and the 16 November list of environments (PAL2NAL 14 for 14.1, ape 5.8.1 for 5.8-1).

## 2026-11-23

### Step 9: loss verification (`s09_loss_verification/20261124T002121Z`)
- **[Step 9 rules](decision-record.md#genome-check-rules-report-step-9-pipeline-s09)** (decided by the user, 23 November 2026, before any search result was read): feedback by the loss map only; one rerun of the alignments, all-nucleotide trees and Step 8 if a sample genome holds an intact missed copy; losses tested by their lineage.
- **[Report](reports/s09_loss_verification/README.md):**
  - Of the 50 robust losses, 35 supported (Ag5 25 of 31, PLA1 10 of 19) and 15 unresolved; none refuted by the rules. One supported Ag5 loss (*Tetraponera*) is contradicted by the rerun's tree.
  - The control finds 127 of 128 Ag5 and 108 of 108 PLA1 copies by other species' queries.
  - Of the 18 family absences, 11 are deletions, 1 a pseudogene and 6 unresolved. Nine formicine genomes are Ag5 deletions and two unresolved.
  - Of the 15 GAGA/RefSeq disagreements, GAGA is right in 6, RefSeq in 1, and 8 are unresolved.
  - The rerun with four missed copies (`s09_loss_verification_rerun/20261124T003520Z`) changes several robust counts (Ag5 losses 31 → 38; PLA1 duplications 24 → 30), mostly on branches other than those of the new copies.
- **Corrections, 24 November 2026** (found by the final review after the results were read; approved by the user before the corrected run; no rule changed): the code had ignored undetermined loci on annotated genes, and let a model over two genes stand for both. The run before them (`20261123T224633Z`) gave 44 of 50. The rerun with three copies (`20261123T231623Z`) was replaced, since it was to hold all missed copies.
- **First run** (`20261123T210236Z`, not used): the sensitivity control kept a species' own hits when it opened the search regions.
- **Post hoc checks** (user decisions, 23 and 24 November 2026): broken loci whose stops sit at splice boundaries ([check](reports/s09_loss_verification/checks/splice_stops.md)), and intact models hidden behind a locus ([check](reports/s09_loss_verification/checks/hidden_models.md)). No rule, class or verdict changed.
- **Figures:** Fig. S3 (Step 8) and Fig. S4 share one drawing (`scripts/lib/event_tree.R`): one circle per robust loss, open before the check and filled when supported; they name no pipeline step. `codons.py prepare` takes the CDS of copies that no annotation holds (`--extra-cds`).
- **Make:** `make s09`, `make checks-s09`, `make summary-s09`, `make fig-s4`, `make rerun-s09`, `make splice-stops-s09`, `make hidden-models-s09`.

### Step 8: reconciliation (`s08_reconciliation/20261123T193704Z`)
- **[Step 8 rules](decision-record.md#reconciliation-rules-report-step-8-pipeline-s08)** (decided by the user, 23 November 2026, before any run on the real families): nucleotide gene trees, both species trees; Notung with rearrangement, on the roots Step 5's rule gives; GeneRax with one GTR+G model; robust events = the lowest count per branch over both methods, both species trees and every root; Fig. S3 is marked unverified and Fig. 3 waits for Step 9.
- **Found while writing the code, before the run:** Notung moves a weakly supported root to reduce events, so the root's branch is never rearranged.
- **[Report](reports/s08_reconciliation/README.md):**
  - Robust: 48 duplications and 31 losses in Ag5, 24 and 19 in PLA1. Most duplications are on terminal branches (*Leptanilla* 12).
  - No formicine has an Ag5 copy; 3 copies are lost on the branch leading to them after rearrangement and in GeneRax (4 at the midpoint root). PLA1 keeps one copy there.
  - Rearranging weak branches removes 28–33% of the duplications and 66–78% of the losses.
  - Ag5's ant-clade tree is not rejected by the AU test (p = 0.498), so both of its roots were used.
  - 87 branches with a loss go to Step 9.
- **Post hoc check** (decided by the user, 23 November 2026, after the review of the run): whether the analyses behind a robust duplication duplicate the same copies. 38 of 48 in Ag5 and 24 of 24 in PLA1 do; Ag5's two deepest do not ([check](reports/s08_reconciliation/checks/duplication_identity.md)). No rule or count changed.
- **GeneRax environment:** the build in `ant-phylo` crashes; `ant-generax` pins one that works. Of a partition file GeneRax uses only the first model ([check](reports/s08_reconciliation/checks/generax_build.md)).
- **First attempt** (`20261123T192753Z`, not used): GeneRax leaves out the branches that no copy reaches; they are now read as without events only below a branch with no copies, and any other gap stops the run.
- **Docs corrected:** PDR Next steps items 7 and 9 and the README's status were out of date.
- **Make:** `make s08`, `make checks-s08`, `make fig-s3`, `make summary-s08`, `make duplication-identity-s08`, `make generax-build-s08`. The node-label code of Fig. 1 is shared (`scripts/lib/figure_layout.R`).

### Post hoc decisions labelled
- **Rule** (decided by the user, 23 November 2026): a decision rule agreed before a run is applied as written; a close result is reported as close; robustness checks are planned before the run, never added after seeing the result. Step 8 therefore reconciles the nucleotide trees only, as Step 6's rule chose.
- **Earlier decisions taken after seeing results are now labelled post hoc**, with what that means for their reading; none is reversed:
  - Step 5: both venom AU hypotheses were chosen from the trees and tested on the same data, so their p-values are descriptive. The Ag5 non-rejection does not exclude the Sol i 3 lineage but is not evidence for it. The PLA1 rejection stands on its effect size and on prior work (Baumann et al. 2018), not on its p-value. Ag5's constrained root, and the MrBayes run-agreement check, were added after the results that prompted them ([report](reports/s05_gene_trees/README.md)).
  - Step 6: the count of equally parsimonious roots, and the scoring of a root on a terminal branch, were added after the first run. Neither changed a count or the decision ([report](reports/s06_codon_signal/README.md)). The report no longer leaves the protein trees in Step 8 as a decision for the group.
  - Step 10: keeping the 20 genus-level states without a uniformity statement, and the dolichoderine subfamily exception. A reduced dolichoderine ancestor inferred with the full matrix restates the subfamily statement; the species-only matrices show what species-level evidence supports ([report](reports/s10_trait_evolution/README.md)).
- **PDR** (Steps 4–5 and Step 10 rules) says the same.

### Step 6: protein vs nucleotide signal (`s06_codon_signal/20261122T234812Z`)
- **[Step 6 rules](decision-record.md#protein-or-nucleotide-rules-report-step-7-pipeline-s06)** (decided by the user, 22 November 2026): PAL2NAL codon alignments of the `gappyout` columns, so the protein tree compared is Step 5's; codons that encode another residue gapped and the one frameshifted CDS left out; nucleotide trees with Step 5's settings, partitioned by codon position; agreement with the species tree as LCA duplications at supported nodes, deep and shallow; amino acids stay unless a nucleotide tree has a lower share of duplications under both species trees.
- **[Report](reports/s06_codon_signal/README.md):**
  - 235 of 236 CDS encode their protein; 7 codons gapped, 1 *Polistes* PLA1 copy left out ([check](reports/s06_codon_signal/checks/cds_match.md)).
  - Third codon positions are saturated between subfamilies (TN93 undefined for 29% of Ag5 and 19% of PLA1 pairs) but not within them; positions 1+2 are not saturated (Fig. 4a).
  - The nucleotide trees resolve more nodes. By the rule, both families use the all-nucleotide trees downstream, PLA1 clearly (share 0.370 against 0.394, fewer duplications and losses), Ag5 by a margin under one duplication (0.554 against 0.559). The deep-node prediction could not be tested: 2–7 supported deep nodes per tree. The decision is the same at every equally parsimonious root (two Ag5 trees have 11 each; final review).
- **Fig. 4** (`make fig-4`), **run checks** (`make checks-s06`) and the **report tables** (`make summary-s06`).
- **PAL2NAL**: it rejects a residue its codon does not encode even with `-nomismatch`, and exits 0; such residues are given to it as X and their codons gapped afterwards.
- **Tests that need a conda environment** skip when it is missing (`has_env` in `tests/conftest.py`).

### Step 7: the BUSCO species tree (`s07_species_tree/20261122T172112Z`)
- **[Step 7 rules](decision-record.md#species-tree-rules-report-step-5-pipeline-s07)** (decided by the user, 22 November 2026): the timing pilot was stopped once it showed the full design would take days to weeks on the only machine, a 4-core laptop (there are no 16-core PCs for the project). The analysis is the smallest the user judged scientifically acceptable:
  - genes single-copy in all 60 taxa;
  - fixed-model (LG+G4) fast gene trees;
  - a 200-gene unpartitioned LG+F+G4 concatenation with SH-aLRT;
  - ASTRAL-III with local PP;
  - gCF and parsimony sCF.
  The measured times are in [checks/pilot.md](reports/s07_species_tree/checks/pilot.md).
- **[Report](reports/s07_species_tree/README.md):**
  - 1,202 genes, none excluded.
  - The concatenated and ASTRAL trees differ by 4 of 57 branches (RF 8), in the poneroids and at the base of Myrmicinae. Each differs from the GAGA tree by 2 branches on 50 shared ants, and ASTRAL agrees with GAGA on the poneroids, the concatenation on the Myrmicinae ([check](reports/s07_species_tree/checks/tree_differences.md)).
  - The disputed branches have gCF 12–27%. Their sites split about equally in the poneroids; at the base of Myrmicinae, genes and sites prefer different arrangements.
  - Pseudomyrmecinae is a clade, sister to Myrmeciinae.
  - Step 8 runs on both trees (#18).
- **Fig. 1** (`make fig-1`): both trees with support/gCF/sCF and the sting states coded from the literature for the ancestral-state reconstruction. The ASTRAL tree is drawn as a cladogram, since its lengths are coalescent units. Node labels are placed clear of the branches, the legends and each other; a test checks every panel's layout.
- **Speed:** `scripts/lib/common.sh` looks up conda's base folder once per run instead of on every tool call (1.8 s each, about 40 min of the Step 7 run; `95dfb09`).
- **Provenance:** Step 7 declares Step 2's checksum manifest (`busco.sha256`) rather than its ~420,000 BUSCO files, which had made each provenance record 83 MB. The two earlier runs' records are kept locally, not committed.
- **Make:** `make s07`, `make checks-s07`, `make differences-s07`, `make fig-1`; the pilot target was removed with the pilot.

## 2026-11-21

### Step 10, part 1: sting and venom tip states, draft with the user's review decisions (`s10_trait_evolution/20261121T201742Z`)
- **[Step 10 rules](decision-record.md#sting-and-venom-coding-rules-report-step-10-pipeline-s10)** (decided by the user, 21 November 2026): sting `functional`, `reduced` or `lost`; chemistry `protein`, `alkaloid`, `formic_acid` or `non_venom_defence`; evidence on the species or its genus, never the subfamily; a tip is `unknown`, one state or two states `a|b`; every known state has a source and an evidence text. The uniformity condition for genus-level states was not applied to 20 of 23; the user decided to keep them, labelled `genus` (21 November 2026), and confirmed the state definitions. For the sting of Dolichoderinae only, a subfamily-wide statement may code a state, labelled `subfamily`; the species-only matrices leave out genus- and subfamily-level states.
- **Coding table:** `config/sting_traits.tsv` codes all 56 ants from the 60 sources in `config/trait_sources.tsv`, in three batches, each checked against its sources and corrected (`fa45f0f`…`c3560ae`). All rows are `draft` until the user reviews them.
- **[Report](reports/s10_trait_evolution/README.md):**
  - Sting: 21 species-level, 15 genus-level, 3 subfamily-level, 17 `unknown`; two two-state tips (*Linepithema humile* and *Tapinoma melanocephalum*, `reduced|lost`). Chemistry: 17 species-level, 8 genus-level, 31 `unknown`.
  - Formicinae: 10 of 11 `lost` and 10 of 11 `formic_acid`, 6 of each at species level.
  - Dolichoderinae: the stings of *Iridomyrmex*, *Liometopum* (`reduced`) and *Tapinoma* (`reduced|lost`) are coded from the subfamily diagnosis of Wheeler (1910), under the user's exception. `reduced` is also coded at genus level (*Dorylus*, *Atta*, *Cyphomyrmex*).
  - Caveats for the review: weak calls (*Polyergus* and *Oecophylla* formic acid, *Monomorium pharaonis* alkaloid from a congener), blanket or behavioural species-level evidence (*Myrmecia croslandi*, *Ooceraea biroi*) and 7 cryptic genera `unknown` for both characters.
- **Dolichoderine sting recoding:** the three rows were recoded from Wheeler WM (1910), *Ants* (p. 142: "Sting very small (except in Aneuretus), vestigial, but not transformed into an organ to support the orifice of the vesicle"), new source `wheeler_1910` (`d809ce1`). *Tapinoma melanocephalum* keeps its species-level "sting lacking" (MacGown & Whitehouse 2016), so it is two-state.
- **Step:** `scripts/s10_trait_evolution/traits.py` validates both tables and writes one tip-probability matrix per character (an `unknown` tip is uniform), a species-only version with genus- and subfamily-level states as `unknown`, and a summary (`make s10`; tests in `tests/s10_trait_evolution/`).
- **[Interpretation limits](decision-record.md#interpretation-limits) revised** (asked for by the user, 21 November 2026): the proposal's "sting loss and sting reduction each occur once" was a subfamily-level picture; the coding also has reduction in *Dorylus*, *Atta* and *Cyphomyrmex*, so the number of independent events is left to the ancestral-state reconstruction.

### Step 5: the PLA1 venom AU hypothesis, clade files (`s05_gene_trees/20261121T151041Z`)
- **PLA1 venom hypothesis** (user decision, 21 November 2026; [report](reports/s05_gene_trees/README.md#au-test)): the Ves v 1 model forms one clade with lineage A, the 71 ant copies that hold the Sol i 1 model (`ves_v_1_in_sol_i_1_lineage`). It is **rejected** (p = 3 × 10⁻³⁸, 114.7 log-likelihood units worse): all ant PLA1 copies form one robust clade apart from the *Vespula* copies, as Baumann et al. (2018) found for these allergens.
- **One venom hypothesis per family, reported whatever the result** (user decision, 21 November 2026). The direct PLA1 counterpart of the Ag5 test is the Myrmicinae hypothesis (p = 0.34): the Sol i 1 lineage is already a clade in the ML tree, so testing it would show nothing.
- **Clade files:** a clade can be a TSV in `config/au_clades/` (`clade_file=`; protein ID, copy number and species). Both venom hypotheses use one; the Ag5 file gives the same constraint as before, reused from the cache. The [config README](../config/README.md) now lists the AU tables.

### Step 5: the venom AU hypothesis and tips by species and copy (`s05_gene_trees/20261121T131849Z`)
- **Venom hypothesis** (user decision, 21 November 2026; [report](reports/s05_gene_trees/README.md#au-test)): the 12 myrmicine Ag5 copies outside the main myrmicine clade, which hold the Sol i 3 model, form one clade (`sol_i_3_lineage_monophyletic`). It is not rejected (p = 0.18, 53.8 log-likelihood units worse than the ML tree). Its 7-copy core is resolved in ML and MrBayes, but it is missing from the NJ tree and alignment-sensitive. Step 8 treats the lineage as an open hypothesis.
- **Clade rules** can list copies by protein ID (`tips=`). Each listed copy must be in the gene set (`ddbcb69`).
- **Figures:** Fig. 2 and Fig. S2 label tips by species and copy number (`#1`, `#2`, … in protein-ID order). The tips tables gain a `copy` column that maps each number to its protein ID.
- **AU p-values** shift slightly with the added tree (Ag5 ant clade 0.40 → 0.42, Dorylinae 0.014 → 0.013); no decision changes.

### Rule: the Makefile stays complete
- **[Design system §1](design_system.md#1-principles)** (asked for by the user, 21 November 2026): every script a person runs gets a Make target in the PR that adds it, and READMEs and reports give the `make` command. `tests/layout/test_make_targets.py` enforces it for each step's `checks.py` and shell scripts.
- **New targets** for the two Step 3 checks that had none: `make domain-coverage-s03` and `make tree-variants-s03 FAMILY= ALIGNMENTS= REFERENCE= [REFERENCE_MIN=] [VARIANTS=]`.

### Step 5: subfamily AU tests, the Ag5 constrained root, Fig. 2 and Fig. S2 (`s05_gene_trees/20261121T040218Z`)
- **AU hypotheses** (user decision, 21 November 2026): each subfamily with copies from at least 3 species (`au_min_species`) is tested for "its copies form one clade", 5 for Ag5 and 6 for PLA1 ([report](reports/s05_gene_trees/README.md#au-test)). Only the Ag5 Dorylinae copies are rejected (p = 0.014, not significant after a Bonferroni correction); the three doryline species each have copies in two Ag5 lineages.
- **Ag5 root** (user decision, 21 November 2026): since the AU test does not reject "all ant copies form one clade" (`rooting_constraint`), the best tree under it is also rooted on the outgroup copies (`rooted_outgroup_constrained.treefile`). Step 8 gets it beside the midpoint-rooted ML tree.
- **Outgroup placement:** `outgroup_placement.tsv` gives, for each outgroup species, whether its copies form a clade and which ant copies are nearest.
- **Figures** ([Fig. 2](reports/s05_gene_trees/figures/fig_2/fig_2_ag5.png), [Fig. S2](reports/s05_gene_trees/figures/fig_2/fig_s2_pla1.png); `make fig-2`): the rooted `gappyout` ML trees with subfamilies, robust nodes and the copies modelling Sol i 3, Ves v 5, Sol i 1 and Ves v 1. The venom AU hypothesis is still to be chosen from them.
- **Make:** targets for the step checks (`make checks-s03` … `checks-s05`, `make checks`), the figures (`make fig-s1`, `make fig-2`, `make figures`) and the MrBayes pilot (`make pilot-s05`); `STEPS` is read from `scripts/`.
- **Tests** are organised in one folder per step under `tests/`, with `tests/lib/` and `tests/layout/`.

### Step 5 done: Ag5 and PLA1 gene trees (`s05_gene_trees/20261121T035155Z`)
- **[Report](reports/s05_gene_trees/README.md):**
  - Trees: three ML trees per family (untrimmed, `gappyout`, `automated1`), an NJ tree and a MrBayes consensus on `gappyout`. ModelFinder chose WAG+I+G4 for Ag5 and cpREV+I+G4 for PLA1.
  - Robust nodes (resolved in ML, present in MrBayes and NJ): 40 of 125 Ag5 splits and 53 of 105 PLA1 splits.
  - Trimming: the Ag5 ML trees differ widely (normalised RF 0.42–0.62; 78 alignment-sensitive splits); PLA1 much less (0.16–0.35; 41).
  - MrBayes stopped at its 3-hour caps without converging (ASDSF 0.040 and 0.056). The runs agree on 84 of the 93 robust nodes; the other 9 are recovered by both runs with imprecise posteriors.
  - Rooting: Ag5 at the midpoint only, since its outgroup copies are not one side of the tree; PLA1 on its outgroup copies, which agrees with the midpoint.
  - AU test: the placeholder "all ant copies form one clade" is not rejected for either family. The hypotheses for Steps 6–8 are still to be chosen.
- **New check** (decided by the user, 21 November 2026; [check](reports/s05_gene_trees/checks/robust_agreement.md)): each robust node's split-frequency SD between the two MrBayes runs must be at most 0.01 (`max_split_sd`; `scripts/s05_gene_trees/agreement.py`). The 9 nodes above it are reported, not dropped; no conclusion rests on a Bayesian posterior alone.
- **Checks** ([run_checks.tsv](reports/s05_gene_trees/checks/run_checks.tsv)): 21 of 23 rows pass or report; the 2 failures are the agreement rows above.
- **Fixes found by the run:**
  - the tree parser now reads a non-numeric support label (phangorn's `NA`, a split in no bootstrap tree) as no support (`64de21f`);
  - MrBayes's `.parts` table, which a long run writes twice, is read once (`cd54bb7`);
  - the AU clade rules and the outgroup lookup read each tip's role from its own annotation (dataset and source). By dataset ID alone, the 22 GAGA copies of the 13 comparison ants took their RefSeq row's role (`refseq_comparison`), so run `20261120T224648Z` left them out of the ant clade and rejected the placeholder trivially. A first fix, `role=ant,refseq_comparison` (`7f36951`), gave the right clade for a wrong reason and was replaced.

### Step 4 done: Ag5 and PLA1 alignments (`s04_alignment/20261120T191238Z`)
- **[Report](reports/s04_alignment/README.md):** MAFFT L-INS-i alignments of the 128 Ag5 and 108 PLA1 sequences, trimmed with trimAl `-gappyout` (120 and 258 columns) and `-automated1` (78 and 179). The untrimmed alignments are 74–80% gaps.
- **Conserved cysteines:** 8 columns in Ag5 and 11 in PLA1, at occupancy ≥ 0.5 and ≥ 90% C. 30 Ag5 and 46 PLA1 sequences lack at least one.
- **Checks:** all 17 pass.
- **Method for Steps 4–5** ([PDR, Steps 4–5 rules](decision-record.md#alignment-and-gene-tree-rules-report-step-6-pipeline-s04-s05)), with the MrBayes limits the user chose on 20 November 2026: one alignment (`gappyout`), ModelFinder's model fixed, starting trees from the perturbed ML tree, and stopping at ASDSF < 0.01 or a 3-hour cap per family set from a [timed pilot](reports/s05_gene_trees/checks/mrbayes_pilot.md).

## 2026-11-20

### Reports reorganised for writing the manuscript
- **One layout for every step report** (`docs/reports/<step>/`; design system §4, Step reports; enforced by `tests/test_report_layout.py`):
  - `README.md` is the report, with the headings Summary, Methods, Results, Interpretation and Files, and optionally Sources;
  - `tables/`, `figures/<figure>/` and `checks/<check>.md` (each with its data in `checks/<check>/`; the checks on the run in `checks/run_checks.tsv`);
  - one folder for a curated deliverable where needed (Step 3: `gene_sets/`).
- **Steps 0–2:** the reports were renamed to `README.md`, their tables moved into `tables/`, and Summary and Files sections added. The titles now read "Step N: …".
- **Step 3:** `homologs.md` became `README.md`, with a Summary and Files section, and its results sections under Results. The explanation of the exploratory tree moved into Methods. The family folders moved to `gene_sets/`, the tables to `tables/`, Fig. S1 to `figures/fig_s1/`, and the three method checks with their data to `checks/`. Each check opens with its question, answer, script and data. The PLA1 tree variants moved to the family-boundary check, where they are discussed.
- **Reports index** ([docs/reports/README.md](reports/README.md)): a map from each report section to the part of the manuscript it serves. The root README no longer says that no analysis has been run.
- **Fig. S1 ring colours:** eight separated hues (gold, magenta, green, violet, brown, sky blue, grey, black) in place of the muted scheme, which had three pinks and two tans.

### Step 3 done: Ag5 and PLA1 gene sets (`s03_homologs/20261120T150035Z`)
- **[Report](reports/s03_homologs/README.md):**
  - Gene sets: 128 Ag5 and 108 PLA1 members in the 60 sample datasets. Uncertain members: none; extra-domain members: none.
  - 13-ant comparison: 15 of 41 loci differ between GAGA and RefSeq in the shared assemblies.
  - Absences: Ag5 is absent from all 11 Formicinae annotations.
  - Step 9 queue: 51 items.
- **Checks** (`scripts/s03_homologs/checks.py`; [checks.tsv](reports/s03_homologs/checks/run_checks.tsv)): all 34 rows pass. They cover anchors, support, the decision log, FASTA and copy-number consistency, and the *S. invicta* Sol i 3 and Sol i 1 models in both annotations at full length.
- **Fig. S1** (`scripts/s03_homologs/figure.sh`: `figure_tips.py`, then `figure_trees.R` with ape in `ant-r`): the two exploratory trees, each family, its anchors and its defining support.
  - Redrawn with one large panel per family (`fig_s1a_ag5.png`, `fig_s1b_pla1.png`; the PDF has one per page). Each panel shades the family's wedge, marks the defining split with its support, and labels each anchor as a venom reference or a non-venom relative. The legend counts the members and the candidates outside the family.
  - The report now explains what the exploratory tree is for.
  - A ring round each tree gives every protein's species by ant subfamily (outgroups in black, RefSeq comparison copies paler), so lineages and species can be read together; `figure_tips.py` adds each tip's subfamily (from `config/taxa_selection.tsv`) and dataset role (from the decision log).
- **Docs:**
  - copies of the step's tables, decision logs, FASTAs and trees in `docs/reports/s03_homologs/`;
  - reports index;
  - PDR (next steps; computing: 128 and 108 sequences keep MAFFT L-INS-i);
  - s03 README (run, checks and figure commands);
  - design system and environments (`ant-r` also draws Fig. S1).

### Added: checks on PLA1's FastTree family
- **Boundary** (`abfeeb5`, `scripts/s03_homologs/boundary_margin.py`):
  - PLA1's out-anchors are at least two edges from the family, behind SH-like 1.0 and 0.887.
  - No RefSeq-named PLA1 joins the family below 435 leaves.
  - Ag5's GAPR-1, by contrast, sits one edge outside the family.
- **Across tree methods** (`tree_variants.sh`, now taking a reference threshold and a variant list): FastTree on the untrimmed alignment, FastTree's slower search on both alignments, and IQ-TREE `--fast` with SH-aLRT all give the same 138 members.
- **Docs:** [report](reports/s03_homologs/checks/family_boundary.md); PDR, step README and runtime report limitation wording.

### Changed: `s03_homologs` complete-domain bar follows the family's in-anchors
- **Decided by the user** after a check (`5cd5c67`; [report](reports/s03_homologs/checks/domain_coverage.md)) found that the flat 0.8 rule flagged complete ant PLA1s. Sol i 1, an in-anchor, covers only 53% of Pfam Lipase.
- **The rule** (`77de960`): the bar is `min_domain_coverage` × the lowest in-anchor coverage, with the anchors scanned by the same cached `hmmscan` call. Ag5 stays at 0.8, and PLA1's bar is 0.424.
- **Run `20261120T150035Z`:**
  - Ag5 is unchanged.
  - PLA1 has the same 138 genes (two isoform swaps), with 5 fragments instead of 118.
  - The Step 9 queue has 51 items instead of 54.
- **Docs:** PDR (Step 3 rules), step README, report.

### Changed: `s03_homologs` exploratory tree is IQ-TREE for Ag5 and FastTree for PLA1
- **Decided by the user** after the first full run (`s03_homologs/20261119T173357Z`, stopped at the PLA1 tree). IQ-TREE took 12 h 16 min for Ag5's 342 sequences (975 iterations; UFBoot never converged), and PLA1's 1,035 sequences would have taken days.
- **A first attempt**, trimming plus an IQ-TREE 300-iteration cap (`ef6f229`, run `20261120T100125Z`), measured about 25 s per Ag5 iteration. That projected 12–21 h for PLA1, so it was superseded.
- **A second attempt**, FastTree for both (`6bca33f`, run `20261120T103611Z`), failed the Ag5 validation: GAPR-1 (out-anchor) fell inside the in-anchors' group. Five more fast variants failed the same way (`02226e4`; `scripts/s03_homologs/tree_variants.sh`, `compare_trees.py`).
- **Final** (`8af87e3`, run `20261120T144042Z`): `exploratory_method` per family.
  - Ag5 keeps the first run's IQ-TREE tree, reused from the cache under its unchanged key: 151 members, UFBoot 97.
  - PLA1 uses FastTree 2.2.0 (LG + gamma, seeded, single-threaded, from the `ant-busco` lock) on a trimAl `-gt 0.1` alignment: 138 members, SH-like 1.0.
  - `family.tsv` now has `support_measure`, `defining_support` and `min_support` columns; the thresholds are UFBoot ≥ 95 (`min_ufboot`) and SH-like ≥ 0.95 (`min_sh_support`).
- **Docs:** [report](reports/s03_homologs/checks/exploratory_tree_method.md), PDR (Step 3 rules, computing, sources: Capella-Gutiérrez et al. 2009; Tan et al. 2015; Price et al. 2010; Zhou et al. 2018), step README, environments and design system tables (`ant-busco` now also serves `s03`).

## 2026-11-19

### Fixed: `s03_homologs` review findings (before its first run)
- **Truncated gene models** ([PDR](decision-record.md#homologue-search-and-family-delimitation-rules-report-steps-34-pipeline-s03)): a protein without a signal peptide escapes the secretion filter only if it lacks the region before its BLAST match, not merely because the match starts late in the query.
  - Signal peptides share little sequence (von Heijne 1990), so the first rule would have exempted most homologs.
  - BLAST output gains `sstart`.
- **Step 9 queue:** gains `refseq_surplus` (a different RefSeq assembly with more members) and `fragment_in_gaga` (a GAGA fragment beside a complete RefSeq copy). This completes the PDR rule that a copy absent or fragmented in GAGA but intact in RefSeq goes to Step 9.
- **Exploratory tree:** ModelFinder is limited to LG, WAG and JTT with gamma rates, and IQ-TREE is capped at 8 GB (decided by the user). Full model selection on ~1,500–2,500 sequences would have taken hours and several GB.
- **Robustness:**
  - an unlabelled defining split no longer crashes;
  - a tree missing a selected sequence, or listing one twice, is an error;
  - two partial copies merged into one gene model are flagged as a repeated domain;
  - SignalP writes no per-sequence plots.
- **Deferred minor findings, for the user:**
  - tool outputs are not validated before caching;
  - the extra-domain overlap test uses 1 bp;
  - the SignalP guard does not check the model weights;
  - an unused `hmmscan_cutoff` parameter, a key string, MAFFT stderr;
  - count consistency between the two comparison tables;
  - absences listed for the comparison annotations;
  - `.iqtree` byte-identity holds only through the cache.

### Added: `s03_homologs` pipeline (Step 3, #14; not yet run)
- **[scripts/s03_homologs/](../scripts/s03_homologs/README.md):** builds the Ag5 and PLA1 gene sets by the [Step 3 rules](decision-record.md#homologue-search-and-family-delimitation-rules-report-steps-34-pipeline-s03). The steps are BLASTp per proteome, clan-aware Pfam domain calls, SignalP 6.0, one protein per gene, and family membership from the anchored clade of an exploratory MAFFT + IQ-TREE tree.
  - Every BLAST hit ends in a decision log with its status and the rule that set it.
  - Members with an extra domain are counted but left out of the analysed set.
  - The GAGA vs RefSeq comparison classes each locus in the ten shared-assembly ants.
  - A Step 9 queue lists absences, extra-domain and repeated-domain members, and RefSeq-only loci.
- **Caching:** tool jobs are cached by every result-affecting input. `antpipe.cache` is the generic helper. MAFFT and IQ-TREE thread counts are pinned in the parameters.
- **SignalP:** the step stops before any search if SignalP 6.0 is not installed.
- **Tests:** 74 new tests, 6 of them end to end with stand-in tools.
- **Not yet run:** the real run needs SignalP 6.0, which each user installs under the DTU licence.

### Added: Step 3 inputs in `s00` and `s01` (#14)
- **Anchor proteins:** Ves v 5 Q05110 (Ag5 in-anchor) and the out-anchors human GLIPR1 P48060, GAPR-1 Q9H4G4, pancreatic lipase P16233 and lipoprotein lipase P06858. They are validated like the other references, listed in [config/families.tsv](../config/families.tsv), and written to [data/references/anchors/](../data/references/README.md#anchors-for-step-3). Sol i 3, Sol i 1 and Ves v 1 were already references.
- **Pfam 39.0** (September 2026): the profile models and clan table, listed in the manifest with their published MD5s (`[s03_homologs] pfam_release`). Downloaded and pinned by `s01_download/20261119T134533Z` (659 MB, kept gzipped); the other 74 datasets were re-verified unchanged ([report](reports/s01_download/README.md#additions-the-busco-gene-set-and-pfam)).
- **Fetch scripts by service:** network snapshots now come from [scripts/s00_preparation/fetch/](../scripts/s00_preparation/README.md#run), one script per outside service: ERDA, NCBI Datasets, NCBI E-utilities, BUSCO, Pfam and UniProt. Each refreshes only its own `sources.json` entries.
  - Run through make: `make fetch-<service>` for one, `make sources` for all, `make refresh` for the chain fetch → `s00` → URL check.
  - They replace `fetch_sample_sources.py`. The E-utilities script gives the 5 November NCBI protein snapshots a fetch script for the first time.
  - Design system §3 now states that steps never use the network.
- **Runs:**
  - `s00_preparation/20261119T140433Z`: rebuild with the anchors and the Pfam row.
  - `make check-urls`: 180/180 endpoints available.
  - `s01_download/20261119T140446Z`: all 75 datasets re-verified at the merged branch's code, because rebasing the branch replaced the commit named by the download run's record.

### Decided
- **Step 3 rules ([PDR](decision-record.md#homologue-search-and-family-delimitation-rules-report-steps-34-pipeline-s03)).** Ag5 and PLA1 gene sets are defined by rules written in advance, with no case judged by hand, so they are reproducible.
  - A family is the smallest group of an exploratory tree that contains its in-anchors and none of its out-anchors. Ag5: Sol i 3 and Ves v 5 in, human GLIPR1 and GAPR-1 out. PLA1: Sol i 1 and Ves v 1 in, human pancreatic lipase and lipoprotein lipase out.
  - The defining split needs ultrafast bootstrap support of at least 95%.
  - Candidates must carry the family's Pfam domain, checked against the full Pfam library, which Step 1 downloads and pins with its clan table. An extra domain is one that does not overlap the family domain and is not from the same Pfam clan. The single-domain rule is applied after the tree: an extra-domain protein inside the family is left out of the analysed set, but counted and listed for Step 9. A protein with two family domains is flagged as a possible merge of neighbouring copies.
  - SignalP 6.0 marks secreted proteins.
  - One protein per gene: complete domain, then best match to the query.
  - Literature for each rule is listed in the PDR's Sources.
- **Use of the RefSeq comparison set.** GAGA's annotation stays the one analysed for all 13 ants with both. Step 3 first counts Ag5 and PLA1 in both annotations of the 13. In the ten that share an assembly, disagreements are classified at the locus by rule, and their rate estimates the annotation error elsewhere in the sample. In the other three, a disagreement is a warning, and GAGA absences go to Step 9. BUSCO cannot answer this, because it measures conserved single-copy genes, not fast-evolving multi-copy families ([PDR](decision-record.md#data-and-annotation)).
- **Corrected:** the PDR said disagreements between GAGA and RefSeq would be "resolved" at the locus. Under the rules above they are classified, not resolved by hand: GAGA's count stays, and RefSeq-only copies go to Step 9.

## 2026-11-18

### Changed: `s01_download` reads each file once (#40)
- **[scripts/s01_download/](../scripts/s01_download/README.md):** GAGA bundles are checked, unpacked and hashed in one streaming pass (before: three decompressions and two re-reads); files are hashed while they download; re-verification reuses hashes already computed; each genome is read once, in 4 MB blocks, for both the ID check and the GAGA vs RefSeq comparison. The checks and their results are unchanged.
- **Benchmark (synthetic 250 Mbp genome):** new GAGA download verified in 1.9 s instead of 4.2 s; ID check 1.6 s instead of 2.3 s; check and comparison of a compared genome 2.5 s instead of 8.8 s. 39 new tests, 147 in total.
- **Pending:** a `FORCE=1 make s01` run on the real data, to confirm the report tables and `raw.sha256` are unchanged.

### Added: `s02_busco_qc` (Step 2, #31)
- **[scripts/s02_busco_qc/](../scripts/s02_busco_qc/README.md):** keeps the longest protein per gene for all 73 proteomes, and runs BUSCO 6.1.0 in protein mode against `hymenoptera_odb10` (release 2024-01-08). BUSCO runs offline, with its run-statistics upload turned off, from `data/interim/` so its files stay out of the repository. The step then flags datasets below 90% complete and compares each result with GAGA's or NCBI's published value, and the GAGA and RefSeq annotations of the 13 ants with both. Parameters are in `[s02_busco_qc]`. There are 29 tests, 7 of them end to end with a stand-in BUSCO.
- **Gene set via `s01`:** the BUSCO gene set is now a manifest dataset (role `busco_lineage`): `s00` takes its release and MD5 from BUSCO's file index, and `s01` downloads, verifies and pins it in `raw.sha256`. Nothing is fetched at analysis time.
- **Design system §3, cached long jobs:** a step may keep finished long jobs in `data/cache/<step>/<key>/` (ignored by Git). The key covers every input that changes the result, so an interrupted run resumes and `FORCE=1` reruns only what is missing.
- **Run:** `s02_busco_qc/20261118T011023Z` (4 jobs, interrupted when its session ended), `20261118T040827Z` (the other 69; 15.8 hours), then `20261118T200024Z` and `20261118T201132Z` (all 73 from the cache, plus the comparison tables). Only `011023Z` and `201132Z` have committed records: the other two list the checksum of every kept file and are 85 MB each. The step now declares those files through one checksum manifest, `busco.sha256`, which design system §6 makes the rule for steps with thousands of files.
- **Findings ([report](reports/s02_busco_qc/README.md)):**
  - two datasets fall below 90% complete: GAGA-0537 *Proceratium* (83.0%) and GAGA-0580 *Probolomyrmex* (80.7%). The other 71 are at 91.7% or above;
  - in the ten ants sharing an assembly, RefSeq is −0.1 to +0.8 points from GAGA. *P. barbatus*, with a different assembly, is +4.5;
  - *T. curvispinosus* (RefSeq) has 6.0% duplicated BUSCOs, about twice any other dataset;
  - the results reproduce GAGA's published values within 0.5 points for 43 of 50, and NCBI's exactly where NCBI used BUSCO 4.x. Where NCBI used 5.7.1, the results are 0.5–0.6 points higher.
- **Telemetry:** BUSCO 6.1.0 uploads run statistics unless `--opt-out-run-stats` is given, even with `--offline`. Two or three jobs of an earlier, discarded run sent them before the flag was added.

## 2026-11-17

### Added: `s01_download` (Step 1, #13)
- **[scripts/s01_download/](../scripts/s01_download/README.md):** a resumable downloader for the 73 manifest datasets. It checks GAGA bundles by size, a full archive read and gzip CRCs (ERDA publishes no checksums), and RefSeq files against NCBI's MD5s and the annotation release in the manifest. Each dataset goes into `data/raw/` by a rename, read-only, and is never overwritten. ID consistency checks and a GAGA vs RefSeq genome comparison follow. Parameters are in `[s01_download]`. There are 53 tests, 20 of them end to end against a local HTTP server.
- **Run:** all 73 datasets were downloaded and verified (16.3 GB, 588 files), and [data/checksums/raw.sha256](../data/checksums/raw.sha256) is committed. Run records: `s01_download/20261117T203331Z` (71 downloaded; *C. hispanica* and *V. vulgaris* stopped on a GFF header style naming the same release) `20261117T210924Z` (the remaining 2, plus the checks) and `20261117T212152Z` (all 73 re-verified after the review fixes).
- **Findings ([report](reports/s01_download/README.md)):**
  - all 73 datasets pass the ID checks;
  - ten of the 13 comparison ants share the RefSeq assembly, which settles *F. exsecta* and *W. auropunctata*;
  - *S. invicta*, *L. humile* and *P. barbatus* have different assemblies.
- **Review fixes:**
  - a dataset that fails keeps its `raw.sha256` entries, so altered data stays failed instead of being re-verified and accepted next run;
  - re-verification now compares every unpacked GAGA file with its bundle member, and requires every RefSeq file to be present.
- **Design system §3:** `s01` is named as the second step that writes outside its own folders (`data/raw/`, `data/checksums/`).

### Decided
- **RefSeq accessions are pinned.** The proposal names the six RefSeq ants by species only, and NCBI's reference for a species changes without notice. Each is pinned in [config/taxa_selection.tsv](../config/taxa_selection.tsv) to NCBI's reference assembly on 17 November 2026; the manifest also records the annotation release and date, because NCBI can re-annotate under the same accession.
- **RefSeq comparison set.** The 13 ants in both sources also get their RefSeq annotation downloaded, only to measure how annotation method changes Ag5 and PLA1 copy counts. The sample is now 73 datasets: 50 GAGA, 23 RefSeq.
- **No unrecorded checks.** Every check, lookup or comparison whose result informs a decision or the report is a committed script with a write-up in `docs/reports/<step>/` ([design system §1](design_system.md#1-principles), [CONTRIBUTING.md](../.github/CONTRIBUTING.md)).

### Added: agreed sample in `s00_preparation`
- **[config/taxa_selection.tsv](../config/taxa_selection.tsv)** now holds the 56 ants and 4 outgroups, with annotation source and pinned RefSeq accessions; the builders check it against the agreed sample instead of the 30–40-ant range.
- **Snapshots** in [data/sources/sample](../data/sources/sample): the ERDA bundle listing and NCBI Datasets reports, saved by `fetch_sample_sources.py`.
- **Tables:** [download_manifest.tsv](../data/inventory/download_manifest.tsv) (73 datasets with URLs, sizes and annotation releases) and [gaga_refseq_comparison.tsv](../data/inventory/gaga_refseq_comparison.tsv), built by `build_sample_manifest.py`. `proposed_taxa.tsv` now lists the 56 ants.
- **Endpoint check:** all 177 endpoints available, including the 12 GAGA bundles not checked before.
- **Report:** [sample datasets](reports/s00_preparation/README.md). Eight of the 13 comparison ants share the RefSeq assembly; *S. invicta*, *L. humile* and *P. barbatus* have a different, more contiguous one.
- **Removed:** `pilot_taxa.tsv` and the *Drosophila* manifest row, retired with the 16 November scope.

### Added: design system
- **[docs/design_system.md](design_system.md)**, the rules for how analysis work is organised, run and recorded:
  - every proposal step is a folder `scripts/sNN_<name>/` with one `run.sh` and a materials-and-methods `README.md` (Purpose, Inputs, Method, Decisions, Outputs, Run);
  - fixed step names, `s00_preparation` to `s11_synthesis`;
  - parameters and seeds only in [config/params.toml](../config/params.toml), filled with the proposal's values;
  - a provenance record per run in `logs/<step>/<run_id>/provenance.json`, which is committed. It holds the commit, an uncommitted-changes flag, the parameters, input/output checksums and the environment lock hashes.
  - read-only raw data, with a committed checksum manifest;
  - tools always run through `in_env`.
- **Step runner:**
  - `make sNN` runs a step through `scripts/lib/run_step.sh`, and skips finished steps unless `FORCE=1`;
  - every failed, interrupted or incomplete run (a declared output never written) still gets a finished provenance record marked `failed`, and no `.done`;
  - before running, a step's `results/` and `data/interim/` folders are emptied;
  - an unknown `param` key stops the step even when used inline;
  - `in_env` sources each environment's activation hooks; `ANT_CONDA_ENVS` points to environments installed outside the conda base;
  - helpers are in `scripts/lib/common.sh` and `scripts/lib/antpipe/` (Python standard library);
  - `scripts/_template/` is the starting point for a new step.
- **`s00_preparation`:** Rafael's inventory, reference and URL-check scripts, moved from `scripts/inventory/` and `scripts/references/`. Its first provenance record is committed (`logs/s00_preparation/20261117T173335Z`).
- **Quality gates:**
  - a pytest suite of 35 tests, covering the helpers, the runner (including failed, interrupted and incomplete runs), the step layout, the byte-identical `s00` rebuild and Markdown links;
  - pre-commit hooks (ruff, ShellCheck, whitespace, YAML/TOML, a 2 MB file limit);
  - `make check` and GitHub Actions CI;
  - a PR checklist template and [CONTRIBUTING.md](../.github/CONTRIBUTING.md).
- **Licences and citation:** [LICENSE](../LICENSE) (MIT, code), [LICENSE-docs](../LICENSE-docs) (CC BY 4.0, docs and derived tables) and [CITATION.cff](../CITATION.cff), with authors João Moutinho, Rafael Correia and Renata Costa.

### Decided
- Strands are not assigned to owners; the group picks up issues as work proceeds.

### Changed
- **Issues:** all 20 open issues now name their step folder (`scripts/sNN_<name>/`) and `params.toml` table, and link the design system. #1 drops the owner-assignment note. #13 uses the design-system raw-data layout and checksum manifest. #31's BUSCO command passes `--datasets_version odb10`.
- **Environments are separate from docs:**
  - specifications, lock files and the Notung fetcher moved to [envs/](../envs/), and the setup guide to [docs/environments.md](environments.md);
  - new `ant-py` environment for running steps, Python logic, tests and linting: Python 3.13, pandas 3.1.1, Biopython 1.88, pytest 9.2.0, ruff 0.17.5, ShellCheck 0.11.0, pre-commit 4.7.0.
- `analysis/test_run/` retired: step READMEs and provenance records replace run notes.
- The branch and PR rules moved from the README to CONTRIBUTING.md.
- Rafael's s00 scripts were reformatted by ruff. A rebuild still produces byte-identical tables (`tests/test_s00_reproducible.py`).

### Fixed
- Broken relative links in `docs/reports/README.md` and `data/README.md`, found by the new link test.

## 2026-11-16

### Added: software environments
- **Software environments** ([docs/environments.md](environments.md); files now in `envs/`): four conda environments, split by purpose, with exact versions agreed with João.

  | Environment | Contents |
  | --- | --- |
  | `ant-phylo` | NCBI Datasets 18.41.1, SeqKit 2.14.0, BLAST+ 2.17.0, HMMER 3.4, MAFFT 7.525, trimAl 1.5.1, IQ-TREE 2.4.0, MrBayes 3.2.9, ASTRAL-III 5.7.8, PAL2NAL 14, GeneRax 2.1.3, miniprot 0.18, OpenJDK |
  | `ant-busco` | BUSCO 6.1.0, used with `--datasets_version odb10` |
  | `ant-r` | R 4.5.3, ape 5.8.1, phangorn 2.12.1, phytools 2.5.2 |
  | `ant-signalp` | Python 3.10 base for a manual SignalP 6.0 install, which needs a licence |

  - Linux only.
  - Each environment has a `.yml` specification and an exact `linux-64` lock file.
  - All packages come from conda-forge and bioconda.
- `scripts/setup/fetch_notung.sh` downloads Notung 2.9.1.5 into `tools/notung/` and checks its SHA-256; `tools/` is ignored by Git.

### Decided: software (with João)
- IQ-TREE 2.4.0 rather than 3.x, and ASTRAL-III rather than ASTRAL-IV, to match the proposal's commands and citations.
- BUSCO gene set `hymenoptera_odb10` (server version 2024-01-08), for comparability with GAGA's published values. BUSCO 6 would default to odb12.
- SignalP 6.0 for the Step 3 secretion filter, installed by each user under their own academic licence.

### Checked: software
- Every tool reported its pinned version, and Notung ran on the environment's Java.
- BUSCO 6.1.0 accepts `--datasets_version odb10`.
- R loaded the three packages and computed a Robinson–Foulds distance.
- All four environments rebuilt from their lock files; test copies were removed.
- A fresh install took about 9 minutes and 4.6 GB.
- No biological data analysed yet; SignalP not installed.
- Found while testing: VS Code put another conda environment (`netsci`) first on the PATH of processes it starts, so BUSCO picked up the wrong Python. The fix is documented in the setup guide.

### Fixed: docs
- The README layout block now lists `environments/` and `reports/` under `docs/`, where they actually are.

### Decided
All three group members agree on the following.

- **The v2 proposal ([Ag5_ants_proposal_v2.pdf](proposals/Ag5_ants_proposal_v2.pdf)) is the project plan**, with the changes below. The PDF itself is not edited; [PDR.md](decision-record.md) records the plan as changed.
  - Steps 1–11 and their methods stay as written in the proposal. That includes reconciliation (Notung and GeneRax), genome checks of inferred losses, and ancestral-state reconstruction; these are core work, not optional extensions.
  - The outgroups stay as in the proposal: *Vespula vulgaris*, *Polistes canadensis*, *Apis mellifera* and *Nasonia vitripennis*. *Drosophila* is dropped.
- **Sampling: 56 ants**, combining the proposal's 31 RefSeq ants with Rafael's 38-ant GAGA sample. 13 ants are in both lists.
  - The 56 cover 12 subfamilies: Myrmicinae 20, Formicinae 11, Ponerinae 5, Dolichoderinae 4, Dorylinae 3, Pseudomyrmecinae 3, and 2 each for Amblyoponinae, Ectatomminae, Myrmeciinae and Proceratiinae, and 1 each for Leptanillinae and Paraponerinae.
  - Compared with the proposal, this adds six subfamilies, raises Dolichoderinae from 1 to 4 species, and raises Pseudomyrmecinae from 1 to 3.
- **Annotation source: GAGA wherever available.** 50 ants use the GAGA study annotations from ERDA. That is the 38 ants in Rafael's sample plus 12 proposal ants with GAGA datasets: NCBI-0003, -0004, -0006, -0013, -0015, -0016 and -0017, and GAGA-0199, -0223, -0224, -0510 and -0515.
  - 6 ants use RefSeq because GAGA has no dataset for them: *Temnothorax curvispinosus*, *Camponotus vicinus*, *Cataglyphis hispanica*, *Polyergus mexicanus*, *Prenolepis imparis* and *Pseudomyrmex gracilis*. The 4 outgroups also use RefSeq.
  - Reason: a single annotation pipeline for 50 of the 56 ants, so an absent gene is less likely to reflect pipeline differences.
  - This changes the proposal's "RefSeq only" data rule. Step 9 should note the 6 RefSeq ants as a second annotation source.
- **Gene families: Ag5 and PLA1 are the core; hyaluronidase and DPP-IV are an extension, taken up after the core is done.**
  - Ag5 and PLA1 go through all of Steps 3–11 with every method comparison.
  - Hyaluronidase and DPP-IV keep their validated references, ready for the extension: queries Api m 2 Q08169 and Ves v 3 B1A4F7, with supporting references P49370 and *Dinoponera* XP_014479089.1.
  - Domains to confirm in Step 3: CAP PF00188 for Ag5; Lipase PF00151 for PLA1; and, for the extension, Glyco_hydro_56 PF01630 for hyaluronidase and DPPIV_N PF00930 plus Peptidase_S9 PF00326 for DPP-IV.

### Checked
- The proposal's seed proteins match the references already validated in [data/references](../data/references/README.md) exactly:
  - Sol i 3, `NP_001291520.1` = UniProt P35778 (234 aa), recorded earlier as an alias.
  - *S. invicta* PLA1 precursor, `NP_001291510.1` = UniProt Q68KK0, Sol i 1 (346 aa); confirmed identical on 16 Nov.
- **13 ants appear in both the 38-ant GAGA sample and the proposal's 31 RefSeq ants.** Download links for these were already verified (see [download_manifest.tsv](../data/inventory/download_manifest.tsv)).
- **25 of the proposal's 31 ants are in GAGA's 163-genome inventory**, so they appear on the published dated tree used for the Step 7 comparison. GAGA lists *Mycetomoellerius zeteki* as NCBI-0015 under its older name, *Trachymyrmex zeteki*. The 6 that are not in the inventory: *Temnothorax curvispinosus*, *Camponotus vicinus*, *Cataglyphis hispanica*, *Polyergus mexicanus*, *Prenolepis imparis* and *Pseudomyrmex gracilis*.
- None of the 25 GAGA-only ants in the 38-ant sample has a RefSeq-annotated genome. Checked with the NCBI Datasets API on 16 Nov, filtering for RefSeq genomes with annotation; positive controls returned the expected *Pseudomyrmex*, *Cataglyphis* and *Camponotus* records.
- **The GAGA archive on ERDA is reachable again (#19).** On 16 Nov the share link, archive page and DOI all returned HTTP 200 in under 3 s; they had timed out on 5 Nov.
  - The archive's `01_Genome_and_annotations/` folder has one bundle per dataset (`<ID>_<species>.tar.gz`).
  - **All 38 proposed ants have a bundle**, and each returned HTTP 200 to a HEAD request; together about 5.2 GB.
  - Streaming and listing the *Myrmecia pilosula* bundle (GAGA-0517) showed: protein, CDS and gene annotation files, both in full and with one representative isoform per gene (`*_noparpse_representative.*`); the soft-masked genome; and the repeat annotation.
  - Nothing was downloaded into the repository.
  - Reran `scripts/inventory/check_inventory_urls.py`: **all 85 links in [url_checks.tsv](../data/inventory/url_checks.tsv) now work**, up from 83 on 5 Nov, and all 38 proposed ants have a genome download. The two ERDA rows changed from timed out to available; every other row changed only its check timestamp. The per-species bundles are not yet in the download manifest, so the script does not check them.
  - The archive also contains GAGA's orthogroups, species trees, BUSCO alignments and an orthology set that includes eight Apoidea outgroups (folders `04_Orthology` and `05_Phylogeny`).
- **GAGA re-annotated the NCBI genomes with its own pipeline; it did not repackage RefSeq.** Streamed the *Solenopsis invicta* bundle (NCBI-0002). Its annotation gene models come from GeMoMa, StringTie and AUGUSTUS, with GAGA's own gene IDs (`Sinv_g…`). So "GAGA wherever available" gives one annotation source for 50 ants.
- **GAGA's one-representative-isoform-per-gene files picked the wrong isoform for both core genes in *S. invicta*.** Aligned with EMBOSS `needle`:

  | Gene | Isoform in representative file | Isoform matching the reference | Longest isoform |
  | --- | --- | --- | --- |
  | Ag5 (Sol i 3) | `g12585_i1`, 198 aa (truncated) | `g12585_i2`, 234 aa, 98.3% identical to P35778 | `g12585_i2` |
  | PLA1 (Sol i 1) | `g04017_i1`, 577 aa (likely merged with neighbouring sequence) | `g04017_i3`, 346 aa, 100% identical to Q68KK0 | `g04017_i1` (wrong) |

  - Step 3 must therefore use the full GAGA protein set and choose isoforms by domain completeness and match to the reference, not by GAGA's representative file or by length alone. The proposal's "longest isoform per gene" rule would pick the wrong PLA1 model here.
  - One species was checked; the others are not yet.

### Still to update
- [config/taxa_selection.tsv](../config/taxa_selection.tsv) and the generated inventory tables still hold the 38-ant sample (to change in Step 1, #13). The 56-ant list is recorded only in [PDR.md](decision-record.md). `scripts/s00_preparation/build_gaga_inventory.py` checks the sample size, so changing the list also means changing that check.
- [download_manifest.tsv](../data/inventory/download_manifest.tsv) still has blank original-annotation fields, and the generated `study_protein_cds_gff_download_status` column still reads "direct file paths unverified". Add the bundle paths and checksums at download time (Step 1).
- Analysis status: no genomes downloaded, BUSCO not run, no searches run (software environments are now set up). In the proposal's timeline, Steps 1–2 (week 1) are outstanding.

### Updated
- Documentation now says the GAGA archive is reachable: [README.md](../README.md), [docs/development/gaga_inventory.md](development/gaga_inventory.md) (new section on the ERDA bundles, with the download URL pattern and contents), [data/README.md](../data/README.md), [data/inventory/README.md](../data/inventory/README.md) and `analysis/test_run/README.md` (retired 17 Nov).
- [PDR.md](decision-record.md), [README.md](../README.md), the [proposal note](proposals/README.md) and [config/families.tsv](../config/families.tsv) now describe the agreed scope: proposal v2, 56 ants with GAGA annotations where available, hymenopteran outgroups, and Ag5 and PLA1 as the core.
- The test-run guide and template, the workflow plan and the archived-candidates note give updated instructions. [data/inventory/README.md](../data/inventory/README.md), [data/references/README.md](../data/references/README.md) and [docs/development/gaga_inventory.md](development/gaga_inventory.md) get a dated scope note; their 5 Nov records of the 38-ant sample, six-ant pilot and *Drosophila* checks are kept as history.
- **Issue tree restructured around the proposal's Steps 1–11** (summary comment on #1):
  - #1 is now the project tracker.
  - Re-scoped: #4 (Steps 1–2 stage), #13 (Step 1, downloads), #14 (Step 3, homologs), #15 (Steps 4–5), #5 (Step 7 stage), and #16, #17 and #18 (Step 7a–c).
  - New: #31 (Step 2), #23 (Steps 3–6 stage), #24 (Step 6), #25 (Steps 8–9 stage), #26 (Step 8), #27 (Step 9), #28 (Steps 10–11 stage), #29 (sting coding), #30 (Steps 10–11 analysis), #32 (report) and #33 (extension).
  - [PDR.md](decision-record.md#work-tracking) maps each step to its issue; README, the test-run guide and the inventory docs point to the new issues.
- README.md gets a "Branches and pull requests" section (since 17 November in [CONTRIBUTING.md](../.github/CONTRIBUTING.md#branches-and-pull-requests)): every PR starts from `main`, one topic per PR, and merged branches are deleted on GitHub and locally. GitHub's automatic branch deletion needs the repository owner to enable it.

## 2026-11-05

### Added
- Project decision record, archived initial 14-ant RefSeq candidate shortlist with wasp/bee outgroups (`38d1f98`, Rafael).
- **GAGA inventory.** All 163 study datasets, matched to the dated reference tree and the orthology species list. Includes assembly statistics, the authors' protein BUSCO values and links to the NCBI projects. Proposed a 38-ant sample covering all 12 available subfamilies and a 6-ant pilot (`b088349`, `79b49c7`, `1a38a63`, Rafael). See [docs/development/gaga_inventory.md](development/gaga_inventory.md).
- **Download-link checks.** 83 of 85 links work. Every proposed ant has a working genome download, and 13 ants plus *Drosophila* have full protein, CDS, annotation and genome downloads. The two failures are the ERDA archive links (#19).
- **Reference proteins.** Four default search queries, one per family (Sol i 3 P35778, Sol i 1 Q68KK0, Api m 2 Q08169, Ves v 3 B1A4F7), plus four optional supporting references, with checksums and quality checks. Two incomplete or conflicting *Dinoponera* models are excluded and kept for audit (`132aa73`, Rafael). See [data/references/README.md](../data/references/README.md).
- Ad hoc pilot guide and run template; plan for a later modular Nextflow workflow (`3ed1718`, Rafael).
- Updated proposal v2, replacing v1 (still in Git history) (`9f99cdb`, João).

### Fixed
- Some genome fields had picked up CDS files, because `_cds_from_genomic.fna.gz` also ends in `_genomic.fna.gz`. Corrected the manifests, and the inventory script now rejects CDS or transcript files in genome fields (`1a38a63`).

### Changed
- Recorded how proposal v2 differs from the working decision record and left them for group review (`d1d798d`). Moved the documentation under `docs/` (`5edc6eb`, `1965b5b`).
