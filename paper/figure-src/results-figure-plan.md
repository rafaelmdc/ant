# ANT Results figure plan

Updated 1 December 2026. This version replaces the first plan (Codex, 30 November). It follows the Results of the report draft (pp. 18–35 of `ant pain-per.pdf`), maps each Results subsection to the figures that now exist in this folder, and lists what is still missing.

Every v2 figure is drawn by a script in its folder from the committed ANT tables (`../ant/docs/reports/`). Each script recomputes its numbers and stops with an error if they no longer match the Results text. All v2 figures share one house style, defined in [`shared/figstyle.py`](shared/figstyle.py): Liberation Sans (metric-compatible with Arial) at 5.5, 6.5 and 8.5 pt, 160 mm wide, bold lower-case panel letters, no titles inside the figure, and one red accent reserved for the venom-allergen proteins.

## 1. Figure index

Folders are numbered in report order (renamed on 1 December 2026). Each `figure-N/` holds the script `draw_figure_N.py`, the outputs `figure-N.pdf/.svg/.png`, an A4 proof and `caption.txt`. The Codex drafts are kept in `archive/codex-drafts/`.

| Figure | File | What it shows | Replaces in the report PDF | Size (mm) |
|---|---|---|---|---|
| Fig. 1 | [figure-1/figure-1.pdf](../figures/figure-1.pdf) | a: Ag5 and PLA1 copies per species on the species tree. b: the split that defines each family, with candidates inside and outside. c: GAGA vs RefSeq agreement, per locus. | Fig. 1 (two circular homologue trees, p. 19) | 160 × 143 |
| Fig. 2 | [figure-2/figure-2.pdf](../figures/figure-2.pdf) | a: concatenated tree collapsed to subfamilies, with gCF on every backbone branch. b: the two disputed regions (poneroids, base of Myrmicinae), concatenated vs coalescent. c: gCF of all 57 branches against support. | Fig. 2 (two full species trees, p. 21) | 160 × 114 |
| Fig. 3 | [figure-3/figure-3.pdf](../figures/figure-3.pdf) | a: support for key groupings across five trees per family. b: all AU tests. c: Ag5 rooting, ML vs ant-constrained tree. d: ant and wasp PLA1 lineages. | The second "Fig. 2" (two full gene trees, p. 23; the PDF numbers two figures as 2) | 160 × 142 |
| Fig. 4 | [figure-4/figure-4.pdf](../figures/figure-4.pdf) | a: saturation of codon positions, including the pairs too saturated to correct. b: duplications and losses needed by each data type's tree. | Fig. 3 (p. 25) | 160 × 99 |
| Fig. 5 | [figure-5/figure-5.pdf](../figures/figure-5.pdf) | a: robust duplications and losses on mirrored Ag5 and PLA1 trees, with the genome verdict of each loss. b: totals. | Figs. 4 and 5 (pp. 27, 29), merged because they repeat the same tree | 160 × 179 |
| Fig. 6 | [figure-6/figure-6.pdf](../figures/figure-6.pdf) | a: robust events before and after adding the four missed copies (formicine stem unchanged: 3 losses). b: share of copies in tandem clusters, and of neighbouring pairs that are sister copies. | Nothing (prose only, p. 29–30) | 160 × 52 |
| Fig. 7 | [figure-7/figure-7.pdf](../figures/figure-7.pdf) | a: reconstructed sting states on the ant tree, with tip codes and their evidence level, venom chemistry and copy counts. b: gene events on the branches where the traits changed. c: verified-loss rate on those branches vs all internal branches. d: number of sting changes with all codes vs species-level codes only. | "Figure X" (p. 32), and the main-text role of Figs. S6–S7 (pp. 33–34) | 160 × 137 |

The Codex drafts are superseded by the v2 versions and kept in `archive/codex-drafts/`. The audits that led to the redesigns are summarised in section 4.

## 2. Coverage of the Results, subsection by subsection

Status: **covered** means a v2 panel carries the claim. **Partial** means part of it is shown. **Gap** means it is prose only, or the report's figure for it has not been redone.

| Results subsection (PDF page) | Claim (heading) | Key numbers in the text | v2 coverage | Status | What is missing / recommendation | Data |
|---|---|---|---|---|---|---|
| Homologue identification (p. 18–20) | Ag5 is absent from every formicine annotation; PLA1 is nearly universal | 128 Ag5 / 108 PLA1 copies; Ag5 in 44 of 56 ants, PLA1 in 54; median 2 (max 13, *Leptanilla*) vs 1 (max 6, *Vollenhovia*); 54% / 88% of candidates outside the family; defining split UFBoot 97 / SH-like 1.0 | Fig. 1a (copies per species), 1b (defining split with counts and anchors) | Covered | The 18 whole-family absences (deletion / pseudogene / unresolved, Table 1) could mark the dashes in Fig. 1a: gap G4 | `s03_homologs/tables/copy_number.tsv`, `figures/fig_s1/*_tips.tsv`, `gene_sets/*/exploratory.treefile` |
| Annotation disagreement and gene names (p. 20) | Annotations disagree on a third of loci, and gene names do not track family membership | 15 of 41 loci differ (9 RefSeq-only, 4 GAGA-only, 1 split, 1 merged); counts agree 18 of 26 (all 13 ants) or 14 of 20 (10 shared assemblies); names: 34 of 100 Ag5, 46 of 115 PLA1 | Fig. 1c (locus matrix; *Monomorium* row = equal counts, no locus shared) | Covered (gene names: text and Table S5) | The text's "18 of 26" uses all 13 ants, while Fig. 1c uses the 10 shared assemblies (14 of 20): align the text. Genome verdicts on the 15 disputed loci (6 GAGA right, 1 RefSeq, 8 unresolved, p. 30) could be added to the glyphs: gap G5 | `s03_homologs/tables/locus_comparison.tsv`, `annotation_comparison.tsv`; `s09_loss_verification/tables/comparison.tsv` |
| Species tree inference (p. 21–22) | The two species trees agree except among the poneroids and at the base of Myrmicinae | 53 of 57 branches agree; 2 branches differ from GAGA; disputed groupings in 12–27% of gene trees; 26 of 57 branches in fewer than half of gene trees; Pseudomyrmecinae + Myrmeciinae 22%; bee + wasps 38% | Fig. 2a (backbone with gCF; disputed branches dashed), 2b (both disputed regions in both trees), 2c (26 of 57 branches below 50% gCF, most with SH-aLRT 100) | Covered (G1 done) | Full trees with every label go to the supplement | `s07_species_tree/trees/*.tre`, `tables/concordance_*.tsv`, `comparison.tsv`, `conflicts.tsv` |
| Gene tree inference (p. 22–23) | PLA1 gives a stable gene tree, Ag5 a fragile one | 40 of 125 vs 53 of 105 branches robust; RF 0.42–0.62 vs 0.16–0.35; 120 vs 258 alignment columns; Bayesian runs agree on 84 of 93 robust nodes | Fig. 3a (support matrix for key groupings; robust counts in the row headers) | Covered | – | `s05_gene_trees/tables/*/robust_nodes.tsv`, `rf.tsv` |
| Rooting and the AU tests (p. 23–24) | Ag5's root is uncertain, and ant and wasp venom PLA1 belong to separate lineages | AU p = 0.42 (ant monophyly), Dorylinae p = 0.013 (not after correction), Sol i 3 lineage p = 0.18, Ves v 1 in Sol i 1 lineage p = 3 × 10⁻³⁸; 101 ant PLA1 copies in one robust clade | Fig. 3b (all 15 AU tests), 3c (both Ag5 roots), 3d (PLA1 lineages) | Covered | The figure shows that the *Nasonia* copies also sit among the ant copies (SH-aLRT 6.4). The text mentions only Ves v 5: add a clause | `s05_gene_trees/tables/*/au.tsv`, `trees/*/rooted_*.treefile` |
| Protein vs nucleotide signal (p. 24–26) | Nucleotide trees fit the species tree at least as well as protein trees, despite saturation | 29% / 19% of between-subfamily pairs too saturated to correct, vs 2–3% within; share 0.554 vs 0.559 (Ag5, a tie) and 0.37 vs 0.39 (PLA1); events 249 vs 273 and 142 vs 183 | Fig. 4a (saturation, with the uncorrectable pairs), 4b (duplications + losses per data type) | Covered | – | `s06_codon_signal/figures/fig_4/saturation_*.tsv`, `tables/comparison.tsv` |
| Gene tree–species tree reconciliation (p. 26–28) | Most duplications are species-specific, and Ag5 was lost on the branch leading to Formicinae | robust: Ag5 48 dup (42 terminal), 31 losses; PLA1 24 (19), 19; rearrangement removes 28–33% of duplications and 66–78% of losses; *Leptanilla* 12; 2 deepest Ag5 duplications not established | Fig. 5a (events on both trees; open squares for the 2 unsettled duplications), 5b (totals) | Covered | Ancestral copy numbers (1 or 2 Ag5 in the first ant) are text only, which is fine | `s08_reconciliation/tables/robust.tsv`, `branches.tsv`, `copy_numbers.tsv`, `rearrangement.tsv` |
| Losses supported by the genome (p. 28–29) | – | 35 of 50 robust losses supported, 0 refuted; Ag5 25 of 31, PLA1 10 of 19; formicine stem 2 supported + 1 unresolved; search sensitivity 127/128 and 108/108; 3 doubtful losses (*Tetraponera*, 2 attine PLA1) | Fig. 5a (filled vs open circles), 5b, formicine-stem line; caption names *Tetraponera* | Covered | Whole-family absences (Table 1): gap G4 | `s09_loss_verification/tables/branch_verdicts.tsv`, `absences.tsv` |
| Missed copies and the reanalysis (p. 29–30) | – | 4 missed copies; rerun Ag5 48→54 dup, 31→38 losses; PLA1 24→30, 19→21; formicine stem keeps 3 (max 4); tandem clusters 82/128 Ag5 copies in 28 clusters vs 33/108 in 13; neighbours sister in 14 of 54 vs 5 of 20 pairs | Fig. 6a (before/after with the branches changed; formicine stem 3 → 3), 6b (tandem clusters, sister neighbours) | Covered (G2, G3 done) | – | `s09_loss_verification/tables/rerun/*.tsv`, `clusters.tsv`, `positions.tsv`, `missed_copies.tsv` |
| Sting and venom states (p. 30–31) | – | sting known for 49 of 56 (24 at species level), chemistry for 25 (17); 11 formicines stingless, 10 with formic acid; 7 reduced, only *M. pharaonis* at species level | Fig. 7a (tip codes: filled = species level, outlined = congener or subfamily; split = ambiguous) | Covered | – | `s10_trait_evolution/tables/review.tsv` |
| Ancestral states (p. 31–32) | – | ancestral sting functional (0.993), protein venom (0.994); formicine stem lost (0.998) + formic acid (0.999); reductions 4 (3–5), 2 (1–3) with species-level codes; AIC 44.53 vs 44.45 | Fig. 7a (sting painted on the tree), 7b (changes per branch), 7d (counts under both code sets) | Partial | Venom-chemistry ancestral states are shown only at the tips and on the changed branches, not painted on the tree. Keep the full pie trees (sting and chemistry) in the supplement | `s10b_ancestral_states/tables/nodes_*.tsv`, `counts.tsv` |
| Gene events where the sting and venom changed (p. 32–33) | – | 3 internal sting changes each carry a verified Ag5 loss; 7 of 54 internal branches overall; PLA1 2 of 54; *Dorylus* PLA1 loss | Fig. 7b (signed event counts per changed branch), 7c (3 of 3 vs 7 of 54) | Covered | – | `s11_synthesis/tables/trait_branches.tsv`, `baseline.tsv` |
| Synthesis: Ag5 against PLA1 (p. 34–35) | – | no formicine has Ag5, every formicine has 1–3 PLA1; verified losses in both families on the same 5 branches (3 attine) | Fig. 7a (formicine copies), Fig. 5a (both families' losses) | Partial | The 5 shared-loss branches are visible in Fig. 5a but not marked: gap G6 | `s11_synthesis/tables/shared_losses.tsv`, `formicine_copies.tsv` |
| Robustness of conclusions (p. 35) | Five of the eight conclusions hold under every method choice | C1–C7b, 3 depend on a choice (gene set, evidence level) | Table 2 (text) | Table | Keep as a table. A figure would need a per-check matrix that the tables do not record (`conclusions.tsv` gives holds/depends and a free-text dependency). Gap G7 is optional | `s11_synthesis/tables/conclusions.tsv`, `table2_methods.tsv` |

## 3. Gaps, in priority order

| Gap | What | Why it matters | Proposed display | Effort |
|---|---|---|---|---|
| ~~G1~~ (done: Fig. 2) | Species-tree figure | The report's Fig. 2 is two giant trees: readers have to hunt for the 4 disputed branches, and the important point (high support, low gene concordance) is buried | a: the concatenated tree collapsed to subfamilies, with the disputed branches marked and gCF as a number on each backbone branch. b: the two disputed regions (poneroids, base of Myrmicinae) as small paired cladograms, concatenated vs ASTRAL, with gCF. c: gCF for all 57 branches as a dot strip with the 50% line, showing that 26 fall below it. Full trees go to the supplement | Medium |
| ~~G2~~ (done: Fig. 6a) | Reanalysis with the missed copies | The total counts change (Ag5 losses 31→38), but the formicine result does not. That is a robustness point readers should see | A compact before/after (dumbbell) panel for duplications and losses per family, with the added losses drawn open and labelled "not genome-checked", and a formicine-stem row showing 3 → 3. Could join Fig. 5 as panel c | Small |
| ~~G3~~ (done: Fig. 6b) | Tandem clustering | A biological result (Ag5 copies cluster more: 82/128 vs 33/108) with no display, which supports birth-and-death evolution | Panel: share of copies in tandem clusters per family (bars), plus neighbour pairs that are sister in the gene tree (14/54 vs 5/20). Could go with G2 in a small "genome checks" figure, or as Fig. 5c | Small |
| ~~G4~~ (done: Fig. 1a symbols ×, ψ, ?) | Whole-family absences | Fig. 1a shows absences as dashes, but not whether the genome confirms them (11 deletions, 1 pseudogene, 6 unresolved) | Replace each dash in Fig. 1a with a symbol for its class (deletion / pseudogene / unresolved) and add it to the legend | Small |
| ~~G5~~ (done: summary line in Fig. 1c and caption; per-locus marks would not fit the 10-locus *Wasmannia* row) | Genome verdict on annotation disagreements | Fig. 1c shows that the annotations disagree; the genome later sides with GAGA at 6 loci and RefSeq at 1 | Mark each disputed locus glyph in Fig. 1c with its verdict | Small |
| ~~G6~~ (done: grey halos in Fig. 5a) | Shared-loss branches | One of the five robust conclusions (C7a) is not marked anywhere | Mark the 5 branches in Fig. 5a, for example a small tick in the species column of the rows they lead to | Small |
| **G7** (optional) | Robustness of conclusions | Table 2 works as a table | Keep Table 2, typeset in the house style | – |

## 4. Design decisions in the v2 figures (why they differ from the report and the first plan)

- **Reduced trees must be honest.** Where a tree is simplified, whole clades are collapsed with their copy counts. Tips are never silently dropped. Codex's first Fig. 2a kept 11 of 128 Ag5 copies and made *Nasonia* look like the sister of Sol i 3. Fig. 3c keeps every branch on the path to a named copy and collapses the rest.
- **Support is shown as categories and numbers, not decimals on every branch.** Robust / not robust is the report's own definition (UFBoot ≥ 95, SH-aLRT ≥ 80, present in MrBayes and NJ).
- **One scope per number.** Fig. 1 counts the 60 sampled species, as the text does. The first draft used all 73 proteomes (151 / 138).
- **Ties are drawn as ties.** Fig. 4b shows events per data type on a zero-based axis. The Ag5 nucleotide choice is labelled as a tie broken by the pre-set rule.
- **Saturated pairs are shown, not dropped.** Fig. 4a plots the 2,328 Ag5 and 1,052 PLA1 pairs that are too saturated to correct.
- **Repeated trees are merged.** The report draws the same species tree in Figs. 2, 4, 5, X, S6 and S7. v2 uses one row order (Fig. 1a) everywhere. Events and verdicts share one tree (Fig. 5), and traits and events share another (Fig. 7).
- **Evidence level is visible.** Fig. 6a distinguishes species-level codes from congener or subfamily codes, because three of the four reductions rest on the latter.
- **No titles inside the figure.** The message of each panel is the first sentence of its caption. Panels carry only axis labels with units, column headers and keys.
- **Compared proportions get 95% Wilson intervals** (Fig. 6b, Fig. 7c). The tandem-clustering contrast is tested within species (Wilcoxon signed-rank over the 18 species with at least two copies of each family: Ag5 more clustered in 13, PLA1 in 1, 4 ties, p = 0.0025). Both families share each assembly, so contiguity cancels out, and each species counts once. A Fisher's exact test on pooled copies was considered and dropped as pseudoreplication. The sister-neighbour comparison has no test (no difference; the intervals show it). Fig. 7c deliberately has no test: the Results call the coincidence of sting changes and Ag5 losses descriptive, the formicine loss lies on the stem by construction, and the three branches are not independent.
- **Scale bars where size encodes a count** (Fig. 1b wedge width: 100 candidates).
- **One meaning per symbol within a figure.** In Fig. 7, venom chemistry keeps ● ▲ ◆ ✕, so gene events are written as signed counts (+1, −3) instead of circles.

## 5. Text changes the figures require

- **Renumber all citations** after the numbering is agreed: the PDF has two "Fig. 2"s, a "Figure X", a "Fig. SX" and "Fig. 3" for the ancestral sting (p. 31). There are also two "Table 1"s (reference proteins, p. 6, and absences, p. 42).
- **Copy-count agreement:** "Of the 26 counts, 18 agree" (all 13 ants) vs Fig. 1c's 14 of 20 (shared assemblies). Use one scope.
- **Ag5 rooting:** the text says only Ves v 5 sits among the ant copies. In the ML tree the *Nasonia* clade also does (sister to an ectatommine copy, SH-aLRT 6.4).
- **Figure 5 caption:** say that the verdicts are the primary ones, and that the *Tetraponera* loss is doubtful (already in the v2 caption).
- **Species-level labels in Fig. 1a** come from the data table ("*Lasius flavus* s1", "*Myrmecia croslandi* 2n=4"). Decide whether to print plain binomials.

## 6. Reproducing the figures

```
python figure-1/draw_figure_1.py
python figure-2/draw_figure_2.py
python figure-3/draw_figure_3.py
python figure-4/draw_figure_4.py
python figure-5/draw_figure_5.py
python figure-6/draw_figure_6.py
python figure-7/draw_figure_7.py
```

Each script writes PDF (embedded fonts), SVG, PNG at 600 dpi, an A4 proof with the caption, and `caption.txt`. They need Python 3 with Biopython and Matplotlib, and read the sibling `../ant` repository.

## 7. Methods figures and table (folders `methods-1` to `methods-4`)

The Methods (pp. 6–18) are 13 pages of prose with no figure. The audit found the content careful and consistent with the step outputs, but the shape of the analysis is hard to see. Benchmarks: Sharma et al. 2018 (*Nat. Commun.*, Fig. 1: pipeline steps with what each filter removes), Koludarov et al. 2023 (*BMC Biol.*, Fig. 1: data flow with counts) and Emms & Kelly 2019 (*Genome Biol.*, Fig. 1: why a tree beats similarity). Each item below is drawn from the committed tables, and its script stops with an error if a count no longer matches the text.

| Folder | What | Proposed place |
|---|---|---|
| [methods-1](../figures/methods-1.pdf) | Analysis overview: twelve numbered steps in Methods order, in four columns read top to bottom (data and gene families, trees, gene events, traits and synthesis), one key result per step, side inputs written as "uses 5, 7" instead of crossing arrows, and tags at the four points where only agreement across alternatives is kept | Fig. 1 of the paper (the user's call; the folder name stays `methods-1`) |
| [methods-2](../figures/methods-2.pdf) | Candidate funnel: proteins remaining after each filter, Ag5 and PLA1 on one scale (1,353 / 2,918 hits → 338 / 1,031 candidates → 151 / 138 members → 128 / 108 in the gene sets), from the step-3 decision log | Methods, homologue identification |
| [methods-3](../figures/methods-3.pdf) | Loss verdicts. a: the three locus classes drawn as gene models against the query protein (intact 4; broken by a frameshift or premature stop 56; unresolved, partial or next to an assembly gap, 160). b: the verdict rule as a ruled table, applied in order over every species below the loss branch, with robust-loss counts (refuted 0 / 0, unresolved 6 / 9, supported 25 / 10) and the whole-family absences | Methods, validation of inferred losses |
| [methods-4](methods-4/key-resources.md) | Key resources table: every tool, version, use and reference; versions checked against the pinned environments (`key-resources.tsv`/`.md` to paste; `methods-4.pdf` preview) | Methods, software and reproducibility |

Methods text changes found by the audit:

- **Multiple testing:** say whether the AU tests were corrected (the Results mention that the Dorylinae rejection would not survive correction for seven tests).
- **Placeholders:** "(Table S?)" in signal-peptide prediction; "[repository URL]".
- **Cross-references to sections that do not exist:** "see Family definition" (heading: *Phylogenetic delimitation of gene families*); "see Isoform selection" (*Representative isoform selection*).
- **New statistic:** add the within-species Wilcoxon signed-rank comparison of tandem clustering to *Search sensitivity, gene positions and reanalysis* (used in Fig. 6b).
- **FastTree version:** "FastTree 2" ran as 2.2.0.
- **Unresolved losses:** "were not interpreted" — Fig. 7b shows them, labelled; consider "shown but not interpreted".
- **Typography:** Google Docs bullet headings (●/○) instead of numbered headings; Table 1 columns too narrow (accessions wrap).
