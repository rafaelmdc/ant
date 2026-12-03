# s08_reconciliation: Reconciliation (report step 8)

## Purpose
Places the duplications and losses of Ag5 and PLA1 on the branches of the species trees by gene-tree/species-tree reconciliation, and lists every inferred loss for the genome check (the proposal's reconciliation, [#26](https://github.com/rafaelmdc/ant/issues/26)).

## Inputs
- The protein-or-nucleotide test: `ml_nt.treefile` (the all-nucleotide gene tree), `ml_nt.iqtree` (its models) and `codon_gappyout.fna` per family.
- The species trees: the two rooted species trees (`rooted/concat.tre`, `rooted/astral.tre`) and `taxa.tsv`.
- `data/inventory/download_manifest.tsv` (the role of each dataset), `config/au_hypotheses.tsv` (the constraint) and the homologue search's `step9_queue.tsv`.

## Method
A branch of a species tree was identified by the species below it, so a branch found in both trees had one ID (`branches.py`). Species, branches and copies were given safe names inside the tools, and every result is in real names.

**Roots.** Each gene tree was rooted by the gene-tree step's rule (`gene_roots.py`). It was rooted on the outgroup copies when they formed one side of a split, and at its midpoint when that differed or the outgroup copies were split. When they were split, a tree constrained to have all ant copies in one clade (`rooting_constraint`) was inferred with IQ-TREE 2.4.0, with the partitioned models the protein-or-nucleotide test chose and the protein-or-nucleotide test's support settings (`s06_codon_signal.ufboot`, `alrt`), and compared with the ML tree by the AU test (`s05_gene_trees.au_replicates`, `au_alpha`). If not rejected, it was rooted on the outgroup copies and used too.

**Notung.** Notung 2.9.1.5 reconciled each rooted tree with each species tree, as it was and after rearrangement (`notung_costdup`, `notung_costloss`). A branch that passed both support thresholds (`s05_gene_trees.min_ufboot`, `min_alrt`) had weight 100 and any other 0, with `notung_threshold`; the root's branch always had 100. All optimal rearrangements Notung reported were kept, up to `notung_maxtrees`; the run stops above that.

**GeneRax.** GeneRax 2.1.3 (build `h103dbdd_1`) corrected and reconciled each family with each species tree under `generax_rec_model`, one model for all sites (`generax_model`), SPR search of radius `generax_spr_radius`, from the ML tree chosen by the protein-or-nucleotide test, seed `global.seed`. `parallel` runs went at once. The run stops if GeneRax discarded the family.

**Events.** Duplications, losses and copies per branch were read from Notung's and GeneRax's own tables and combined (`events.py`). The robust count of a branch is the lowest over Notung with rearrangement and GeneRax, both species trees, every root and every optimum; a branch in only one species tree has 0. `depends_on` names why the highest count is above it.

## Decisions
The rules and their reasons are in the [decision record](../../docs/decision-record.md#reconciliation-rules-report-step-8-pipeline-s08). Also:

- GeneRax in its own environment, with a pinned build — the build in `ant-phylo` crashes, and changing that environment's lock file would invalidate the cached trees of the homologue search and the gene trees ([check](../../docs/reports/s08_reconciliation/checks/generax_build.md)).
- The root's branch is never rearranged — Notung otherwise moves a weakly supported root to reduce events.
- Notung's and GeneRax's own event tables are used, not a third count — GeneRax's reconciliation is its likelihood solution, which an LCA count need not give.

## Outputs
In `results/s08_reconciliation/`:

- `branches.tsv`: each branch, its label, the trees that hold it and the species below it.
- `events.tsv`: duplications, losses and copies per family, method, mode (`raw`, `rearranged`, `joint`), species tree, root, optimum and branch.
- `robust.tsv`: per family, event and branch, the robust and highest counts and what they depend on.
- `copy_numbers.tsv`: the lowest and highest copy number at the end of each branch.
- `totals.tsv`: totals per analysis, with the number of optima.
- `losses_to_verify.tsv`: every inferred loss, with each species below its branch (the genome check).
- `<family>/roots.tsv`, `au.tsv`, `constrained.treefile`, `rooted_*.nwk`, `notung_*.nwk`, `generax_*.nwk`.

## Run
`make s08`, then `make checks-s08`, `make summary-s08` (the report's summary tables) and `make fig-s3`. `make generax-build-s08` checks the GeneRax builds, and `make duplication-identity-s08` (post hoc) whether the analyses duplicate the same copies.
