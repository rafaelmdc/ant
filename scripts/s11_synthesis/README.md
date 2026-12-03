# s11_synthesis: Synthesis (report step 12)

## Purpose
Does the Ag5 pattern repeat in PLA1, and which conclusions hold under every method choice (Table 2)? This is the proposal's synthesis. It runs no new analysis: it combines the results of the species trees, reconciliation, the genome check, the trait coding and the ancestral-state reconstruction.

## Inputs
- Reconciliation: `robust.tsv` (robust duplications), `copy_numbers.tsv` and `branches.tsv` (species-tree branches by the ants below them).
- The genome check: `branch_verdicts.tsv` (robust, verified, refuted and unresolved losses per branch), `losses.tsv` (each species' status below a loss), and the triggered rerun's `comparison.tsv`.
- The trait coding: the sting and chemistry tip matrices. The ancestral-state reconstruction: the main runs' `nodes.tsv` and `agreement.tsv`.
- The species trees: `taxa.tsv`; `config/taxa_selection.tsv` (species names of the RefSeq comparison genomes). `config/table2_methods.tsv`: the proposal's method comparisons (§6), each with the finding of its step report.

## Method
Events were reconciliation's robust duplications (the lowest count over Notung and GeneRax, both species trees and every root) and the genome check's verified losses; only verified losses were interpreted, as the proposal's decision rule says (`synthesis.py`). For each family the totals were summed over branches, and the branches with a verified loss in both families were listed. A branch was taken as a change of the sting or of venom chemistry when the top state at its end in the ancestral-state reconstruction's main run differed from the state at its start. At a tip the coded state was used, and only when it is a single state. Each change branch carries the weaker of its two ends' tiers (a coded tip counts as strongly supported), and the Ag5 and PLA1 duplications and robust and verified losses on it. As a baseline, the ant branches of the ancestral-state reconstruction's tree (54 inner branches below the root, and the tips) were counted with and without a verified loss of each family. Each formicine's lowest copy number of each family came from reconciliation.

The conclusions (C1–C7b) were each marked *yes* when they hold under every analysis the project ran, and otherwise *depends*, naming the choice. Robust counts hold by construction. A conclusion on the sting holds when every check of the ancestral-state reconstruction agrees with the main run (`agreement.tsv`). The genome check applies only to the main gene sets: the triggered rerun's added losses were not checked, so a conclusion on verified losses depends on the gene set. Table 2's method rows are copied from `config/table2_methods.tsv`, whose findings are taken from the step reports.

## Decisions
- Only verified losses are interpreted — the proposal's decision rule for the genome check.
- No statistical test — the sample holds one loss and about four reductions of the sting (PDR, interpretation limits).
- A change branch keeps the weaker of its two ends' tiers — an equivocal change is never reported as a fact.
- Table 2's method findings are curated text with a report per row — they summarise each step report. The report's tests check that the table matches the curated file; the numbers were checked by hand against each step report in the final review (26 November 2026), not by a test.

## Outputs
In `results/s11_synthesis/`:

- `totals.tsv`: per family, robust duplications and robust, verified, refuted and unresolved losses.
- `shared_losses.tsv`: branches with a verified loss in both families.
- `trait_branches.tsv`: each branch where the sting or chemistry changes, with its tier and the Ag5 and PLA1 events on it.
- `baseline.tsv`: per family, the ant branches (inner and tips) and how many carry a verified loss.
- `formicine_copies.tsv`: each formicine's lowest Ag5 and PLA1 copy number.
- `conclusions.tsv`: C1–C7b with *holds* (`yes` or `depends`), what they depend on, and the evidence.
- `table2_methods.tsv`: the method comparisons and their findings.

## Run
`make s11`.
