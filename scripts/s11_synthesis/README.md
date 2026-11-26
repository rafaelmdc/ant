# s11_synthesis

## Purpose
Does the Ag5 pattern repeat in PLA1, and which conclusions hold under every method choice (Table 2)? This is proposal Step 11. It runs no new analysis: it combines the results of Steps 7–10b.

## Inputs
- Step 8: `robust.tsv` (robust duplications), `copy_numbers.tsv` and `branches.tsv` (species-tree branches by the ants below them).
- Step 9: `branch_verdicts.tsv` (robust, verified, refuted and unresolved losses per branch).
- Step 10: the sting and chemistry tip matrices. Step 10b: the main runs' `nodes.tsv` and `agreement.tsv`.
- Step 7: `taxa.tsv`. `config/table2_methods.tsv`: the proposal's method comparisons (§6), each with the finding of its step report.

## Method
Events were Step 8's robust duplications (the lowest count over Notung and GeneRax, both species trees and every root) and Step 9's verified losses; only verified losses were interpreted, as the proposal's decision rule says (`synthesis.py`). For each family the totals were summed over branches, and the branches with a verified loss in both families were listed. A branch was taken as a change of the sting or of venom chemistry when the top state at its end in Step 10b's main run differed from the state at its start. At a tip the coded state was used, and only when it is a single state. Each change branch carries its end node's tier, and the Ag5 and PLA1 events on it. Each formicine's lowest copy number of each family came from Step 8.

The conclusions (C1–C7) were each marked *yes* when they hold under every analysis the project ran, and otherwise *depends*, naming the choice. Robust counts hold by construction. A conclusion on the sting holds when every Step 10b check agrees with the main run (`agreement.tsv`). Table 2's method rows are copied from `config/table2_methods.tsv`, whose findings are taken from the step reports.

## Decisions
- Only verified losses are interpreted — the proposal's decision rule for Step 9.
- No statistical test — the sample holds one loss and about four reductions of the sting (PDR, interpretation limits).
- A change branch keeps its node's tier — an unresolved change is never reported as a fact.
- Table 2's method findings are curated text with a report per row — they summarise each step report; their numbers are checked by the report's tests.

## Outputs
In `results/s11_synthesis/`:

- `totals.tsv`: per family, robust duplications and robust, verified, refuted and unresolved losses.
- `shared_losses.tsv`: branches with a verified loss in both families.
- `trait_branches.tsv`: each branch where the sting or chemistry changes, with its tier and the Ag5 and PLA1 events on it.
- `formicine_copies.tsv`: each formicine's lowest Ag5 and PLA1 copy number.
- `conclusions.tsv`: C1–C7 with *holds* (`yes` or `depends`), what they depend on, and the evidence.
- `table2_methods.tsv`: the method comparisons and their findings.

## Run
`make s11`.
