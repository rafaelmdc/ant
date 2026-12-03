# s10b_ancestral_states: Ancestral states (report step 11)

## Purpose
How many times, and where, the sting was reduced or lost in the 56 sampled ants, and how venom chemistry changed: ancestral states reconstructed on the species tree from the tip states of the trait coding. This is the proposal's trait coding, part 2; part 1 (the tip states) is `s10_trait_evolution`.

## Inputs
- The trait coding: the tip-probability matrices `sting_matrix.tsv`, `chemistry_matrix.tsv` and their species-only versions.
- The species trees: the rooted concatenated tree (`rooted/concat.tre`), the ASTRAL tree (`astral.tre`), the gene alignments (`alignments/`) and the 200 genes of the concatenation (`concat_genes.txt`).
- Reconciliation: `branches.tsv`, to name each node by its species-tree branch.
- `config/taxa_selection.tsv` (the four outgroups, by `role`).

## Method
**Trees.** Each tree was rooted on the four outgroups, which were then pruned, leaving the 56 ants; the outgroups have no sourced state. The main tree was the concatenated tree with its substitution lengths. For the ASTRAL check, the species-tree step's 200-gene supermatrix was rebuilt from its alignments in the same gene order (`genes.py supermatrix`), and IQ-TREE 2.4.0 estimated substitution lengths on the fixed ASTRAL topology (`-te`) under the species-tree step's model (`s07_species_tree.concat_model`), with `iqtree_threads` threads and seed `global.seed`.

**Tips.** Each tip row of the trait coding matrices was divided by its maximum, so that every possible state of a tip is 1 (`prepare.py`): an `unknown` tip allows every state and a two-state tip both of its states.

**Models.** In R 4.5.3, phytools 2.5-2 (`fitMk`) fitted Mk models to each run: for the sting equal rates (ER), all rates different (ARD) and an ordered model (functional ↔ reduced ↔ lost, one shared rate, no direct functional ↔ lost change); for chemistry ER and ARD. Each fit was the best likelihood of the default start and `fit_starts` random starts. The root was given equal probabilities, or fixed as `functional` in the root check. The model with the lowest AIC was selected; among models within `aic_tie` units of it, the one with fewest parameters, then the lowest AIC. A fit is flagged when the optimiser did not converge or a rate is at a bound.

**States.** The exact marginal probabilities of each inner node came from the selected fit (`ancr`). A node's state is strongly supported at a probability of at least `strong`, most likely from `likely` to below `strong`, and the node is equivocal below `likely` (`nodes.py`). `stochastic_maps` stochastic maps were drawn from the selected fit, with its rates and root (`simmap`, seed `global.seed`); they give each node's share of maps and the changes along each branch.

**Counts.** In each map, every kind of change was counted (`counts.py`). A loss is any change into `lost`, a reduction a change from `functional` to `reduced`, and a stepping stone a reduction followed by a loss on the same branch. Changes on the branch to a tip without one known state were counted apart (`excluded`), since the map's state there is the model's guess. Each count is given as the median and 95% interval (2.5% and 97.5% quantiles) over the maps.

**Parsimony.** phangorn 2.12.1 reconstructed the most-parsimonious states (Sankoff, `ancestral.pars` with `type = "MPR"`), with the ordered costs for the sting (functional ↔ lost costs 2) and equal costs for chemistry.

**Checks.** Each sting and chemistry main run was repeated with the species-level tips only and on the ASTRAL tree, and the sting run with the root fixed as `functional`; each refitted every model and selected by the same rule. A node agrees when the same state is strongly supported or most likely in the check; a node equivocal in the main run is not tested; a clade missing from the check's tree is "not in this tree". A count agrees when the main median lies inside the check's 95% interval.

## Decisions
The rules and their reasons are in the [decision record](../../docs/decision-record.md#ancestral-state-rules-report-step-11-pipeline-s10b), set before the step was run. Also:

- A separate step folder, `s10b` — the user's choice; the proposal-step numbering of the folders is kept.
- The supermatrix is rebuilt, not read from the species-tree step's `data/interim/` — a step does not read another's interim files, which a rerun of that step empties.
- The best of several starts per fit — one start can stop at a local optimum for ARD, which has 6 (sting) or 12 (chemistry) rates.
- The node tiers come from the exact marginal probabilities, not the share of maps — so that a tier does not depend on the seed.

## Outputs
In `results/s10b_ancestral_states/`:

- `inputs/`: the run table (`runs.tsv`), the rescaled tip matrices, the tips without one known state (`uncertain_*.txt`) and the outgroups.
- `astral_lengths.nwk`: the ASTRAL topology with substitution lengths.
- `<run>/` for each of the seven runs: `fits.tsv` (each model's parameters, lnL, AIC, selection and warnings), `marginal.tsv`, `map_share.tsv`, `nodes.tsv` (state, probability, tier and reconciliation's branch id per node), `edges.tsv` (the states along each branch in each map), `counts.tsv`, `parsimony.tsv` (total steps in its first line), `tree.nwk` and `node_keys.tsv` (the ants below each node label).
- `fits.tsv`, `counts.tsv`: all runs stacked.
- `agreement.tsv`: each check against its main run.

## Run
`make s10b`, then `make checks-s10b`.
