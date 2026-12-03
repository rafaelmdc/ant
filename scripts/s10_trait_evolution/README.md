# s10_trait_evolution: Sting and venom (report step 10)

## Purpose

The proposal's trait coding, part 1: the tip states of the sting and of venom chemistry for the 56 ants, read from the literature and checked, as the input to the ancestral-state reconstruction on the species tree (part 2, still to come). The step turns the coding table into one probability matrix per character.

## Inputs

- `config/sting_traits.tsv`: one row per ant of `config/taxa_selection.tsv` with the state of each character, its evidence level, source keys and evidence text, and the row's `status` (`draft` or `reviewed`).
- `config/trait_sources.tsv`: each source key with its DOI or URL and its citation.
- `config/taxa_selection.tsv`: the ants (`role = ant`), whose `dataset_id`, `species` and `subfamily` the coding table copies verbatim.

## Method

The coding rules are in the [PDR, rules for the trait coding](../../docs/decision-record.md#sting-and-venom-coding-rules-report-step-10-pipeline-s10). Sting is `functional`, `reduced` or `lost`; chemistry is `protein`, `alkaloid`, `formic_acid` or `non_venom_defence`. A state comes from evidence on the species or on its genus, with the level recorded (`species`, `genus`, or, for one case, `subfamily`). A tip is `unknown`, one state, or two uncertain states `a|b`. The user decided on 21 November 2026 that the 20 genus-level states coded from a congener without a statement that the genus is uniform stay, labelled `genus`, and that the sting of Dolichoderinae, and only that, may be coded from a subfamily-wide statement, labelled `subfamily` (`SUBFAMILY_EXCEPTIONS` in `traits.py`); the state definitions were confirmed.

`traits.py` (Python 3.13.18, from the `ant-py` lock file; standard library only) first checked both tables: each has the expected columns, every ant of the sample has exactly one row, `species` and `subfamily` match the sample, a known state has a level, a source and an evidence text, an `unknown` has none of them, every source key is defined and cited, and every source has a DOI or URL. Any error stopped the step, with one line per error. Then it wrote, for each character, a matrix of one row per tip in table order. A tip with *k* known states gave 1/*k* to each of them; an `unknown` tip gave 1/*n* to each of the *n* states of the character. The `_species_only` matrices treated a genus-level or subfamily-level state as `unknown`, so that the reconstruction can be repeated on species-level evidence alone. The summary counted tips by character, subfamily, state and level.

## Decisions

- Three sting states and four chemistry states, per the user's decisions of 21 November 2026 — sting `functional`, `reduced`, `lost`; chemistry with `non_venom_defence` as a fourth state, so ants that do not defend with venom are not forced into a venom state.
- Species or genus evidence, with one subfamily exception — a subfamily-wide statement hides the variation the reconstruction is meant to find, so it is used only for the dolichoderine sting (user decision, 21 November 2026): no species- or genus-level source calls that sting vestigial, and without it sting reduction has almost no tips. The level `subfamily` marks these states, and a species-level source that disagrees is kept as a second state.
- Genus-level states from a congener stay (user decision, 21 November 2026) — congeners are usually alike, every such state is labelled `genus`, and the species-only matrices leave them out.
- Two uncertain states `a|b`, never with `unknown` — evidence that does not settle between two states is recorded as both, not decided by hand.
- Sources and status — a known state needs a source and an evidence text; a row is `draft` until a second person checks it.
- Matrices of probabilities, with a species-only version — uncertain and unknown tips enter the reconstruction as equal weights, and the effect of genus- and subfamily-level coding can be tested.

## Outputs

In `results/s10_trait_evolution/`:

- `sting_matrix.tsv` and `chemistry_matrix.tsv`: `dataset_id` and the probability of each state, one row per ant.
- `sting_matrix_species_only.tsv` and `chemistry_matrix_species_only.tsv`: the same, with genus-level and subfamily-level states as `unknown`.
- `summary.tsv`: `character`, `subfamily`, `state`, `level`, `n`.

Probabilities are rounded to 4 significant figures, so a row is proportional rather than exact: a uniform 3-state row sums to 0.9999. Normalise the rows if a tool needs exact sums.

## Run

`make s10`. The run stops with the list of errors if the tables are invalid. `make check` runs the tests, which check the committed tables too.
