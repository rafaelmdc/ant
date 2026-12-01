#!/usr/bin/env bash
# s10b_ancestral_states: ancestral states of the sting and venom chemistry on the ant species tree
# (proposal Step 10, part 2; part 1, the tip states, is s10_trait_evolution). Run with: make s10b
# Rules: PDR, Step 10b rules.
# shellcheck source=../lib/common.sh
source "$ANT_ROOT/scripts/lib/common.sh"
here="$ANT_ROOT/scripts/s10b_ancestral_states"
s07="$ANT_ROOT/results/s07_species_tree"
p() { param "s10b_ancestral_states.$1"; }

step_input results/s10_trait_evolution results/s07_species_tree/astral.tre \
  results/s07_species_tree/rooted/concat.tre results/s07_species_tree/alignments \
  results/s07_species_tree/concat_genes.txt results/s08_reconciliation/branches.tsv \
  config/taxa_selection.tsv

# 1. Tip matrices in ambiguity coding, the tips without one known state, and the run table.
inputs="$OUT_DIR/inputs"
ant_py "$here/prepare.py" --s10 "$ANT_ROOT/results/s10_trait_evolution" \
  --taxa "$ANT_ROOT/config/taxa_selection.tsv" --out "$inputs"

# 2. Substitution lengths on the ASTRAL topology (fixed): Step 7's 200-gene supermatrix, rebuilt
#    from its alignments in the same gene order, under Step 7's concatenation model.
ant_py "$ANT_ROOT/scripts/s07_species_tree/genes.py" supermatrix "$s07/alignments" \
  "$s07/concat_genes.txt" >"$INTERIM_DIR/super.faa"
in_env ant-phylo iqtree2 -s "$INTERIM_DIR/super.faa" -te "$s07/astral.tre" \
  -m "$(param s07_species_tree.concat_model)" -T "$(p iqtree_threads)" -seed "$(param global.seed)" \
  --prefix "$INTERIM_DIR/astral_lengths" -quiet
cp "$INTERIM_DIR/astral_lengths.treefile" "$OUT_DIR/astral_lengths.nwk"
cp "$INTERIM_DIR/astral_lengths.iqtree" "$RUN_DIR/astral_lengths.iqtree"

# 3. Mk fits, selection, exact marginals, stochastic maps and parsimony, for every run.
in_env ant-r Rscript "$here/asr.R" --runs "$inputs/runs.tsv" --prepared "$inputs" \
  --concat "$s07/rooted/concat.tre" --astral "$OUT_DIR/astral_lengths.nwk" \
  --nsim "$(p stochastic_maps)" --seed "$(param global.seed)" --tie "$(p aic_tie)" \
  --starts "$(p fit_starts)" --out "$OUT_DIR"

# 4. Event counts per run, then the node tiers, the stacked tables and the agreement table.
while IFS=$'\t' read -r run character _ tips _; do
  states="$(head -1 "$inputs/tips_${character}_${tips}.tsv" | cut -f2- | tr '\t' ',')"
  ant_py "$here/counts.py" --run-dir "$OUT_DIR/$run" \
    --uncertain "$inputs/uncertain_${character}_${tips}.txt" --states "$states"
done < <(tail -n +2 "$inputs/runs.tsv")
ant_py "$here/nodes.py" --runs "$inputs/runs.tsv" --asr "$OUT_DIR" \
  --branches "$ANT_ROOT/results/s08_reconciliation/branches.tsv" --strong "$(p strong)" \
  --likely "$(p likely)"

step_output "$OUT_DIR"
