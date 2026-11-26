#!/usr/bin/env bash
# s11_synthesis: Ag5 against PLA1 on the species tree, and Table 2 (which conclusions hold under
# every method choice). Proposal Step 11. Run with: make s11
# shellcheck source=../lib/common.sh
source "$ANT_ROOT/scripts/lib/common.sh"

step_input results/s07_species_tree/taxa.tsv results/s08_reconciliation/robust.tsv \
  results/s08_reconciliation/copy_numbers.tsv results/s08_reconciliation/branches.tsv \
  results/s09_loss_verification/branch_verdicts.tsv results/s09_loss_verification/losses.tsv \
  results/s09_loss_verification_rerun/comparison.tsv results/s10_trait_evolution/sting_matrix.tsv \
  results/s10_trait_evolution/chemistry_matrix.tsv results/s10b_ancestral_states \
  config/table2_methods.tsv config/taxa_selection.tsv

ant_py "$ANT_ROOT/scripts/s11_synthesis/synthesis.py" --root "$ANT_ROOT" --out "$OUT_DIR"
cp "$ANT_ROOT/config/table2_methods.tsv" "$OUT_DIR/table2_methods.tsv"

step_output "$OUT_DIR"
