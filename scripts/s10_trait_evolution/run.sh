#!/usr/bin/env bash
# s10_trait_evolution: sting and venom tip states for the ancestral-state reconstruction (Step 10, part 1). Run with: make s10
# shellcheck source=../lib/common.sh
source "$ANT_ROOT/scripts/lib/common.sh"
here="$ANT_ROOT/scripts/s10_trait_evolution"

step_input config/sting_traits.tsv config/trait_sources.tsv config/taxa_selection.tsv

ant_py "$here/traits.py" --traits "$ANT_ROOT/config/sting_traits.tsv" \
  --sources "$ANT_ROOT/config/trait_sources.tsv" \
  --sample "$ANT_ROOT/config/taxa_selection.tsv" --out "$OUT_DIR"

step_output "$OUT_DIR"
