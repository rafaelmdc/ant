#!/usr/bin/env bash
# Supplementary Fig. S1 from the last s03_homologs run: both exploratory trees with each family,
# its anchors and its defining support (figure_tips.py, then figure_trees.R in ant-r).
#
#   figure.sh OUT_DIR
#
# Writes OUT_DIR/fig_s1_exploratory_trees.{pdf,png} and the tip tables it drew from.
# shellcheck source=../lib/common.sh
source "$(dirname "${BASH_SOURCE[0]}")/../lib/common.sh"
out="$1" results="$ANT_ROOT/results/s03_homologs"
mkdir -p "$out"
declare -A display=([ag5]=Ag5 [pla1]=PLA1)
titles=()
for family in ag5 pla1; do
  ant_py "$ANT_ROOT/scripts/s03_homologs/figure_tips.py" --root "$ANT_ROOT" --family "$family" \
    --results "$results" --out "$out/${family}_tips.tsv"
  measure="$(awk -F'\t' 'NR == 2 { print $3 }' "$results/$family/family.tsv")"
  support="$(awk -F'\t' 'NR == 2 { print $4 }' "$results/$family/family.tsv")"
  titles+=("$(printf '%s: %s, defining split %s %s' "${display[$family]}" "${measure#* (}" \
    "${measure%% (*}" "$support" | tr -d ')')")
done
in_env ant-r Rscript "$ANT_ROOT/scripts/s03_homologs/figure_trees.R" "$out/fig_s1_exploratory_trees" \
  "$results/ag5/exploratory.treefile" "$out/ag5_tips.tsv" "${titles[0]}" \
  "$results/pla1/exploratory.treefile" "$out/pla1_tips.tsv" "${titles[1]}"
