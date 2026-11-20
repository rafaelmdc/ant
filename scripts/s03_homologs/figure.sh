#!/usr/bin/env bash
# Supplementary Fig. S1 from the last s03_homologs run: each exploratory tree with its family, its
# anchors and its defining support (figure_tips.py, then figure_trees.R in ant-r).
#
#   figure.sh OUT_DIR
#
# Writes OUT_DIR/fig_s1a_ag5.png, OUT_DIR/fig_s1b_pla1.png, OUT_DIR/fig_s1_exploratory_trees.pdf
# (both panels, one per page), and the tables it drew from (<family>_tips.tsv, panels.tsv).
# shellcheck source=../lib/common.sh
source "$(dirname "${BASH_SOURCE[0]}")/../lib/common.sh"
out="$(realpath -m "$1")" results="$ANT_ROOT/results/s03_homologs"
mkdir -p "$out"
declare -A display=([ag5]=Ag5 [pla1]=PLA1) letter=([ag5]=A [pla1]=B) domain=([ag5]=CAP [pla1]=Lipase)
printf 'file\tletter\tname\tmethod\tmeasure\tsupport\tdomain\ttree\ttips\n' >"$out/panels.tsv"
for family in ag5 pla1; do
  ant_py "$ANT_ROOT/scripts/s03_homologs/figure_tips.py" --root "$ANT_ROOT" --family "$family" \
    --results "$results" --out "$out/${family}_tips.tsv"
  # family.tsv: support_measure is "MEASURE (METHOD)"; defining_support is a number.
  measure="$(awk -F'\t' 'NR == 2 { print $3 }' "$results/$family/family.tsv")"
  support="$(awk -F'\t' 'NR == 2 { print $4 }' "$results/$family/family.tsv")"
  method="${measure#* (}"
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "fig_s1${letter[$family],,}_$family" \
    "${letter[$family]}" "${display[$family]}" "${method%)}" "${measure%% (*}" "$support" \
    "${domain[$family]}" "results/s03_homologs/$family/exploratory.treefile" \
    "$(realpath --relative-to="$ANT_ROOT" "$out/${family}_tips.tsv")" \
    >>"$out/panels.tsv"
done
# Paths in panels.tsv are relative to the repository root.
cd "$ANT_ROOT" && in_env ant-r Rscript "$ANT_ROOT/scripts/s03_homologs/figure_trees.R" "$out" "$out/panels.tsv"
