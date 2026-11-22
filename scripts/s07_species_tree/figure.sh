#!/usr/bin/env bash
# Fig. 1 from the last s07_species_tree run: the rooted species tree(s), tips coloured by
# subfamily, the sting state at the tips (config/sting_traits.tsv), support/gCF/sCF at the nodes.
#
#   figure.sh OUT_DIR
#
# The trees drawn are those of decision.tsv (#18): the concatenated tree, and the ASTRAL tree too
# when the two topologies differ. figure_labels.py writes each panel's labelled tree and tips
# table; figure.R draws them (ant-r). Writes OUT_DIR/fig_1_<tree>.png,
# OUT_DIR/fig_1_species_trees.pdf and the tables drawn from (panels.tsv, <tree>.tre, tips.tsv).
# The ASTRAL tree is drawn as a cladogram: its lengths are coalescent units, none on terminals.
# shellcheck source=../lib/common.sh
source "$(dirname "${BASH_SOURCE[0]}")/../lib/common.sh"
out="$(realpath -m "$1")" here="$ANT_ROOT/scripts/s07_species_tree"
results="$ANT_ROOT/results/s07_species_tree"
mkdir -p "$out"
rel() { realpath --relative-to="$ANT_ROOT" "$1"; }
declare -A title=([concat]="Fig. 1. Species tree (concatenation)"
  [astral]="Fig. 1b. Species tree (ASTRAL)")
declare -A support=([concat]="SH-aLRT" [astral]="local posterior probability")
n_trees="$(wc -l <"$results/genetrees.nwk")"
n_concat="$(wc -l <"$results/concat_genes.txt")"
declare -A method=([concat]="IQ-TREE, LG+F+G4, $n_concat genes"
  [astral]="ASTRAL-III, $n_trees gene trees; topology only (no branch lengths)")
trees="$(awk -F'\t' 'NR == 2 { print $1 }' "$results/decision.tsv" | tr ',' ' ')"
printf 'file\ttitle\tsubtitle\ttree\ttips\n' >"$out/panels.tsv"
for name in $trees; do
  shape=()
  [[ "$name" == astral ]] && shape=(--cladogram)
  ant_py "$here/figure_labels.py" --tree "$results/rooted/$name.tre" --cf "$results/cf_$name" \
    --taxa "$results/taxa.tsv" --traits "$ANT_ROOT/config/sting_traits.tsv" \
    --out-tree "$out/$name.tre" --out-tips "$out/tips.tsv" "${shape[@]}"
  subtitle="${method[$name]}; rooted on the outgroups. Node labels: ${support[$name]}/gCF/sCF (%)"
  printf '%s\t%s\t%s\t%s\t%s\n' "fig_1_$name" "${title[$name]}" "$subtitle" \
    "$(rel "$out/$name.tre")" "$(rel "$out/tips.tsv")" >>"$out/panels.tsv"
done
# Paths in panels.tsv are relative to the repository root.
cd "$ANT_ROOT" && in_env ant-r Rscript "$here/figure.R" "$out" "$out/panels.tsv"
