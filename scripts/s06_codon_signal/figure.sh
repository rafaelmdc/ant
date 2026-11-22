#!/usr/bin/env bash
# Fig. 4 from the last s06_codon_signal run: saturation by codon position, and each data type's
# gene tree against the concatenated species tree.
#
#   figure.sh OUT_DIR
#
# Copies the tables drawn from (saturation_<family>.tsv, comparison.tsv, taxa.tsv) into OUT_DIR,
# then draws them with figure.R (ant-r).
# shellcheck source=../lib/common.sh
source "$(dirname "${BASH_SOURCE[0]}")/../lib/common.sh"
out="$(realpath -m "$1")" here="$ANT_ROOT/scripts/s06_codon_signal"
results="$ANT_ROOT/results/s06_codon_signal"
mkdir -p "$out"
for family in $(param s03_homologs.families); do
  cp "$results/$family/saturation.tsv" "$out/saturation_$family.tsv"
done
cp "$results/comparison.tsv" "$out/"
cp "$ANT_ROOT/results/s07_species_tree/taxa.tsv" "$out/"
in_env ant-r Rscript "$here/figure.R" "$out"
