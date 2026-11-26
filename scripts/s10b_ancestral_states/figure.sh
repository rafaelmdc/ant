#!/usr/bin/env bash
# Fig. 3 (the sting on the species tree), Fig. S5 (venom chemistry), and Figs. S6 and S7 (the sting
# and venom chemistry with the Ag5 and PLA1 duplications and losses) from the last s10b run.
#
#   figure.sh FIGURES
#
# Writes FIGURES/fig_3/, fig_s5/, fig_s6/ and fig_s7/, each with the tables it was drawn from.
# shellcheck source=../lib/common.sh
source "$(dirname "${BASH_SOURCE[0]}")/../lib/common.sh"
out="$(realpath -m --relative-to="$ANT_ROOT" "$1")"
# Paths in panels.tsv are relative to the repository root.
cd "$ANT_ROOT"
ant_py scripts/s10b_ancestral_states/figure_data.py --root . --out "$out"
in_env ant-r Rscript scripts/s10b_ancestral_states/figure.R "$out"
