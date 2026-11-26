#!/usr/bin/env bash
# Fig. 3 (the sting reconstruction with Ag5 and PLA1 duplications and losses) and Fig. S5 (venom
# chemistry) from the last s10b_ancestral_states run.
#
#   figure.sh FIGURES
#
# Writes FIGURES/fig_3/ (fig_3_<family>.png, fig_3.pdf) and FIGURES/fig_s5/ (fig_s5.png,
# fig_s5.pdf), each with the tables it was drawn from.
# shellcheck source=../lib/common.sh
source "$(dirname "${BASH_SOURCE[0]}")/../lib/common.sh"
out="$(realpath -m --relative-to="$ANT_ROOT" "$1")"
# Paths in panels.tsv are relative to the repository root.
cd "$ANT_ROOT"
ant_py scripts/s10b_ancestral_states/figure_data.py --root . --out "$out"
in_env ant-r Rscript scripts/s10b_ancestral_states/figure.R "$out"
