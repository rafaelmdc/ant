#!/usr/bin/env bash
# Fig. S4 from the last s09_loss_verification run: the verified losses on the species trees, drawn
# with Step 8's figure.R.
#
#   figure.sh OUT_DIR
# shellcheck source=../lib/common.sh
source "$(dirname "${BASH_SOURCE[0]}")/../lib/common.sh"
out="$(realpath -m --relative-to="$ANT_ROOT" "$1")"
cd "$ANT_ROOT"
ant_py scripts/s09_loss_verification/figure_data.py --root . --out "$out"
in_env ant-r Rscript scripts/s08_reconciliation/figure.R "$out" "$out/panels.tsv"
