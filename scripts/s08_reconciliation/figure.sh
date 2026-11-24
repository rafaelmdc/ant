#!/usr/bin/env bash
# Fig. S3 from the last s08_reconciliation run: duplications, losses and copy numbers on the
# species trees, before the genome check.
#
#   figure.sh OUT_DIR
#
# Writes OUT_DIR/fig_s3_<family>_<tree>.png, OUT_DIR/fig_s3_events.pdf and the tables drawn from.
# shellcheck source=../lib/common.sh
source "$(dirname "${BASH_SOURCE[0]}")/../lib/common.sh"
out="$(realpath -m --relative-to="$ANT_ROOT" "$1")"
here="$ANT_ROOT/scripts/s08_reconciliation"
# Paths in panels.tsv are relative to the repository root.
cd "$ANT_ROOT"
ant_py "$here/figure_data.py" --results results/s08_reconciliation \
  --taxa results/s07_species_tree/taxa.tsv --rooted results/s07_species_tree/rooted --out "$out"
in_env ant-r Rscript "$here/figure.R" "$out" "$out/panels.tsv"
