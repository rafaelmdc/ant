#!/usr/bin/env bash
# Post hoc check of the last s09_loss_verification run: intact gene models hidden behind a broken or
# incomplete unannotated locus (hidden_models.py).
#
#   hidden_models.sh OUT_DIR
# shellcheck source=../lib/common.sh
source "$(dirname "${BASH_SOURCE[0]}")/../lib/common.sh"
out="$(realpath -m "$1")"
here="$ANT_ROOT/scripts/s09_loss_verification"
work="$ANT_ROOT/data/interim/s09_loss_verification_hidden"
mkdir -p "$work"
ant_py "$here/hidden_models.py" prepare "$ANT_ROOT" "$work"
in_env ant-phylo blastp -query "$work/models.faa" -db \
  "$ANT_ROOT/data/interim/s09_loss_verification/subjects" -evalue \
  "$(param s09_loss_verification.family_evalue)" -max_target_seqs 100000 -outfmt \
  "6 qseqid sseqid bitscore" -num_threads 4 -out "$work/blastp.tsv"
ant_py "$here/hidden_models.py" report "$ANT_ROOT" "$work" "$out"
