#!/usr/bin/env bash
# Does a GeneRax build work, and what does it do with partitions and with a given root?
#
#   generax_build.sh OUT_DIR
#
# Runs GeneRax on a simulated family (generax_toy.py) in ant-phylo and in ant-generax. Writes
# OUT_DIR/results.tsv: environment, build, test, exit status, observed (event counts, final
# log-likelihoods).
# shellcheck source=../lib/common.sh
source "$(dirname "${BASH_SOURCE[0]}")/../lib/common.sh"
out="$(realpath -m "$1")"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
mkdir -p "$out"
seed="$(param global.seed)" rec="$(param s08_reconciliation.generax_rec_model)"
ant_py "$ANT_ROOT/scripts/s08_reconciliation/generax_toy.py" "$work/toy"
printf 'environment\tbuild\ttest\texit\tobserved\n' >"$out/results.tsv"
for env in ant-phylo ant-generax; do
  build="$(basename "$(ls "$(env_prefix "$env")"/conda-meta/generax-*.json)" .json)"
  for test in full:SPR full:EVAL missing:SPR jc:SPR jc_first:SPR gtr_first:SPR \
    rooted_dup:EVAL rooted_tip:EVAL; do
    family="${test%:*}" mode="${test#*:}" run="$work/$env-${test/:/-}" status=0
    in_env "$env" timeout 300 generax -f "$work/toy/$family.families" -s "$work/toy/species.nwk" \
      -r "$rec" --geneSearchStrategy "$mode" --seed "$seed" -p "$run" \
      >"$run.log" 2>&1 || status=$?
    observed="no result"
    if [[ $status == 0 ]]; then
      observed="$(tr '\n' ' ' <"$run/reconciliations/f_eventCounts.txt")| log-likelihoods $(
        head -1 "$run/results/f/stats.txt")"
    fi
    printf '%s\t%s\t%s\t%s\t%s\n' "$env" "$build" "$test" "$status" "$observed" \
      >>"$out/results.tsv"
  done
done
