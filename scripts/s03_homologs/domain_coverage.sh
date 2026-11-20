#!/usr/bin/env bash
# Score each family's anchors with the step's hmmscan call, then compare known complete proteins
# with the fragment rule (domain_coverage.py). See docs/reports/s03_homologs/checks/domain_coverage.md.
#
#   domain_coverage.sh PRESSED_PFAM_HMM OUT_DIR
#
# PRESSED_PFAM_HMM is the step's pressed Pfam-A.hmm (its cache entry in data/cache/s03_homologs/).
# Reads results/s03_homologs/<family>/candidates.tsv from the last s03 run.
# shellcheck source=../lib/common.sh
source "$(dirname "${BASH_SOURCE[0]}")/../lib/common.sh"
pressed="$1" out="$2"
mkdir -p "$out"
min_cov="$(param s03_homologs.min_domain_coverage)"
for family in $(param s03_homologs.families); do
  in_env ant-phylo hmmscan --cut_ga --domtblout "$out/${family}_anchors.domtbl" -o /dev/null \
    "$pressed" "$ANT_ROOT/data/references/anchors/$family.faa"
  ant_py "$ANT_ROOT/scripts/s03_homologs/domain_coverage.py" --family "$family" \
    --pfam "$(param "s03_homologs.pfam.$family")" --domtbl "$out/${family}_anchors.domtbl" \
    --candidates "$ANT_ROOT/results/s03_homologs/$family/candidates.tsv" \
    --min-coverage "$min_cov" --out-dir "$out"
done
