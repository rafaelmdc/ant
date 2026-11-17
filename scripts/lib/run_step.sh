#!/usr/bin/env bash
# Run one analysis step with provenance: bash scripts/lib/run_step.sh sNN
# Skips a step whose results/<step>/.done exists unless FORCE=1.
set -euo pipefail
# shellcheck source=common.sh
source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/common.sh"

if [[ $# -ne 1 || ! "$1" =~ ^s[0-9]{2}$ ]]; then
  echo "usage: run_step.sh sNN" >&2
  exit 2
fi

shopt -s nullglob
matches=("${ANT_ROOT}"/scripts/"$1"_*/run.sh)
shopt -u nullglob
if [[ ${#matches[@]} -ne 1 ]]; then
  echo "expected exactly one scripts/$1_*/run.sh, found ${#matches[@]}" >&2
  exit 2
fi

script="${matches[0]}"
STEP="$(basename "$(dirname "${script}")")"
OUT_DIR="${ANT_ROOT}/results/${STEP}"
INTERIM_DIR="${ANT_ROOT}/data/interim/${STEP}"

if [[ -f "${OUT_DIR}/.done" && "${FORCE:-0}" != "1" ]]; then
  echo "skip: ${STEP} already done (run_id $(cat "${OUT_DIR}/.done")); FORCE=1 to rerun"
  exit 0
fi

rm -f "${OUT_DIR}/.done"
mkdir -p "${OUT_DIR}" "${INTERIM_DIR}"
RUN_DIR="$(ant_py -m antpipe.provenance start "${STEP}" -- bash "${script#"${ANT_ROOT}"/}")"
echo "ant-py" >"${RUN_DIR}/envs_used.txt"
export STEP RUN_DIR OUT_DIR INTERIM_DIR

set +e
(cd "${ANT_ROOT}" && in_env ant-py bash "${script}") 2>&1 | tee "${RUN_DIR}/run.log"
status="${PIPESTATUS[0]}"
set -e

ant_py -m antpipe.provenance finish "${RUN_DIR}" "${status}"
if [[ "${status}" -eq 0 ]]; then
  basename "${RUN_DIR}" >"${OUT_DIR}/.done"
  echo "done: ${STEP} (run_id $(basename "${RUN_DIR}"))"
else
  echo "failed: ${STEP} exited ${status}; see ${RUN_DIR}/run.log" >&2
fi
exit "${status}"
