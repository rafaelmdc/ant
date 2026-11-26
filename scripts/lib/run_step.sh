#!/usr/bin/env bash
# Run one analysis step with provenance: bash scripts/lib/run_step.sh sNN
# Skips a step whose results/<step>/.done exists unless FORCE=1.
set -euo pipefail
# shellcheck source=common.sh
source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/common.sh"

if [[ $# -ne 1 || ! "$1" =~ ^s[0-9]{2}[a-z]?$ ]]; then
  echo "usage: run_step.sh sNN (or sNNx, a lettered step)" >&2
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

# Start from empty output folders, so files from an earlier run are never recorded as this run's.
rm -rf "${OUT_DIR}" "${INTERIM_DIR}"
mkdir -p "${OUT_DIR}" "${INTERIM_DIR}"
RUN_DIR="$(ant_py -m antpipe.provenance start "${STEP}" -- bash "${script#"${ANT_ROOT}"/}")"
echo "ant-py" >"${RUN_DIR}/envs_used.txt"
export STEP RUN_DIR OUT_DIR INTERIM_DIR

# An interrupted run (Ctrl-C, kill) still gets a finished, failed provenance record.
# shellcheck disable=SC2329 # invoked by the traps below
on_signal() {
  trap - INT TERM
  ant_py -m antpipe.provenance finish "${RUN_DIR}" "$1" || true
  echo "interrupted: ${STEP} (exit $1); see ${RUN_DIR}/run.log" >&2
  exit "$1"
}
trap 'on_signal 130' INT
trap 'on_signal 143' TERM

set +e
(cd "${ANT_ROOT}" && in_env ant-py bash "${script}") 2>&1 | tee "${RUN_DIR}/run.log"
status="${PIPESTATUS[0]}"
ant_py -m antpipe.provenance finish "${RUN_DIR}" "${status}"
final=$?
set -e
# finish fails a step that exited 0 without creating a declared output.
if [[ "${final}" -ne 0 && "${status}" -eq 0 ]]; then
  status="${final}"
fi
if [[ "${status}" -eq 0 ]]; then
  basename "${RUN_DIR}" >"${OUT_DIR}/.done"
  echo "done: ${STEP} (run_id $(basename "${RUN_DIR}"))"
else
  echo "failed: ${STEP} exited ${status}; see ${RUN_DIR}/run.log" >&2
fi
exit "${status}"
