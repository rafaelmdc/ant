#!/usr/bin/env bash
# Shared helpers for step scripts. Every scripts/sNN_*/run.sh sources this file.
# See docs/design_system.md ("Step contract").
set -euo pipefail

# Always derived from this file's location, never inherited, so a step cannot act on another
# checkout.
ANT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
export ANT_ROOT
export PYTHONPATH="${ANT_ROOT}/scripts/lib${PYTHONPATH:+:${PYTHONPATH}}"

# env_prefix <name>: print the conda environment's prefix; fail if it is not installed.
env_prefix() {
  local base
  base="${ANT_CONDA_ENVS:-$(conda info --base)/envs}"
  if [[ ! -d "${base}/$1" ]]; then
    echo "conda environment not found: ${base}/$1 (see docs/environments.md)" >&2
    return 1
  fi
  echo "${base}/$1"
}

# in_env <name> <command...>: run a command with that environment first on PATH.
# Records the environment in $RUN_DIR/envs_used.txt for provenance.
in_env() {
  local name="$1" prefix
  shift
  prefix="$(env_prefix "${name}")" || return 1
  if [[ -n "${RUN_DIR:-}" ]] && ! grep -qx "${name}" "${RUN_DIR}/envs_used.txt" 2>/dev/null; then
    echo "${name}" >>"${RUN_DIR}/envs_used.txt"
  fi
  PATH="${prefix}/bin:${PATH}" CONDA_PREFIX="${prefix}" "$@"
}

# ant_py <args...>: run the ant-py Python interpreter.
ant_py() {
  local prefix
  prefix="$(env_prefix ant-py)" || return 1
  "${prefix}/bin/python" "$@"
}

# param <dotted.key>: print one value from config/params.toml; fail on an unknown key.
param() {
  ant_py -m antpipe.params get "$1"
}

# _declare <file> <paths...>: append paths, relative to ANT_ROOT, to a run declaration file.
_declare() {
  local file="$1" path
  shift
  [[ -n "${RUN_DIR:-}" ]] || return 0
  for path in "$@"; do
    realpath -m --relative-to="${ANT_ROOT}" "${path}" >>"${RUN_DIR}/${file}"
  done
}

# step_input <paths...> / step_output <paths...>: declare files or folders for provenance.
step_input() { _declare inputs.txt "$@"; }
step_output() { _declare outputs.txt "$@"; }
