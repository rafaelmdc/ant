#!/usr/bin/env bash
# Shared helpers for step scripts. Every scripts/sNN_*/run.sh sources this file.
# See docs/design_system.md ("Step contract").
set -euo pipefail

# Always derived from this file's location, never inherited, so a step cannot act on another
# checkout.
ANT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
export ANT_ROOT
export PYTHONPATH="${ANT_ROOT}/scripts/lib${PYTHONPATH:+:${PYTHONPATH}}"

# The environments folder: ANT_CONDA_ENVS if set, else conda's base. `conda info --base` costs
# about 2 s of CPU, so it runs once and child processes inherit the result.
if [[ -z "${ANT_CONDA_ENVS:-}" ]] && command -v conda >/dev/null 2>&1; then
  ANT_CONDA_ENVS="$(conda info --base)/envs"
  export ANT_CONDA_ENVS
fi

# env_prefix <name>: print the conda environment's prefix; fail if it is not installed.
env_prefix() {
  local base
  base="${ANT_CONDA_ENVS:-$(conda info --base)/envs}"
  if [[ ! -d "${base}/$1" ]]; then
    echo "conda environment not found: ${base}/$1. Install it (make envs), or set" \
      "ANT_CONDA_ENVS to the folder holding your environments (docs/environments.md)." >&2
    return 1
  fi
  echo "${base}/$1"
}

# in_env <name> <command...>: run a command as if the environment were activated: its bin/ first
# on PATH, CONDA_PREFIX set, and its etc/conda/activate.d hooks sourced (BUSCO, Java and R set
# variables there). Runs in a subshell; records the environment in $RUN_DIR/envs_used.txt.
in_env() {
  local name="$1" prefix
  shift
  prefix="$(env_prefix "${name}")" || return 1
  if [[ -n "${RUN_DIR:-}" ]] && ! grep -qx "${name}" "${RUN_DIR}/envs_used.txt" 2>/dev/null; then
    echo "${name}" >>"${RUN_DIR}/envs_used.txt"
  fi
  (
    export PATH="${prefix}/bin:${PATH}" CONDA_PREFIX="${prefix}"
    set +u # activation hooks often read unset variables
    for hook in "${prefix}"/etc/conda/activate.d/*.sh; do
      # shellcheck source=/dev/null
      [[ -f "${hook}" ]] && source "${hook}"
    done
    set -u
    "$@"
  )
}

# ant_py <args...>: run the ant-py Python interpreter.
ant_py() {
  local prefix
  prefix="$(env_prefix ant-py)" || return 1
  "${prefix}/bin/python" "$@"
}

# param <dotted.key>: print one value from config/params.toml. An unknown key stops the whole
# step, even when used inline as "$(param key)", where set -e alone would pass an empty value on.
param() {
  local value
  if ! value="$(ant_py -m antpipe.params get "$1")"; then
    echo "stopping: unknown parameter $1" >&2
    [[ $- == *i* ]] || kill -s TERM "$$"
    return 1
  fi
  printf '%s\n' "${value}"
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

# Cache of long jobs (design system §3, "May cache long jobs").
# cache_init [DIR]: use DIR (default data/cache/$STEP) and start $RUN_DIR/cache_hits.tsv.
cache_init() {
  cache="${1:-${ANT_ROOT}/data/cache/${STEP}}"
  mkdir -p "${cache}"
  printf 'name\tcache_key\n' >"${RUN_DIR}/cache_hits.tsv"
}

# cache_key ARGS...: SHA-256 over files and "str:" strings (antpipe.cache key).
cache_key() { ant_py -m antpipe.cache key "$@"; }

# cached NAME KEY JOB [ARGS...]: run JOB, which writes into "$tmp", unless KEY is already cached.
# Afterwards "$entry" is the cache entry; reused entries are listed in cache_hits.tsv.
cached() {
  local name="$1" k="$2"
  shift 2
  entry="${cache}/${k}"
  if [[ -d "${entry}" ]]; then
    printf '%s\t%s\n' "${name}" "${k}" >>"${RUN_DIR}/cache_hits.tsv"
    return 0
  fi
  tmp="${cache}/tmp.${k}"
  rm -rf "${tmp}"
  mkdir -p "${tmp}"
  "$@"
  ant_py -m antpipe.cache commit "${tmp}" "${entry}"
}
