#!/usr/bin/env bash
# s01_download: download, verify and lock the manifest datasets, then check the genomes' IDs.
# Run with: make s01. Needs the network; resumable (a rerun fetches only what is missing).
# shellcheck source=../lib/common.sh
source "$ANT_ROOT/scripts/lib/common.sh"

step_input data/inventory/download_manifest.tsv data/sources/sample

# Parameters ([s01_download] in config/params.toml) are read by the modules themselves.
ant_py "$ANT_ROOT/scripts/s01_download/download.py" \
  --root "$ANT_ROOT" --out-dir "$OUT_DIR" --interim-dir "$INTERIM_DIR"
ant_py "$ANT_ROOT/scripts/s01_download/consistency.py" --root "$ANT_ROOT" --out-dir "$OUT_DIR"

step_output data/checksums/raw.sha256 "$OUT_DIR"
