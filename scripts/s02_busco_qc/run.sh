#!/usr/bin/env bash
# s02_busco_qc: BUSCO completeness of the 73 proteomes (longest isoform per gene).
# Run with: make s02. Finished BUSCO jobs are cached in data/cache/s02_busco_qc/ (design system §3).
# shellcheck source=../lib/common.sh
source "$ANT_ROOT/scripts/lib/common.sh"
here="$ANT_ROOT/scripts/s02_busco_qc"

step_input data/inventory/download_manifest.tsv data/checksums/raw.sha256 data/raw/busco

# Raw data must be exactly what s01 recorded (design system §7); stop before any BUSCO job.
ant_py -m antpipe.checksums verify data/checksums/raw.sha256

ant_py "$here/isoforms.py" --root "$ANT_ROOT" --out-dir "$OUT_DIR" --interim-dir "$INTERIM_DIR"

lineage="$(param s02_busco_qc.lineage)"
mode="$(param s02_busco_qc.mode)"
threads="$(param global.threads)"
mapfile -t lineage_dirs < <(find "$ANT_ROOT/data/raw/busco" -mindepth 1 -maxdepth 1 -type d -name "${lineage}.*")
if [[ ${#lineage_dirs[@]} -ne 1 ]]; then
  echo "expected one ${lineage} release in data/raw/busco, found ${#lineage_dirs[@]} (run make s01)" >&2
  exit 1
fi
lineage_dir="${lineage_dirs[0]}"
version="$(in_env ant-busco busco --version | awk '{print $2}')"
cache="$ANT_ROOT/data/cache/$STEP"
keys="$RUN_DIR/busco_keys.tsv"
printf 'source\tdataset_id\trole\tkey\tcache_key\tname\n' >"$keys"
printf 'name\tcache_key\n' >"$RUN_DIR/cache_hits.tsv"

# One BUSCO job per proteome, in the order of isoform_selection.tsv; cached keys are reused.
while IFS=$'\t' read -r dataset_id role source key _; do
  name="${source}_${key}"
  faa="$INTERIM_DIR/proteomes/${name}.faa"
  cache_key="$(ant_py "$here/busco_cache.py" key "$faa" "$(basename "$lineage_dir")" "$version" "$mode")"
  if [[ -d "$cache/$cache_key" ]]; then
    printf '%s\t%s\n' "$name" "$cache_key" >>"$RUN_DIR/cache_hits.tsv"
  else
    tmp="$cache/tmp.$cache_key"
    rm -rf "$tmp"
    echo "busco: $name ($(date -u +%H:%M:%S) UTC)"
    in_env ant-busco busco -i "$faa" -m "$mode" -l "$lineage_dir/$lineage" --offline \
      -c "$threads" -o "$name" --out_path "$tmp" --download_path "$INTERIM_DIR/busco_downloads" -q
    ant_py "$here/busco_cache.py" commit "$tmp" "$cache/$cache_key"
  fi
  printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$source" "$dataset_id" "$role" "$key" "$cache_key" "$name" >>"$keys"
done < <(tail -n +2 "$OUT_DIR/isoform_selection.tsv")

ant_py "$here/summarise.py" --root "$ANT_ROOT" --out-dir "$OUT_DIR" --cache-dir "$cache" --keys "$keys"

step_output "$OUT_DIR"
