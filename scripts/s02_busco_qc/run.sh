#!/usr/bin/env bash
# s02_busco_qc: BUSCO completeness of the 73 proteomes (longest isoform per gene).
# Run with: make s02. Finished BUSCO jobs are cached in data/cache/s02_busco_qc/ (design system §3).
# shellcheck source=../lib/common.sh
source "$ANT_ROOT/scripts/lib/common.sh"
here="$ANT_ROOT/scripts/s02_busco_qc"

# The BUSCO gene set in data/raw/busco is pinned through raw.sha256, so it is not listed file by file.
step_input config/params.toml data/checksums/raw.sha256 \
  data/inventory/download_manifest.tsv data/inventory/gaga_species_inventory.tsv \
  data/sources/sample/ncbi_refseq_assemblies.json envs/ant-busco.linux-64.lock.txt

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
lineage_rel="${lineage_dir#"$ANT_ROOT"/}"
lock="envs/ant-busco.linux-64.lock.txt"
version="$(in_env ant-busco busco --version | awk '{print $2}')"
# Arguments that change BUSCO's result go into the cache key; -c and paths do not.
result_args=(-m "$mode")
cache="$ANT_ROOT/data/cache/$STEP"
keys="$RUN_DIR/busco_keys.tsv"
printf 'source\tdataset_id\trole\tkey\tcache_key\tname\n' >"$keys"
printf 'name\tcache_key\n' >"$RUN_DIR/cache_hits.tsv"

# One BUSCO job per proteome, in the order of isoform_selection.tsv; cached keys are reused.
while IFS=$'\t' read -r dataset_id role source key _; do
  name="${source}_${key}"
  faa="$INTERIM_DIR/proteomes/${name}.faa"
  cache_key="$(ant_py "$here/busco_cache.py" key "$faa" data/checksums/raw.sha256 "$lineage_rel" \
    "$lock" "$version" "${result_args[*]}")"
  if [[ -d "$cache/$cache_key" ]]; then
    printf '%s\t%s\n' "$name" "$cache_key" >>"$RUN_DIR/cache_hits.tsv"
  else
    tmp="$cache/tmp.$cache_key"
    rm -rf "$tmp"
    echo "busco: $name ($(date -u +%H:%M:%S) UTC)"
    # From $INTERIM_DIR, so BUSCO's own log and download folder never land in the repository.
    # --opt-out-run-stats: BUSCO otherwise uploads run statistics and looks up the IP address.
    (cd "$INTERIM_DIR" && in_env ant-busco busco -i "$faa" "${result_args[@]}" -l "$lineage_dir/$lineage" \
      --offline --opt-out-run-stats -c "$threads" -o "$name" --out_path "$tmp" -q </dev/null)
    ant_py "$here/busco_cache.py" commit "$tmp" "$cache/$cache_key"
  fi
  printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$source" "$dataset_id" "$role" "$key" "$cache_key" "$name" >>"$keys"
done < <(tail -n +2 "$OUT_DIR/isoform_selection.tsv")

ant_py "$here/summarise.py" --root "$ANT_ROOT" --out-dir "$OUT_DIR" --cache-dir "$cache" --keys "$keys"
ant_py "$here/compare.py" --summary "$OUT_DIR/busco_summary.tsv" --out-dir "$OUT_DIR"

# busco/ holds about 420,000 files; one checksum manifest of them keeps the provenance record small.
ant_py -m antpipe.checksums write "$OUT_DIR/busco.sha256" "$OUT_DIR/busco"
step_output "$OUT_DIR"/{isoform_selection,busco_summary,annotation_comparison,published_agreement}.tsv \
  "$OUT_DIR/busco.sha256"
