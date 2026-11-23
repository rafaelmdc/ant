#!/usr/bin/env bash
# s09_loss_verification: are the losses inferred in Step 8 real? (PDR, Step 9 rules). Run with:
# make s09
# Searches 63 genomes with the 236 gene-set proteins (tblastn, then miniprot in the regions hit),
# `searches` genomes at once and cached per genome (this script's `search` mode), compares each
# locus's protein with Step 3's members and rejected candidates (blastp), and writes the tables
# (collect.py).
# shellcheck source=../lib/common.sh
source "$ANT_ROOT/scripts/lib/common.sh"
here="$ANT_ROOT/scripts/s09_loss_verification"
p() { param "s09_loss_verification.$1"; }
phylo_lock="$ANT_ROOT/envs/ant-phylo.linux-64.lock.txt"
queries="$INTERIM_DIR/queries.faa" entries="$INTERIM_DIR/entries"
evalue="$(param s03_homologs.blastp_evalue)" threads="$(p threads)"
gap="$(p region_gap)" flank="$(p region_flank)" gap_run="$(p gap_run)"
read -r -a miniprot_args <<<"$(p miniprot_args)"
blast_format="6 qseqid sseqid qstart qend sstart send evalue bitscore"

search_job() { # GENOME_GZ
  zcat -f "$1" >"$tmp/genome.fa"
  in_env ant-phylo makeblastdb -in "$tmp/genome.fa" -dbtype nucl -out "$tmp/db" >/dev/null
  in_env ant-phylo tblastn -query "$queries" -db "$tmp/db" -evalue "$evalue" -outfmt \
    "$blast_format" -num_threads "$threads" -out "$tmp/tblastn.tsv"
  ant_py "$here/loci9.py" regions "$tmp/tblastn.tsv" "$tmp/genome.fa" "$gap" "$flank" \
    "$tmp/regions.tsv" "$tmp/regions.fa"
  if [[ -s "$tmp/regions.fa" ]]; then
    in_env ant-phylo miniprot -t "$threads" --gff --trans "${miniprot_args[@]}" "$tmp/regions.fa" \
      "$queries" >"$tmp/miniprot.gff" 2>/dev/null
  else
    : >"$tmp/miniprot.gff"
  fi
  ant_py "$here/collect.py" genome-tables "$tmp/genome.fa" "$gap_run" "$tmp/lengths.tsv" \
    "$tmp/gaps.tsv"
  rm -f "$tmp"/genome.fa "$tmp"/db* "$tmp/regions.fa"
}

# Worker mode: one genome, cached; records where its cache entry is.
if [[ "${1:-}" == search ]]; then
  cache="$ANT_ROOT/data/cache/$STEP"
  key_text="tblastn -evalue $evalue $blast_format; regions $gap $flank; gaps $gap_run;"
  key_text+=" miniprot --gff --trans ${miniprot_args[*]}"
  cached "search:$2" "$(cache_key "$3" "$queries" "$phylo_lock" "str:$key_text")" search_job "$3"
  printf '%s\t%s\n' "$2" "$entry" >"$entries/$2"
  exit 0
fi

families="$(param s03_homologs.families)"
step_input config/params.toml data/checksums/raw.sha256 data/inventory/download_manifest.tsv \
  results/s03_homologs data/references/anchors "$phylo_lock" \
  docs/reports/s08_reconciliation/tables docs/reports/s08_reconciliation/trees \
  docs/reports/s07_species_tree/trees
for family in $families; do step_input "results/s06_codon_signal/$family/ml_nt.treefile"; done
(cd "$ANT_ROOT" && ant_py -m antpipe.checksums verify data/checksums/raw.sha256)
cache_init
mkdir -p "$entries"
for family in $families; do cat "$ANT_ROOT/results/s03_homologs/$family/$family.faa"; done \
  >"$queries"

ant_py "$here/collect.py" targets "$ANT_ROOT" >"$INTERIM_DIR/targets.tsv"
tr '\t' '\n' <"$INTERIM_DIR/targets.tsv" | xargs -P "$(p searches)" -n 2 bash "$0" search
printf 'key\tentry\n' >"$INTERIM_DIR/entries.tsv"
while IFS=$'\t' read -r key _; do cat "$entries/$key"; done <"$INTERIM_DIR/targets.tsv" \
  >>"$INTERIM_DIR/entries.tsv"
echo "genomes searched: $(wc -l <"$INTERIM_DIR/targets.tsv")"

# Each locus's protein against the members, the rejected candidates and the anchors.
ant_py "$here/collect.py" subjects "$ANT_ROOT" "$INTERIM_DIR/subjects.faa" \
  "$INTERIM_DIR/subjects.tsv"
ant_py "$here/collect.py" loci "$ANT_ROOT" "$INTERIM_DIR/entries.tsv" "$INTERIM_DIR"
in_env ant-phylo makeblastdb -in "$INTERIM_DIR/subjects.faa" -dbtype prot -out \
  "$INTERIM_DIR/subjects" >/dev/null
in_env ant-phylo blastp -query "$INTERIM_DIR/loci.faa" -db "$INTERIM_DIR/subjects" -evalue \
  "$(p family_evalue)" -max_target_seqs 100000 -outfmt "6 qseqid sseqid bitscore" -num_threads 4 \
  -out "$INTERIM_DIR/blastp_hsps.tsv"
# One row per pair: its best HSP.
sort -k1,1 -k2,2 -k3,3gr "$INTERIM_DIR/blastp_hsps.tsv" | awk -F'\t' '!seen[$1 FS $2]++' \
  >"$INTERIM_DIR/blastp.tsv"
ant_py "$here/collect.py" tables "$ANT_ROOT" "$INTERIM_DIR/entries.tsv" "$INTERIM_DIR" "$OUT_DIR"
step_output "$OUT_DIR"
