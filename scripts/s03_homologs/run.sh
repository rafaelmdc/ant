#!/usr/bin/env bash
# s03_homologs: Ag5 and PLA1 gene sets by written rules (PDR, Step 3 rules). Run with: make s03
# Tools run here through in_env, each job cached in data/cache/s03_homologs/ (design system §3);
# every rule is applied in Python (candidates.py, tables.py).
# shellcheck source=../lib/common.sh
source "$ANT_ROOT/scripts/lib/common.sh"
here="$ANT_ROOT/scripts/s03_homologs"
phylo_lock="envs/ant-phylo.linux-64.lock.txt"
signalp_lock="envs/ant-signalp.linux-64.lock.txt"
busco_lock="envs/ant-busco.linux-64.lock.txt" # FastTree comes with BUSCO

step_input config/params.toml config/families.tsv data/checksums/raw.sha256 \
  data/inventory/download_manifest.tsv data/references/anchors data/references/queries \
  results/s02_busco_qc/busco_summary.tsv results/s01_download/genome_comparison.tsv \
  "$phylo_lock" "$signalp_lock" "$busco_lock"

# SignalP 6.0 is licensed and installed by hand; the step never runs without the secretion rule.
if ! in_env ant-signalp signalp6 --help >/dev/null 2>&1; then
  echo "SignalP 6.0 (signalp6) is not installed in ant-signalp;" \
    "install it as described in docs/environments.md" >&2
  exit 1
fi

# Raw data must be exactly what s01 recorded (design system §7).
ant_py -m antpipe.checksums verify data/checksums/raw.sha256

threads="$(param global.threads)"
seed="$(param global.seed)"
evalue="$(param s03_homologs.blastp_evalue)"
signalp_mode="$(param s03_homologs.signalp_mode)"
model="$(param s03_homologs.exploratory_model)"
mset="$(param s03_homologs.exploratory_mset)"
mrate="$(param s03_homologs.exploratory_mrate)"
mem="$(param s03_homologs.exploratory_mem)"
ufboot="$(param s03_homologs.exploratory_ufboot)"
tree_threads="$(param s03_homologs.exploratory_threads)"
trim_gap="$(param s03_homologs.exploratory_trim_gap)"
read -r -a fasttree_args <<<"$(param s03_homologs.exploratory_fasttree_args)"
pfam="data/raw/pfam/Pfam-A.$(param s03_homologs.pfam_release)/Pfam-A.hmm.gz"
# BLAST runs single-threaded so its output order, and so tie-breaking, never depends on threads.
blast_format="6 sseqid evalue bitscore qstart qend qlen sstart"
blast_args="blastp -evalue $evalue -seg no -max_target_seqs all -num_threads 1 -outfmt $blast_format"
signalp_version="$(in_env ant-signalp python -c \
  'import importlib.metadata as m; print(m.version("signalp6"))' 2>/dev/null || echo unknown)"

cache="$ANT_ROOT/data/cache/$STEP"
mkdir -p "$cache"
printf 'name\tcache_key\n' >"$RUN_DIR/cache_hits.tsv"

key() { ant_py -m antpipe.cache key "$@"; }

# cached NAME KEY JOB [ARGS...]: run JOB, which writes into "$tmp", unless KEY is already cached.
# Afterwards "$entry" is the cache entry; reused entries are listed in cache_hits.tsv.
cached() {
  local name="$1" k="$2"
  shift 2
  entry="$cache/$k"
  if [[ -d "$entry" ]]; then
    printf '%s\t%s\n' "$name" "$k" >>"$RUN_DIR/cache_hits.tsv"
    return 0
  fi
  tmp="$cache/tmp.$k"
  rm -rf "$tmp"
  mkdir -p "$tmp"
  "$@"
  ant_py -m antpipe.cache commit "$tmp" "$entry"
}

blast_job() { # PROTEOME QUERY
  gzip -dc "$1" >"$tmp/db.faa"
  in_env ant-phylo makeblastdb -dbtype prot -in "$tmp/db.faa" -out "$tmp/db" >/dev/null
  local n
  n="$(grep -c '^>' "$tmp/db.faa")"
  in_env ant-phylo blastp -query "$2" -db "$tmp/db" -evalue "$evalue" -seg no \
    -max_target_seqs "$n" -num_threads 1 -outfmt "$blast_format" >"$tmp/hits.tsv"
  rm -f "$tmp"/db.*
}

press_job() {
  gzip -dc "$pfam" >"$tmp/Pfam-A.hmm"
  in_env ant-phylo hmmpress "$tmp/Pfam-A.hmm" >/dev/null
}

scan_job() { # CANDIDATES (--cpu does not change hmmscan's output)
  in_env ant-phylo hmmscan --cut_ga --cpu "$threads" --domtblout "$tmp/domains.domtbl" \
    -o /dev/null "$pressed" "$1"
}

signalp_job() { # CANDIDATES
  in_env ant-signalp signalp6 --fastafile "$1" --organism eukarya --output_dir "$tmp" \
    --format none --mode "$signalp_mode" >/dev/null
}

# Exploratory tree, by the family's exploratory_method (params; PDR, Step 3 rules).
iqtree_job() { # TREE_INPUT (MAFFT single-threaded and IQ-TREE's -T pinned, for reproducibility)
  in_env ant-phylo mafft --auto --thread 1 "$1" >"$tmp/tree_input.aln" 2>/dev/null
  in_env ant-phylo iqtree2 -s "$tmp/tree_input.aln" -m "$model" --mset "$mset" --mrate "$mrate" \
    -B "$ufboot" -seed "$seed" -T "$tree_threads" --mem "$mem" --prefix "$tmp/exploratory" \
    -quiet >/dev/null
}

fasttree_job() { # TREE_INPUT (MAFFT and FastTree single-threaded, for reproducibility)
  in_env ant-phylo mafft --auto --thread 1 "$1" >"$tmp/tree_input.aln" 2>/dev/null
  # Drop the near-empty columns that fragments and divergent copies open up (PDR, Step 3 rules).
  in_env ant-phylo trimal -in "$tmp/tree_input.aln" -out "$tmp/tree_input.trimmed.aln" -fasta \
    -gt "$trim_gap" >/dev/null
  in_env ant-busco fasttree "${fasttree_args[@]}" -seed "$seed" -log "$tmp/exploratory.log" \
    "$tmp/tree_input.trimmed.aln" >"$tmp/exploratory.treefile" 2>/dev/null
}

build_tree() { # FAMILY TREE_INPUT: build (or reuse) the tree, then copy its files to the family's tree/
  local method
  method="$(param "s03_homologs.exploratory_method.$1")"
  case "$method" in
    iqtree) # this key is the 2026-11-19 run's, so its Ag5 tree is reused
      cached "tree:$1" "$(key "$2" "$phylo_lock" "str:mafft --auto --thread 1; iqtree2 -m $model \
--mset $mset --mrate $mrate -B $ufboot -seed $seed -T $tree_threads")" iqtree_job "$2"
      cp "$entry"/{exploratory.treefile,exploratory.log,exploratory.iqtree,tree_input.aln} \
        "$INTERIM_DIR/$1/tree/"
      ;;
    fasttree)
      cached "tree:$1" "$(key "$2" "$phylo_lock" "$busco_lock" \
        "str:mafft --auto --thread 1; trimal -gt $trim_gap; fasttree ${fasttree_args[*]} -seed $seed")" \
        fasttree_job "$2"
      cp "$entry"/{exploratory.treefile,exploratory.log,tree_input.aln,tree_input.trimmed.aln} \
        "$INTERIM_DIR/$1/tree/"
      ;;
    *)
      echo "stopping: [s03_homologs] exploratory_method for $1 is '$method' (iqtree or fasttree)" >&2
      exit 1
      ;;
  esac
}

cached pfam "$(key "$pfam" "$phylo_lock" str:hmmpress)" press_job
pressed="$entry/Pfam-A.hmm"

outputs=()
for family in $(param s03_homologs.families); do
  work="$INTERIM_DIR/$family"
  mkdir -p "$INTERIM_DIR/blast/$family" "$work/signalp" "$work/tree"
  query="$(ant_py "$here/candidates.py" query --root "$ANT_ROOT" --family "$family")"
  anchors_faa="$ANT_ROOT/data/references/anchors/$family.faa"
  # One BLAST job per proteome; fd 3 keeps the loop's input away from the commands inside it.
  while IFS=$'\t' read -r name proteome <&3; do
    cached "blast:$family:$name" "$(key "$proteome" "$query" "$phylo_lock" "str:$blast_args")" \
      blast_job "$proteome" "$query"
    cp "$entry/hits.tsv" "$INTERIM_DIR/blast/$family/$name.tsv"
  done 3< <(ant_py "$here/candidates.py" datasets --root "$ANT_ROOT")

  ant_py "$here/candidates.py" extract --root "$ANT_ROOT" --interim-dir "$INTERIM_DIR" \
    --family "$family"
  # The in-anchors set how much of the model a complete member covers (candidates.py).
  cached "hmmscan:anchors:$family" "$(key "$anchors_faa" "$pfam" "$phylo_lock" \
    "str:hmmscan --cut_ga")" scan_job "$anchors_faa"
  cp "$entry/domains.domtbl" "$work/anchors.domtbl"
  faa="$work/candidates.faa"
  if [[ -s "$faa" ]]; then
    cached "hmmscan:$family" "$(key "$faa" "$pfam" "$phylo_lock" "str:hmmscan --cut_ga")" \
      scan_job "$faa"
    cp "$entry/domains.domtbl" "$work/domains.domtbl"
    cached "signalp:$family" "$(key "$faa" "$signalp_lock" \
      "str:signalp6 $signalp_version --organism eukarya --mode $signalp_mode")" signalp_job "$faa"
    cp "$entry/prediction_results.txt" "$work/signalp/prediction_results.txt"
  else
    : >"$work/domains.domtbl"
    : >"$work/signalp/prediction_results.txt"
  fi

  ant_py "$here/candidates.py" filter --root "$ANT_ROOT" --interim-dir "$INTERIM_DIR" \
    --family "$family"
  build_tree "$family" "$work/tree_input.faa"

  ant_py "$here/candidates.py" finish --root "$ANT_ROOT" --interim-dir "$INTERIM_DIR" \
    --out-dir "$OUT_DIR" --family "$family"
  outputs+=("$OUT_DIR/$family")
done

ant_py "$here/tables.py" --root "$ANT_ROOT" --out-dir "$OUT_DIR"

step_output "$OUT_DIR"/{copy_number,names_vs_homology,annotation_comparison,locus_comparison,step9_queue}.tsv \
  "${outputs[@]}"
