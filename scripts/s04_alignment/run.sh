#!/usr/bin/env bash
# s04_alignment: three alignments per family and the cysteine check (PDR, Steps 4-5 rules).
# Run with: make s04
# shellcheck source=../lib/common.sh
source "$ANT_ROOT/scripts/lib/common.sh"
here="$ANT_ROOT/scripts/s04_alignment"
phylo_lock="envs/ant-phylo.linux-64.lock.txt"

step_input config/params.toml results/s03_homologs "$phylo_lock"

read -r -a mafft_args <<<"$(param s04_alignment.mafft_args)"
read -r -a modes <<<"$(param s04_alignment.trimal_modes)"
min_cys="$(param s04_alignment.cys_min_fraction)"
min_occupancy="$(param s04_alignment.cys_min_occupancy)"

seconds_since() { echo "$(($(date +%s) - $1))"; }

for family in $(param s03_homologs.families); do
  faa="$ANT_ROOT/results/s03_homologs/$family/$family.faa"
  if [[ ! -s "$faa" ]]; then
    echo "missing $faa: run make s03 first" >&2
    exit 1
  fi
  d="$OUT_DIR/$family"
  mkdir -p "$d"
  ant_py "$here/names.py" rename "$faa" "$INTERIM_DIR/$family.faa" "$d/names.tsv"

  # One thread: MAFFT's multithreaded iterative refinement need not repeat exactly.
  start="$(date +%s)"
  in_env ant-phylo mafft "${mafft_args[@]}" --thread 1 "$INTERIM_DIR/$family.faa" \
    >"$d/untrimmed.aln" 2>"$RUN_DIR/mafft_$family.log"
  mafft_seconds="$(seconds_since "$start")"

  for mode in "${modes[@]}"; do
    if [[ "$mode" == none ]]; then
      version=untrimmed seconds="$mafft_seconds"
    else
      version="$mode" start="$(date +%s)"
      in_env ant-phylo trimal -in "$d/untrimmed.aln" -out "$d/$version.aln" "-$mode"
      seconds="$(seconds_since "$start")"
    fi
    ant_py "$here/summary.py" --family "$family" --version "$version" \
      --alignment "$d/$version.aln" --seconds "$seconds" --out "$OUT_DIR/alignment_summary.tsv"
    ant_py "$here/names.py" restore-fasta "$d/$version.aln" "$d/$version.named.aln" \
      "$d/names.tsv"
  done

  ant_py "$here/cysteines.py" --family "$family" --alignment "$d/untrimmed.aln" \
    --names "$d/names.tsv" --min-fraction "$min_cys" --min-occupancy "$min_occupancy" \
    --columns "$OUT_DIR/cysteine_columns.tsv" --sequences "$OUT_DIR/cysteines.tsv"
done

step_output "$OUT_DIR"
