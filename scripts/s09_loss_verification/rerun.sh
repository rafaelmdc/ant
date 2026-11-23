#!/usr/bin/env bash
# The one rerun triggered by intact missed copies (PDR, Step 9 rules): all of them are added to the
# gene sets, and the alignment (Step 4's commands), the codon alignment and all-nucleotide tree
# (Step 6's) and Step 8 (its own run.sh, in a folder where only these trees differ) are run with
# those steps' parameters. Replaces nothing. Run with: make rerun-s09 (FORCE=1 runs it again).
# shellcheck source=../lib/common.sh
source "$(dirname "${BASH_SOURCE[0]}")/../lib/common.sh"
export STEP=s09_loss_verification_rerun
export OUT_DIR="$ANT_ROOT/results/$STEP" INTERIM_DIR="$ANT_ROOT/data/interim/$STEP"
here="$ANT_ROOT/scripts/s09_loss_verification"
names_py="$ANT_ROOT/scripts/s04_alignment/names.py" codons_py="$ANT_ROOT/scripts/s06_codon_signal/codons.py"
missed="$ANT_ROOT/results/s09_loss_verification/missed_copies.tsv"
shadow="$INTERIM_DIR/root"

# Worker mode: the all-nucleotide tree of one family (Step 6's command).
if [[ "${1:-}" == tree ]]; then
  w="$INTERIM_DIR/$2"
  in_env ant-phylo iqtree2 -s "$w/codon_gappyout.fna" -p "$w/pos123.nex" -m \
    "$(param s06_codon_signal.model)" -B "$(param s06_codon_signal.ufboot)" -alrt \
    "$(param s06_codon_signal.alrt)" -T 1 -seed "$(param global.seed)" --prefix "$w/ml_nt" -quiet
  exit 0
fi

# Body: the run itself.
if [[ "${1:-}" == body ]]; then
  families="$(param s03_homologs.families)"
  read -r -a mafft_args <<<"$(param s04_alignment.mafft_args)"
  read -r -a pal2nal_options <<<"$(param s06_codon_signal.pal2nal_options)"
  step_input config/params.toml config/au_hypotheses.tsv data/checksums/raw.sha256 \
    data/inventory/download_manifest.tsv "$missed" results/s03_homologs \
    results/s07_species_tree/rooted results/s07_species_tree/taxa.tsv \
    docs/reports/s03_homologs/tables/step9_queue.tsv docs/reports/s08_reconciliation/tables \
    envs/ant-phylo.linux-64.lock.txt envs/ant-generax.linux-64.lock.txt \
    tools/notung/Notung-2.9.1.5/Notung-2.9.1.5.jar
  (cd "$ANT_ROOT" && ant_py -m antpipe.checksums verify data/checksums/raw.sha256)
  ant_py "$here/rerun.py" copies "$ANT_ROOT" "$OUT_DIR" "$INTERIM_DIR"

  for family in $families; do
    w="$INTERIM_DIR/$family" d="$OUT_DIR/$family"
    mkdir -p "$d"
    ant_py "$names_py" rename "$w/$family.faa" "$w/safe.faa" "$d/names.tsv"
    in_env ant-phylo mafft "${mafft_args[@]}" --thread 1 "$w/safe.faa" >"$w/untrimmed.aln" \
      2>"$RUN_DIR/mafft_$family.log"
    in_env ant-phylo trimal -in "$w/untrimmed.aln" -out "$w/gappyout.aln" -gappyout
    for aln in untrimmed gappyout; do
      ant_py "$names_py" restore-fasta "$w/$aln.aln" "$d/$aln.aln" "$d/names.tsv"
    done
    echo "$family: $(ant_py "$codons_py" prepare --faa "$w/$family.faa" --aln "$w/untrimmed.aln" \
      --names "$d/names.tsv" --raw "$ANT_ROOT/data/raw" --out "$w" --extra-cds \
      "$INTERIM_DIR/extra.fna")"
    in_env ant-phylo pal2nal.pl "$w/protein.aln" "$w/cds.fna" "${pal2nal_options[@]}" \
      >"$w/codon_untrimmed.fna"
    in_env ant-phylo trimal -in "$w/untrimmed.aln" -out "$w/gappyout_check.aln" -gappyout \
      -colnumbering >"$w/columns.txt"
    ant_py "$codons_py" gappyout --codon "$w/codon_untrimmed.fna" --protein "$w/untrimmed.aln" \
      --kept "$w/protein.aln" --columns "$w/columns.txt" --out "$w"
    masked="$(ant_py "$codons_py" check --protein "$w/gappyout.aln" --codon \
      "$w/codon_gappyout.fna")"
    echo "$family: $masked gappyout codons gapped (they encode another residue)"
    ant_py "$names_py" restore-fasta "$w/codon_gappyout.fna" "$d/codon_gappyout.fna" "$d/names.tsv"
  done
  # shellcheck disable=SC2086 # one family per line
  printf '%s\n' $families | xargs -P "$(param s06_codon_signal.parallel)" -n 1 bash "$0" tree

  # Step 8 in a folder that is this repository, except for the Step 6 results.
  mkdir -p "$shadow/results" "$OUT_DIR/s08_reconciliation" "$INTERIM_DIR/s08" "$INTERIM_DIR/s08_run"
  for part in scripts config envs tools data docs; do ln -sfn "$ANT_ROOT/$part" "$shadow/$part"; done
  ln -sfn "$ANT_ROOT/results/s07_species_tree" "$shadow/results/s07_species_tree"
  ln -sfn "$OUT_DIR" "$shadow/results/s06_codon_signal"
  ln -sfn "$OUT_DIR/s08_reconciliation" "$shadow/results/s08_reconciliation"
  for family in $families; do
    w="$INTERIM_DIR/$family" d="$OUT_DIR/$family"
    ant_py "$names_py" restore-newick "$w/ml_nt.treefile" "$d/ml_nt.treefile" "$d/names.tsv"
    cp "$w/ml_nt.iqtree" "$d/"
  done
  s08_out="$OUT_DIR/s08_reconciliation" s08_work="$INTERIM_DIR/s08" s08_run="$INTERIM_DIR/s08_run"
  echo ant-py >"$s08_run/envs_used.txt"
  env ANT_ROOT="$shadow" STEP=s08_reconciliation OUT_DIR="$s08_out" INTERIM_DIR="$s08_work" \
    RUN_DIR="$s08_run" bash "$shadow/scripts/s08_reconciliation/run.sh"
  cat "$s08_run/envs_used.txt" >>"$RUN_DIR/envs_used.txt"

  ant_py "$here/rerun.py" present "$ANT_ROOT" "$OUT_DIR" "$INTERIM_DIR"
  ant_py "$here/rerun.py" compare "$ANT_ROOT" "$OUT_DIR"
  step_output "$OUT_DIR"
  exit 0
fi

# Nothing to add: no rerun.
status=0
ant_py "$here/rerun.py" trigger "$missed" || status=$?
if ((status == 3)); then exit 0; fi
((status == 0)) || exit "$status"
if [[ -f "$OUT_DIR/.done" && "${FORCE:-0}" != 1 ]]; then
  echo "skip: $STEP already done (run_id $(cat "$OUT_DIR/.done")); FORCE=1 to rerun"
  exit 0
fi
rm -rf "$OUT_DIR" "$INTERIM_DIR"
mkdir -p "$OUT_DIR" "$INTERIM_DIR"
cd "$ANT_ROOT"
RUN_DIR="$(ant_py -m antpipe.provenance start "$STEP" -- bash scripts/s09_loss_verification/rerun.sh)"
export RUN_DIR
echo ant-py >"$RUN_DIR/envs_used.txt"
set +e
bash "$0" body 2>&1 | tee "$RUN_DIR/run.log"
status="${PIPESTATUS[0]}"
ant_py -m antpipe.provenance finish "$RUN_DIR" "$status"
final=$?
set -e
if ((status == 0)); then status="$final"; fi
if ((status != 0)); then
  echo "failed: $STEP exited $status; see $RUN_DIR/run.log" >&2
  exit "$status"
fi
basename "$RUN_DIR" >"$OUT_DIR/.done"
echo "done: $STEP (run_id $(basename "$RUN_DIR"))"
# Step 8's own checks, on the rerun.
ant_py scripts/s08_reconciliation/checks.py --root "$shadow" --run "$RUN_DIR" \
  --out docs/reports/s09_loss_verification/checks/rerun_checks.tsv
