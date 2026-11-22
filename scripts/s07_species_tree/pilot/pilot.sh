#!/usr/bin/env bash
# Timing pilot for Step 7 (BUSCO species tree): how long, and how much memory, each method choice
# takes, so the choices for the full run can be made from numbers (PDR, Step 7 rules).
#
#   pilot.sh OUT_DIR
#
# Selects the BUSCO genes into OUT_DIR/orth (orthologs.py, s07_species_tree.min_taxon_occupancy, as
# the full run), samples genes with global.seed, then times under /usr/bin/time -v:
#   per gene (1 thread each, up to PILOT_THREADS genes at once): MAFFT L-INS-i, trimAl -gappyout,
#     gene tree with (a) full ModelFinder or (b) the four-model set, with and without UFBoot 1000;
#   concatenation, one at a time with -T PILOT_THREADS: (i) -m MFP+MERGE, (ii) with -rcluster 10,
#     (iii) each gene's model fixed from its gene tree, (iv) LG+F+G4 for all; (iii) again with half
#     the threads at N = PILOT_SCALE_N (thread scaling); ASTRAL on the gene trees; gCF (on the timed
#     gene trees) and sCF on the concatenation tree of the largest N up to 100.
# Alignment and model preparation for genes outside the timed sample is timed too, as prep_*
# stages, but is not part of any choice. Writes OUT_DIR/pilot.tsv and OUT_DIR/estimates.tsv.
#
# The defaults fit one night on a 4-core laptop (the 40 genes and N up to 200 first planned would
# take 1-2 days there): PILOT_GENE_SAMPLE (8) genes for the timed gene stages; PILOT_CONCAT_N
# ("10 25 50") concatenation sizes, nested; PILOT_MERGE_CAP_SECONDS (3600): (i) runs only while the
# previous N took less than this; PILOT_SCALE_N (25); PILOT_THREADS (the physical cores: hardware
# threads oversubscribe IQ-TREE, 10x slower in the smoke test).
# shellcheck source=../../lib/common.sh
source "$(dirname "${BASH_SOURCE[0]}")/../../lib/common.sh"
out="$(realpath -m "$1")"
here="$ANT_ROOT/scripts/s07_species_tree"
seed="$(param global.seed)" occupancy="$(param s07_species_tree.min_taxon_occupancy)"
min_sites="$(param s07_species_tree.min_gene_sites)" scfl="$(param s07_species_tree.scfl)"
threads="${PILOT_THREADS:-$(lscpu -p=core,socket | grep -v '^#' | sort -u | wc -l)}"
n_trees="${PILOT_GENE_SAMPLE:-8}" cap="${PILOT_MERGE_CAP_SECONDS:-3600}"
scale_n="${PILOT_SCALE_N:-25}"
read -r -a concat_n <<<"${PILOT_CONCAT_N:-10 25 50}"
mset="LG,WAG,JTT,Q.insect"
orth="$out/orth"
mkdir -p "$out/times" "$out/aln" "$out/gt" "$out/models" "$out/concat"
manifest="$out/manifest.tsv"
: >"$manifest"

# Run a command inside the ant-phylo environment (functions cannot go under /usr/bin/time).
# shellcheck disable=SC2016 # the inner shell expands $1 and $@
PHY=(bash -c 'source "$1"; shift; in_env ant-phylo "$@"' _ "$ANT_ROOT/scripts/lib/common.sh")

# timed STAGE CHOICE N THREADS TAG COMMAND...: run under /usr/bin/time -v and record the result;
# a failed run is recorded too (status `failed`), so a crash or a kill at large N stays visible.
timed() {
  local stage="$1" choice="$2" n="$3" thr="$4" tag="$5" file status=ok
  shift 5
  file="$out/times/$stage.$choice.$tag.time"
  if ! /usr/bin/time -v -o "$file" "$@" >"$file.log" 2>&1; then
    status=failed
    echo "FAILED: $stage $choice $tag (see $file.log)" >&2
  fi
  printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$stage" "$choice" "$n" "$thr" "$file" "$status" >>"$manifest"
}

# slot: wait until fewer than `threads` background jobs run.
slot() {
  while (($(jobs -rp | wc -l) >= threads)); do wait -n || true; done
}

mafft_trim() { # GENE STAGE-PREFIX: align and trim one gene
  local g="$1" stage="$2" a="$out/aln/$1"
  # shellcheck disable=SC2016 # $1 and $2 expand in the inner shell
  timed "$stage" mafft 1 1 "$g" "${PHY[@]}" bash -c \
    'mafft --localpair --maxiterate 1000 --thread 1 "$1" > "$2"' _ "$orth/genes/$g.faa" "$a.raw.aln"
  timed "$stage" trimal 1 1 "$g" "${PHY[@]}" trimal -in "$a.raw.aln" -out "$a.aln" -gappyout
}

best_model() { grep -m1 'Best-fit model' "$1" | awk '{print $NF}'; }

[[ -s "$orth/selected.txt" ]] || ant_py "$here/orthologs.py" \
  --summary "$ANT_ROOT/results/s02_busco_qc/busco_summary.tsv" \
  --busco-root "$ANT_ROOT/results/s02_busco_qc/busco" --min-occupancy "$occupancy" --out "$orth" \
  --taxa-selection "$ANT_ROOT/config/taxa_selection.tsv"
n_total="$(wc -l <"$orth/selected.txt")"
n_concat_max=0
for n in "${concat_n[@]}"; do ((n <= n_concat_max)) || n_concat_max="$n"; done
ant_py "$here/pilot/pilot_tools.py" sample "$orth/selected.txt" "$seed" "$n_trees" \
  "$n_concat_max" "$out/sample"
mapfile -t tree_genes <"$out/sample/tree_genes.txt"
mapfile -t concat_genes <"$out/sample/concat_genes.txt"

# usable_genes GENE...: those whose trimmed alignment has at least 4 sequences and min_gene_sites.
usable_genes() {
  local g files=()
  for g in "$@"; do files+=("$out/aln/$g.aln"); done
  ant_py "$here/pilot/pilot_tools.py" usable 4 "$min_sites" "${files[@]}" | xargs -r -n1 basename |
    sed 's/\.aln$//'
}

# 1. Alignment and trimming: the gene-tree sample is a timed stage; the other concatenation genes
# are prep.
for g in "${tree_genes[@]}"; do
  slot
  mafft_trim "$g" align &
done
wait
for g in "${concat_genes[@]}"; do
  [[ -s "$out/aln/$g.aln" ]] && continue
  slot
  mafft_trim "$g" prep_align &
done
wait
mapfile -t tree_genes < <(usable_genes "${tree_genes[@]}")
mapfile -t concat_genes < <(usable_genes "${concat_genes[@]}")
echo "usable genes: ${#tree_genes[@]} for gene trees, ${#concat_genes[@]} for concatenation" >&2

# 2. Gene trees: (a) full ModelFinder, (b) four models; each with UFBoot 1000 and without.
for g in "${tree_genes[@]}"; do
  for choice in a_boot a_noboot b_boot b_noboot; do
    args=(-m MFP)
    [[ "$choice" == b_* ]] && args+=(-mset "$mset")
    [[ "$choice" == *_boot ]] && args+=(-B 1000)
    slot
    timed genetree "$choice" 1 1 "$g" "${PHY[@]}" iqtree2 -s "$out/aln/$g.aln" "${args[@]}" \
      -T 1 -seed "$seed" --prefix "$out/gt/$g.$choice" -quiet -redo &
  done
done
wait

# 3. Models of the concatenation genes: from their gene tree (b, no UFBoot) when they have one,
# otherwise a quick untimed-for-(iii) prep run of the same four-model search.
declare -A model_of
for g in "${tree_genes[@]}"; do
  [[ -s "$out/gt/$g.b_noboot.iqtree" ]] && model_of[$g]="$(best_model "$out/gt/$g.b_noboot.iqtree")"
done
for g in "${concat_genes[@]}"; do
  [[ -n "${model_of[$g]:-}" ]] && continue
  slot
  timed prep_models mfp 1 1 "$g" "${PHY[@]}" iqtree2 -s "$out/aln/$g.aln" -m MF -mset "$mset" \
    -T 1 -seed "$seed" --prefix "$out/models/$g" -quiet -redo &
done
wait
: >"$out/models.tsv"
for g in "${concat_genes[@]}"; do
  [[ -n "${model_of[$g]:-}" ]] || model_of[$g]="$(best_model "$out/models/$g.iqtree" 2>/dev/null || true)"
  [[ -n "${model_of[$g]}" ]] || model_of[$g]="LG+G4"
  printf '%s\t%s\n' "$g" "${model_of[$g]}" >>"$out/models.tsv"
done

# 4. Concatenations, one at a time with PILOT_THREADS threads.
cc() { # N CHOICE THREADS IQTREE-ARGS...: one concatenation run; prefix concat/N/CHOICE_THREADS
  local n="$1" choice="$2" thr="$3" d="$out/concat/n$1"
  shift 3
  timed concat "$choice" "$n" "$thr" "n$n.t$thr" "${PHY[@]}" iqtree2 -s "$d/super.faa" "$@" \
    -T "$thr" -seed "$seed" --prefix "$d/${choice}_t$thr" -quiet -redo
}
last_merge=0 cf_n=0
for n in "${concat_n[@]}"; do
  ((n <= ${#concat_genes[@]})) || {
    echo "skipping N=$n: only ${#concat_genes[@]} usable genes" >&2
    continue
  }
  d="$out/concat/n$n"
  mkdir -p "$d"
  rm -f "$d"/*_t*.treefile # the gates below must not see a tree from an earlier run
  files=()
  for g in "${concat_genes[@]:0:$n}"; do files+=("$out/aln/$g.aln"); done
  ant_py "$here/pilot/pilot_tools.py" concat "$d/super" "$out/models.tsv" "${files[@]}"
  if ((n <= 100)); then
    if ((last_merge < cap)); then
      cc "$n" i "$threads" -p "$d/super.parts.nex" -m MFP+MERGE -B 1000
      last_merge="$(ant_py "$here/pilot/pilot_tools.py" seconds \
        "$out/times/concat.i.n$n.t$threads.time" 2>/dev/null || echo 0)"
    else
      echo "skipping (i) at N=$n: the previous N took $last_merge s (cap $cap s)" >&2
    fi
  fi
  cc "$n" ii "$threads" -p "$d/super.parts.nex" -m MFP+MERGE -rcluster 10 -B 1000
  cc "$n" iii "$threads" -p "$d/super.models.nex" -B 1000
  cc "$n" iv "$threads" -m LG+F+G4 -B 1000
  ((n > 100)) || cf_n="$n"
done

# 5. Thread scaling: (iii) at PILOT_SCALE_N with half the threads.
if [[ -s "$out/concat/n$scale_n/iii_t$threads.treefile" ]] && ((threads >= 2)); then
  cc "$scale_n" iii $((threads / 2)) -p "$out/concat/n$scale_n/super.models.nex" -B 1000
fi

# 6. ASTRAL on the (b, no UFBoot) gene trees: all of them, and four copies for timing only.
if ((${#tree_genes[@]} > 0)); then
  : >"$out/astral_1x.trees"
  : >"$out/astral_4x.trees"
  for g in "${tree_genes[@]}"; do
    [[ -s "$out/gt/$g.b_noboot.treefile" ]] || continue
    cat "$out/gt/$g.b_noboot.treefile" >>"$out/astral_1x.trees"
    for _ in 1 2 3 4; do cat "$out/gt/$g.b_noboot.treefile" >>"$out/astral_4x.trees"; done
  done
  for copies in 1 4; do
    n_trees_astral=$(($(wc -l <"$out/astral_${copies}x.trees")))
    timed astral default "$n_trees_astral" 1 "x$copies" "${PHY[@]}" astral \
      -i "$out/astral_${copies}x.trees" -o "$out/astral_${copies}x.tre"
  done
fi

# 7. gCF (with the timed gene trees: its cost is per tree) and sCF on the concatenation tree of
# the largest N up to 100.
if ((cf_n > 0)) && [[ -s "$out/concat/n$cf_n/iii_t$threads.treefile" ]]; then
  : >"$out/gcf_genetrees.trees"
  for g in "${tree_genes[@]}"; do
    [[ -s "$out/gt/$g.b_noboot.treefile" ]] && cat "$out/gt/$g.b_noboot.treefile" >>"$out/gcf_genetrees.trees"
  done
  n_gcf=$(($(wc -l <"$out/gcf_genetrees.trees")))
  d="$out/concat/n$cf_n"
  # IQ-TREE refuses --gcf with --scfl in one run: two runs. gCF counts gene-tree splits, so it
  # needs no alignment (-t with no -s does not search; its cost is per gene tree); sCFL uses the
  # fixed per-gene models on the fixed tree (-te).
  timed gcf gcf "$n_gcf" 1 "n$cf_n" "${PHY[@]}" iqtree2 \
    -t "$d/iii_t$threads.treefile" --gcf "$out/gcf_genetrees.trees" \
    -seed "$seed" --prefix "$d/gcf" -quiet -redo
  timed gcf scfl "$cf_n" "$threads" "n$cf_n" "${PHY[@]}" iqtree2 \
    -te "$d/iii_t$threads.treefile" --scfl "$scfl" -s "$d/super.faa" \
    -p "$d/super.models.nex" -T "$threads" -seed "$seed" --prefix "$d/scfl" -quiet -redo
fi

ant_py "$here/pilot/pilot_tools.py" table "$manifest" "$out/pilot.tsv"
ant_py "$here/pilot/pilot_tools.py" estimates "$out/pilot.tsv" "$n_total" "$out/estimates.tsv"
head -5 "$out/pilot.tsv" >&2
echo "wrote $out/pilot.tsv and $out/estimates.tsv" >&2
n_failed="$(awk -F'\t' '$6 == "failed"' "$manifest" | wc -l)"
((n_failed == 0)) || {
  echo "$n_failed runs failed (status failed in pilot.tsv; see times/*.log)" >&2
  exit 1
}
