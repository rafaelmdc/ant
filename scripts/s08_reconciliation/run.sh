#!/usr/bin/env bash
# s08_reconciliation: duplications and losses of Ag5 and PLA1 on the branches of the species trees
# (PDR, Step 8 rules). Run with: make s08
# Per family: the roots of the Step 6 nucleotide tree (with a constrained IQ-TREE tree and an AU
# test when it splits the outgroup copies), Notung on every root and species tree, before and
# after rearrangement, and GeneRax on every species tree, `parallel` at once through this
# script's `generax` mode. events.py combines the runs.
# shellcheck source=../lib/common.sh
source "$ANT_ROOT/scripts/lib/common.sh"
here="$ANT_ROOT/scripts/s08_reconciliation"
p() { param "s08_reconciliation.$1"; }
seed="$(param global.seed)"

# Worker mode: GeneRax on one family and species tree.
if [[ "${1:-}" == generax ]]; then
  d="$INTERIM_DIR/$2/generax_$3"
  in_env ant-generax generax -f "$d/families.txt" -s "$d/species.nwk" -r "$(p generax_rec_model)" \
    --geneSearchStrategy SPR --max-spr-radius "$(p generax_spr_radius)" --seed "$seed" \
    -p "$d/run" >"$d/generax.log" 2>&1 ||
    { tail -20 "$d/generax.log" >&2 && echo "GeneRax failed on $2 ($3)" >&2 && exit 1; }
  ant_py "$here/events.py" generax-log "$d/generax.log" "$2"
  exit 0
fi

s06="$ANT_ROOT/results/s06_codon_signal" s07="$ANT_ROOT/results/s07_species_tree"
manifest="$ANT_ROOT/data/inventory/download_manifest.tsv"
queue="$ANT_ROOT/docs/reports/s03_homologs/tables/step9_queue.tsv"
jar="$ANT_ROOT/tools/notung/Notung-2.9.1.5/Notung-2.9.1.5.jar"
species=("concat=$s07/rooted/concat.tre" "astral=$s07/rooted/astral.tre")
families="$(param s03_homologs.families)" hypothesis="$(p rooting_constraint)"
step_input config/params.toml config/au_hypotheses.tsv "$manifest" "$queue" "$s07/rooted" \
  "$s07/taxa.tsv" envs/ant-phylo.linux-64.lock.txt envs/ant-generax.linux-64.lock.txt "$jar"
for family in $families; do
  step_input "$s06/$family/ml_nt.treefile" "$s06/$family/ml_nt.iqtree" \
    "$s06/$family/codon_gappyout.fna"
done

for family in $families; do
  w="$INTERIM_DIR/$family" d="$OUT_DIR/$family"
  mkdir -p "$w" "$d"
  tree="$s06/$family/ml_nt.treefile" aln="$s06/$family/codon_gappyout.fna"

  # Roots (Step 5's rule). Exit 3: the outgroup copies are one side of a split.
  rule="$(awk -F'\t' -v f="$family" -v h="$hypothesis" '$1 == f && $2 == h { print $3 }' \
    "$ANT_ROOT/config/au_hypotheses.tsv")"
  [[ -n "$rule" ]] || { echo "$family: no hypothesis $hypothesis" >&2 && exit 2; }
  tested=() status=0
  ant_py "$here/gene_roots.py" constraint "$tree" "$manifest" "$rule" "$w/constraint.nwk" ||
    status=$?
  if ((status == 0)); then
    ant_py "$here/gene_roots.py" scheme "$s06/$family/ml_nt.iqtree" "$aln" "$w/scheme.nex"
    in_env ant-phylo iqtree2 -s "$aln" -p "$w/scheme.nex" -g "$w/constraint.nwk" \
      -B "$(param s06_codon_signal.ufboot)" -alrt "$(param s06_codon_signal.alrt)" -T 1 \
      -seed "$seed" --prefix "$w/constrained" -quiet
    cat "$tree" "$w/constrained.treefile" >"$w/au_trees.nwk"
    echo "$hypothesis" >"$w/au_hypotheses.txt"
    in_env ant-phylo iqtree2 -s "$aln" -p "$w/scheme.nex" -z "$w/au_trees.nwk" -n 0 \
      -zb "$(param s05_gene_trees.au_replicates)" -au -T 1 -seed "$seed" --prefix "$w/au" -quiet
    ant_py "$ANT_ROOT/scripts/s05_gene_trees/cli.py" au "$w/au.iqtree" "$w/au_hypotheses.txt" \
      "$(param s05_gene_trees.au_alpha)" "$d/au.tsv"
    cp "$w/constrained.treefile" "$d/constrained.treefile"
    tested=("$d/au.tsv" "$w/constrained.treefile")
  elif ((status != 3)); then
    exit "$status"
  fi
  ant_py "$here/gene_roots.py" roots "$family" "$tree" "$manifest" "$d" "$hypothesis" \
    "${tested[@]}"

  ant_py "$here/events.py" inputs "$family" "$tree" "$aln" "$d" "$w" "$(p generax_model)" \
    "$(param s05_gene_trees.min_ufboot)" "$(param s05_gene_trees.min_alrt)" "${species[@]}"

  # Notung: each root and species tree, as it is (raw) and rearranged.
  for gene in "$w"/gene_*.nwk; do
    root="$(basename "$gene" .nwk)" root="${root#gene_}"
    [[ "$root" == tree ]] && continue # gene_tree.nwk, the unrooted tree
    for spec in "${species[@]}"; do
      name="${spec%%=*}"
      for mode in raw rearranged; do
        run="$w/notung_$mode.$name.$root" options=(--reconcile)
        [[ "$mode" == rearranged ]] && options=(--rearrange --threshold "$(p notung_threshold)"
          --maxtrees "$(p notung_maxtrees)")
        mkdir -p "$run"
        in_env ant-phylo java -jar "$jar" -g "$gene" -s "$w/species_$name.nwk" "${options[@]}" \
          --speciestag postfix --edgeweights name --costdup "$(p notung_costdup)" \
          --costloss "$(p notung_costloss)" --parsable --treeoutput newick --nolosses \
          --outputdir "$run" >"$run/notung.log" 2>&1 || { cat "$run/notung.log" >&2 && exit 1; }
        if [[ "$mode" == rearranged ]]; then
          ant_py "$here/events.py" histories "$run/notung.log" "$(p notung_maxtrees)"
        fi
      done
    done
  done
done

for family in $families; do printf '%s concat\n%s astral\n' "$family" "$family"; done |
  xargs -P "$(p parallel)" -n 2 bash "$0" generax

ant_py "$here/events.py" collect "$OUT_DIR" "$INTERIM_DIR" "$s07/taxa.tsv" "$queue" \
  "${species[@]}"
step_output "$OUT_DIR"
