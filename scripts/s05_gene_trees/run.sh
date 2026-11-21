#!/usr/bin/env bash
# s05_gene_trees: ML, Bayesian and NJ gene trees, trimming sensitivity, robust nodes, AU tests and
# rooting for each family (PDR, Steps 4-5 rules). Run with: make s05
# Long jobs (IQ-TREE, NJ, MrBayes) are cached in data/cache/s05_gene_trees/ (design system §3).
# shellcheck source=../lib/common.sh
source "$ANT_ROOT/scripts/lib/common.sh"
here="$ANT_ROOT/scripts/s05_gene_trees"
s04="$ANT_ROOT/results/s04_alignment"
manifest="$ANT_ROOT/data/inventory/download_manifest.tsv"
phylo_lock="envs/ant-phylo.linux-64.lock.txt"
r_lock="envs/ant-r.linux-64.lock.txt"

step_input config/params.toml config/au_hypotheses.tsv config/au_clades results/s04_alignment \
  data/inventory/download_manifest.tsv "$phylo_lock" "$r_lock"

p() { param "s05_gene_trees.$1"; }
seed="$(param global.seed)" threads="$(param global.threads)"
families="$(param s03_homologs.families)"
# The generation caps come from the pilot (scripts/s05_gene_trees/pilot/pilot.sh); check them all
# before any long job starts.
for family in $families; do
  if [[ "$(p "mrbayes_ngen.$family")" -le 0 ]]; then
    echo "s05_gene_trees.mrbayes_ngen.$family is 0: run the MrBayes pilot" \
      "(scripts/s05_gene_trees/pilot/pilot.sh) and set the cap first" >&2
    exit 1
  fi
done

iqtree_args=(-m "$(p model)" --mset "$(p iqtree_mset)" --mrate "$(p iqtree_mrate)"
  -mfreq "$(p iqtree_mfreq)" -B "$(p ufboot)" -alrt "$(p alrt)" -seed "$seed" -T "$threads")
mb_settings=("nruns=$(p mrbayes_runs)" "nchains=$(p mrbayes_chains)"
  "samplefreq=$(p mrbayes_samplefreq)" "diagnfreq=$(p mrbayes_diagnfreq)"
  "burninfrac=$(p mrbayes_burninfrac)" "stopval=$(p max_asdsf)" "nperts=$(p mrbayes_nperts)")
processes="$(p mrbayes_processes)"
bayes_version="$(p mrbayes_alignment)"
# 4 cores with 2 threads each: MPI counts hardware threads as slots. The kernel forbids the
# shared-memory single-copy mechanism (ptrace), so it is turned off rather than warned about.
export OMPI_MCA_btl_vader_single_copy_mechanism=none

cache_init
cli() { ant_py "$here/cli.py" "$@"; }

iqtree_job() { # ALIGNMENT [EXTRA_ARGS...]
  local aln="$1"
  shift
  in_env ant-phylo iqtree2 -s "$aln" "$@" --prefix "$tmp/ml" -quiet
}

nj_job() { # ALIGNMENT MATRIX
  in_env ant-r Rscript "$here/nj.R" "$1" "$2" "$(p nj_bootstrap)" "$seed" "$tmp/nj.treefile"
}

mrbayes_job() { # NEXUS
  cp "$1" "$tmp/mb.nex"
  (cd "$tmp" && in_env ant-phylo mpirun -np "$processes" --use-hwthread-cpus --bind-to none \
    mb-mpi mb.nex >mb.log 2>&1)
}

for family in $families; do
  a="$s04/$family" w="$INTERIM_DIR/$family" d="$OUT_DIR/$family"
  names="$a/names.tsv"
  mkdir -p "$w" "$d"

  # ML trees on the three alignments.
  for version in untrimmed gappyout automated1; do
    cached "iqtree:$family:$version" "$(cache_key "$a/$version.aln" "$phylo_lock" \
      "str:iqtree2 ${iqtree_args[*]}")" iqtree_job "$a/$version.aln" "${iqtree_args[@]}"
    cp "$entry/ml.treefile" "$w/ml_$version.treefile"
    cp "$entry/ml.iqtree" "$w/ml_$version.iqtree"
    ant_py "$ANT_ROOT/scripts/s04_alignment/names.py" restore-newick "$w/ml_$version.treefile" \
      "$d/ml_$version.treefile" "$names"
    cp "$entry/ml.iqtree" "$d/ml_$version.iqtree"
  done
  read -r model mb_matrix mb_rates nj_matrix <<<"$(cli model "$w/ml_$bayes_version.iqtree")"
  echo "$family: ModelFinder chose $model (MrBayes $mb_matrix, $mb_rates)"
  aln="$a/$bayes_version.aln"

  # Neighbour-joining baseline.
  cached "nj:$family" "$(cache_key "$aln" "$r_lock" "$here/nj.R" \
    "str:$nj_matrix $(p nj_bootstrap) $seed")" nj_job "$aln" "$nj_matrix"
  cp "$entry/nj.treefile" "$w/nj.treefile"

  # MrBayes on the chosen alignment, from the ML tree.
  ngen="$(p "mrbayes_ngen.$family")"
  cli nexus "$aln" "$w/ml_$bayes_version.treefile" "$w/ml_$bayes_version.iqtree" "$ngen" \
    "$seed" "$w/mb.nex" "${mb_settings[@]}"
  cached "mrbayes:$family" "$(cache_key "$w/mb.nex" "$phylo_lock" \
    "str:mpirun -np $processes mb-mpi")" mrbayes_job "$w/mb.nex"
  cp "$entry/mb.log" "$RUN_DIR/mrbayes_$family.log"
  cli diagnostics "$entry/mb.nex" "$ngen" "$(p max_asdsf)" "$(p min_ess)" "$family" \
    "$d/mrbayes_diagnostics.tsv"
  cli consensus "$entry/mb.nex.con.tre" "$w/bayes.con.tre"

  # Comparisons, robust nodes and rooting, on the safe names; tables restore the names.
  cli compare "$family" "$w" "$w/bayes.con.tre" "$w/nj.treefile" "$(p min_ufboot)" \
    "$(p min_alrt)" "$names" "$d"
  for tree in nj.treefile bayes.con.tre; do
    ant_py "$ANT_ROOT/scripts/s04_alignment/names.py" restore-newick "$w/$tree" "$d/$tree" \
      "$names"
  done

  # AU tests: the ML tree against each hypothesis's constrained ML tree.
  cp "$w/ml_$bayes_version.treefile" "$w/au_trees.nwk"
  : >"$w/au_hypotheses.txt"
  while IFS=$'\t' read -r fam hypothesis clade; do
    [[ "$fam" == "$family" ]] || continue
    status=0
    cli constraint "$aln" "$names" "$manifest" "$clade" "$w/$hypothesis.constraint" || status=$?
    if ((status == 3)); then continue; elif ((status != 0)); then exit "$status"; fi
    cached "constrained:$family:$hypothesis" "$(cache_key "$aln" "$w/$hypothesis.constraint" \
      "$phylo_lock" "str:iqtree2 -m $model -g -seed $seed -T $threads")" \
      iqtree_job "$aln" -m "$model" -g "$w/$hypothesis.constraint" -seed "$seed" -T "$threads"
    cat "$entry/ml.treefile" >>"$w/au_trees.nwk"
    cp "$entry/ml.treefile" "$w/constrained_$hypothesis.treefile"
    echo "$hypothesis" >>"$w/au_hypotheses.txt"
  done < <(tail -n +2 "$ANT_ROOT/config/au_hypotheses.tsv")
  if [[ -s "$w/au_hypotheses.txt" ]]; then
    cached "au:$family" "$(cache_key "$aln" "$w/au_trees.nwk" "$phylo_lock" \
      "str:iqtree2 -m $model -z -n 0 -zb $(p au_replicates) -au -seed $seed")" \
      iqtree_job "$aln" -m "$model" -z "$w/au_trees.nwk" -n 0 -zb "$(p au_replicates)" -au \
      -seed "$seed" -T 1
    cli au "$entry/ml.iqtree" "$w/au_hypotheses.txt" "$(p au_alpha)" "$d/au.tsv"
  else
    printf 'hypothesis\ttree\tlogl\tp_au\trejected\n' >"$d/au.tsv"
  fi

  # Rooting, after the AU tests: when the ML tree splits the outgroup copies, the constrained tree
  # of rooting_constraint, if the AU test does not reject it, is rooted on them too.
  constraint="$(p rooting_constraint)"
  cli root "$w/ml_$bayes_version.treefile" "$names" "$manifest" "$family" "$d" "$d/au.tsv" \
    "$w/constrained_$constraint.treefile" "$constraint"
done

step_output "$OUT_DIR"
