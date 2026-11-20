#!/usr/bin/env bash
# MrBayes pilot for Steps 4-5 (PDR, Steps 4-5 rules).
# Measures, per family, how long each stage of the agreed method takes, so the MrBayes generation
# cap can be set from a time budget:
#   MAFFT L-INS-i -> trimAl -gappyout -> IQ-TREE (ModelFinder restricted to models MrBayes runs,
#   UFBoot 1000, SH-aLRT 1000) -> MrBayes 2 runs x 4 chains (mb-mpi, 8 processes, BEAGLE SSE),
#   model fixed to ModelFinder's, chains started from the ML tree with 5 perturbations,
#   stop rule ASDSF < 0.01, for PILOT_NGEN generations or PILOT_MINUTES, whichever comes first.
#
#   pilot.sh OUT_DIR [PILOT_NGEN [PILOT_MINUTES]]
#
# Writes OUT_DIR/<family>/ (all tool files, timing.tsv, asdsf.tsv) and OUT_DIR/pilot.tsv.
# shellcheck source=../../lib/common.sh
source "$(dirname "${BASH_SOURCE[0]}")/../../lib/common.sh"
out="$(realpath -m "$1")" ngen="${2:-50000}" minutes="${3:-75}"
here="$ANT_ROOT/scripts/s05_gene_trees/pilot"
seed="$(param global.seed)" threads="$(param global.threads)"
mset="LG,WAG,JTT,Dayhoff,VT,Blosum62,cpREV,rtREV"
mkdir -p "$out"
# 4 cores with 2 threads each: MPI counts hardware threads as slots. The kernel forbids the
# shared-memory single-copy mechanism (ptrace), so turn it off instead of warning on every run.
export OMPI_MCA_btl_vader_single_copy_mechanism=none
printf 'family\tstage\tseconds\tdetail\n' >"$out/pilot.tsv"

stage() { # FAMILY NAME DETAIL COMMAND...
  local family="$1" name="$2" detail="$3" start end
  shift 3
  start="$(date +%s)"
  "$@"
  end="$(date +%s)"
  printf '%s\t%s\t%s\t%s\n' "$family" "$name" "$((end - start))" "$detail" >>"$out/pilot.tsv"
}

for family in ag5 pla1; do
  d="$out/$family"
  mkdir -p "$d"
  ant_py "$here/pilot_tools.py" rename "$ANT_ROOT/results/s03_homologs/$family/$family.faa" \
    "$d/input.faa" "$d/names.tsv"
  stage "$family" mafft_linsi "--localpair --maxiterate 1000" bash -c \
    "source '$ANT_ROOT/scripts/lib/common.sh'; in_env ant-phylo mafft --localpair --maxiterate 1000 \
     --thread $threads '$d/input.faa' > '$d/untrimmed.aln' 2> '$d/mafft.log'"
  stage "$family" trimal_gappyout "-gappyout" \
    in_env ant-phylo trimal -in "$d/untrimmed.aln" -out "$d/gappyout.aln" -gappyout
  stage "$family" iqtree "MFP --mset $mset --mrate E,I,G,I+G -mfreq FU -B 1000 -alrt 1000" \
    in_env ant-phylo iqtree2 -s "$d/gappyout.aln" -m MFP --mset "$mset" --mrate E,I,G,I+G \
    -mfreq FU -B 1000 -alrt 1000 -T "$threads" -seed "$seed" --prefix "$d/ml" -quiet
  ant_py "$here/pilot_tools.py" nexus "$d/gappyout.aln" "$d/ml.treefile" "$d/ml.iqtree" \
    "$ngen" "$seed" "$d/mb.nex"
  model="$(grep -m1 'Best-fit model' "$d/ml.iqtree" | awk '{print $NF}')"
  # MrBayes writes next to its input; timeout caps the pilot's wall time (exit 124 is expected).
  stage "$family" mrbayes "model $model; up to $ngen generations or $minutes min" bash -c \
    "cd '$d' && source '$ANT_ROOT/scripts/lib/common.sh' && \
     timeout ${minutes}m bash -c 'source \"$ANT_ROOT/scripts/lib/common.sh\"; \
       in_env ant-phylo mpirun -np 8 --use-hwthread-cpus --bind-to none mb-mpi mb.nex' > mb.log 2>&1 || \
     [[ \$? -eq 124 ]]"
  ant_py "$here/pilot_tools.py" diagnostics "$d/mb.nex" "$d/mb.log" "$d/asdsf.tsv"
  last="$(tail -1 "$d/asdsf.tsv" | cut -f1)"
  printf '%s\t%s\t%s\t%s\n' "$family" "mrbayes_generations" "${last:-0}" \
    "last generation in the .mcmc diagnostics" >>"$out/pilot.tsv"
done
cat "$out/pilot.tsv"
