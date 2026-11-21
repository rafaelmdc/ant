#!/usr/bin/env bash
# Fig. 2 (Ag5) and Fig. S2 (PLA1) from the last s05_gene_trees run: the rooted gappyout ML tree,
# tips coloured by subfamily, robust nodes marked, venom-reference models starred.
#
#   figure.sh OUT_DIR
#
# For each family: blastp of the venom references (Step 3 in-anchors) against the gene set
# (ant-phylo), venom.py (the best hit in each annotation of the reference's species), then
# figure_tips.py; figure_tree.R draws both panels (ant-r). The tree drawn is the ML tree with its
# first root in rooting.tsv: the outgroup root when the outgroup copies are one side, else the
# midpoint. Writes OUT_DIR/fig_2_ag5.png, OUT_DIR/fig_s2_pla1.png, OUT_DIR/fig_2_gene_trees.pdf,
# and the tables drawn from (panels.tsv, <family>_tips.tsv, <family>_venom_models.tsv,
# <family>_venom_blast.tsv).
# shellcheck source=../lib/common.sh
source "$(dirname "${BASH_SOURCE[0]}")/../lib/common.sh"
out="$(realpath -m "$1")" here="$ANT_ROOT/scripts/s05_gene_trees"
results="$ANT_ROOT/results/s05_gene_trees" manifest="$ANT_ROOT/data/inventory/download_manifest.tsv"
mkdir -p "$out"
declare -A file=([ag5]=fig_2_ag5 [pla1]=fig_s2_pla1) title=([ag5]="Fig. 2. Ag5 gene tree" \
  [pla1]="Fig. S2. PLA1 gene tree")
declare -A root_text=([outgroup]="rooted on the outgroup copies" [midpoint]="midpoint-rooted")
rel() { realpath --relative-to="$ANT_ROOT" "$1"; }
printf 'file\ttitle\tsubtitle\ttree\ttips\trobust\tsensitive\n' >"$out/panels.tsv"
for family in ag5 pla1; do
  d="$results/$family"
  in_env ant-phylo blastp -query "$ANT_ROOT/data/references/anchors/$family.faa" \
    -subject "$ANT_ROOT/results/s03_homologs/$family/$family.faa" -evalue 1e-5 \
    -max_target_seqs 1000 -outfmt "6 qseqid sseqid pident length evalue bitscore" \
    >"$out/${family}_venom_blast.tsv"
  ant_py "$here/venom.py" --family "$family" --anchors "$ANT_ROOT/data/references/anchors/$family.faa" \
    --blast "$out/${family}_venom_blast.tsv" --manifest "$manifest" \
    --out "$out/${family}_venom_models.tsv"
  root="$(awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) if ($i == "roots") c = i }
    NR == 2 { split($c, r, ","); print r[1] }' "$d/rooting.tsv")"
  ant_py "$here/figure_tips.py" --tree "$d/rooted_$root.treefile" --manifest "$manifest" \
    --venom "$out/${family}_venom_models.tsv" --out "$out/${family}_tips.tsv"
  model="$(sed -n 's/^Best-fit model according to BIC: //p' "$d/ml_gappyout.iqtree")"
  copies="$(($(wc -l <"$out/${family}_tips.tsv") - 1))"
  species="$(tail -n +2 "$out/${family}_tips.tsv" | cut -f2 | sort -u | wc -l)"
  subtitle="ML tree of the gappyout alignment (IQ-TREE, $model), ${root_text[$root]}; $copies copies from $species species"
  subtitle+=". A species' copies are numbered #1, #2, ... (protein IDs in ${family}_tips.tsv)"
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "${file[$family]}" "${title[$family]}" "$subtitle" \
    "$(rel "$d/rooted_$root.treefile")" "$(rel "$out/${family}_tips.tsv")" \
    "$(rel "$d/robust_nodes.tsv")" "$(rel "$d/sensitive_splits.tsv")" >>"$out/panels.tsv"
done
# Paths in panels.tsv are relative to the repository root.
cd "$ANT_ROOT" && in_env ant-r Rscript "$here/figure_tree.R" "$out" "$out/panels.tsv"
