#!/usr/bin/env bash
# s07_species_tree: species tree from BUSCO single-copy genes, barebones for a 4-core laptop
# (PDR, Step 7 rules). Run with: make s07
# Per gene (all genes single-copy in every taxon): MAFFT L-INS-i, trimAl -gappyout, a fixed-model
# IQ-TREE -fast gene tree. Gene jobs run `threads` at once through this script's `gene` mode and
# are cached in data/cache/s07_species_tree/ (design system §3).
# shellcheck source=../lib/common.sh
source "$ANT_ROOT/scripts/lib/common.sh"
here="$ANT_ROOT/scripts/s07_species_tree"
phylo_lock="envs/ant-phylo.linux-64.lock.txt"
p() { param "s07_species_tree.$1"; }
seed="$(param global.seed)" threads="$(p threads)"
min_sites="$(p min_gene_sites)" gene_model="$(p gene_tree_model)"
concat_model="$(p concat_model)" alrt="$(p alrt)" scf="$(p scf_quartets)"
orth="$INTERIM_DIR/orthologs" entries="$INTERIM_DIR/entries"

gene_job() { # GENE: align, trim, check, and build the gene tree unless excluded
  local g="$1"
  # shellcheck disable=SC2016 # $1 and $2 expand in the inner shell
  in_env ant-phylo bash -c 'mafft --quiet --localpair --maxiterate 1000 --thread 1 "$1" >"$2/aln.faa" &&
    trimal -in "$2/aln.faa" -out "$2/trim.faa" -gappyout' _ "$orth/genes/$g.faa" "$tmp"
  local status=0
  ant_py "$here/genes.py" check "$tmp/trim.faa" "$min_sites" >"$tmp/excluded.txt" || status=$?
  if ((status == 0)); then
    rm "$tmp/excluded.txt"
    in_env ant-phylo iqtree2 -s "$tmp/trim.faa" -m "$gene_model" -fast -T 1 -seed "$seed" \
      --prefix "$tmp/gene" -quiet
  elif ((status != 3)); then
    return "$status"
  fi
}

# Worker mode: one gene, cached; records where its cache entry is.
if [[ "${1:-}" == gene ]]; then
  cache="$ANT_ROOT/data/cache/$STEP"
  g="$2"
  key_text="gene $g mafft-linsi trimal-gappyout check:$min_sites"
  key_text+=" iqtree2 -m $gene_model -fast -seed $seed"
  cached "gene:$g" "$(cache_key "$orth/genes/$g.faa" "$phylo_lock" "str:$key_text")" gene_job "$g"
  printf '%s\t%s\n' "$g" "$entry" >"$entries/$g"
  exit 0
fi

# Step 2's BUSCO folder holds ~420,000 files: its checksum manifest stands in for them.
step_input config/params.toml config/taxa_selection.tsv results/s02_busco_qc/busco_summary.tsv \
  results/s02_busco_qc/busco.sha256 data/sources/gaga/reference_tree.tre "$phylo_lock"
cache_init
mkdir -p "$entries"

# 1. Genes single-copy in at least min_taxon_occupancy of the taxa (1.0: all of them).
ant_py "$here/orthologs.py" --summary "$ANT_ROOT/results/s02_busco_qc/busco_summary.tsv" \
  --busco-root "$ANT_ROOT/results/s02_busco_qc/busco" --min-occupancy "$(p min_taxon_occupancy)" \
  --out "$orth" --taxa-selection "$ANT_ROOT/config/taxa_selection.tsv"
cp "$orth/occupancy.tsv" "$orth/taxa.tsv" "$orth/selected.txt" "$OUT_DIR/"

# 2. Gene jobs, `threads` at once.
xargs -P "$threads" -n 1 bash "$0" gene <"$orth/selected.txt"
while read -r g; do cat "$entries/$g"; done <"$orth/selected.txt" >"$INTERIM_DIR/entries.tsv"
ant_py "$here/genes.py" collect --genes "$orth/selected.txt" \
  --cache-dirs "$INTERIM_DIR/entries.tsv" --out "$OUT_DIR"
echo "gene trees: $(wc -l <"$OUT_DIR/used.txt") used," \
  "$(($(wc -l <"$OUT_DIR/excluded.tsv") - 1)) excluded"

# 3. Concatenation: a seeded sample of the used genes, one model, fast search, SH-aLRT.
ant_py "$here/genes.py" sample "$OUT_DIR/used.txt" "$(p concat_genes)" "$seed" \
  >"$OUT_DIR/concat_genes.txt"
ant_py "$here/genes.py" supermatrix "$OUT_DIR/alignments" "$OUT_DIR/concat_genes.txt" \
  >"$INTERIM_DIR/super.faa"
concat_job() {
  in_env ant-phylo iqtree2 -s "$1" -m "$concat_model" -fast -alrt "$alrt" -T "$threads" \
    -seed "$seed" --prefix "$tmp/concat" -quiet
}
cached concat "$(cache_key "$INTERIM_DIR/super.faa" "$phylo_lock" \
  "str:iqtree2 -m $concat_model -fast -alrt $alrt -T $threads -seed $seed")" \
  concat_job "$INTERIM_DIR/super.faa"
cp "$entry/concat.treefile" "$entry/concat.iqtree" "$OUT_DIR/"

# 4. ASTRAL-III on all gene trees (local posterior probabilities by default).
astral_job() { in_env ant-phylo astral -i "$1" -o "$tmp/astral.tre" 2>"$tmp/astral.log"; }
cached astral "$(cache_key "$OUT_DIR/genetrees.nwk" "$phylo_lock" "str:astral")" \
  astral_job "$OUT_DIR/genetrees.nwk"
cp "$entry/astral.tre" "$entry/astral.log" "$OUT_DIR/"

# 5. gCF (all gene trees) and parsimony sCF (the supermatrix) on each species tree, which -te
# keeps fixed; its branch lengths are re-estimated on the supermatrix.
cf_job() { # TREE
  in_env ant-phylo iqtree2 -te "$1" -m "$concat_model" -s "$INTERIM_DIR/super.faa" \
    --gcf "$OUT_DIR/genetrees.nwk" --scf "$scf" -T "$threads" -seed "$seed" --prefix "$tmp/cf" \
    -quiet
}
for pair in concat:concat.treefile astral:astral.tre; do
  name="${pair%%:*}" tree="$OUT_DIR/${pair#*:}"
  cached "cf:$name" "$(cache_key "$tree" "$INTERIM_DIR/super.faa" "$OUT_DIR/genetrees.nwk" \
    "$phylo_lock" "str:iqtree2 -te -m $concat_model --gcf --scf $scf -seed $seed")" cf_job "$tree"
  for ext in tree stat branch; do cp "$entry/cf.cf.$ext" "$OUT_DIR/cf_$name.cf.$ext"; done
done

# 6. Rooting on the outgroups, comparison with each other and with GAGA, the #18 decision.
ant_py "$here/compare.py" --concat "$OUT_DIR/concat.treefile" --astral "$OUT_DIR/astral.tre" \
  --gaga "$ANT_ROOT/data/sources/gaga/reference_tree.tre" --taxa "$OUT_DIR/taxa.tsv" \
  --cf-concat "$OUT_DIR/cf_concat" --cf-astral "$OUT_DIR/cf_astral" --out "$OUT_DIR"
cat "$OUT_DIR/comparison.tsv" "$OUT_DIR/decision.tsv"

step_output "$OUT_DIR"
