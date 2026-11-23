#!/usr/bin/env bash
# s06_codon_signal: codon alignments, saturation and nucleotide trees for the core families
# (PDR, Step 6 rules). Run with: make s06
# Per family: each protein's CDS (codons.py prepare), PAL2NAL on Step 4's untrimmed alignment,
# the gappyout codon columns (trimAl -colnumbering on the same alignment), saturation by codon
# position (ape), and two IQ-TREE trees (all positions; positions 1+2), partitioned by codon
# position. The four trees run `parallel` at once through this script's `tree` mode.
# shellcheck source=../lib/common.sh
source "$ANT_ROOT/scripts/lib/common.sh"
here="$ANT_ROOT/scripts/s06_codon_signal"
names_py="$ANT_ROOT/scripts/s04_alignment/names.py"
s04="$ANT_ROOT/results/s04_alignment"
p() { param "s06_codon_signal.$1"; }
seed="$(param global.seed)"

# Worker mode: one nucleotide tree (FAMILY nt|nt12) in the family's interim folder.
if [[ "${1:-}" == tree ]]; then
  w="$INTERIM_DIR/$2"
  case "$3" in
    nt) aln="codon_gappyout.fna" part="pos123.nex" ;;
    nt12) aln="nt12_gappyout.fna" part="pos12.nex" ;;
    *) echo "unknown tree $3" >&2 && exit 2 ;;
  esac
  in_env ant-phylo iqtree2 -s "$w/$aln" -p "$w/$part" -m "$(p model)" -B "$(p ufboot)" \
    -alrt "$(p alrt)" -T 1 -seed "$seed" --prefix "$w/ml_$3" -quiet
  exit 0
fi

families="$(param s03_homologs.families)"
# The raw CDS files are declared through Step 1's checksum manifest and the download manifest.
step_input config/params.toml data/checksums/raw.sha256 data/inventory/download_manifest.tsv \
  results/s03_homologs results/s04_alignment results/s07_species_tree/rooted \
  results/s07_species_tree/taxa.tsv envs/ant-phylo.linux-64.lock.txt envs/ant-r.linux-64.lock.txt
for family in $families; do step_input "results/s05_gene_trees/$family/ml_gappyout.treefile"; done
read -r -a pal2nal_options <<<"$(p pal2nal_options)"

for family in $families; do
  a="$s04/$family" w="$INTERIM_DIR/$family" d="$OUT_DIR/$family"
  mkdir -p "$w" "$d"
  echo "$family: $(ant_py "$here/codons.py" prepare --faa \
    "$ANT_ROOT/results/s03_homologs/$family/$family.faa" --aln "$a/untrimmed.aln" \
    --names "$a/names.tsv" --raw "$ANT_ROOT/data/raw" --out "$w")"
  in_env ant-phylo pal2nal.pl "$w/protein.aln" "$w/cds.fna" "${pal2nal_options[@]}" \
    >"$w/codon_untrimmed.fna"
  in_env ant-phylo trimal -in "$a/untrimmed.aln" -out "$w/gappyout_check.aln" -gappyout \
    -colnumbering >"$w/columns.txt"
  ant_py "$here/codons.py" gappyout --codon "$w/codon_untrimmed.fna" --protein \
    "$a/untrimmed.aln" --kept "$w/protein.aln" --columns "$w/columns.txt" --out "$w"
  masked="$(ant_py "$here/codons.py" check --protein "$a/gappyout.aln" \
    --codon "$w/codon_gappyout.fna")"
  echo "$family: $masked gappyout codons gapped (they encode another residue)"
  cut -f1,3- "$w/cds_match.tsv" >"$d/cds_match.tsv"  # real names only
  for aln in codon_gappyout nt12_gappyout; do
    ant_py "$names_py" restore-fasta "$w/$aln.fna" "$d/$aln.fna" "$a/names.tsv"
  done
done

for family in $families; do printf '%s nt\n%s nt12\n' "$family" "$family"; done |
  xargs -P "$(p parallel)" -n 2 bash "$0" tree

for family in $families; do
  w="$INTERIM_DIR/$family" d="$OUT_DIR/$family"
  for tree in nt nt12; do
    ant_py "$names_py" restore-newick "$w/ml_$tree.treefile" "$d/ml_$tree.treefile" \
      "$s04/$family/names.tsv"
    cp "$w/ml_$tree.iqtree" "$d/"
  done
  in_env ant-r Rscript "$here/saturation.R" "$d/codon_gappyout.fna" "$d/saturation.tsv" \
    "$(p saturation_model)"
  # Each data type's tree against both species trees; the protein tree is Step 5's.
  s07="$ANT_ROOT/results/s07_species_tree"
  ant_py "$here/compare.py" family --family "$family" \
    --aa "$ANT_ROOT/results/s05_gene_trees/$family/ml_gappyout.treefile" \
    --nt "$d/ml_nt.treefile" --nt12 "$d/ml_nt12.treefile" \
    --species "concat=$s07/rooted/concat.tre" "astral=$s07/rooted/astral.tre" \
    --taxa "$s07/taxa.tsv" --min-ufboot "$(param s05_gene_trees.min_ufboot)" \
    --min-alrt "$(param s05_gene_trees.min_alrt)" --out "$OUT_DIR"
done
ant_py "$here/compare.py" decide --out "$OUT_DIR"
step_output "$OUT_DIR"
