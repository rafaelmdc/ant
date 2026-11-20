#!/usr/bin/env bash
# Exploratory-tree variants for one family's Step 3 alignments, each scored against a reference
# tree by compare_trees.py. Used to choose the Step 3 tree method; see
# docs/reports/s03_homologs/checks/exploratory_tree_method.md.
#
#   tree_variants.sh FAMILY ALIGNMENT_DIR REFERENCE_TREEFILE OUT_DIR [REFERENCE_MIN [VARIANT...]]
#
# REFERENCE_MIN is the reference tree's support threshold (default 95, UFBoot; 0.95 for a FastTree
# reference). VARIANT names pick which variants to run (default: all six, in the order below).
#
# ALIGNMENT_DIR holds tree_input.aln (MAFFT) and tree_input.trimmed.aln (trimAl), as s03 leaves
# them in data/interim/s03_homologs/<family>/tree/. Writes OUT_DIR/<variant>/ (tree, log,
# agreement and differences) and OUT_DIR/variants.tsv (each variant's agreement row, with its
# alignment and wall seconds).
# shellcheck source=../lib/common.sh
source "$(dirname "${BASH_SOURCE[0]}")/../lib/common.sh"
family="$1" alignments="$2" reference="$3" out="$4" reference_min="${5:-95}"
chosen=("${@:6}")
seed="$(param global.seed)"
mkdir -p "$out"

# Anchors as the step names them in its trees.
anchors() { # ROLE
  awk -F'\t' -v fam="$family" -v col="$1" 'NR == 1 { for (i = 1; i <= NF; i++) h[$i] = i; next }
    $h["family"] == fam { print $h[col] }' "$ANT_ROOT/config/families.tsv" |
    tr ';' '\n' | sed 's/^/ANCHOR__/' | paste -sd,
}
ins="$(anchors in_anchors)" outs="$(anchors out_anchors)"

variant() { # NAME ALIGNMENT SUPPORT_MIN COMMAND... (the command writes $dir/exploratory.treefile)
  local name="$1" aln="$2" min="$3" start end
  shift 3
  if ((${#chosen[@]})) && [[ " ${chosen[*]} " != *" $name "* ]]; then return 0; fi
  dir="$out/$name"
  mkdir -p "$dir"
  start="$(date +%s)"
  "$@"
  end="$(date +%s)"
  ant_py "$ANT_ROOT/scripts/s03_homologs/compare_trees.py" --reference "$reference" \
    --test "$dir/exploratory.treefile" --family "$family" --in-anchors "$ins" \
    --out-anchors "$outs" --reference-min "$reference_min" --test-min "$min" --out-dir "$dir" \
    >"$dir/compare.txt" 2>&1
  [[ -s "$out/variants.tsv" ]] ||
    printf 'variant\talignment\twall_seconds\t%s\n' "$(head -1 "$dir/$family"_tree_agreement.tsv)" \
      >"$out/variants.tsv"
  printf '%s\t%s\t%s\t%s\n' "$name" "$(basename "$aln")" "$((end - start))" \
    "$(tail -1 "$dir/$family"_tree_agreement.tsv)" >>"$out/variants.tsv"
}

run_fasttree() { # ALIGNMENT EXTRA_ARGS...
  local aln="$1"
  shift
  in_env ant-busco fasttree -lg -gamma "$@" -seed "$seed" -log "$dir/exploratory.log" "$aln" \
    >"$dir/exploratory.treefile" 2>/dev/null
}

run_iqtree_alrt() { # ALIGNMENT (IQ-TREE's standard search, SH-aLRT supports, no UFBoot)
  in_env ant-phylo iqtree2 -s "$1" -m MFP --mset LG,WAG,JTT --mrate G --alrt 1000 \
    -seed "$seed" -T 8 --mem 8G --prefix "$dir/exploratory" -quiet >/dev/null
}

run_iqtree_fast() { # ALIGNMENT (IQ-TREE's FastTree-like search, SH-aLRT supports)
  in_env ant-phylo iqtree2 -s "$1" -m MFP --mset LG,WAG,JTT --mrate G --fast --alrt 1000 \
    -seed "$seed" -T 8 --mem 8G --prefix "$dir/exploratory" -quiet >/dev/null
}

:>"$out/variants.tsv"
raw="$alignments/tree_input.aln" trimmed="$alignments/tree_input.trimmed.aln"
accurate=(-spr 4 -mlacc 2 -slownni) # FastTree's documented slower, more accurate search
variant fasttree_trimmed "$trimmed" 0.95 run_fasttree "$trimmed"
variant fasttree_untrimmed "$raw" 0.95 run_fasttree "$raw"
variant fasttree_accurate_trimmed "$trimmed" 0.95 run_fasttree "$trimmed" "${accurate[@]}"
variant fasttree_accurate_untrimmed "$raw" 0.95 run_fasttree "$raw" "${accurate[@]}"
variant iqtree_fast_trimmed "$trimmed" 80 run_iqtree_fast "$trimmed"
variant iqtree_alrt_trimmed "$trimmed" 80 run_iqtree_alrt "$trimmed"
cat "$out/variants.tsv"
