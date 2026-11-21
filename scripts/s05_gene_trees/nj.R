# Neighbour-joining baseline for Step 5 (PDR, Steps 4-5 rules).
#
#   Rscript nj.R ALIGNMENT MATRIX REPLICATES SEED OUT_TREEFILE
#
# ML distances under MATRIX (ModelFinder's matrix; phangorn's name for it), ape's nj, and
# REPLICATES bootstrap trees; each node is labelled with the percentage of bootstrap trees that
# hold its split (unrooted bipartitions). Needs ape and phangorn (ant-r).
suppressPackageStartupMessages({
  library(ape)
  library(phangorn)
})
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 5)
data <- read.phyDat(args[1], format = "fasta", type = "AA")
matrix <- args[2]
reps <- as.integer(args[3])
set.seed(as.integer(args[4]))
nj_tree <- function(x) nj(dist.ml(x, model = matrix))
tree <- nj_tree(data)
boot <- bootstrap.phyDat(data, nj_tree, bs = reps)
tree <- addConfidences(tree, boot)
tree$node.label <- round(100 * as.numeric(tree$node.label))
write.tree(tree, args[5])
