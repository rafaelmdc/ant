# Fig. 2 (Ag5) and Fig. S2 (PLA1): the rooted gappyout ML gene tree, tips coloured by subfamily,
# robust nodes marked, the copies that model the venom references starred (proposal, expected
# outputs). Drawn with ape (ant-r).
#
#   Rscript figure_tree.R OUT_DIR PANELS_TSV
#
# PANELS_TSV: one row per panel with file, title, tree (rooted Newick, gene-set names), tips
# (figure_tips.py), robust (robust_nodes.tsv) and sensitive (sensitive_splits.tsv). Writes
# OUT_DIR/<file>.png for each panel and OUT_DIR/fig_2_gene_trees.pdf with one panel per page.
suppressPackageStartupMessages(library(ape))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
out_dir <- args[1]
panels <- read.delim(args[2], stringsAsFactors = FALSE)

# The Fig. S1 ring colours, so a subfamily has the same colour in every figure.
file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
source(file.path(dirname(sub("^--file=", "", file_arg)), "../lib/palette.R"))
# The shared subfamily colours; venom-allergen models are marked by a black star (ink text).

group_of <- function(subfamily, role) {
  ifelse(role == "outgroup", "outgroups (not ants)",
         ifelse(subfamily %in% names(sub_cols), subfamily, "other ant subfamilies"))
}

# Node -> the tips below it, as one sorted comma-joined key per node.
clade_keys <- function(tree) {
  n <- Ntip(tree)
  keys <- character(tree$Nnode)
  for (node in (n + 1):(n + tree$Nnode)) {
    below <- extract.clade(tree, node)$tip.label
    keys[node - n] <- paste(sort(below), collapse = ",")
  }
  keys
}

# A split matches a node when it is the node's tips or their complement (the table is unrooted).
# The root's two children are one split; it is marked once, on the larger child.
split_match <- function(splits, keys, tree) {
  everything <- tree$tip.label
  hit <- sapply(keys, function(k) {
    tips <- strsplit(k, ",")[[1]]
    other <- paste(sort(setdiff(everything, tips)), collapse = ",")
    k %in% splits || other %in% splits
  })
  n <- Ntip(tree)
  children <- tree$edge[tree$edge[, 1] == n + 1, 2]
  children <- children[children > n]
  if (length(children) == 2 && all(hit[children - n])) {
    sizes <- sapply(children, function(c) length(extract.clade(tree, c)$tip.label))
    hit[children[which.min(sizes)] - n] <- FALSE
  }
  hit
}

draw <- function(p) {
  tree <- ladderize(read.tree(p$tree), right = FALSE)
  tips <- read.delim(p$tips, colClasses = "character")  # a blank copy stays "", not NA
  tips <- tips[match(tree$tip.label, tips$tip), ]
  robust <- read.delim(p$robust, stringsAsFactors = FALSE)
  sensitive <- read.delim(p$sensitive, stringsAsFactors = FALSE)
  group <- group_of(tips$subfamily, tips$role)
  # Robust nodes: resolved in ML and present in MrBayes and NJ; open when alignment-sensitive.
  keys <- clade_keys(tree)
  is_robust <- split_match(robust$split[robust$robust == "yes"], keys, tree)
  is_sensitive <- split_match(sensitive$split[sensitive$sensitive == "yes"], keys, tree)
  # Species and copy number; the tips table maps each copy to its protein ID.
  # "#" because a species name can end in a number (Myrmecia croslandi 2n=4).
  label <- ifelse(tips$copy == "", tips$species, paste0(tips$species, " #", tips$copy))
  label <- ifelse(tips$venom != "", paste0(label, "   [", tips$venom, " model]"), label)
  tree$tip.label <- label
  n <- Ntip(tree)

  depth <- max(node.depth.edgelength(tree))
  par(mar = c(3, 0.5, 4, 0.5), xpd = NA)
  plot(tree, type = "phylogram", cex = 0.42, align.tip.label = TRUE, underscore = TRUE,
       label.offset = 0.075 * depth, tip.color = "grey15",
       edge.width = 0.8, no.margin = FALSE, x.lim = c(0, 1.42 * depth))
  pp <- get("last_plot.phylo", envir = .PlotPhyloEnv)
  tip_x <- max(pp$xx[1:n])

  # Subfamily strip between the aligned tips and their labels.
  rect(tip_x + 0.015 * depth, pp$yy[1:n] - 0.5, tip_x + 0.06 * depth, pp$yy[1:n] + 0.5,
       col = sub_cols[group], border = NA)
  venom <- which(tips$venom != "")
  for (v in venom) draw_star(tip_x + 0.0685 * depth, pp$yy[v], 0.0055 * depth)

  nodes <- (n + 1):(n + tree$Nnode)
  # Every robust split of the table must be a node of the drawn tree.
  stopifnot(sum(is_robust) == sum(robust$robust == "yes"))
  solid <- nodes[is_robust & !is_sensitive]
  open <- nodes[is_robust & is_sensitive]
  points(pp$xx[solid], pp$yy[solid], pch = 21, bg = "black", col = "black", cex = 0.75)
  points(pp$xx[open], pp$yy[open], pch = 21, bg = "white", col = "black", cex = 0.75)

  add.scale.bar(x = 0, y = -1.5, length = 0.5, cex = 0.6, lwd = 1)
  text(0.25, -3.2, "substitutions per site", cex = 0.6)
  title(p$title, cex.main = 0.95, line = 2.4, adj = 0)
  title(p$subtitle, cex.main = 0.7, font.main = 1, line = 1.2, adj = 0)

  used <- names(sub_cols)[names(sub_cols) %in% group]
  lg <- legend("topleft", inset = c(0, -0.005), bty = "n", cex = 0.6, ncol = 1,
         title = "Subfamily (strip)", title.adj = 0,
         legend = c(used, "robust node", "robust, alignment-sensitive", "venom reference model"),
         pch = c(rep(15, length(used)), 21, 21, NA),
         col = c(sub_cols[used], "black", "black", NA),
         pt.bg = c(rep(NA, length(used)), "black", "white", NA), pt.cex = 1.1)
  k <- length(lg$text$x)
  draw_star(lg$text$x[k] - 0.5 * strwidth("MM", cex = 0.6), lg$text$y[k], 0.007 * depth)
}

pdf(file.path(out_dir, "fig_2_gene_trees.pdf"), width = 10, height = 16)
for (i in seq_len(nrow(panels))) draw(panels[i, ])
invisible(dev.off())
for (i in seq_len(nrow(panels))) {
  png(file.path(out_dir, paste0(panels$file[i], ".png")), width = 10, height = 16, units = "in",
      res = 200)
  draw(panels[i, ])
  invisible(dev.off())
}
