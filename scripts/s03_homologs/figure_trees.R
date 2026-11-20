# Supplementary Fig. S1: the exploratory trees that define the Ag5 and PLA1 families (PDR, Step 3).
#
#   Rscript figure_trees.R OUT_STEM AG5_TREE AG5_TIPS AG5_TITLE PLA1_TREE PLA1_TIPS PLA1_TITLE
#
# Each tree is rooted on the edge that defines its family (the family is one side of that edge).
# Family branches are blue, everything else grey; in-anchors are blue circles and out-anchors
# orange triangles, both labelled. Writes OUT_STEM.pdf and OUT_STEM.png. Needs ape (ant-r).
suppressPackageStartupMessages(library(ape))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 7)
out <- args[1]
panels <- list(args[2:4], args[5:7])

family_col <- "#0072B2"  # Okabe-Ito blue
out_col <- "#D55E00"     # Okabe-Ito vermillion
other_col <- "grey70"

draw <- function(tree_file, tips_file, title, letter) {
  tree <- read.tree(tree_file)
  tips <- read.delim(tips_file, stringsAsFactors = FALSE, quote = "")
  family <- tips$tip[tips$class %in% c("member", "in_anchor")]
  tree <- root(tree, outgroup = family, resolve.root = TRUE)
  tree <- ladderize(tree)
  kind <- setNames(tips$class, tips$tip)[tree$tip.label]
  label <- setNames(tips$label, tips$tip)[tree$tip.label]
  # An edge is in the family when every tip below it is.
  n <- Ntip(tree)
  below <- prop.part(tree)  # tips under each internal node, node n + i
  inside <- function(node) {
    if (node <= n) return(kind[node] %in% c("member", "in_anchor"))
    all(kind[below[[node - n]]] %in% c("member", "in_anchor"))
  }
  colours <- ifelse(vapply(tree$edge[, 2], inside, logical(1)), family_col, other_col)
  radius <- max(node.depth.edgelength(tree))
  lim <- c(-1.3, 1.3) * radius  # room for the anchor labels
  plot(tree, type = "fan", show.tip.label = FALSE, edge.color = colours, edge.width = 0.6,
       no.margin = FALSE, main = "", x.lim = lim, y.lim = lim)
  title(main = paste0(letter, "  ", title), adj = 0, cex.main = 0.95, font.main = 1)
  anchors <- which(kind %in% c("in_anchor", "out_anchor"))
  is_in <- kind[anchors] == "in_anchor"
  # Labels go outward from each anchor, on a white box so branches do not run through them.
  last <- get("last_plot.phylo", envir = .PlotPhyloEnv)
  x <- last$xx[anchors]
  y <- last$yy[anchors]
  angle <- atan2(y, x)
  lx <- x + 0.05 * radius * cos(angle)
  ly <- y + 0.05 * radius * sin(angle)
  right <- cos(angle) >= 0
  text_cex <- 0.62
  w <- strwidth(label[anchors], cex = text_cex)
  h <- strheight(label[anchors], cex = text_cex)
  rect(ifelse(right, lx, lx - w) - 0.01 * radius, ly - 0.75 * h,
       ifelse(right, lx + w, lx) + 0.01 * radius, ly + 0.75 * h, col = "white", border = NA)
  text(lx[right], ly[right], label[anchors][right], adj = c(0, 0.5), cex = text_cex,
       col = ifelse(is_in[right], family_col, out_col))
  text(lx[!right], ly[!right], label[anchors][!right], adj = c(1, 0.5), cex = text_cex,
       col = ifelse(is_in[!right], family_col, out_col))
  tiplabels(tip = anchors, pch = ifelse(is_in, 21, 24), bg = ifelse(is_in, family_col, out_col),
            col = "black", cex = 1.1)
  legend("bottomleft", bty = "n", cex = 0.65,
         legend = c(sprintf("family: %d members + 2 in-anchors", sum(kind == "member")),
                    sprintf("outside the family: %d", sum(kind == "other")),
                    "in-anchor", "out-anchor"),
         col = c(family_col, other_col, "black", "black"), lwd = c(2, 2, NA, NA),
         pch = c(NA, NA, 21, 24), pt.bg = c(NA, NA, family_col, out_col))
}

render <- function() {
  par(mfrow = c(1, 2), mar = c(0.5, 0.5, 2, 0.5))
  draw(panels[[1]][1], panels[[1]][2], panels[[1]][3], "A")
  draw(panels[[2]][1], panels[[2]][2], panels[[2]][3], "B")
}
pdf(paste0(out, ".pdf"), width = 12, height = 6.4)
render()
invisible(dev.off())
png(paste0(out, ".png"), width = 12, height = 6.4, units = "in", res = 200, type = "cairo")
render()
invisible(dev.off())
