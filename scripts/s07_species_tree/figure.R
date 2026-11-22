# Fig. 1: the rooted species tree, tips coloured by subfamily, the sting state of each ant at its
# tip (Step 10 coding), and support/gCF/sCF at the internal nodes. Drawn with ape (ant-r).
#
#   Rscript figure.R OUT_DIR PANELS_TSV
#
# PANELS_TSV: one row per panel with file, title, subtitle, tree (rooted Newick with
# support/gCF/sCF node labels, figure_labels.py) and tips (figure_labels.py). Writes
# OUT_DIR/<file>.png for each panel and OUT_DIR/fig_1_species_trees.pdf, one panel per page.
suppressPackageStartupMessages(library(ape))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
out_dir <- args[1]
panels <- read.delim(args[2], stringsAsFactors = FALSE)

# The Fig. S1 colours, so a subfamily has the same colour in every figure.
sub_cols <- c(
  Myrmicinae = "#E6AB02", Formicinae = "#E7298A", Ponerinae = "#1B9E77",
  Dolichoderinae = "#7570B3", Dorylinae = "#8C510A", Pseudomyrmecinae = "#56B4E9",
  "other ant subfamilies" = "#A6A6A6", "outgroups (not ants)" = "black"
)
sting_cols <- c(functional = "#1A9641", reduced = "#FDAE61", lost = "#D7191C")

group_of <- function(subfamily, role) {
  ifelse(role == "outgroup", "outgroups (not ants)",
         ifelse(subfamily %in% names(sub_cols), subfamily, "other ant subfamilies"))
}

draw <- function(p) {
  tree <- ladderize(read.tree(p$tree), right = FALSE)
  tips <- read.delim(p$tips, colClasses = "character", quote = "")
  tips <- tips[match(tree$tip.label, tips$dataset_id), ]
  stopifnot(!anyNA(tips$dataset_id))
  group <- group_of(tips$subfamily, tips$role)
  tree$tip.label <- tips$species
  n <- Ntip(tree)
  has_lengths <- !is.null(tree$edge.length)
  span <- if (has_lengths) max(node.depth.edgelength(tree)) else max(node.depth(tree))

  par(mar = c(3, 0.5, 4, 0.5), xpd = NA)
  plot(tree, type = "phylogram", cex = 0.6, font = 3, align.tip.label = TRUE,
       use.edge.length = has_lengths, label.offset = 0.09 * span,
       tip.color = sub_cols[group], edge.width = 0.8, no.margin = FALSE,
       show.node.label = FALSE)
  pp <- get("last_plot.phylo", envir = .PlotPhyloEnv)
  depth <- max(pp$xx[1:n])

  # Sting state: one square per coded state (two for an uncertain a|b), open when unknown.
  for (i in seq_len(n)) {
    s <- tips$sting[i]
    if (s == "outgroup") next
    states <- strsplit(s, "|", fixed = TRUE)[[1]]
    for (k in seq_along(states)) {
      x <- depth + (0.02 + 0.03 * (k - 1)) * depth
      if (states[k] == "unknown") {
        points(x, pp$yy[i], pch = 22, bg = "white", col = "grey40", cex = 0.9)
      } else {
        points(x, pp$yy[i], pch = 22, bg = sting_cols[states[k]], col = "grey20", cex = 0.9)
      }
    }
  }

  # support/gCF/sCF at the internal nodes.
  lab <- tree$node.label
  if (!is.null(lab)) {
    keep <- which(lab != "")
    nodes <- n + keep
    text(pp$xx[nodes], pp$yy[nodes], lab[keep], cex = 0.38, pos = 2, offset = 0.15,
         col = "grey25")
  }

  if (has_lengths) {
    add.scale.bar(x = 0, y = -1.5, length = 0.05, cex = 0.6, lwd = 1)
    text(0.025, -3.2, "substitutions per site", cex = 0.6)
  }
  title(p$title, cex.main = 0.95, line = 2.4, adj = 0)
  title(p$subtitle, cex.main = 0.7, font.main = 1, line = 1.2, adj = 0)

  used <- names(sub_cols)[names(sub_cols) %in% group]
  legend("topleft", inset = c(0, -0.005), bty = "n", cex = 0.6,
         title = "Subfamily (tip label)", title.adj = 0, legend = used,
         pch = 15, col = sub_cols[used], pt.cex = 1.1)
  legend("topleft", inset = c(0, 0.14), bty = "n", cex = 0.6, title = "Sting (Step 10)",
         title.adj = 0,
         legend = c(names(sting_cols), "unknown", "two squares: uncertain between two states"),
         pch = c(22, 22, 22, 22, NA), pt.bg = c(sting_cols, "white", NA),
         col = c(rep("grey20", 3), "grey40", NA), pt.cex = 1.1)
}

pdf(file.path(out_dir, "fig_1_species_trees.pdf"), width = 10, height = 13)
for (i in seq_len(nrow(panels))) draw(panels[i, ])
invisible(dev.off())
for (i in seq_len(nrow(panels))) {
  png(file.path(out_dir, paste0(panels$file[i], ".png")), width = 10, height = 13, units = "in",
      res = 200)
  draw(panels[i, ])
  invisible(dev.off())
}
