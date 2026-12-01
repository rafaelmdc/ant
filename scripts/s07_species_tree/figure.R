# Fig. 1: the rooted species tree, tips coloured by subfamily, the sting state of each ant at its
# tip (coded from the literature for the ancestral-state reconstruction), and support/gCF/sCF at
# the internal nodes. Drawn with ape (ant-r).
#
#   Rscript figure.R OUT_DIR PANELS_TSV
#
# PANELS_TSV: one row per panel with file, title, subtitle, tree (rooted Newick with
# support/gCF/sCF node labels, figure_labels.py) and tips (figure_labels.py). Writes
# OUT_DIR/<file>.png for each panel, OUT_DIR/fig_1_species_trees.pdf (one panel per page) and
# OUT_DIR/<file>_layout.tsv: the branches, node labels and legends of the PNG as boxes
# (kind, x0, y0, x1, y1, text, in plot units), from which the tests check that no node label
# touches a branch, another label or a legend.
#
# A tree without branch lengths is drawn with every branch one unit long, so each internal
# branch is wide enough for its label. Node labels are placed beside their node, on the side of
# the incoming branch away from the sister clade; where that is taken, the first free place
# along or beyond the branch, and failing that a free place nearby, joined to the node by a
# thin line.
suppressPackageStartupMessages(library(ape))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
out_dir <- args[1]
panels <- read.delim(args[2], stringsAsFactors = FALSE)

file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
source(file.path(dirname(sub("^--file=", "", file_arg)), "../lib/figure_layout.R"))

# Sting states in ink, grey and white (STATE_FILL, palette.R); hues mean subfamilies and events.
sting_cols <- STATE_FILL[c("functional", "reduced", "lost")]

draw <- function(p, layout_file = NULL) {
  tree <- ladderize(read.tree(p$tree), right = FALSE)
  tips <- read.delim(p$tips, colClasses = "character", quote = "")
  tips <- tips[match(tree$tip.label, tips$dataset_id), ]
  stopifnot(!anyNA(tips$dataset_id))
  group <- group_of(tips$subfamily, tips$role)
  tree$tip.label <- tips$species
  n <- Ntip(tree)
  has_lengths <- !is.null(tree$edge.length)
  if (!has_lengths) tree$edge.length <- rep(1, Nedge(tree))
  span <- max(node.depth.edgelength(tree))

  par(mar = c(3, 0.5, 4, 0.5), xpd = NA)
  plot(tree, type = "phylogram", cex = 0.6, font = 3, align.tip.label = TRUE,
       use.edge.length = TRUE, label.offset = 0.09 * span, x.lim = c(0, 1.2 * span),
       tip.color = ink, edge.width = 0.8, no.margin = FALSE,
       show.node.label = FALSE)
  pp <- get("last_plot.phylo", envir = .PlotPhyloEnv)
  depth <- max(pp$xx[1:n])

  # Subfamily: a square just before the name (ink names; gold and sky are too light for text).
  points(rep(depth + 0.077 * depth, n), pp$yy[1:n], pch = 15, cex = 0.75, col = sub_cols[group])
  # Sting state: one square per coded state (two for an uncertain a|b), "?" when unknown.
  for (i in seq_len(n)) {
    s <- tips$sting[i]
    if (s == "outgroup") next
    states <- strsplit(s, "|", fixed = TRUE)[[1]]
    for (k in seq_along(states)) {
      x <- depth + (0.02 + 0.03 * (k - 1)) * depth
      if (states[k] == "unknown") {
        text(x, pp$yy[i], "?", cex = 0.6, col = "grey40", font = 2)
      } else {
        points(x, pp$yy[i], pch = 22, bg = sting_cols[states[k]], col = ink, cex = 0.9)
      }
    }
  }

  blocked <- data.frame(kind = character(0), x0 = numeric(0), y0 = numeric(0),
                        x1 = numeric(0), y1 = numeric(0), text = character(0))
  if (has_lengths) {
    add.scale.bar(x = 0, y = -1.5, length = 0.05, cex = 0.6, lwd = 1)
    text(0.025, -3.2, "substitutions per site", cex = 0.6)
    blocked <- rbind(blocked, data.frame(kind = "scale", x0 = 0, y0 = -3.6,
                                         x1 = max(0.1, 0.025 + strwidth("substitutions per site",
                                                                        cex = 0.6) / 2),
                                         y1 = -1, text = "scale"))
  }
  title(p$title, cex.main = 0.95, line = 2.4, adj = 0)
  title(p$subtitle, cex.main = 0.7, font.main = 1, line = 1.2, adj = 0)

  used <- names(sub_cols)[names(sub_cols) %in% group]
  sub_title <- "Subfamily (square before the name)"
  lg1 <- legend("topleft", inset = c(0, -0.005), bty = "n", cex = 0.6,
                title = sub_title, title.adj = 0, legend = used,
                pch = 15, col = sub_cols[used], pt.cex = 1.1)
  sting_title <- "Sting state, from the literature"
  sting_text <- c(names(sting_cols), "unknown", "two squares: uncertain between two states",
                  "tip states for the ancestral-state reconstruction")
  lg2 <- legend("topleft", inset = c(0, 0.11), bty = "n", cex = 0.6, title = sting_title,
                title.adj = 0, legend = sting_text,
                pch = c(22, 22, 22, NA, NA, NA), pt.bg = c(sting_cols, NA, NA, NA),
                col = c(rep(ink, 3), NA, NA, NA), pt.cex = 1.1)
  text(lg2$rect$left + 0.5 * (lg2$text$x[1] - lg2$rect$left), lg2$text$y[4], "?", cex = 0.6,
       col = "grey40", font = 2)
  blocked <- rbind(blocked, legend_box(lg1, paste(c(sub_title, used), collapse = "; ")),
                   legend_box(lg2, paste(c(sting_title, sting_text), collapse = "; ")))

  # support/gCF/sCF at the internal nodes, clear of the branches, the legends and each other.
  segs <- branch_segments(tree, pp, depth)
  lab <- tree$node.label
  placed <- NULL
  if (!is.null(lab)) {
    keep <- which(lab != "")
    cex <- 0.38
    placed <- place_labels(tree, pp, n + keep, lab[keep], segs, blocked, cex, depth)
    for (j in which(placed$leader)) {
      v <- placed$node[j]
      cx <- min(max(pp$xx[v], placed$x0[j]), placed$x1[j])
      cy <- min(max(pp$yy[v], placed$y0[j]), placed$y1[j])
      segments(pp$xx[v], pp$yy[v], cx, cy, col = "grey60", lwd = 0.4)
    }
    text((placed$x0 + placed$x1) / 2, (placed$y0 + placed$y1) / 2, placed$text, cex = cex,
         col = "grey25")
  }

  if (!is.null(layout_file)) {
    rows <- rbind(data.frame(kind = "branch", segs, text = ""), blocked)
    if (!is.null(placed)) {
      rows <- rbind(rows, data.frame(kind = "label", placed[, c("x0", "y0", "x1", "y1")],
                                     text = placed$text))
    }
    write.table(rows, layout_file, sep = "\t", quote = FALSE, row.names = FALSE)
  }
}

pdf(file.path(out_dir, "fig_1_species_trees.pdf"), width = 10, height = 13)
for (i in seq_len(nrow(panels))) draw(panels[i, ])
invisible(dev.off())
for (i in seq_len(nrow(panels))) {
  png(file.path(out_dir, paste0(panels$file[i], ".png")), width = 10, height = 13, units = "in",
      res = 200)
  draw(panels[i, ], file.path(out_dir, paste0(panels$file[i], "_layout.tsv")))
  invisible(dev.off())
}
