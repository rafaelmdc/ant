# Fig. S3: the species tree, with each branch's copy number, duplications and losses. Drawn with
# ape (ant-r).
#
#   Rscript figure.R OUT_DIR PANELS_TSV
#
# PANELS_TSV (figure_data.py): file, title, subtitle, tree (Newick with node labels, "_" for a
# space) and tips. Writes OUT_DIR/<file>.png, OUT_DIR/fig_s3_events.pdf (one panel per page) and
# OUT_DIR/<file>_layout.tsv, from which the tests check that no label touches another or a branch.
suppressPackageStartupMessages(library(ape))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
out_dir <- args[1]
panels <- read.delim(args[2], stringsAsFactors = FALSE, quote = "")
file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
source(file.path(dirname(sub("^--file=", "", file_arg)), "../lib/figure_layout.R"))

draw <- function(p, layout_file = NULL) {
  tree <- ladderize(read.tree(p$tree), right = FALSE)
  tips <- read.delim(p$tips, colClasses = "character", quote = "")
  tips <- tips[match(tree$tip.label, tips$dataset_id), ]
  stopifnot(!anyNA(tips$dataset_id))
  group <- group_of(tips$subfamily, tips$role)
  n <- Ntip(tree)
  tree$tip.label <- ifelse(tips$events == "", tips$species,
                           paste0(tips$species, "   [", tips$events, "]"))
  tree$edge.length <- rep(1, Nedge(tree))
  span <- max(node.depth.edgelength(tree))

  par(mar = c(1, 0.5, 4, 0.5), xpd = NA)
  plot(tree, type = "phylogram", cex = 0.6, align.tip.label = TRUE, label.offset = 0.02 * span,
       x.lim = c(0, 1.45 * span), y.lim = c(-5, n + 1), tip.color = sub_cols[group], edge.width = 0.8,
       no.margin = FALSE, show.node.label = FALSE)
  pp <- get("last_plot.phylo", envir = .PlotPhyloEnv)
  depth <- max(pp$xx[1:n])
  title(p$title, cex.main = 0.95, line = 2.4, adj = 0)
  title(p$subtitle, cex.main = 0.7, font.main = 1, line = 1.2, adj = 0)

  used <- names(sub_cols)[names(sub_cols) %in% group]
  key <- c("copies, lowest-highest over the analyses", "+ duplications, - losses on the branch",
           "events are robust/highest count")
  lg1 <- legend("topleft", bty = "n", cex = 0.6, title = "Subfamily (tip label)", title.adj = 0,
                legend = used, pch = 15, col = sub_cols[used], pt.cex = 1.1)
  key_title <- "Numbers (unverified)"
  if (!is.null(p$legend)) {  # another figure's own legend: its title, then its lines
    parts <- strsplit(p$legend, "|", fixed = TRUE)[[1]]
    key_title <- parts[1]
    key <- parts[-1]
  }
  lg2 <- legend("bottomleft", bty = "n", cex = 0.6, title = key_title, title.adj = 0,
                legend = key)
  blocked <- rbind(legend_box(lg1, "subfamilies"), legend_box(lg2, "numbers"))

  segs <- branch_segments(tree, pp, depth)
  lab <- gsub("_", " ", tree$node.label)
  keep <- which(lab != "")
  cex <- 0.4
  placed <- NULL
  if (length(keep)) {
    placed <- place_labels(tree, pp, n + keep, lab[keep], segs, blocked, cex, depth)
  }
  if (!is.null(placed)) {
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

# The figure's name from its first panel (fig_s4_ag5_concat: fig_s4); fig_s3 otherwise.
figure <- if (grepl("^fig_s[0-9]+_", panels$file[1])) sub("_[a-z0-9]+_[a-z]+$", "", panels$file[1]) else "fig_s3"
pdf(file.path(out_dir, paste0(figure, "_events.pdf")), width = 11, height = 14)
for (i in seq_len(nrow(panels))) draw(panels[i, ])
invisible(dev.off())
for (i in seq_len(nrow(panels))) {
  png(file.path(out_dir, paste0(panels$file[i], ".png")), width = 11, height = 14, units = "in",
      res = 200)
  draw(panels[i, ], file.path(out_dir, paste0(panels$file[i], "_layout.tsv")))
  invisible(dev.off())
}
