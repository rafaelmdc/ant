# Fig. S4: the losses on the species tree, as the genomes support them. Drawn with ape (ant-r).
#
#   Rscript figure.R OUT_DIR PANELS_TSV
#
# PANELS_TSV (figure_data.py): file, title, subtitle, tree (branch ids at the nodes), branches
# (losses per branch) and tips (copies per species). One dot per loss, on its branch. Writes
# OUT_DIR/<file>.png, OUT_DIR/fig_s4_losses.pdf (one panel per page) and OUT_DIR/<file>_layout.tsv,
# from which the tests check that every loss has its dot and the legends touch nothing.
suppressPackageStartupMessages(library(ape))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
out_dir <- args[1]
panels <- read.delim(args[2], stringsAsFactors = FALSE, quote = "")
file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
source(file.path(dirname(sub("^--file=", "", file_arg)), "../lib/figure_layout.R"))

# Colour-blind safe on white; the fill (solid or hollow) says the same as the colour.
col_supported <- "#C2410C"
col_unresolved <- "#2F6FB0"
ink <- "#1A1A1A"
muted <- "#6B6B66"
plain <- "#B5B5AF"
faint <- "#D3D3CD"

draw <- function(p, layout_file = NULL) {
  tree <- ladderize(read.tree(p$tree), right = FALSE)
  tips <- read.delim(p$tips, colClasses = "character", quote = "")
  tips <- tips[match(tree$tip.label, tips$dataset_id), ]
  stopifnot(!anyNA(tips$dataset_id))
  copies <- as.integer(tips$copies)
  group <- group_of(tips$subfamily, tips$role)
  br <- read.delim(p$branches, stringsAsFactors = FALSE, quote = "", na.strings = NULL)
  n <- Ntip(tree)
  # The row of `br` for each edge, by the node at its end.
  key <- ifelse(tree$edge[, 2] <= n, tree$tip.label[tree$edge[, 2]],
                tree$node.label[pmax(tree$edge[, 2] - n, 1)])
  row <- ifelse(tree$edge[, 2] <= n, match(key, br$dataset_id), match(key, br$branch))
  get <- function(name) ifelse(is.na(row), 0, as.integer(br[[name]][row]))
  supported <- get("supported")
  unresolved <- get("unresolved")
  refuted <- get("refuted")
  losses <- supported + unresolved + refuted
  absent <- !is.na(row) & br$absent[row] == "yes"

  tree$tip.label <- tips$species
  tree$edge.length <- rep(1, Nedge(tree))
  span <- max(node.depth.edgelength(tree))
  par(mar = c(1, 0.5, 4, 0.5), xpd = NA)
  edge_col <- ifelse(losses > 0, ifelse(unresolved > 0, col_unresolved, col_supported),
                     ifelse(absent, faint, plain))
  plot(tree, type = "phylogram", cex = 0.6, align.tip.label = FALSE, label.offset = 0.02 * span,
       x.lim = c(0, 1.5 * span), y.lim = c(-6, n + 1), show.tip.label = FALSE,
       edge.color = edge_col, edge.width = ifelse(losses > 0, 2.6, 0.9),
       edge.lty = ifelse(absent, 2, 1), no.margin = FALSE)
  pp <- get0("last_plot.phylo", envir = .PlotPhyloEnv)
  depth <- max(pp$xx[1:n])
  title(p$title, cex.main = 1, line = 2.4, adj = 0)
  title(p$subtitle, cex.main = 0.7, font.main = 1, line = 1.2, adj = 0)

  # Species: a subfamily square, the name (faint when no copy is left) and a bar of its copies.
  short <- pp$xx[1:n] < depth
  segments(pp$xx[1:n][short], pp$yy[1:n][short], depth, pp$yy[1:n][short], col = faint, lty = 3,
           lwd = 0.7)
  sq <- depth + 0.015 * span
  points(rep(sq, n), pp$yy[1:n], pch = 15, cex = 0.75, col = sub_cols[group])
  name_x <- depth + 0.03 * span
  text(name_x, pp$yy[1:n], tips$species, adj = 0, cex = 0.6, font = 3,
       col = ifelse(copies == 0, "#8A8A84", ink))
  bar_x <- depth + 0.22 * span
  unit <- 0.016 * span
  rect(bar_x, pp$yy[1:n] - 0.3, bar_x + copies * unit, pp$yy[1:n] + 0.3, col = "#8C8C86",
       border = NA)
  text(bar_x + copies * unit + 0.006 * span, pp$yy[1:n], copies, adj = 0, cex = 0.5, col = muted)
  text(bar_x, n + 1.1, "copies per species", adj = 0, cex = 0.5, col = muted)

  # One dot per loss, spread along the middle of its branch.
  x0 <- pp$xx[tree$edge[, 1]]
  x1 <- pp$xx[tree$edge[, 2]]
  y <- pp$yy[tree$edge[, 2]]
  marks <- NULL
  size <- 1.15
  for (i in which(losses > 0)) {
    kinds <- rep(c("supported", "unresolved", "refuted"), c(supported[i], unresolved[i], refuted[i]))
    step <- 0.27 * (x1[i] - x0[i])
    at <- (x0[i] + x1[i]) / 2 + (seq_along(kinds) - (length(kinds) + 1) / 2) * step
    pch <- c(supported = 21, unresolved = 21, refuted = 4)[kinds]
    points(at, rep(y[i], length(at)), pch = pch, cex = size, lwd = 1.6,
           col = ifelse(kinds == "supported", "white",
                        ifelse(kinds == "refuted", ink, col_unresolved)),
           bg = ifelse(kinds == "supported", col_supported, "white"))
    r <- 0.5 * size * strheight("0", cex = 1)
    marks <- rbind(marks, data.frame(kind = kinds, x0 = at - r * 0.2, y0 = y[i] - r,
                                     x1 = at + r * 0.2, y1 = y[i] + r, text = br$branch[row[i]]))
  }

  used <- names(sub_cols)[names(sub_cols) %in% group]
  lg1 <- legend("topleft", bty = "n", cex = 0.6, title = "Subfamily", title.adj = 0, legend = used,
                pch = 15, col = sub_cols[used], pt.cex = 1.1)
  key_text <- c("loss supported: no intact copy of the lost lineage found", "loss unresolved by the genomes",
                "no species below has a copy")
  key_pch <- c(21, 21, NA)
  key_col <- c("white", col_unresolved, muted)
  key_bg <- c(col_supported, "white", NA)
  key_lty <- c(NA, NA, 2)
  if (any(refuted > 0)) {
    key_text <- c(key_text, "loss refuted: an intact copy of the lost lineage was found")
    key_pch <- c(key_pch, 4)
    key_col <- c(key_col, ink)
    key_bg <- c(key_bg, NA)
    key_lty <- c(key_lty, NA)
  }
  lg2 <- legend("bottomleft", bty = "n", cex = 0.65, title = "One dot per loss", title.adj = 0,
                legend = key_text, pch = key_pch, col = key_col, pt.bg = key_bg, lty = key_lty,
                pt.cex = 1.3, pt.lwd = 1.6, seg.len = 1.6)
  if (!is.null(layout_file)) {
    rows <- rbind(data.frame(kind = "branch", branch_segments(tree, pp, depth), text = ""),
                  legend_box(lg1, "subfamilies"), legend_box(lg2, "losses"), marks)
    write.table(rows, layout_file, sep = "\t", quote = FALSE, row.names = FALSE)
  }
}

pdf(file.path(out_dir, "fig_s4_losses.pdf"), width = 11, height = 14)
for (i in seq_len(nrow(panels))) draw(panels[i, ])
invisible(dev.off())
for (i in seq_len(nrow(panels))) {
  png(file.path(out_dir, paste0(panels$file[i], ".png")), width = 11, height = 14, units = "in",
      res = 200)
  draw(panels[i, ], file.path(out_dir, paste0(panels$file[i], "_layout.tsv")))
  invisible(dev.off())
}
