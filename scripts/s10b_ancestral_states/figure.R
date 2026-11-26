# Fig. 3 and Figs. S5-S7 from figure_data.py. Drawn with ape (ant-r).
#
#   Rscript figure.R FIGURES
#
# Fig. 3 (sting) and Fig. S5 (venom chemistry): the reconstruction on the ant species tree alone,
# FIGURES/fig_3/fig_3.png and .pdf, FIGURES/fig_s5/fig_s5.png and .pdf. Fig. S6: Fig. S4's drawing
# (lib/event_tree.R) with the sting reconstruction, one panel per family: FIGURES/fig_s6/
# fig_s6_<family>.png, their layout tables, fig_s6.pdf (a page per panel) and fig_s6.png (the two
# panels side by side). Fig. S7: the same for venom chemistry, FIGURES/fig_s7/.
suppressPackageStartupMessages(library(ape))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1)
out <- args[1]
file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
lib <- file.path(dirname(sub("^--file=", "", file_arg)), "../lib")
source(file.path(lib, "figure_layout.R"))
source(file.path(lib, "event_tree.R"))
read <- function(path) read.delim(path, stringsAsFactors = FALSE, quote = "")

# The ant tree with node pies and coded tip states, no gene events.
draw_state_tree <- function(p, legend_title) {
  tree <- ladderize(read.tree(p$tree), right = FALSE)
  tips <- read.delim(p$tips, colClasses = "character", quote = "")
  tips <- tips[match(tree$tip.label, tips$dataset_id), ]
  stopifnot(!anyNA(tips$dataset_id))
  group <- group_of(tips$subfamily, tips$role)
  n <- Ntip(tree)
  tree$edge.length <- rep(1, Nedge(tree))
  span <- max(node.depth.edgelength(tree))
  par(mar = c(1, 0.5, 4, 0.5), xpd = NA)
  plot(tree, type = "phylogram", x.lim = c(0, 1.45 * span), y.lim = c(-7, n + 1),
       show.tip.label = FALSE, edge.color = plain, edge.width = 0.9, no.margin = FALSE)
  pp <- get("last_plot.phylo", envir = .PlotPhyloEnv)
  tx <- pp$xx[1:n]
  ty <- pp$yy[1:n]
  depth <- max(tx)
  title(p$title, cex.main = 1, line = 2.4, adj = 0)
  title(p$subtitle, cex.main = 0.7, font.main = 1, line = 1.2, adj = 0)
  short <- tx < depth
  segments(tx[short], ty[short], depth, ty[short], col = faint, lty = 3, lwd = 0.7)
  cols <- draw_states(p, tree, pp, depth + 0.012 * span, ty, span)
  points(rep(depth + 0.05 * span, n), ty, pch = 15, cex = 0.75, col = sub_cols[group])
  text(depth + 0.065 * span, ty, tips$species, adj = 0, cex = 0.6, font = 3, col = ink)
  used <- names(sub_cols)[names(sub_cols) %in% group]
  legend("topleft", bty = "n", cex = 0.6, title = "Subfamily", title.adj = 0, legend = used,
         pch = 15, col = sub_cols[used], pt.cex = 1.1)
  legend("bottomleft", bty = "n", cex = 0.65, title.adj = 0, title = legend_title,
         legend = c(gsub("_", " ", cols), "unknown"), pch = 22,
         pt.bg = c(STATE_COLS[cols], "white"), col = "grey20", pt.cex = 1.2)
}

state_figure <- function(folder, name, legend_title) {
  p <- read(file.path(folder, paste0(name, "_panel.tsv")))[1, ]
  pdf(file.path(folder, paste0(name, ".pdf")), width = 11, height = 14)
  draw_state_tree(p, legend_title)
  invisible(dev.off())
  png(file.path(folder, paste0(name, ".png")), width = 11, height = 14, units = "in", res = 200)
  draw_state_tree(p, legend_title)
  invisible(dev.off())
}

state_figure(file.path(out, "fig_3"), "fig_3", "Sting (pie: share of maps; square: coded)")
state_figure(file.path(out, "fig_s5"), "fig_s5",
             "Venom chemistry (pie: share of maps; square: coded)")

# One page per panel, and the panels side by side.
events_figure <- function(name) {
  folder <- file.path(out, name)
  panels <- read(file.path(folder, "panels.tsv"))
  draw_panels(folder, panels, paste0(name, ".pdf"))
  png(file.path(folder, paste0(name, ".png")), width = 22, height = 14, units = "in", res = 150)
  par(mfrow = c(1, nrow(panels)))
  for (i in seq_len(nrow(panels))) draw_events(panels[i, ])
  invisible(dev.off())
}
events_figure("fig_s6")
events_figure("fig_s7")
