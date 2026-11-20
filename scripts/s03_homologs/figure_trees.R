# Supplementary Fig. S1: the exploratory trees that define the Ag5 and PLA1 families (PDR, Step 3).
#
#   Rscript figure_trees.R OUT_DIR PANELS_TSV
#
# PANELS_TSV has one row per panel: file (output name, no extension), letter, name (family),
# method, measure (support measure), support (of the defining split), domain (Pfam domain the
# candidates share), tree (Newick) and tips (figure_tips.py table).
#
# Each panel is one page: the tree as a fan, rooted on the edge that defines the family, so the
# family is one wedge, and fitted to the page. The family's branches are blue on a pale blue
# wedge, everything else grey; venom references (in-anchors) are blue circles and non-venom
# relatives (out-anchors) orange triangles, both labelled; a black diamond marks the defining split
# and gives its support. The legend counts the family's members and the candidates outside it.
# Writes OUT_DIR/<file>.png per panel and OUT_DIR/fig_s1_exploratory_trees.pdf with every panel,
# one per page. Needs ape (ant-r).
suppressPackageStartupMessages(library(ape))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
out_dir <- args[1]
panels <- read.delim(args[2], stringsAsFactors = FALSE, quote = "")

family_col <- "#0072B2"  # Okabe-Ito blue
out_col <- "#D55E00"     # Okabe-Ito vermillion
other_col <- "grey65"
wedge_col <- adjustcolor(family_col, alpha.f = 0.10)

# Angular span of a contiguous run of tips on the fan, padded by half a tip step: the circular
# complement of the largest gap between their angles.
span <- function(angles, n) {
  a <- sort(angles %% (2 * pi))
  gaps <- diff(c(a, a[1] + 2 * pi))
  i <- which.max(gaps)
  from <- a[i %% length(a) + 1]
  to <- a[i]
  if (to < from) to <- to + 2 * pi
  c(from, to) + c(-1, 1) * pi / n
}

sector <- function(from, to, r0, r1, col) {
  t <- seq(from, to, length.out = 200)
  polygon(c(r0 * cos(t), r1 * cos(rev(t))), c(r0 * sin(t), r1 * sin(rev(t))), col = col,
          border = NA)
}

# Text placed outward from the centre at angle `a`, on a white box so branches do not run
# through it.
radial_text <- function(x, y, a, labels, cex, col, font = 1, box = TRUE) {
  right <- cos(a) >= 0
  w <- strwidth(labels, cex = cex, font = font)
  h <- strheight(labels, cex = cex, font = font)
  if (box) {
    pad <- 0.4 * strwidth("m", cex = cex)
    rect(ifelse(right, x, x - w) - pad, y - h / 2 - pad, ifelse(right, x + w, x) + pad,
         y + h / 2 + pad, col = "white", border = NA)
  }
  for (side in c(TRUE, FALSE)) {
    k <- right == side
    if (any(k)) text(x[k], y[k], labels[k], adj = c(if (side) 0 else 1, 0.5), cex = cex,
                     col = col[k], font = font)
  }
}

draw <- function(p) {
  tree <- read.tree(p$tree)
  tips <- read.delim(p$tips, stringsAsFactors = FALSE, quote = "")
  family <- tips$tip[tips$class %in% c("member", "in_anchor")]
  tree <- ladderize(root(tree, outgroup = family, resolve.root = TRUE))
  kind <- setNames(tips$class, tips$tip)[tree$tip.label]
  label <- setNames(tips$label, tips$tip)[tree$tip.label]
  n <- Ntip(tree)
  in_family <- kind %in% c("member", "in_anchor")
  below <- prop.part(tree)  # tips under each internal node, node n + i
  inside <- function(node) {
    if (node <= n) return(in_family[node])
    all(in_family[below[[node - n]]])
  }
  colours <- ifelse(vapply(tree$edge[, 2], inside, logical(1)), family_col, other_col)
  radius <- max(node.depth.edgelength(tree))

  # Coordinates first (an invisible tree), so the plot can be fitted to the tree's extent.
  fan <- function(edge_col, lim_x, lim_y) {
    plot(tree, type = "fan", show.tip.label = FALSE, edge.color = edge_col, edge.width = 0.9,
         no.margin = FALSE, x.lim = lim_x, y.lim = lim_y)
  }
  fan("transparent", c(-1, 1) * radius, c(-1, 1) * radius)
  last <- get("last_plot.phylo", envir = .PlotPhyloEnv)
  xx <- last$xx
  yy <- last$yy
  angle <- atan2(yy, xx)
  dist <- sqrt(xx^2 + yy^2)
  node <- getMRCA(tree, which(in_family))
  wedge <- span(angle[which(in_family)], n)
  outer <- 1.04 * max(dist[which(in_family)])
  mid <- mean(wedge)
  # Fit the page to the tree, the wedge's arc and the family label.
  arc <- seq(wedge[1], wedge[2], length.out = 50)
  bx <- c(xx, outer * cos(arc), (outer + 0.12 * radius) * cos(mid))
  by <- c(yy, outer * sin(arc), (outer + 0.12 * radius) * sin(mid))
  centre <- c(mean(range(bx)), mean(range(by)))
  half <- 0.56 * max(diff(range(bx)), diff(range(by)))  # room for the labels round the tree
  lim_x <- centre[1] + c(-1, 1) * half
  lim_y <- centre[2] + c(-1, 1) * half
  fan("transparent", lim_x, lim_y)  # the wedge must be drawn in the tree's own coordinates
  sector(wedge[1], wedge[2], 0.5 * dist[node], outer, wedge_col)
  par(new = TRUE)
  fan(colours, lim_x, lim_y)
  par(xpd = NA)  # labels may run into the margins

  radial_text((outer + 0.03 * radius) * cos(mid), (outer + 0.03 * radius) * sin(mid), mid,
              sprintf("%s family", p$name), cex = 1.3, col = family_col, font = 2, box = FALSE)

  # Anchors: symbol on the tip, label just outside it.
  anchors <- which(kind %in% c("in_anchor", "out_anchor"))
  is_in <- kind[anchors] == "in_anchor"
  a <- angle[anchors]
  r <- dist[anchors] + 0.04 * radius
  # "Name, what it is (accession)" -> "Name (accession)" over "what it is".
  wrapped <- sub("^([^,]*), (.*) \\(([^)]*)\\)$", "\\1 (\\3)\n\\2", label[anchors])
  radial_text(r * cos(a), r * sin(a), a, wrapped, cex = 0.9,
              col = ifelse(is_in, family_col, out_col))
  tiplabels(tip = anchors, pch = ifelse(is_in, 21, 24), bg = ifelse(is_in, family_col, out_col),
            col = "black", cex = 1.8)

  # The defining split: the edge into the family's root node. Its label goes away from the family.
  a <- mid + pi
  radial_text(xx[node] + 0.05 * radius * cos(a), yy[node] + 0.05 * radius * sin(a), a,
              sprintf("defining split: %s %s", p$measure, p$support), cex = 0.95,
              col = "black", font = 2)
  points(xx[node], yy[node], pch = 23, bg = "black", col = "white", cex = 1.9)

  title(main = sprintf("%s  %s: which candidates belong to the family", p$letter, p$name),
        adj = 0, cex.main = 1.4, line = 3.4)
  mtext(sprintf(paste0("%s tree of all %d candidates from the 73 proteomes (secreted, with the",
                       " %s domain) and 4 reference proteins.\nThe family is the smallest",
                       " clade holding both venom references and neither non-venom relative."),
                p$method, n - 4, p$domain),
        side = 3, adj = 0, line = 0.7, cex = 0.95, col = "grey20")
  legend(lim_x[1], lim_y[1], yjust = 1, bty = "n", cex = 0.95, ncol = 2,
         legend = c(sprintf("%s family: %d proteins", p$name, sum(kind == "member")),
                    sprintf("outside: %d other %s proteins", sum(kind == "other"), p$domain),
                    "defining split",
                    "venom reference (in-anchor)", "non-venom relative (out-anchor)", ""),
         col = c(family_col, other_col, "black", "black", "black", NA),
         lwd = c(3, 3, NA, NA, NA, NA), pch = c(NA, NA, 23, 21, 24, NA),
         pt.bg = c(NA, NA, "black", family_col, out_col, NA), pt.cex = 1.4)
  add.scale.bar(x = lim_x[2] - 0.25 * half, y = lim_y[1] - 0.04 * half, length = 0.5, cex = 0.85,
                col = "grey30")
  text(lim_x[2] - 0.25 * half, lim_y[1] - 0.12 * half, "substitutions per site", adj = c(0, 0.5),
       cex = 0.85, col = "grey30")
}

layout_page <- function() par(mar = c(5, 1, 5, 1))
pdf(file.path(out_dir, "fig_s1_exploratory_trees.pdf"), width = 10, height = 10.6)
for (i in seq_len(nrow(panels))) {
  layout_page()
  draw(panels[i, ])
}
invisible(dev.off())
for (i in seq_len(nrow(panels))) {
  png(file.path(out_dir, paste0(panels$file[i], ".png")), width = 10, height = 10.6, units = "in",
      res = 220, type = "cairo")
  layout_page()
  draw(panels[i, ])
  invisible(dev.off())
}
