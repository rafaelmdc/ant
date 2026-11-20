# Supplementary Fig. S1: the exploratory trees that define the Ag5 and PLA1 families (PDR, Step 3).
#
#   Rscript figure_trees.R OUT_DIR PANELS_TSV
#
# PANELS_TSV has one row per panel: file (output name, no extension), letter, name (family),
# method, measure (support measure), support (of the defining split), domain (Pfam domain the
# candidates share), tree (Newick) and tips (figure_tips.py table).
#
# Each panel is one page: the tree as a fan, rooted on the edge that defines the family, so the
# family is one wedge. Two things are shown for every protein:
# - which lineage it belongs to: the family's branches are blue on a pale blue wedge, everything
#   else grey; venom references (in-anchors) are blue circles and non-venom relatives
#   (out-anchors) orange triangles, both labelled; a black diamond marks the defining split and
#   gives its support;
# - which species it comes from: a ring round the tips, coloured by the species' ant subfamily
#   (outgroups in black), paler for the RefSeq comparison annotations of ants already sampled.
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
# Ring colours: eight hues spread round the colour wheel and in lightness, none of them the
# family blue or the out-anchor orange. The six largest subfamilies by datasets get their own
# colour; the six with one or two datasets share one.
ring_cols <- c(
  Myrmicinae = "#E6AB02", Formicinae = "#E7298A", Ponerinae = "#1B9E77",
  Dolichoderinae = "#7570B3", Dorylinae = "#8C510A", Pseudomyrmecinae = "#56B4E9",
  "other ant subfamilies" = "#A6A6A6", "outgroups (not ants)" = "black"
)
comparison_alpha <- 0.35

ring_group <- function(subfamily, role) {
  ifelse(role == "anchor", NA,
         ifelse(role == "outgroup", "outgroups (not ants)",
                ifelse(subfamily %in% names(ring_cols), subfamily, "other ant subfamilies")))
}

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

sector <- function(from, to, r0, r1, col, steps = 200) {
  t <- seq(from, to, length.out = steps)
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
  tips <- read.delim(p$tips, stringsAsFactors = FALSE, quote = "", na.strings = "")
  tips[is.na(tips)] <- ""
  family <- tips$tip[tips$class %in% c("member", "in_anchor")]
  tree <- ladderize(root(tree, outgroup = family, resolve.root = TRUE))
  at <- match(tree$tip.label, tips$tip)
  kind <- tips$class[at]
  label <- tips$label[at]
  group <- ring_group(tips$subfamily[at], tips$role[at])
  comparison <- tips$role[at] == "refseq_comparison"
  n <- Ntip(tree)
  in_family <- kind %in% c("member", "in_anchor")
  below <- prop.part(tree)  # tips under each internal node, node n + i
  inside <- function(node) {
    if (node <= n) return(in_family[node])
    all(in_family[below[[node - n]]])
  }
  colours <- ifelse(vapply(tree$edge[, 2], inside, logical(1)), family_col, other_col)
  radius <- max(node.depth.edgelength(tree))
  ring <- c(1.03, 1.09) * radius
  half <- 1.27 * ring[2]  # room for the labels round the ring
  lim <- c(-1, 1) * half

  fan <- function(edge_col) {
    plot(tree, type = "fan", show.tip.label = FALSE, edge.color = edge_col, edge.width = 0.9,
         no.margin = FALSE, x.lim = lim, y.lim = lim)
  }
  # Coordinates first (an invisible tree), then the wedge, then the tree over it.
  fan("transparent")
  last <- get("last_plot.phylo", envir = .PlotPhyloEnv)
  xx <- last$xx
  yy <- last$yy
  angle <- atan2(yy, xx)
  dist <- sqrt(xx^2 + yy^2)
  node <- getMRCA(tree, which(in_family))
  wedge <- span(angle[which(in_family)], n)
  mid <- mean(wedge)
  sector(wedge[1], wedge[2], 0.5 * dist[node], ring[2] + 0.02 * radius, wedge_col)
  par(new = TRUE)
  fan(colours)
  par(xpd = NA)  # labels may run into the margins

  # The species ring: one segment per tip.
  for (i in which(!is.na(group))) {
    col <- ring_cols[[group[i]]]
    if (comparison[i]) col <- adjustcolor(col, alpha.f = comparison_alpha)
    sector(angle[i] - pi / n, angle[i] + pi / n, ring[1], ring[2], col, steps = 4)
  }

  r <- ring[2] + 0.05 * radius
  radial_text(r * cos(mid), r * sin(mid), mid, sprintf("%s family", p$name), cex = 1.3,
              col = family_col, font = 2, box = FALSE)

  # Anchors: symbol on the tip, a dotted leader to the ring, the label outside the ring.
  anchors <- which(kind %in% c("in_anchor", "out_anchor"))
  is_in <- kind[anchors] == "in_anchor"
  a <- angle[anchors]
  col <- ifelse(is_in, family_col, out_col)
  segments(xx[anchors], yy[anchors], ring[2] * cos(a), ring[2] * sin(a), lty = 3, col = col)
  # "Name, what it is (accession)" -> "Name (accession)" over "what it is".
  wrapped <- sub("^([^,]*), (.*) \\(([^)]*)\\)$", "\\1 (\\3)\n\\2", label[anchors])
  r <- ring[2] + 0.03 * radius
  radial_text(r * cos(a), r * sin(a), a, wrapped, cex = 0.9, col = col)
  tiplabels(tip = anchors, pch = ifelse(is_in, 21, 24), bg = col, col = "black", cex = 1.8)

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

  # Legends below the tree: the lineages (branches and symbols) and the species (ring).
  legend(lim[1], lim[1], yjust = 1, bty = "n", cex = 0.9, title = "Branches and references",
         title.adj = 0, title.font = 2,
         legend = c(sprintf("%s family: %d proteins", p$name, sum(kind == "member")),
                    sprintf("outside: %d other %s proteins", sum(kind == "other"), p$domain),
                    "defining split", "venom reference (in-anchor)",
                    "non-venom relative (out-anchor)"),
         col = c(family_col, other_col, "black", "black", "black"), lwd = c(3, 3, NA, NA, NA),
         pch = c(NA, NA, 23, 21, 24), pt.bg = c(NA, NA, "black", family_col, out_col),
         pt.cex = 1.3)
  legend(lim[1] + 0.95 * half, lim[1], yjust = 1, bty = "n", cex = 0.9, ncol = 2,
         title = "Ring: subfamily of the protein's species (paler: RefSeq comparison copy)",
         title.adj = 0, title.font = 2, legend = names(ring_cols), fill = ring_cols,
         border = NA)
  add.scale.bar(x = lim[2] - 0.3 * half, y = lim[2] - 0.02 * half, length = 0.5, cex = 0.85,
                col = "grey30")
  text(lim[2] - 0.3 * half, lim[2] - 0.09 * half, "substitutions per site", adj = c(0, 0.5),
       cex = 0.85, col = "grey30")
}

layout_page <- function() par(mar = c(7.5, 1, 5, 1))
pdf(file.path(out_dir, "fig_s1_exploratory_trees.pdf"), width = 10, height = 11.2)
for (i in seq_len(nrow(panels))) {
  layout_page()
  draw(panels[i, ])
}
invisible(dev.off())
for (i in seq_len(nrow(panels))) {
  png(file.path(out_dir, paste0(panels$file[i], ".png")), width = 10, height = 11.2,
      units = "in", res = 220, type = "cairo")
  layout_page()
  draw(panels[i, ])
  invisible(dev.off())
}
