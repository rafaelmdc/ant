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

# Branches as segments (x0, y0, x1, y1): the horizontal ones (to `depth` for a tip, which takes
# the dotted line to its aligned label) and one vertical per internal node.
branch_segments <- function(tree, pp, depth) {
  e <- tree$edge
  n <- Ntip(tree)
  h <- data.frame(x0 = pp$xx[e[, 1]], y0 = pp$yy[e[, 2]],
                  x1 = ifelse(e[, 2] <= n, depth, pp$xx[e[, 2]]), y1 = pp$yy[e[, 2]])
  v <- do.call(rbind, lapply(unique(e[, 1]), function(p) {
    ys <- pp$yy[e[e[, 1] == p, 2]]
    data.frame(x0 = pp$xx[p], y0 = min(ys), x1 = pp$xx[p], y1 = max(ys))
  }))
  rbind(h, v)
}

# Place the node labels clear of the segments, the blocked boxes and each other. Returns one row
# per label: node, text, x0, y0, x1, y1 and leader (TRUE when drawn away from its node).
place_labels <- function(tree, pp, nodes, labs, segs, blocked, cex, xmax) {
  e <- tree$edge
  usr <- par("usr")
  w <- strwidth(labs, cex = cex)
  h <- strheight("0/9", cex = cex)
  gy <- 0.35 * h  # gaps around a label, in each axis's own units
  gx <- 0.5 * strwidth("0", cex = cex)
  boxes <- blocked[, c("x0", "y0", "x1", "y1")]
  free <- function(b) {
    if (b[1] < usr[1] || b[3] > xmax || b[2] < usr[3] || b[4] > usr[4]) return(FALSE)
    p <- c(b[1] - gx / 2, b[2] - gy / 2, b[3] + gx / 2, b[4] + gy / 2)
    hit_seg <- pmin(segs$x0, segs$x1) <= p[3] & pmax(segs$x0, segs$x1) >= p[1] &
      pmin(segs$y0, segs$y1) <= p[4] & pmax(segs$y0, segs$y1) >= p[2]
    hit_box <- boxes$x0 < p[3] & p[1] < boxes$x1 & boxes$y0 < p[4] & p[2] < boxes$y1
    !any(hit_seg) && !any(hit_box)
  }
  candidates <- function(i, ks) {
    v <- nodes[i]
    nx <- pp$xx[v]
    ny <- pp$yy[v]
    parent <- e[e[, 2] == v, 1]
    sisters <- if (length(parent)) setdiff(e[e[, 1] == parent, 2], v) else integer(0)
    outer <- if (length(sisters) && ny < mean(pp$yy[sisters])) -1 else 1
    step <- 0.25 * w[i]
    out <- list()
    for (k in ks) {
      for (side in c(outer, -outer)) {
        y0 <- if (side > 0) ny + gy else ny - gy - h
        out[[length(out) + 1]] <- c(nx - gx - k * step - w[i], y0, nx - gx - k * step, y0 + h)
      }
      out[[length(out) + 1]] <- c(nx + gx + k * step, ny - h / 2, nx + gx + k * step + w[i],
                                  ny + h / 2)
    }
    out
  }
  placed <- vector("list", length(nodes))
  # Natural places first, for every node; then the search along the branch; then anywhere near.
  for (pass in 1:3) {
    for (i in seq_along(nodes)) {
      if (!is.null(placed[[i]])) next
      cands <- if (pass == 1) candidates(i, 0) else if (pass == 2) candidates(i, 1:16) else {
        grid <- expand.grid(dx = seq(-8, 4) * 0.5 * w[i], dy = seq(-6, 6) * 1.1 * h)
        grid <- grid[order(sqrt((grid$dx / w[i])^2 + (grid$dy / h)^2)), ]
        lapply(seq_len(nrow(grid)), function(j) {
          cx <- pp$xx[nodes[i]] + grid$dx[j]
          cy <- pp$yy[nodes[i]] + grid$dy[j]
          c(cx - w[i] / 2, cy - h / 2, cx + w[i] / 2, cy + h / 2)
        })
      }
      for (b in cands) {
        if (free(b)) {
          placed[[i]] <- c(b, pass == 3)
          boxes <- rbind(boxes, data.frame(x0 = b[1], y0 = b[2], x1 = b[3], y1 = b[4]))
          if (pass == 3) {  # the leader line is a segment later labels must keep clear of
            v <- nodes[i]
            segs <- rbind(segs, data.frame(x0 = pp$xx[v], y0 = pp$yy[v],
                                           x1 = min(max(pp$xx[v], b[1]), b[3]),
                                           y1 = min(max(pp$yy[v], b[2]), b[4])))
          }
          break
        }
      }
      if (pass == 3 && is.null(placed[[i]])) stop("no free place for node label ", labs[i])
    }
  }
  m <- do.call(rbind, placed)
  data.frame(node = nodes, text = labs, x0 = m[, 1], y0 = m[, 2], x1 = m[, 3], y1 = m[, 4],
             leader = m[, 5] == 1)
}

legend_box <- function(lg, text) {
  r <- lg$rect
  data.frame(kind = "legend", x0 = r$left, y0 = r$top - r$h, x1 = r$left + r$w, y1 = r$top,
             text = text)
}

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
  sub_title <- "Subfamily (tip label)"
  lg1 <- legend("topleft", inset = c(0, -0.005), bty = "n", cex = 0.6,
                title = sub_title, title.adj = 0, legend = used,
                pch = 15, col = sub_cols[used], pt.cex = 1.1)
  sting_title <- "Sting state, from the literature (draft)"
  sting_text <- c(names(sting_cols), "unknown", "two squares: uncertain between two states",
                  "tip states for the ancestral-state reconstruction")
  lg2 <- legend("topleft", inset = c(0, 0.11), bty = "n", cex = 0.6, title = sting_title,
                title.adj = 0, legend = sting_text,
                pch = c(22, 22, 22, 22, NA, NA), pt.bg = c(sting_cols, "white", NA, NA),
                col = c(rep("grey20", 3), "grey40", NA, NA), pt.cex = 1.1)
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
