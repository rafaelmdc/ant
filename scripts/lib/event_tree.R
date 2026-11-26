# Draws the duplications and losses of a family on the species tree (Fig. S3 before the genome
# check, Fig. S4 after it), with ape. Sourced, not run; needs figure_layout.R.
#
# A panel: file, title, subtitle, tree (branch ids at the nodes), branches (per branch:
# duplications, inferred, supported, unresolved, refuted, absent and, for a label at each internal
# node, copies; a column left out is 0) and tips (copies per species). One circle per loss on its
# branch, one triangle per duplicated branch with the number beside it when above one.
# Optional (Fig. 3): `pies`, a table of each node's share of stochastic maps per state (first
# column the node label), and `states`, each tip's coded state (dataset_id, state: one state,
# `a|b` or `unknown`); then the coded state is a square before each name and the pies sit on the
# nodes. Without them the figure is drawn exactly as before.

# Colour-blind safe on white. Shape and fill say the same as the colour: rings are losses not yet
# checked or unresolved, solid circles are losses the genomes support.
col_loss <- "#C2410C"
col_unresolved <- "#2F6FB0"
col_duplication <- "#6D4BB5"
# Fig. 1's sting colours, and Okabe-Ito colours for venom chemistry.
STATE_COLS <- c(functional = "#1A9641", reduced = "#FDAE61", lost = "#D7191C",
                protein = "#0072B2", alkaloid = "#E69F00", formic_acid = "#CC79A7",
                non_venom_defence = "#009E73")

has_column <- function(p, name) {
  !is.null(p[[name]]) && !is.na(p[[name]]) && nzchar(p[[name]])
}

# Coded tip states as squares at x (two squares for `a|b`, white for unknown), and the node pies.
draw_states <- function(p, tree, pp, x, ty, span) {
  states <- read.delim(p$states, colClasses = "character", quote = "")
  state <- states$state[match(tree$tip.label, states$dataset_id)]
  stopifnot(any(!is.na(state)))
  for (i in which(!is.na(state))) {  # a tip without a coded state (an outgroup) gets no square
    parts <- strsplit(state[i], "|", fixed = TRUE)[[1]]
    for (k in seq_along(parts)) {
      fill <- if (parts[k] == "unknown") "white" else STATE_COLS[[parts[k]]]
      points(x + (k - 1) * 0.012 * span, ty[i], pch = 22, bg = fill, col = "grey20", cex = 0.7)
    }
  }
  pies <- read.delim(p$pies, colClasses = "character", quote = "")
  cols <- setdiff(names(pies), names(pies)[1])
  node <- Ntip(tree) + match(pies[[1]], tree$node.label)
  stopifnot(!anyNA(node))
  share <- sapply(cols, function(s) as.numeric(pies[[s]]))
  nodelabels(node = node, pie = share, piecol = STATE_COLS[cols], cex = 0.42)
  cols
}
ink <- "#1A1A1A"
muted <- "#6B6B66"
plain <- "#B5B5AF"
faint <- "#D3D3CD"
LOSSES <- c("inferred", "supported", "unresolved", "refuted")
LOSS_PCH <- c(inferred = 21, supported = 21, unresolved = 21, refuted = 4)
LOSS_COL <- c(inferred = col_loss, supported = "white", unresolved = col_unresolved, refuted = ink)
LOSS_BG <- c(inferred = "white", supported = col_loss, unresolved = "white", refuted = NA)
LOSS_KEY <- c(inferred = "loss inferred, not yet checked",
              supported = "loss supported: no intact copy of the lost lineage found",
              unresolved = "loss unresolved by the genomes",
              refuted = "loss refuted: an intact copy of the lost lineage was found")

draw_events <- function(p, layout_file = NULL) {
  tree <- ladderize(read.tree(p$tree), right = FALSE)
  tips <- read.delim(p$tips, colClasses = "character", quote = "")
  tips <- tips[match(tree$tip.label, tips$dataset_id), ]
  stopifnot(!anyNA(tips$dataset_id))
  copies <- as.integer(tips$copies)
  group <- group_of(tips$subfamily, tips$role)
  br <- read.delim(p$branches, colClasses = "character", quote = "")
  n <- Ntip(tree)
  is_tip <- tree$edge[, 2] <= n
  row <- ifelse(is_tip, match(tree$tip.label[tree$edge[, 2]], br$dataset_id),
                match(tree$node.label[pmax(tree$edge[, 2] - n, 1)], br$branch))
  stopifnot(!anyNA(row))
  count <- function(name) if (is.null(br[[name]])) rep(0, length(row)) else as.integer(br[[name]][row])
  losses <- sapply(LOSSES, count)
  total <- rowSums(losses)
  duplications <- count("duplications")
  absent <- br$absent[row] == "yes"

  tree$edge.length <- rep(1, Nedge(tree))
  span <- max(node.depth.edgelength(tree))
  with_states <- has_column(p, "states")
  shift <- if (with_states) 0.035 * span else 0
  par(mar = c(1, 0.5, 4, 0.5), xpd = NA)
  edge_col <- ifelse(total > 0, ifelse(losses[, "unresolved"] > 0, col_unresolved, col_loss),
                     ifelse(absent, faint, plain))
  plot(tree, type = "phylogram", x.lim = c(0, 1.5 * span), y.lim = c(-6, n + 1),
       show.tip.label = FALSE, edge.color = edge_col, edge.width = ifelse(total > 0, 2.6, 0.9),
       edge.lty = ifelse(absent, 2, 1), no.margin = FALSE)
  pp <- get("last_plot.phylo", envir = .PlotPhyloEnv)
  tx <- pp$xx[1:n]
  ty <- pp$yy[1:n]
  depth <- max(tx)
  title(p$title, cex.main = 1, line = 2.4, adj = 0)
  title(p$subtitle, cex.main = 0.7, font.main = 1, line = 1.2, adj = 0)

  # Species: a subfamily square, the name (faint when no copy is left) and a bar of its copies.
  short <- tx < depth
  segments(tx[short], ty[short], depth, ty[short], col = faint, lty = 3, lwd = 0.7)
  points(rep(depth + 0.015 * span + shift, n), ty, pch = 15, cex = 0.75, col = sub_cols[group])
  text(depth + 0.03 * span + shift, ty, tips$species, adj = 0, cex = 0.6, font = 3,
       col = ifelse(copies == 0, "#8A8A84", ink))
  state_cols <- if (with_states) draw_states(p, tree, pp, depth + 0.012 * span, ty, span)
  bar <- depth + 0.22 * span + shift
  unit <- 0.016 * span
  rect(bar, ty - 0.3, bar + copies * unit, ty + 0.3, col = "#8C8C86", border = NA)
  text(bar + copies * unit + 0.006 * span, ty, copies, adj = 0, cex = 0.5, col = muted)
  text(bar, n + 1.1, "copies per species", adj = 0, cex = 0.5, col = muted)

  # One circle per loss, spread along the middle of its branch.
  x0 <- pp$xx[tree$edge[, 1]]
  x1 <- pp$xx[tree$edge[, 2]]
  y <- pp$yy[tree$edge[, 2]]
  ids <- br$branch[row]
  size <- 1.15
  ry <- 0.5 * size * strheight("0")
  rx <- 0.5 * size * strwidth("0")
  marks <- NULL
  for (i in which(total > 0)) {
    kinds <- rep(LOSSES, losses[i, ])
    gap <- 0.27 * (x1[i] - x0[i])
    at <- (x0[i] + x1[i]) / 2 + (seq_along(kinds) - (length(kinds) + 1) / 2) * gap
    points(at, rep(y[i], length(at)), pch = LOSS_PCH[kinds], cex = size, lwd = 1.6,
           col = LOSS_COL[kinds], bg = LOSS_BG[kinds])
    marks <- rbind(marks, data.frame(kind = kinds, x0 = at - rx / 2, y0 = y[i] - ry,
                                     x1 = at + rx / 2, y1 = y[i] + ry, text = ids[i]))
  }
  # A triangle on the start of a duplicated branch, and its number above it.
  for (i in which(duplications > 0)) {
    at <- x0[i] + 0.16 * (x1[i] - x0[i])
    points(at, y[i], pch = 24, cex = 0.95, lwd = 1, col = "white", bg = col_duplication)
    marks <- rbind(marks, data.frame(kind = "duplications", x0 = at - 0.5 * rx, y0 = y[i] - 0.3,
                                     x1 = at + 0.5 * rx, y1 = y[i] + 0.3, text = ids[i]))
    if (duplications[i] > 1) {
      label <- as.character(duplications[i])
      w <- strwidth(label, cex = 0.5, font = 2)
      h <- strheight(label, cex = 0.5)
      text(at + 0.7 * rx, y[i] + 0.5, label, adj = c(0, 0.5), cex = 0.5, font = 2, col = ink)
      marks <- rbind(marks, data.frame(kind = "number", x0 = at + 0.7 * rx, y0 = y[i] + 0.5 - h / 2,
                                       x1 = at + 0.7 * rx + w, y1 = y[i] + 0.5 + h / 2,
                                       text = ids[i]))
    }
  }

  used <- names(sub_cols)[names(sub_cols) %in% group]
  lg1 <- legend("topleft", bty = "n", cex = 0.6, title = "Subfamily", title.adj = 0, legend = used,
                pch = 15, col = sub_cols[used], pt.cex = 1.1)
  kinds <- LOSSES[LOSSES %in% names(br)]
  if (!any(losses[, "refuted"] > 0)) kinds <- setdiff(kinds, "refuted")
  key <- data.frame(text = LOSS_KEY[kinds], pch = LOSS_PCH[kinds], col = LOSS_COL[kinds],
                    bg = LOSS_BG[kinds], lty = NA)
  if ("duplications" %in% names(br)) {
    key <- rbind(key, data.frame(text = "duplication (the number, when more than one)", pch = 24,
                                 col = col_duplication, bg = col_duplication, lty = NA))
  }
  key <- rbind(key, data.frame(text = "no species below has a copy", pch = NA, col = muted,
                               bg = NA, lty = 2))
  if ("copies" %in% names(br)) {
    key <- rbind(key, data.frame(text = "number at a node: copies, lowest-highest over the analyses",
                                 pch = NA, col = NA, bg = NA, lty = NA))
  }
  lg2 <- legend("bottomleft", bty = "n", cex = 0.65, title = "One circle per loss", title.adj = 0,
                legend = key$text, pch = key$pch, col = key$col, pt.bg = key$bg, lty = key$lty,
                pt.cex = ifelse(key$pch %in% 24, 1, 1.3), pt.lwd = 1.6, seg.len = 1.6)
  blocked <- rbind(legend_box(lg1, "subfamilies"), legend_box(lg2, "events"))
  if (with_states) {
    lg3 <- legend("topleft", inset = c(0.16, 0), bty = "n", cex = 0.6, title.adj = 0,
                  title = if (has_column(p, "state_title")) p$state_title
                          else "Sting (pie: share of maps; square: coded)",
                  legend = c(gsub("_", " ", state_cols), "unknown"), pch = 22,
                  pt.bg = c(STATE_COLS[state_cols], "white"), col = "grey20", pt.cex = 1.1)
    blocked <- rbind(blocked, legend_box(lg3, "states"))
  }

  segs <- branch_segments(tree, pp, depth)
  placed <- NULL
  if ("copies" %in% names(br)) {
    labs <- br$copies[match(tree$node.label, br$branch)]
    boxes <- rbind(blocked, marks)
    placed <- place_labels(tree, pp, n + seq_along(labs), labs, segs, boxes, 0.4, depth)
    for (j in which(placed$leader)) {
      v <- placed$node[j]
      segments(pp$xx[v], pp$yy[v], min(max(pp$xx[v], placed$x0[j]), placed$x1[j]),
               min(max(pp$yy[v], placed$y0[j]), placed$y1[j]), col = "grey60", lwd = 0.4)
    }
    text((placed$x0 + placed$x1) / 2, (placed$y0 + placed$y1) / 2, placed$text, cex = 0.4,
         col = muted)
  }
  if (!is.null(layout_file)) {
    rows <- rbind(data.frame(kind = "branch", segs, text = ""), blocked, marks)
    if (!is.null(placed)) {
      rows <- rbind(rows, data.frame(kind = "label", placed[, c("x0", "y0", "x1", "y1")],
                                     text = placed$text))
    }
    write.table(rows, layout_file, sep = "\t", quote = FALSE, row.names = FALSE)
  }
}

# Every panel: one PDF (a page per panel), and a PNG and a layout table each.
draw_panels <- function(out_dir, panels, pdf_name) {
  pdf(file.path(out_dir, pdf_name), width = 11, height = 14)
  for (i in seq_len(nrow(panels))) draw_events(panels[i, ])
  invisible(dev.off())
  for (i in seq_len(nrow(panels))) {
    png(file.path(out_dir, paste0(panels$file[i], ".png")), width = 11, height = 14, units = "in",
        res = 200)
    draw_events(panels[i, ], file.path(out_dir, paste0(panels$file[i], "_layout.tsv")))
    invisible(dev.off())
  }
}
