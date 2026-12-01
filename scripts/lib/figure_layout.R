# Shared by the species-tree figures (Fig. 1, Fig. S3, Fig. S4): subfamily colours, and node labels placed
# clear of the branches, the legends and each other. Sourced, not run.
# The shared palette (palette.R, read from palette.tsv): a subfamily has the same colour in every figure.
local({
  for (i in rev(seq_len(sys.nframe()))) {
    f <- sys.frame(i)$ofile
    if (!is.null(f) && basename(f) == "figure_layout.R") {
      source(file.path(dirname(f), "palette.R"), local = FALSE)
      return(invisible())
    }
  }
  source("scripts/lib/palette.R", local = FALSE)
})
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
