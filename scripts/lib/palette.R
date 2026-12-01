# The figure palette shared with the Python main figures: scripts/lib/palette.tsv. Each hue has one
# meaning in every figure; sting and venom states are ink, greys, hatching and dots. Sourced, not run.
local({
  here <- tryCatch(dirname(sys.frame(1)$ofile), error = function(e) NULL)
  if (is.null(here)) {
    for (i in rev(seq_len(sys.nframe()))) {
      f <- sys.frame(i)$ofile
      if (!is.null(f) && file.exists(file.path(dirname(f), "palette.tsv"))) { here <- dirname(f); break }
    }
  }
  if (is.null(here) || !file.exists(file.path(here, "palette.tsv"))) here <- "scripts/lib"
  pal <- read.delim(file.path(here, "palette.tsv"), colClasses = "character", quote = "")
  assign("PALETTE", setNames(pal$hex, pal$key), envir = globalenv())
})
sub_cols <- c(
  Myrmicinae = PALETTE[["myrmicinae"]], Formicinae = PALETTE[["formicinae"]],
  Ponerinae = PALETTE[["ponerinae"]], Dolichoderinae = PALETTE[["dolichoderinae"]],
  Dorylinae = PALETTE[["dorylinae"]], Pseudomyrmecinae = PALETTE[["pseudomyrmecinae"]],
  "other ant subfamilies" = PALETTE[["other_ants"]], "outgroups (not ants)" = PALETTE[["outgroups"]]
)
col_duplication <- PALETTE[["duplication"]]
col_loss <- PALETTE[["loss"]]
ink <- PALETTE[["ink"]]
grey_mid <- PALETTE[["grey_mid"]]
grey_light <- PALETTE[["grey_light"]]
STATE_FILL <- c(functional = ink, reduced = grey_mid, lost = "white",
                protein = ink, alkaloid = grey_mid, formic_acid = "hatch", non_venom_defence = "dots")

# A polygon filled with a colour, "hatch" (diagonal lines) or "dots", with an ink outline.
fill_polygon <- function(xs, ys, fill, lwd = 0.6) {
  if (fill == "hatch") {
    polygon(xs, ys, col = "white", border = NA)
    polygon(xs, ys, density = 25, angle = 45, col = ink, border = NA, lwd = 0.6)
  } else if (fill == "dots") {
    polygon(xs, ys, col = "white", border = NA)
    # dots on a grid, kept inside the polygon
    rx <- range(xs); ry <- range(ys)
    sx <- strwidth("o", cex = 0.12); sy <- strheight("o", cex = 0.12)
    gx <- seq(rx[1], rx[2], length.out = max(4, round(diff(rx) / (2.2 * sx))))
    gy <- seq(ry[1], ry[2], length.out = max(4, round(diff(ry) / (2.2 * sy))))
    g <- expand.grid(x = gx, y = gy)
    inside <- point_in_polygon(g$x, g$y, xs, ys)
    points(g$x[inside], g$y[inside], pch = 16, cex = 0.16, col = ink)
  } else {
    polygon(xs, ys, col = fill, border = NA)
  }
  polygon(xs, ys, col = NA, border = ink, lwd = lwd)
}

point_in_polygon <- function(px, py, xs, ys) {
  n <- length(xs)
  inside <- rep(FALSE, length(px))
  j <- n
  for (i in seq_len(n)) {
    hit <- ((ys[i] > py) != (ys[j] > py)) &
      (px < (xs[j] - xs[i]) * (py - ys[i]) / (ys[j] - ys[i]) + xs[i])
    inside <- xor(inside, hit)
    j <- i
  }
  inside
}

# A pie of radius r (in x units; y is scaled to stay round on the device) at (x, y).
draw_pie <- function(x, y, r, shares, fills) {
  asp <- (diff(par("usr")[3:4]) / par("pin")[2]) / (diff(par("usr")[1:2]) / par("pin")[1])
  ok <- shares > 0
  shares <- shares[ok] / sum(shares[ok])
  fills <- fills[ok]
  if (length(shares) == 1) {
    t <- seq(0, 2 * pi, length.out = 60)
    fill_polygon(x + r * cos(t), y + r * asp * sin(t), fills[1])
    return(invisible())
  }
  a <- pi / 2
  for (k in seq_along(shares)) {
    b <- a - 2 * pi * shares[k]
    t <- seq(a, b, length.out = max(3, ceiling(60 * shares[k])))
    fill_polygon(c(x, x + r * cos(t)), c(y, y + r * asp * sin(t)), fills[k], lwd = 0.5)
    a <- b
  }
}

# A square of half-width `half` (x units) at (x, y), filled as fill_polygon.
fill_square <- function(x, y, half, fill) {
  asp <- (diff(par("usr")[3:4]) / par("pin")[2]) / (diff(par("usr")[1:2]) / par("pin")[1])
  h <- half * asp
  fill_polygon(c(x - half, x + half, x + half, x - half), c(y - h, y - h, y + h, y + h), fill)
}

# A five-pointed star (allergen references), in ink.
draw_star <- function(x, y, r, col = ink) {
  asp <- (diff(par("usr")[3:4]) / par("pin")[2]) / (diff(par("usr")[1:2]) / par("pin")[1])
  i <- 0:9
  rr <- ifelse(i %% 2 == 0, r, 0.45 * r)
  polygon(x + rr * sin(pi * i / 5), y + rr * asp * cos(pi * i / 5), col = col, border = NA)
}
