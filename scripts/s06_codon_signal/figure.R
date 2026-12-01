# Fig. 4: (a) saturation by codon position, p-distance against the TN93 distance for every pair
# of sequences; (b) agreement of each data type's gene tree with the concatenated species tree,
# as the share of supported nodes that are duplications, deep and shallow.
#
#   Rscript figure.R DIR
#
# DIR holds saturation_<family>.tsv, comparison.tsv and taxa.tsv (figure.sh copies them there).
# Writes DIR/fig_4_saturation.png, DIR/fig_4_comparison.png and DIR/fig_4.pdf (both pages).
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1)
dir <- args[1]
families <- sub("^saturation_(.*)\\.tsv$", "\\1", list.files(dir, "^saturation_.*\\.tsv$"))
label <- c(ag5 = "Ag5", pla1 = "PLA1")
fam_label <- function(f) ifelse(f %in% names(label), label[f], f)
taxa <- read.delim(file.path(dir, "taxa.tsv"), colClasses = "character", quote = "")
comparison <- read.delim(file.path(dir, "comparison.tsv"), stringsAsFactors = FALSE)
file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
source(file.path(dirname(sub("^--file=", "", file_arg)), "../lib/palette.R"))
# Pair classes in greys with their own symbol (hues are reserved for subfamilies and events).
class_cols <- c("within a subfamily" = grey_light, "between subfamilies" = grey_mid,
                "with an outgroup" = ink)
class_pch <- c("within a subfamily" = 16, "between subfamilies" = 17, "with an outgroup" = 15)

pair_class <- function(a, b) {
  i <- match(sub("__.*", "", a), taxa$dataset_id)
  j <- match(sub("__.*", "", b), taxa$dataset_id)
  ifelse(taxa$role[i] == "outgroup" | taxa$role[j] == "outgroup", "with an outgroup",
         ifelse(taxa$subfamily[i] == taxa$subfamily[j], "within a subfamily",
                "between subfamilies"))
}

saturation <- function() {
  par(mfrow = c(length(families), 2), mar = c(4.2, 4.2, 3.2, 1), oma = c(0, 0, 2.5, 0))
  for (f in families) {
    s <- read.delim(file.path(dir, paste0("saturation_", f, ".tsv")), stringsAsFactors = FALSE)
    s$class <- pair_class(s$a, s$b)
    xmax <- max(s$corrected, na.rm = TRUE)
    for (k in c("12", "3")) {
      d <- s[s$positions == k, ]
      ok <- !is.na(d$corrected)
      plot(d$corrected[ok], d$p[ok], pch = class_pch[d$class[ok]], cex = 0.35,
           col = adjustcolor(class_cols[d$class[ok]], alpha.f = 0.35),
           xlim = c(0, xmax), ylim = c(0, max(s$p)), xlab = "TN93 distance",
           ylab = "p-distance (uncorrected)",
           main = paste0(fam_label(f), ", codon position", if (k == "12") "s 1+2" else " 3"))
      abline(0, 1, lty = 2, col = "grey50")
      mtext(sprintf("TN93 undefined for %d of %d pairs (not drawn)", sum(!ok), nrow(d)),
            side = 3, line = 0.2, cex = 0.6)
    }
  }
  mtext("Fig. 4a. Saturation by codon position", outer = TRUE, adj = 0, cex = 1, font = 2,
        line = 1)
  par(xpd = NA)
  legend("bottomright", inset = c(0, 0), bty = "n", cex = 0.7, pch = class_pch,
         col = class_cols, legend = names(class_cols), title = "Pairs of sequences")
  par(xpd = FALSE)
}

agreement <- function() {
  data <- c(aa = "amino acids", nt = "nucleotides,\nall positions",
            nt12 = "nucleotides,\npositions 1+2")
  par(mfrow = c(1, length(families)), mar = c(6.5, 4.5, 3.2, 1), oma = c(0, 0, 3, 0))
  c0 <- comparison[comparison$species_tree == "concat", ]
  for (f in families) {
    d <- c0[c0$family == f, ][match(names(data), c0$data[c0$family == f]), ]
    deep <- ifelse(d$deep_nodes > 0, d$deep_duplications / d$deep_nodes, NA)
    shallow <- ifelse(d$shallow_nodes > 0, d$shallow_duplications / d$shallow_nodes, NA)
    x <- seq_along(data)
    plot(x, deep, ylim = c(0, 1), xlim = c(0.5, length(data) + 0.5), xaxt = "n", pch = 19,
         xlab = "", ylab = "share of supported nodes that are duplications",
         main = fam_label(f), col = ink)
    points(x, shallow, pch = 1, col = ink, cex = 1.2)
    counts <- sprintf("\n%d deep, %d shallow", d$deep_nodes, d$shallow_nodes)
    axis(1, at = x, labels = FALSE)
    # mtext, not axis labels: axis() silently drops labels that would touch.
    mtext(paste0(data, counts), side = 1, line = 0.8, at = x, padj = 1, cex = 0.62)
  }
  mtext("Fig. 4b. Gene trees against the concatenated species tree", outer = TRUE, adj = 0,
        font = 2, line = 1.4)
  mtext(paste("Filled: deep nodes (spanning more than one subfamily).",
              "Open: shallow nodes (within one subfamily). Supported nodes under each label."),
        outer = TRUE, adj = 0, line = 0.2, cex = 0.75)
}

png(file.path(dir, "fig_4_saturation.png"), width = 9, height = 4.2 * length(families),
    units = "in", res = 200)
saturation()
invisible(dev.off())
png(file.path(dir, "fig_4_comparison.png"), width = 4.2 * length(families) + 1, height = 5.4,
    units = "in", res = 200)
agreement()
invisible(dev.off())
pdf(file.path(dir, "fig_4.pdf"), width = 9, height = 4.2 * length(families))
saturation()
agreement()
invisible(dev.off())
