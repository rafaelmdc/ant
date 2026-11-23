# Saturation of each codon-position class: for every pair of sequences, the uncorrected
# p-distance and a model-corrected distance (ape dist.dna, pairwise deletion), for codon
# positions 1+2 and for position 3.
#
#   Rscript saturation.R CODON_ALN OUT_TSV MODEL
#
# Writes OUT_TSV with a, b, positions ("12" or "3"), p and corrected (NA where the model
# distance is undefined: the pair is too divergent for the model).
suppressPackageStartupMessages(library(ape))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3)
aln <- as.matrix(read.dna(args[1], format = "fasta"))
stopifnot(ncol(aln) %% 3 == 0)
classes <- list("12" = c(TRUE, TRUE, FALSE), "3" = c(FALSE, FALSE, TRUE))
rows <- lapply(names(classes), function(k) {
  part <- aln[, rep(classes[[k]], ncol(aln) / 3)]
  p <- as.matrix(dist.dna(part, model = "raw", pairwise.deletion = TRUE))
  d <- as.matrix(dist.dna(part, model = args[3], pairwise.deletion = TRUE))
  pairs <- which(upper.tri(p), arr.ind = TRUE)
  data.frame(a = rownames(p)[pairs[, 1]], b = colnames(p)[pairs[, 2]], positions = k,
             p = signif(p[pairs], 6), corrected = signif(d[pairs], 6))
})
out <- do.call(rbind, rows)
out$corrected[!is.finite(out$corrected)] <- NA
write.table(out, args[2], sep = "\t", quote = FALSE, row.names = FALSE)
