# Fig. S3: the species tree with the inferred duplications and losses, before the genome check. Drawn with ape (ant-r).
#
#   Rscript figure.R OUT_DIR PANELS_TSV
#
# PANELS_TSV: figure_data.py. Writes OUT_DIR/<file>.png, OUT_DIR/fig_s3_events.pdf (one panel per page)
# and OUT_DIR/<file>_layout.tsv, from which the tests check the drawing (lib/event_tree.R).
suppressPackageStartupMessages(library(ape))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
lib <- file.path(dirname(sub("^--file=", "", file_arg)), "../lib")
source(file.path(lib, "figure_layout.R"))
source(file.path(lib, "event_tree.R"))
draw_panels(args[1], read.delim(args[2], stringsAsFactors = FALSE, quote = ""), "fig_s3_events.pdf")
