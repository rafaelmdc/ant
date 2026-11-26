#!/usr/bin/env Rscript
# Ancestral states for s10b_ancestral_states (PDR, Step 10b rules): for each run of runs.tsv, Mk
# fits (phytools fitMk), model selection by AIC, exact marginal states (ancr), stochastic maps from
# the selected fit (simmap), and an ordered Sankoff parsimony reconstruction (phangorn).
#
#   asr.R --runs runs.tsv --prepared DIR --concat TREE --astral TREE --nsim N --seed S --tie 2
#         --starts K --out OUT [--force MODEL]
#
# --force MODEL (tests only) maps MODEL whatever AIC says. Writes OUT/<run>/: fits.tsv,
# marginal.tsv, map_share.tsv, edges.tsv, parsimony.tsv, tree.nwk (inner nodes labelled n<number>)
# and node_keys.tsv (label -> key, the sorted tips below the node joined by ",").
suppressPackageStartupMessages({
  library(phytools)
  library(phangorn)
})

STATES <- list(
  sting = c("functional", "reduced", "lost"),
  chemistry = c("protein", "alkaloid", "formic_acid", "non_venom_defence")
)

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default = NULL) {
  i <- match(paste0("--", name), args)
  if (is.na(i)) {
    if (is.null(default)) stop("missing --", name)
    return(default)
  }
  args[i + 1]
}

read_tsv <- function(path) {
  read.delim(path, colClasses = "character", check.names = FALSE)
}

write_tsv <- function(x, path, comment = NULL) {
  con <- file(path, "w")
  if (!is.null(comment)) writeLines(comment, con)
  write.table(x, con, sep = "\t", quote = FALSE, row.names = FALSE)
  close(con)
}

# The ant tree: rooted on the outgroups, which are then pruned.
ant_tree <- function(path, outgroups) {
  tree <- read.tree(path)
  tree <- root(tree, outgroup = outgroups, resolve.root = TRUE)
  tree <- drop.tip(tree, outgroups)
  if (!is.binary(tree) || !is.rooted(tree)) stop(path, ": ant tree not rooted and binary")
  tree$node.label <- NULL
  tree
}

node_keys <- function(tree) {
  n <- Ntip(tree)
  keys <- character(n + tree$Nnode)
  keys[seq_len(n)] <- tree$tip.label
  for (node in (n + 1):(n + tree$Nnode)) {
    tips <- tree$tip.label[Descendants(tree, node, "tips")[[1]]]
    keys[node] <- paste(sort(tips), collapse = ",")
  }
  keys
}

model_matrix <- function(model, states) {
  if (model != "ordered") return(model)
  k <- length(states)
  m <- matrix(0, k, k, dimnames = list(states, states))
  for (i in seq_len(k - 1)) m[i, i + 1] <- m[i + 1, i] <- 1
  m
}

# Best of one default and `starts` random starts; a warning flags non-convergence or a bound.
fit_model <- function(tree, x, model, pi, starts) {
  mm <- model_matrix(model, colnames(x))
  fits <- list(fitMk(tree, x, model = mm, pi = pi))
  for (i in seq_len(starts)) {
    fits[[i + 1]] <- fitMk(tree, x, model = mm, pi = pi, rand_start = TRUE)
  }
  lnl <- vapply(fits, function(f) as.numeric(logLik(f)), numeric(1))
  best <- fits[[which.max(lnl)]]
  max_q <- max(nodeHeights(tree)) * 100
  warning <- c(
    if (best$opt_results$convergence != 0) "not converged",
    if (any(best$rates <= 1e-6)) "rate at lower bound",
    if (any(best$rates >= 0.999 * max_q)) "rate at upper bound"
  )
  list(fit = best, warning = paste(warning, collapse = "; "))
}

# Each allowed change and its fitted rate, "from>to=rate" joined by ";".
rate_text <- function(fit) {
  q <- as.Qmatrix(fit)
  idx <- fit$index.matrix
  pairs <- which(!is.na(idx) & idx > 0, arr.ind = TRUE)
  pairs <- pairs[order(pairs[, 1], pairs[, 2]), , drop = FALSE]
  paste(sprintf("%s>%s=%s", rownames(q)[pairs[, 1]], colnames(q)[pairs[, 2]],
                signif(q[pairs], 8)), collapse = ";")
}

# Lowest AIC; within `tie` of it, the fewest parameters, then the lowest AIC.
select_model <- function(table, tie) {
  close <- table[table$AIC - min(table$AIC) <= tie, ]
  close <- close[close$k == min(close$k), ]
  close$model[which.min(close$AIC)]
}

probabilities <- function(ace, keys, states) {
  out <- data.frame(key = keys[as.integer(rownames(ace))], check.names = FALSE)
  for (s in states) out[[s]] <- signif(ace[, s], 8)
  out
}

parsimony_table <- function(tree, x, states, character, keys) {
  k <- length(states)
  cost <- if (character == "sting") abs(outer(seq_len(k), seq_len(k), "-")) else 1 - diag(k)
  dimnames(cost) <- list(states, states)
  codes <- apply(x, 1, paste, collapse = "")
  contrast <- unique(x)
  rownames(contrast) <- apply(contrast, 1, paste, collapse = "")
  data <- phyDat(matrix(codes, ncol = 1, dimnames = list(names(codes), NULL)),
                 type = "USER", contrast = contrast)
  steps <- parsimony(tree, data, method = "sankoff", cost = cost)
  anc <- ancestral.pars(tree, data, type = "MPR", cost = cost)
  nodes <- (Ntip(tree) + 1):(Ntip(tree) + tree$Nnode)
  mpr <- vapply(nodes, function(node) {
    paste(states[anc[[node]][1, ] > 0], collapse = "|")
  }, character(1))
  list(steps = steps, table = data.frame(key = keys[nodes], states = mpr))
}

run_one <- function(run, trees, prepared, nsim, seed, tie, starts, force, out) {
  set.seed(seed)  # the random starts of the fits, then (reset below) the maps
  states <- STATES[[run$character]]
  tree <- trees[[run$tree]]
  tips <- read_tsv(file.path(prepared, sprintf("tips_%s_%s.tsv", run$character, run$tips)))
  x <- as.matrix(sapply(tips[states], as.numeric))
  rownames(x) <- tips$dataset_id
  if (!setequal(rownames(x), tree$tip.label)) stop(run$run, ": tips and tree differ")
  x <- x[tree$tip.label, , drop = FALSE]
  pi <- if (run$root == "functional") setNames(c(1, rep(0, length(states) - 1)), states) else "equal"
  models <- if (run$character == "sting") c("ER", "ARD", "ordered") else c("ER", "ARD")

  fits <- lapply(models, function(m) fit_model(tree, x, m, pi, starts))
  names(fits) <- models
  table <- data.frame(
    model = models,
    k = vapply(fits, function(f) length(f$fit$rates), integer(1)),
    lnL = vapply(fits, function(f) as.numeric(logLik(f$fit)), numeric(1)),
    AIC = vapply(fits, function(f) AIC(f$fit), numeric(1)),
    warning = vapply(fits, function(f) f$warning, character(1)),
    rates = vapply(fits, function(f) rate_text(f$fit), character(1))
  )
  chosen <- if (is.null(force)) select_model(table, tie) else force
  table$selected <- ifelse(table$model == chosen, "yes", "no")
  table$lnL <- signif(table$lnL, 10)
  table$AIC <- signif(table$AIC, 10)
  fit <- fits[[chosen]]$fit

  dir <- file.path(out, run$run)
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  keys <- node_keys(tree)
  write_tsv(table[c("model", "k", "lnL", "AIC", "selected", "warning", "rates")],
            file.path(dir, "fits.tsv"))
  write_tsv(probabilities(ancr(fit)$ace, keys, states), file.path(dir, "marginal.tsv"))

  set.seed(seed)
  maps <- simmap(fit, nsim = nsim)
  # A node's state in a map is the first state of an edge leaving it.
  nodes <- (Ntip(tree) + 1):(Ntip(tree) + tree$Nnode)
  first_edge <- match(nodes, tree$edge[, 1])
  at_nodes <- sapply(maps, function(m) vapply(m$maps[first_edge], function(e) names(e)[1], ""))
  share <- t(apply(matrix(at_nodes, nrow = length(nodes)), 1, function(v) {
    table(factor(v, levels = states)) / length(v)
  }))
  dimnames(share) <- list(nodes, states)
  write_tsv(probabilities(share, keys, states), file.path(dir, "map_share.tsv"))

  child <- keys[tree$edge[, 2]]
  edges <- do.call(rbind, lapply(seq_along(maps), function(i) {
    paths <- vapply(maps[[i]]$maps, function(m) paste(names(m), collapse = ">"), character(1))
    data.frame(map = i, key = child, path = paths)
  }))
  write_tsv(edges, file.path(dir, "edges.tsv"))

  pars <- parsimony_table(tree, x, states, run$character, keys)
  write_tsv(pars$table, file.path(dir, "parsimony.tsv"), sprintf("# steps=%g", pars$steps))

  labelled <- tree
  labelled$node.label <- paste0("n", (Ntip(tree) + 1):(Ntip(tree) + tree$Nnode))
  write.tree(labelled, file.path(dir, "tree.nwk"))
  labels <- c(tree$tip.label, labelled$node.label)
  write_tsv(data.frame(label = labels, key = keys), file.path(dir, "node_keys.tsv"))
  message(run$run, ": ", chosen, " (", paste(table$model, signif(table$AIC, 5), collapse = ", "), ")")
}

main <- function() {
  prepared <- opt("prepared")
  outgroups <- readLines(file.path(prepared, "outgroups.txt"))
  trees <- list(concat = ant_tree(opt("concat"), outgroups), astral = ant_tree(opt("astral"), outgroups))
  runs <- read_tsv(opt("runs"))
  force <- if ("--force" %in% args) opt("force") else NULL
  for (i in seq_len(nrow(runs))) {
    run_one(as.list(runs[i, ]), trees, prepared, as.integer(opt("nsim")), as.integer(opt("seed")),
            as.numeric(opt("tie")), as.integer(opt("starts", "4")), force, opt("out"))
  }
}

main()
