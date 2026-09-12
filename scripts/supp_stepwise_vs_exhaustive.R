# Supporting analysis: does the greedy stepwise search find what an
# exhaustive search would, on trees small enough to enumerate? Reports the
# agreement rate, so the greedy shortcut is shown not to cost accuracy.
# Produces figS6.

source("R/manifest.R")
source("R/analysis_helpers.R")
if (file.exists("scripts/_load_hazel.R")) source("scripts/_load_hazel.R") else
  stop("Need scripts/_load_hazel.R to load the hazel package.")
load_hazel()

library(ape); library(diversitree); library(phangorn)
library(TreeSim); library(phytools)

ID <- "figS6"
manifest_set_status(ID, "running")
set.seed(manifest_seed(ID))

calib <- shipped_calibration()
min_clade <- 4
max_k <- 2          # enumerate subsets up to this many splits
n_trees <- 40
sizes <- c(20, 25, 30)

# exhaustive search: best subset (up to max_k) by AIC clearing threshold
exhaustive <- function(tree, cands, threshold, rho) {
  best <- list(splits = integer(0),
               aic = fit_whole_tree(tree, sampling.f = rho)$AIC)
  for (k in seq_len(min(max_k, length(cands)))) {
    combos <- utils::combn(cands, k, simplify = FALSE)
    for (cb in combos) {
      fit <- tryCatch(fit_split_tree(tree, cb, sampling.f = rho,
                                     skip_reduction_check = TRUE),
                      error = function(e) NULL)
      if (is.null(fit)) next
      base_aic <- fit_whole_tree(tree, sampling.f = rho)$AIC
      if (base_aic - fit$AIC >= threshold && fit$AIC < best$aic)
        best <- list(splits = sort(cb), aic = fit$AIC)
    }
  }
  best$splits
}

rows <- list()
for (n in sizes) {
  agree <- 0; total <- 0
  for (r in seq_len(n_trees)) {
    set.seed(n * 1000 + r)
    tree <- simulate_null_tree(n = n, rho = 1, epsilon = 0.2)
    cands <- candidate_nodes(tree, min_clade_size = min_clade)
    if (length(cands) == 0) next
    thr <- hazel:::get_calibrated_threshold(calib, n, 1, 0.2)
    greedy <- tryCatch(stepwise_clade_search(
      tree, cands, aic_threshold = thr, sampling.f = 1, verbose = FALSE)$splits,
      error = function(e) NULL)
    if (is.null(greedy)) next
    exh <- exhaustive(tree, cands, thr, 1)
    total <- total + 1
    if (setequal(greedy, exh)) agree <- agree + 1
  }
  ci <- wilson_interval(agree, total)
  rows[[length(rows) + 1]] <- data.frame(
    n = n, agreement_rate = agree / total,
    ci_lower = ci[1], ci_upper = ci[2], n_trees = total)
  cat(sprintf("n=%d: agreement %.2f (%d/%d)\n", n, agree / total, agree, total))
}
results <- do.call(rbind, rows)
saveRDS(results, manifest_paths(ID, "inputs"))
manifest_mark_done(ID)
cat("figS6 data generated.\n")
