# Experiment 1 (keystone): calibration controls the Type I error rate.
#
# On constant-rate null trees (the true generating process, so any detected
# shift is a genuine Type I error, not rejection of a strawman null), run
# detection two ways on the SAME tree:
#   calibrated   -- the shipped/calibrated AIC threshold
#   uncalibrated -- the textbook AIC rule (accept any shift improving AIC by
#                   the conventional delta), the MEDUSA-style baseline
# Only the threshold differs; search and likelihood are identical, so the
# comparison is fair. Record the proportion of null trees on which each
# version detects at least one spurious shift, across tree size, sampling
# fraction, and extinction fraction.
#
# Produces fig1. Registered in the manifest as the source of fig1.

# --- load ---
source("R/manifest.R")
source("R/analysis_helpers.R")
if (file.exists("scripts/_load_hazel.R")) source("scripts/_load_hazel.R") else
  stop("Need scripts/_load_hazel.R to load the hazel package.")
load_hazel()

library(ape); library(diversitree); library(phangorn)
library(TreeSim); library(phytools); library(parallel)

ID <- "fig1"
manifest_set_status(ID, "running")
set.seed(manifest_seed(ID))

# --- parameters ---
# Textbook AIC rule: conventional acceptance is delta-AIC > 2. This is the
# fair, standard uncalibrated baseline.
UNCALIBRATED_THRESHOLD <- 2
TARGET_ALPHA <- 0.05

n_grid       <- c(50, 100, 200, 350, 1000)
rho_grid     <- c(1.0, 0.5)
epsilon_grid <- c(0, 0.5, 0.9)
n_null_trees <- 200            # held-out null trees per cell
min_clade    <- 5
n_cores      <- max(1, detectCores() - 1)

calib <- shipped_calibration()

# Detect at least one shift on one null tree, under a given threshold rule.
# Returns TRUE if any (spurious) shift is detected.
detects_shift <- function(n, rho, epsilon, threshold_mode, seed) {
  set.seed(seed)
  tree <- tryCatch(simulate_null_tree(n = n, rho = rho, epsilon = epsilon),
                   error = function(e) NULL)
  if (is.null(tree)) return(NA)
  cands <- candidate_nodes(tree, min_clade_size = min_clade)
  if (length(cands) == 0) return(FALSE)

  threshold <- if (threshold_mode == "calibrated") {
    hazel:::get_calibrated_threshold(calib, n, rho, epsilon)
  } else {
    UNCALIBRATED_THRESHOLD
  }

  res <- tryCatch(
    stepwise_clade_search(tree, cands, aic_threshold = threshold,
                          sampling.f = rho, verbose = FALSE),
    error = function(e) NULL)
  if (is.null(res)) return(NA)
  length(res$splits) > 0
}

wilson <- wilson_interval

grid <- expand.grid(n = n_grid, rho = rho_grid, epsilon = epsilon_grid)
rows <- list()

for (i in seq_len(nrow(grid))) {
  n <- grid$n[i]; rho <- grid$rho[i]; eps <- grid$epsilon[i]
  cat(sprintf("cell %d/%d: n=%d rho=%.2f eps=%.2f\n", i, nrow(grid), n, rho, eps))

  for (mode in c("calibrated", "uncalibrated")) {
    seeds <- (i * 10000) + (if (mode == "calibrated") 0 else 5000) + seq_len(n_null_trees)
    hits <- run_seeded(seeds, function(s) detects_shift(n, rho, eps, mode, s),
                       n_cores = n_cores)
    valid <- hits[!is.na(hits)]
    k <- sum(valid); nn <- length(valid)
    ci <- wilson(k, nn)
    rows[[length(rows) + 1]] <- data.frame(
      n = n, rho = rho, epsilon = eps, mode = mode,
      false_positive_rate = k / nn, ci_lower = ci[1], ci_upper = ci[2],
      n_valid = nn)
    cat(sprintf("  %-12s FPR = %.3f [%.3f, %.3f]\n",
                mode, k / nn, ci[1], ci[2]))
  }
}

results <- do.call(rbind, rows)
attr(results, "target_alpha") <- TARGET_ALPHA
saveRDS(results, manifest_paths(ID, "inputs"))

cat("\n=== EXPERIMENT 1 RESULTS ===\n")
print(results, row.names = FALSE)
cat(sprintf("\nTarget Type I error rate: %.2f\n", TARGET_ALPHA))
cat("Calibrated should track the target; uncalibrated should exceed it.\n")

manifest_mark_done(ID)
cat("\nfig1 data generated and marked done in the manifest.\n")
cat("Run scripts/plot_fig1.R to render the figure.\n")
