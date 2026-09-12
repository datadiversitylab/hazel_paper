# Experiment 3: recovery of multiple simultaneous shifts.
#
# Trees carry k non-overlapping clade shifts at once. We score how many of
# the true shifts are recovered (fraction recovered), how often all are
# recovered, and how often a spurious shift is detected on a tree that does
# contain real ones. The result characterizes how tree size must scale with
# the number of true shifts.
#
# Produces fig3.

source("R/manifest.R")
source("R/analysis_helpers.R")
if (file.exists("scripts/_load_hazel.R")) source("scripts/_load_hazel.R") else
  stop("Need scripts/_load_hazel.R to load the hazel package.")
load_hazel()

library(ape); library(diversitree); library(phangorn)
library(TreeSim); library(phytools); library(parallel)

ID <- "fig3"
manifest_set_status(ID, "running")
set.seed(manifest_seed(ID))

n_grid       <- c(80, 150, 300, 600, 1200)
k_grid       <- c(2, 3, 5)
n_replicates <- 60
lambda_ratio <- 8
min_clade    <- 5
n_cores      <- max(1, detectCores() - 1)

calib <- shipped_calibration()

# One replicate: graft k shifts, detect, score per shift.
multi_replicate <- function(n_background, k, seed) {
  set.seed(seed)
  n_shifted <- max(8, round(n_background * 0.25 / k))
  shifts_spec <- rep(list(list(n_shifted = n_shifted, lambda_ratio = lambda_ratio)), k)
  sim <- tryCatch(simulate_multi_shift_tree(
    n_background = n_background, shifts = shifts_spec, epsilon = 0.2),
    error = function(e) NULL)
  if (is.null(sim)) return(NULL)
  res <- tryCatch(hazel(sim$tree, calibration = calib, rho = 1, epsilon = 0.2,
                      min_clade_size = min_clade, verbose = FALSE),
                  error = function(e) NULL)
  if (is.null(res)) res <- list(splits = integer(0))
  score <- score_multi_shift_detection(res, sim$tree, sim$shifts)
  c(fraction = score$fraction_recovered,
    all = as.numeric(score$all_recovered),
    false_pos = score$n_false_positive)
}

grid <- expand.grid(n = n_grid, k = k_grid)
rows <- list()

for (i in seq_len(nrow(grid))) {
  n <- grid$n[i]; k <- grid$k[i]
  seeds <- (i * 10000) + seq_len(n_replicates)
  raw <- parallel::mclapply(seeds, function(s) multi_replicate(n, k, s),
                            mc.cores = n_cores)
  raw <- raw[!vapply(raw, is.null, logical(1))]
  if (length(raw) == 0) next
  m <- do.call(rbind, raw)
  n_all <- sum(m[, "all"], na.rm = TRUE); nn <- nrow(m)
  ci <- wilson_interval(n_all, nn)
  rows[[length(rows) + 1]] <- data.frame(
    n = n, k = k,
    mean_fraction_recovered = mean(m[, "fraction"], na.rm = TRUE),
    all_recovered_rate = n_all / nn,
    ci_lower = ci[1], ci_upper = ci[2],
    mean_false_positives = mean(m[, "false_pos"], na.rm = TRUE),
    n_valid = nn)
  cat(sprintf("n=%d k=%d: frac %.2f, all %.2f [%.2f, %.2f], fp %.2f\n",
              n, k, mean(m[, "fraction"], na.rm = TRUE), n_all / nn,
              ci[1], ci[2], mean(m[, "false_pos"], na.rm = TRUE)))
}

results <- do.call(rbind, rows)
saveRDS(results, manifest_paths(ID, "inputs"))

manifest_mark_done(ID)
cat("\nfig3 data generated. Run scripts/plot_fig3.R to render.\n")
