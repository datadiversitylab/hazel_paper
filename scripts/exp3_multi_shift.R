# Experiment 3: recovery of multiple shifts, in two scenarios.
#
# Independent shifts: several non-overlapping clade shifts on one tree, the
# common case. We score how many true shifts are recovered, how often all
# are, and how often a spurious shift appears on a tree with real ones.
#
# Nested shifts: one rate shift inside another (an outer clade with its own
# rate, containing an inner clade with a further change). This is the harder
# case, since the two regimes must be attributed correctly at once. We score
# whether the outer and inner shifts are each recovered.
#
# Produces fig3 (both scenarios, side by side).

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

n_grid       <- c(75, 150, 350, 500, 1000)
k_grid       <- c(2, 3, 5)
n_replicates <- 60
lambda_ratio <- 8
min_clade    <- 5
n_cores      <- max(1, detectCores() - 1)

calib <- shipped_calibration()

# --- scenario 1: independent shifts ---
multi_replicate <- function(n_background, k, seed) {
  set.seed(seed)
  n_shifted <- max(8, round(n_background * 0.25 / k))
  shifts_spec <- rep(list(list(n_shifted = n_shifted, lambda_ratio = lambda_ratio)), k)
  sim <- tryCatch(simulate_multi_shift_tree(
    n_background = n_background, shifts = shifts_spec, epsilon = 0.2),
    error = function(e) NULL)
  if (is.null(sim)) return(NULL)
  res <- tryCatch(hazel(sim$tree, calibration = calib, rho = 1, epsilon = 0.2,
                        min_clade_size = min_clade, n_tips = n_background, verbose = FALSE),
                  error = function(e) NULL)
  if (is.null(res)) res <- list(splits = integer(0))
  score <- score_multi_shift_detection(res, sim$tree, sim$shifts)
  c(fraction = score$fraction_recovered,
    all = as.numeric(score$all_recovered),
    false_pos = score$n_false_positive)
}

independent_grid <- expand.grid(n = n_grid, k = k_grid)
independent_rows <- list()

for (i in seq_len(nrow(independent_grid))) {
  n <- independent_grid$n[i]; k <- independent_grid$k[i]
  seeds <- (i * 10000) + seq_len(n_replicates)
  raw <- parallel::mclapply(seeds, function(s) multi_replicate(n, k, s),
                            mc.cores = n_cores)
  raw <- raw[!vapply(raw, is.null, logical(1))]
  if (length(raw) == 0) next
  m <- do.call(rbind, raw)
  n_all <- sum(m[, "all"], na.rm = TRUE); nn <- nrow(m)
  ci <- wilson_interval(n_all, nn)
  independent_rows[[length(independent_rows) + 1]] <- data.frame(
    scenario = "independent", n = n, k = k,
    mean_fraction_recovered = mean(m[, "fraction"], na.rm = TRUE),
    all_recovered_rate = n_all / nn,
    ci_lower = ci[1], ci_upper = ci[2],
    mean_false_positives = mean(m[, "false_pos"], na.rm = TRUE),
    n_valid = nn)
  cat(sprintf("independent n=%d k=%d: frac %.2f, all %.2f [%.2f, %.2f]\n",
              n, k, mean(m[, "fraction"], na.rm = TRUE), n_all / nn, ci[1], ci[2]))
}
independent <- do.call(rbind, independent_rows)

# --- scenario 2: nested shifts ---
# Score both the outer and inner shift by tip-set overlap. A nested tree
# has exactly two true shifts (outer, inner), so recovery is out of two.
# The inner shift competes against an already-fast outer regime, so its
# detectability depends on the CONTRAST between the two rates, not just its
# absolute rate. We measure this two ways: across tree size at a fixed
# contrast, and across inner/outer contrast at a fixed tree size.
OUTER_RATIO <- 4

nested_replicate <- function(n_background, inner_ratio, outer_ratio, seed) {
  set.seed(seed)
  n_outer <- max(12, round(n_background * 0.30))
  n_inner <- max(8, round(n_outer * 0.45))
  sim <- tryCatch(simulate_nested_shift_tree(
    n_background = n_background, n_outer = n_outer, n_inner = n_inner,
    outer_ratio = outer_ratio, inner_ratio = inner_ratio, epsilon = 0.2),
    error = function(e) NULL)
  if (is.null(sim)) return(NULL)
  res <- tryCatch(hazel(sim$tree, calibration = calib, rho = 1, epsilon = 0.2,
                        min_clade_size = min_clade, n_tips = n_background, verbose = FALSE),
                  error = function(e) NULL)
  detected <- if (is.null(res)) integer(0) else res$shifts

  overlaps <- function(true_tips) {
    if (length(detected) == 0) return(0)
    o <- vapply(detected, function(nd) {
      dt <- sim$tree$tip.label[phangorn::Descendants(sim$tree, nd, type = "tips")[[1]]]
      length(intersect(dt, true_tips)) / length(true_tips)
    }, numeric(1))
    max(o)
  }
  outer_found <- overlaps(sim$outer_clade_tips) >= 0.7
  inner_found <- overlaps(sim$inner_clade_tips) >= 0.7
  c(outer = as.numeric(outer_found), inner = as.numeric(inner_found),
    both = as.numeric(outer_found && inner_found))
}

# sweep 1: across tree size, at a fixed inner/outer contrast (10 vs 4)
nested_rows <- list()
for (i in seq_along(n_grid)) {
  n <- n_grid[i]
  seeds <- 700000 + (i * 10000) + seq_len(n_replicates)
  raw <- parallel::mclapply(seeds, function(s)
    nested_replicate(n, inner_ratio = 10, outer_ratio = OUTER_RATIO, s),
    mc.cores = n_cores)
  raw <- raw[!vapply(raw, is.null, logical(1))]
  if (length(raw) == 0) next
  m <- do.call(rbind, raw); nn <- nrow(m)
  both_k <- sum(m[, "both"], na.rm = TRUE)
  ci <- wilson_interval(both_k, nn)
  nested_rows[[length(nested_rows) + 1]] <- data.frame(
    scenario = "nested", n = n,
    outer_recovery = mean(m[, "outer"], na.rm = TRUE),
    inner_recovery = mean(m[, "inner"], na.rm = TRUE),
    both_recovery = both_k / nn,
    ci_lower = ci[1], ci_upper = ci[2], n_valid = nn)
  cat(sprintf("nested n=%d: outer %.2f, inner %.2f, both %.2f [%.2f, %.2f]\n",
              n, mean(m[, "outer"], na.rm = TRUE), mean(m[, "inner"], na.rm = TRUE),
              both_k / nn, ci[1], ci[2]))
}
nested <- do.call(rbind, nested_rows)

# sweep 2: across inner/outer contrast, at a fixed large tree size, to show
# how much stronger the inner shift must be, relative to the outer regime,
# before it is reliably detected. Contrast is inner_ratio / outer_ratio.
CONTRAST_N <- 500
inner_ratio_grid <- OUTER_RATIO * c(1.5, 2, 3, 4, 6)   # inner is 1.5x .. 6x the outer rate
contrast_rows <- list()
for (ir in inner_ratio_grid) {
  seeds <- 800000 + round(ir * 100) + seq_len(n_replicates)
  raw <- parallel::mclapply(seeds, function(s)
    nested_replicate(CONTRAST_N, inner_ratio = ir, outer_ratio = OUTER_RATIO, s),
    mc.cores = n_cores)
  raw <- raw[!vapply(raw, is.null, logical(1))]
  if (length(raw) == 0) next
  m <- do.call(rbind, raw); nn <- nrow(m)
  inner_k <- sum(m[, "inner"], na.rm = TRUE)
  ci <- wilson_interval(inner_k, nn)
  contrast_rows[[length(contrast_rows) + 1]] <- data.frame(
    scenario = "nested_contrast", n = CONTRAST_N,
    outer_ratio = OUTER_RATIO, inner_ratio = ir,
    contrast = ir / OUTER_RATIO,
    outer_recovery = mean(m[, "outer"], na.rm = TRUE),
    inner_recovery = inner_k / nn,
    ci_lower = ci[1], ci_upper = ci[2], n_valid = nn)
  cat(sprintf("contrast %.1fx (inner=%.0f): inner recovery %.2f [%.2f, %.2f]\n",
              ir / OUTER_RATIO, ir, inner_k / nn, ci[1], ci[2]))
}
nested_contrast <- do.call(rbind, contrast_rows)

results <- list(independent = independent, nested = nested,
                nested_contrast = nested_contrast)
saveRDS(results, manifest_paths(ID, "inputs"))

manifest_mark_done(ID)
cat("\nfig3 data generated (independent, nested, nested-contrast). Run scripts/plot_fig3.R to render.\n")
