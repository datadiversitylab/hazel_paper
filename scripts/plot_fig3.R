# Experiment 3: recovery of multiple shifts, in two scenarios.
#
# Independent shifts: several non-overlapping clade shifts on one tree.
# We score how many true shifts are recovered, how often all are recovered,
# and the mean number of spurious shifts on trees with real ones.
#
# Nested shifts: one rate shift inside another. We score outer and inner
# recovery separately. The outer shift is expected to be reliably detected.
# The inner shift is not, because once the outer regime is fitted, the inner
# clade's marginal AIC improvement is at or below zero: the outer rate
# estimate absorbs much of the inner clade's signal, leaving insufficient
# likelihood gain for a further partition. This is reported as a
# characterization of the method's behavior on nested rate structures, not
# as a power failure.
#
# Produces fig3 (two panels: independent and nested).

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
OUTER_RATIO  <- 4
INNER_RATIO  <- 10

calib <- shipped_calibration()

# --- scenario 1: independent shifts ---
multi_replicate <- function(n_background, k, seed) {
  set.seed(seed)
  n_shifted   <- max(8, round(n_background * 0.25 / k))
  shifts_spec <- rep(list(list(n_shifted = n_shifted,
                               lambda_ratio = lambda_ratio)), k)
  sim <- tryCatch(simulate_multi_shift_tree(
    n_background = n_background, shifts = shifts_spec, epsilon = 0.2),
    error = function(e) NULL)
  if (is.null(sim)) return(NULL)
  res <- tryCatch(hazel(sim$tree, calibration = calib, rho = 1, epsilon = 0.2,
                        min_clade_size = min_clade, verbose = FALSE),
                  error = function(e) NULL)
  if (is.null(res)) res <- list(shifts = integer(0))
  score <- score_multi_shift_detection(res, sim$tree, sim$shifts)
  c(fraction  = score$fraction_recovered,
    all       = as.numeric(score$all_recovered),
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
  m     <- do.call(rbind, raw)
  n_all <- sum(m[, "all"], na.rm = TRUE); nn <- nrow(m)
  ci    <- wilson_interval(n_all, nn)
  independent_rows[[length(independent_rows) + 1]] <- data.frame(
    scenario                = "independent", n = n, k = k,
    mean_fraction_recovered = mean(m[, "fraction"], na.rm = TRUE),
    all_recovered_rate      = n_all / nn,
    ci_lower                = ci[1], ci_upper = ci[2],
    mean_false_positives    = mean(m[, "false_pos"], na.rm = TRUE),
    n_valid                 = nn)
  cat(sprintf("independent n=%d k=%d: frac %.2f, all %.2f [%.2f, %.2f]\n",
              n, k, mean(m[, "fraction"], na.rm = TRUE),
              n_all / nn, ci[1], ci[2]))
}
independent <- do.call(rbind, independent_rows)

# --- scenario 2: nested shifts ---
# Score outer and inner recovery separately. Outer recovery uses a simple
# tip-set overlap criterion. Inner recovery additionally requires the
# detected clade to be substantially smaller than the outer clade, so that
# a detection of the outer clade cannot score as inner recovery by
# containment (inner tips are a strict subset of outer tips by construction).
nested_replicate <- function(n_background, inner_ratio, outer_ratio, seed) {
  set.seed(seed)
  n_outer <- max(12, round(n_background * 0.30))
  n_inner <- max(8,  round(n_outer * 0.45))
  sim <- tryCatch(simulate_nested_shift_tree(
    n_background = n_background, n_outer = n_outer, n_inner = n_inner,
    outer_ratio = outer_ratio, inner_ratio = inner_ratio, epsilon = 0.2),
    error = function(e) NULL)
  if (is.null(sim)) return(NULL)
  res <- tryCatch(hazel(sim$tree, calibration = calib, rho = 1, epsilon = 0.2,
                        min_clade_size = min_clade, verbose = FALSE),
                  error = function(e) NULL)
  detected <- if (is.null(res)) integer(0) else res$shifts
  
  outer_found <- FALSE
  if (length(detected) > 0) {
    for (nd in detected) {
      dt <- sim$tree$tip.label[
        phangorn::Descendants(sim$tree, nd, type = "tips")[[1]]]
      if (length(intersect(dt, sim$outer_clade_tips)) /
          length(sim$outer_clade_tips) >= 0.7) {
        outer_found <- TRUE; break
      }
    }
  }
  
  inner_found <- FALSE
  if (length(detected) > 0) {
    outer_size <- length(sim$outer_clade_tips)
    for (nd in detected) {
      dt <- sim$tree$tip.label[
        phangorn::Descendants(sim$tree, nd, type = "tips")[[1]]]
      overlap_inner <- length(intersect(dt, sim$inner_clade_tips)) /
        length(sim$inner_clade_tips)
      is_specific   <- length(dt) <= outer_size * 0.75
      if (overlap_inner >= 0.7 && is_specific) {
        inner_found <- TRUE; break
      }
    }
  }
  
  c(outer = as.numeric(outer_found),
    inner = as.numeric(inner_found),
    both  = as.numeric(outer_found && inner_found))
}

nested_rows <- list()
for (i in seq_along(n_grid)) {
  n     <- n_grid[i]
  seeds <- 700000 + (i * 10000) + seq_len(n_replicates)
  raw   <- parallel::mclapply(seeds, function(s)
    nested_replicate(n, inner_ratio = INNER_RATIO,
                     outer_ratio = OUTER_RATIO, s),
    mc.cores = n_cores)
  raw  <- raw[!vapply(raw, is.null, logical(1))]
  if (length(raw) == 0) next
  m    <- do.call(rbind, raw); nn <- nrow(m)
  # One interval per quantity, named after the quantity it bounds
  ci_outer <- wilson_interval(sum(m[, "outer"], na.rm = TRUE), nn)
  ci_inner <- wilson_interval(sum(m[, "inner"], na.rm = TRUE), nn)
  ci_both  <- wilson_interval(sum(m[, "both"],  na.rm = TRUE), nn)
  nested_rows[[length(nested_rows) + 1]] <- data.frame(
    scenario       = "nested", n = n,
    outer_recovery = mean(m[, "outer"], na.rm = TRUE),
    outer_ci_lower = ci_outer[1], outer_ci_upper = ci_outer[2],
    inner_recovery = mean(m[, "inner"], na.rm = TRUE),
    inner_ci_lower = ci_inner[1], inner_ci_upper = ci_inner[2],
    both_recovery  = sum(m[, "both"], na.rm = TRUE) / nn,
    both_ci_lower  = ci_both[1],  both_ci_upper  = ci_both[2],
    n_valid        = nn)
  cat(sprintf("nested n=%d: outer %.2f [%.2f, %.2f], inner %.2f [%.2f, %.2f]\n",
              n, mean(m[, "outer"], na.rm = TRUE), ci_outer[1], ci_outer[2],
              mean(m[, "inner"], na.rm = TRUE), ci_inner[1], ci_inner[2]))
}
nested <- do.call(rbind, nested_rows)

# A point estimate outside its own interval means the two were computed from
# different data, which is how the interval was previously paired with the
# wrong column
stopifnot(all(nested$outer_recovery >= nested$outer_ci_lower &
                nested$outer_recovery <= nested$outer_ci_upper),
          all(nested$inner_recovery >= nested$inner_ci_lower &
                nested$inner_recovery <= nested$inner_ci_upper),
          all(nested$both_recovery  >= nested$both_ci_lower &
                nested$both_recovery  <= nested$both_ci_upper))

results <- list(independent = independent, nested = nested)
saveRDS(results, manifest_paths(ID, "inputs"))

manifest_mark_done(ID)
cat("\nfig3 data generated (independent + nested). Run scripts/plot_fig3.R to render.\n")