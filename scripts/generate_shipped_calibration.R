# Regenerate the calibration table shipped with hazel.
#
# hazel already ships a default calibration table. Run this only when you
# want to regenerate it, for example after changing the method, widening
# the grid, or increasing replicate counts. The output overwrites
# data/calibration_default.rda in the package source, so rebuild or
# reinstall the package afterward to ship the new table.
#
# Run this on real hardware. It is designed to be interrupted and resumed:
# each cell's result is written to a partial-results file as it completes,
# so a crash or restart loses at most one cell, not the whole run. At the
# grid and replicate counts below this is a multi-hour to multi-day job;
# adjust GRID and N_REPLICATES down for a faster, coarser table.
#
# Usage:
#   Sys.setenv(HAZEL_SRC = "../hazel")   # path to package source root
#   source("scripts/generate_shipped_calibration.R")

# Load hazel (see scripts/_load_hazel.R)
if (file.exists("scripts/_load_hazel.R")) {
  source("scripts/_load_hazel.R")
} else if (file.exists("_load_hazel.R")) {
  source("_load_hazel.R")
} else {
  stop("Cannot find _load_hazel.R; run from the repo root or the scripts/ folder.")
}
load_hazel()


library(ape); library(diversitree); library(phangorn)
library(TreeSim); library(phytools); library(parallel)

# ---- Use the existing shipped table by default ----
# Regenerating the calibration table is a multi-hour to multi-day job, so
# by default this script does nothing if the package already ships a table:
# it reports the existing one and stops. Regenerate only when explicitly
# requested (set FORCE_REGENERATE <- TRUE before sourcing, or the
# environment variable HAZEL_FORCE_REGENERATE=1), or when no table exists yet.

FORCE_REGENERATE <- TRUE

if (!exists("FORCE_REGENERATE")) {
  FORCE_REGENERATE <- identical(Sys.getenv("HAZEL_FORCE_REGENERATE"), "1")
}

existing <- tryCatch(resolve_calibration(NULL, verbose = FALSE),
                     error = function(e) NULL)

if (!is.null(existing) && !FORCE_REGENERATE) {
  cat("A calibration table already ships with hazel; using it, not regenerating.\n")
  cat(sprintf("  %d cells covering n in [%d, %d], rho in [%.2f, %.2f], epsilon in [%.2f, %.2f].\n",
              nrow(existing), min(existing$n), max(existing$n),
              min(existing$rho), max(existing$rho),
              min(existing$epsilon), max(existing$epsilon)))
  cat("To regenerate anyway, set FORCE_REGENERATE <- TRUE before sourcing,\n")
  cat("or run with the environment variable HAZEL_FORCE_REGENERATE=1.\n")
  # Stop here without error: sourcing simply does nothing further.
  if (sys.nframe() == 0) quit(save = "no") else
    stop("Stopping: existing table used (not an error).", call. = FALSE)
}

if (is.null(existing)) {
  cat("No shipped calibration table found; generating one.\n")
} else {
  cat("FORCE_REGENERATE is set; regenerating the calibration table.\n")
}

# ---- Production grid. Edit here to trade coverage against compute. ----
N_GRID       <- c(20, 25, 30, 40, 50, 60, 75, 100, 125, 150, 200, 250, 350, 500, 750, 1000)
RHO_GRID     <- seq(0.1, 1.0, by = 0.05)
EPSILON_GRID <- seq(0, 0.95, by = 0.05)
N_REPLICATES <- 500
MIN_CLADE    <- 5
TARGET_PCTL  <- 0.95
PARTIAL_FILE <- "results/calibration_partial.rds"
PACKAGE_ROOT <- Sys.getenv("HAZEL_SRC", unset = "../hazel")

n_cores <- max(1, detectCores() - 1)
cat(sprintf("Generating calibration with %d cores.\n", n_cores))
dir.create("results", showWarnings = FALSE)

# One cell's calibration: simulate null trees, run one uncalibrated
# forward step each, return the target-percentile AIC improvement.
calibrate_one_cell <- function(n, rho, epsilon, n_replicates, min_clade,
                               target_pctl, n_cores) {
  
  improvements <- unlist(mclapply(seq_len(n_replicates), function(r) {
    set.seed(as.integer(n * 1e6 + rho * 1e4 + epsilon * 1e2 + r))
    tree <- tryCatch(simulate_null_tree(n = n, rho = rho, epsilon = epsilon),
                     error = function(e) NULL)
    if (is.null(tree)) return(NA_real_)
    cands <- candidate_nodes(tree, min_clade_size = min_clade)
    if (length(cands) == 0) return(NA_real_)
    step <- tryCatch(
      stepwise_clade_search(tree, cands, aic_threshold = NULL,
                            sampling.f = rho, verbose = FALSE),
      error = function(e) list(aic_improvement = NA_real_))
    step$aic_improvement
  }, mc.cores = n_cores))
  
  valid <- improvements[!is.na(improvements)]
  threshold <- if (length(valid) > 0)
    stats::quantile(valid, probs = target_pctl, na.rm = TRUE) else NA_real_
  
  data.frame(n = n, rho = rho, epsilon = epsilon,
             n_valid_replicates = length(valid),
             aic_threshold = unname(threshold))
}

grid <- expand.grid(n = N_GRID, rho = RHO_GRID, epsilon = EPSILON_GRID)

# Resume support: load any partial results and skip completed cells
done <- if (file.exists(PARTIAL_FILE)) readRDS(PARTIAL_FILE) else NULL
completed_key <- if (!is.null(done)) paste(done$n, done$rho, done$epsilon) else character(0)

results <- if (is.null(done)) list() else split(done, seq_len(nrow(done)))

for (i in seq_len(nrow(grid))) {
  
  key <- paste(grid$n[i], grid$rho[i], grid$epsilon[i])
  if (key %in% completed_key) {
    cat(sprintf("[%d/%d] skip (done): n=%d rho=%.2f eps=%.2f\n",
                i, nrow(grid), grid$n[i], grid$rho[i], grid$epsilon[i]))
    next
  }
  
  t0 <- Sys.time()
  cat(sprintf("[%d/%d] n=%d rho=%.2f eps=%.2f ... ",
              i, nrow(grid), grid$n[i], grid$rho[i], grid$epsilon[i]))
  
  cell <- calibrate_one_cell(grid$n[i], grid$rho[i], grid$epsilon[i],
                             N_REPLICATES, MIN_CLADE, TARGET_PCTL, n_cores)
  results[[length(results) + 1]] <- cell
  
  # Persist after every cell so the run is resumable
  saveRDS(do.call(rbind, results), PARTIAL_FILE)
  
  cat(sprintf("threshold=%.2f (%.1f min)\n",
              cell$aic_threshold, as.numeric(Sys.time() - t0, units = "mins")))
}

calibration_table <- do.call(rbind, results)
calibration_table <- calibration_table[order(calibration_table$n,
                                             calibration_table$rho,
                                             calibration_table$epsilon), ]

cat("\n=== FINAL CALIBRATION TABLE ===\n")
print(calibration_table, row.names = FALSE)

# Save into the package as the shipped default
save_as_default_calibration(calibration_table, package_root = PACKAGE_ROOT)

# Also keep a standalone copy in results/ for reference
saveRDS(calibration_table, "results/calibration_final.rds")
cat("\nDone. Rebuild/reinstall the package to ship the new table.\n")