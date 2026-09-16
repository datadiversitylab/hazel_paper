# Experiment 6 (supplementary): runtime scaling.
#
# Measures detection wall-clock time as a function of tree size and shift
# count, single-threaded, so the honest per-core cost is visible. Records
# the hardware. Calibration cost is reported separately and only for
# context, since the shipped table means most users never pay it.
#
# Produces figS3.

source("R/manifest.R")
source("R/analysis_helpers.R")
if (file.exists("scripts/_load_hazel.R")) source("scripts/_load_hazel.R") else
  stop("Need scripts/_load_hazel.R to load the hazel package.")
load_hazel()

library(ape); library(diversitree); library(phangorn)
library(TreeSim); library(phytools)

ID <- "figS3"
manifest_set_status(ID, "running")
set.seed(manifest_seed(ID))

# Record hardware, so "fast" is meaningful
hardware <- list(
  cores_available = parallel::detectCores(),
  sysname = Sys.info()[["sysname"]],
  machine = Sys.info()[["machine"]],
  R_version = R.version.string
)

calib <- shipped_calibration()

n_grid <- c(50, 100, 200, 350, 750)
k_grid <- c(1, 3, 5)
n_timing_reps <- 5      # a few trees per cell; time is the measurement

# Time one detection run (single-threaded), returning seconds
time_detection <- function(n_background, k, seed) {
  set.seed(seed)
  n_shifted <- max(8, round(n_background * 0.25 / max(1, k)))
  if (k == 0 || k == 1) {
    sim <- simulate_clade_shift_tree(
      n_background = n_background, n_shifted = max(8, round(n_background * 0.4)),
      lambda_ratio = 8, epsilon = 0.2)
    tree <- sim$tree
  } else {
    shifts_spec <- rep(list(list(n_shifted = n_shifted, lambda_ratio = 8)), k)
    tree <- simulate_multi_shift_tree(
      n_background = n_background, shifts = shifts_spec, epsilon = 0.2)$tree
  }
  t0 <- Sys.time()
  invisible(hazel(tree, calibration = calib, rho = 1, epsilon = 0.2,
                min_clade_size = 5, n_tips = n_background, verbose = FALSE))
  as.numeric(Sys.time() - t0, units = "secs")
}

grid <- expand.grid(n = n_grid, k = k_grid)
rows <- list()
for (i in seq_len(nrow(grid))) {
  n <- grid$n[i]; k <- grid$k[i]
  times <- vapply(seq_len(n_timing_reps), function(r)
    time_detection(n, k, i * 1000 + r), numeric(1))
  rows[[length(rows) + 1]] <- data.frame(
    n = n, k = k, median_seconds = median(times),
    min_seconds = min(times), max_seconds = max(times))
  cat(sprintf("n=%d k=%d: median %.2f s\n", n, k, median(times)))
}

results <- list(timing = do.call(rbind, rows), hardware = hardware)
saveRDS(results, manifest_paths(ID, "inputs"))

cat("\nHardware:\n"); str(hardware)
manifest_mark_done(ID)
cat("\nfigS3 data generated.\n")
