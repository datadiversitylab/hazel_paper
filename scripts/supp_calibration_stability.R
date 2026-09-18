# Supporting analysis: calibration threshold stability across the grid.
#
# Runs a dedicated mini-calibration across a coarse grid, saving the full
# null AIC improvement distribution per cell (not just the threshold). Uses
# those raw distributions to bootstrap 95% confidence intervals on the
# threshold estimate, so the stability plot shows point estimates AND their
# uncertainty. Cells with wide intervals (small n, high extinction) are
# where the shipped calibration is least precise, connecting directly to the
# elevated Type I error at those conditions seen in Experiment 1.
#
# The mini-calibration is run fresh here with its own seeds and is not the
# shipped table. It exists solely to provide raw distributions for the figure.
# Produces figS5.

source("R/manifest.R")
source("R/analysis_helpers.R")
if (file.exists("scripts/_load_hazel.R")) source("scripts/_load_hazel.R") else
  stop("Need scripts/_load_hazel.R to load the hazel package.")
load_hazel()

library(ape); library(phangorn); library(TreeSim); library(parallel)

ID <- "figS5"
manifest_set_status(ID, "running")
set.seed(manifest_seed(ID))

# Coarse grid: representative n values and a few (rho, epsilon) conditions
# that span the easy-to-hard range. We include the high-epsilon cells where
# the threshold is expected to be noisiest.
N_GRID       <- c(20, 30, 50, 75, 100, 150, 250, 500)
RHO_GRID     <- c(1.0, 0.5)
EPSILON_GRID <- c(0.0, 0.2, 0.5, 0.9)
N_REPLICATES <- 200          # enough for stable bootstrap intervals
N_BOOTSTRAP  <- 1000         # bootstrap draws per cell
MIN_CLADE    <- 5
TARGET_PCTL  <- 0.95
n_cores      <- max(1, detectCores() - 1)

# Per-cell function: simulate null trees, record best-candidate AIC
# improvement on each, return the full vector of improvements.
one_cell_raw <- function(n, rho, epsilon) {
  REPLICATE_TIMEOUT <- max(60, ceiling(n * 0.6))
  improvements <- parallel::mclapply(seq_len(N_REPLICATES), function(r) {
    setTimeLimit(cpu = REPLICATE_TIMEOUT,
                 elapsed = REPLICATE_TIMEOUT, transient = TRUE)
    on.exit(setTimeLimit(cpu = Inf, elapsed = Inf, transient = TRUE))
    set.seed(as.integer(n * 1e6 + rho * 1e4 + epsilon * 1e2 + r + 99000))
    tree <- tryCatch(simulate_null_tree(n = n, rho = rho, epsilon = epsilon),
                     error = function(e) NULL)
    if (is.null(tree)) return(NA_real_)
    cands <- candidate_nodes(tree, min_clade_size = MIN_CLADE)
    if (length(cands) == 0) return(NA_real_)
    tryCatch({
      step <- stepwise_clade_search(tree, cands, aic_threshold = NULL,
                                    sampling.f = rho, verbose = FALSE)
      step$aic_improvement
    }, error = function(e) NA_real_)
  }, mc.cores = n_cores)
  imps <- suppressWarnings(as.numeric(unlist(improvements)))
  imps[is.finite(imps)]
}

# Bootstrap CI on a quantile from a vector of values.
bootstrap_quantile_ci <- function(x, p = 0.95, n_boot = 1000,
                                  ci_level = 0.95) {
  if (length(x) < 10) return(c(lo = NA_real_, hi = NA_real_))
  boot_q <- replicate(n_boot, quantile(sample(x, length(x), replace = TRUE),
                                       probs = p, na.rm = TRUE))
  alpha <- (1 - ci_level) / 2
  c(lo = unname(quantile(boot_q, alpha)),
    hi = unname(quantile(boot_q, 1 - alpha)))
}

grid <- expand.grid(n = N_GRID, rho = RHO_GRID, epsilon = EPSILON_GRID)
rows <- list()

for (i in seq_len(nrow(grid))) {
  n <- grid$n[i]; rho <- grid$rho[i]; eps <- grid$epsilon[i]
  cat(sprintf("[%d/%d] n=%d rho=%.1f eps=%.1f ... ",
              i, nrow(grid), n, rho, eps))
  t0 <- Sys.time()
  
  raw  <- one_cell_raw(n, rho, eps)
  thr  <- if (length(raw) > 0) quantile(raw, TARGET_PCTL) else NA_real_
  ci   <- bootstrap_quantile_ci(raw, TARGET_PCTL, N_BOOTSTRAP)
  
  rows[[i]] <- data.frame(
    n = n, rho = rho, epsilon = eps,
    n_valid     = length(raw),
    threshold   = unname(thr),
    ci_lo       = ci["lo"],
    ci_hi       = ci["hi"],
    ci_width    = ci["hi"] - ci["lo"])
  cat(sprintf("thr=%.2f [%.2f, %.2f] (%d valid, %.1f min)\n",
              unname(thr), ci["lo"], ci["hi"], length(raw),
              as.numeric(Sys.time() - t0, units = "mins")))
}

results <- do.call(rbind, rows)
saveRDS(results, manifest_paths(ID, "inputs"))
manifest_mark_done(ID)
cat("\nfigS5 data generated. Run scripts/plot_figS5.R to render.\n")