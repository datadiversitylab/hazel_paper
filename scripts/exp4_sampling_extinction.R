# Experiment 4 (supplementary): detection across incomplete sampling and
# extinction, and robustness to a misspecified extinction assumption.
#
# Part 1 sweeps sampling fraction against extinction fraction on a fixed,
# detectable shift. Part 2 holds the true extinction fixed and varies the
# assumed extinction the method is given, to show how much a wrong
# assumption costs. Produces figS1 (surface) and figS2 (misspecification).

source("R/manifest.R")
source("R/analysis_helpers.R")
if (file.exists("scripts/_load_hazel.R")) source("scripts/_load_hazel.R") else
  stop("Need scripts/_load_hazel.R to load the hazel package.")
load_hazel()

library(ape); library(diversitree); library(phangorn)
library(TreeSim); library(phytools); library(parallel)

ID <- "figS1"                     # figS2 shares this script and data
manifest_set_status(ID, "running")
manifest_set_status("figS2", "running")
set.seed(manifest_seed(ID))

n_background <- 125
lambda_ratio <- 8
rho_grid     <- c(1.0, 0.8, 0.5, 0.3)
epsilon_grid <- c(0, 0.3, 0.5, 0.8, 0.9)
n_replicates <- 60
min_clade    <- 5
n_cores      <- max(1, detectCores() - 1)

one_run <- function(rho, true_eps, assumed_eps, seed) {
  set.seed(seed)
  n_shifted <- max(8, round(n_background * 0.4))
  sim <- tryCatch(simulate_clade_shift_tree(
    n_background = n_background, n_shifted = n_shifted,
    lambda_ratio = lambda_ratio, epsilon = true_eps, rho = rho),
    error = function(e) NULL)
  if (is.null(sim)) return(NA)
  res <- tryCatch(hazel(sim$tree, rho = rho, epsilon = assumed_eps,
                      min_clade_size = min_clade, n_tips = n_background, verbose = FALSE),
                  error = function(e) NULL)
  if (is.null(res)) return(NA)
  recovered_single(sim$tree, res$shifts, sim$shifted_clade_tips)
}

# --- part 1: rho x epsilon surface (assumed = true) ---
grid <- expand.grid(rho = rho_grid, epsilon = epsilon_grid)
surf_rows <- list()
for (i in seq_len(nrow(grid))) {
  rho <- grid$rho[i]; eps <- grid$epsilon[i]
  seeds <- (i * 10000) + seq_len(n_replicates)
  hits <- run_seeded(seeds, function(s) one_run(rho, eps, eps, s), n_cores)
  valid <- hits[!is.na(hits)]; k <- sum(valid); nn <- length(valid)
  ci <- wilson_interval(k, nn)
  surf_rows[[length(surf_rows) + 1]] <- data.frame(
    rho = rho, epsilon = eps, detection_rate = k / nn,
    ci_lower = ci[1], ci_upper = ci[2], n_valid = nn)
  cat(sprintf("rho=%.2f eps=%.2f: %.2f\n", rho, eps, k / nn))
}
surface <- do.call(rbind, surf_rows)

# --- part 2: epsilon misspecification (true fixed, assumed varied) ---
true_eps_fixed <- 0.25
mis_rows <- list()
for (assumed in epsilon_grid) {
  seeds <- 800000 + round(assumed * 100) + seq_len(n_replicates)
  hits <- run_seeded(seeds, function(s)
    one_run(1.0, true_eps_fixed, assumed, s), n_cores)
  valid <- hits[!is.na(hits)]; k <- sum(valid); nn <- length(valid)
  ci <- wilson_interval(k, nn)
  mis_rows[[length(mis_rows) + 1]] <- data.frame(
    true_epsilon = true_eps_fixed, assumed_epsilon = assumed,
    detection_rate = k / nn, ci_lower = ci[1], ci_upper = ci[2], n_valid = nn)
  cat(sprintf("true=%.2f assumed=%.2f: %.2f\n", true_eps_fixed, assumed, k / nn))
}
misspec <- do.call(rbind, mis_rows)

results <- list(surface = surface, misspec = misspec)
saveRDS(results, manifest_paths(ID, "inputs"))

manifest_mark_done(ID)
manifest_mark_done("figS2")
cat("\nfigS1/figS2 data generated.\n")
