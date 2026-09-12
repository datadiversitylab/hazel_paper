# Supporting analysis: does the calibrated threshold stabilize as the
# number of null replicates grows? Recomputes the threshold for one cell
# at increasing replicate counts, to show the shipped table's replicate
# count is enough for a stable threshold. Produces figS5.

source("R/manifest.R")
source("R/analysis_helpers.R")
if (file.exists("scripts/_load_hazel.R")) source("scripts/_load_hazel.R") else
  stop("Need scripts/_load_hazel.R to load the hazel package.")
load_hazel()

library(ape); library(diversitree); library(phangorn)
library(TreeSim); library(phytools); library(parallel)

ID <- "figS5"
manifest_set_status(ID, "running")
set.seed(manifest_seed(ID))

n <- 100; rho <- 1; epsilon <- 0.2; min_clade <- 5
n_cores <- max(1, detectCores() - 1)

# best-candidate AIC improvement on a null tree (calibration-mode search)
null_improvement <- function(seed) {
  set.seed(seed)
  tree <- simulate_null_tree(n = n, rho = rho, epsilon = epsilon)
  cands <- candidate_nodes(tree, min_clade_size = min_clade)
  if (length(cands) == 0) return(NA)
  step <- tryCatch(stepwise_clade_search(tree, cands, aic_threshold = NULL,
                                         sampling.f = rho, verbose = FALSE),
                   error = function(e) list(aic_improvement = NA))
  step$aic_improvement
}

# draw a large pool once, then compute the 95th percentile threshold from
# growing prefixes of it
pool_size <- 500
improvements <- run_seeded(seq_len(pool_size), null_improvement, n_cores)
improvements <- improvements[!is.na(improvements)]

replicate_counts <- seq(20, length(improvements), by = 20)
rows <- lapply(replicate_counts, function(m) {
  thr <- stats::quantile(improvements[seq_len(m)], 0.95, na.rm = TRUE)
  data.frame(n_replicates = m, threshold = unname(thr))
})
results <- do.call(rbind, rows)
saveRDS(results, manifest_paths(ID, "inputs"))
manifest_mark_done(ID)
cat("figS5 data generated.\n")
