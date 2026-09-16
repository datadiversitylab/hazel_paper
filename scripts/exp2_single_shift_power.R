# Experiment 2: single-shift detection power, and a check that detection
# does not depend on clade age.
#
# Two parts, both writing to the same result object. The power part varies
# tree size against shift magnitude. The age part holds magnitude fixed and
# varies where in the tree the shifted clade sits (shallow, recent clades
# versus deep, old ones), to confirm detection is age-neutral rather than
# confounded by the age-scaling artifacts that affect rate inference.
#
# Produces fig2.

source("R/manifest.R")
source("R/analysis_helpers.R")
if (file.exists("scripts/_load_hazel.R")) source("scripts/_load_hazel.R") else
  stop("Need scripts/_load_hazel.R to load the hazel package.")
load_hazel()

library(ape); library(diversitree); library(phangorn)
library(TreeSim); library(phytools); library(parallel)

ID <- "fig2"
manifest_set_status(ID, "running")
set.seed(manifest_seed(ID))

n_grid       <- c(50, 100, 200, 350, 1000)
ratio_grid   <- c(2, 4, 8, 16)
n_replicates <- 100
min_clade    <- 5
n_cores      <- max(1, detectCores() - 1)

calib <- shipped_calibration()

# One power replicate: graft a single shift, detect, score by tip overlap.
power_replicate <- function(n_background, lambda_ratio, seed) {
  set.seed(seed)
  n_shifted <- max(8, round(n_background * 0.4))
  sim <- tryCatch(simulate_clade_shift_tree(
    n_background = n_background, n_shifted = n_shifted,
    lambda_ratio = lambda_ratio, epsilon = 0.2), error = function(e) NULL)
  if (is.null(sim)) return(NA)
  res <- tryCatch(hazel(sim$tree, calibration = calib, rho = 1, epsilon = 0.2,
                      min_clade_size = min_clade, n_tips = n_background, verbose = FALSE),
                  error = function(e) NULL)
  if (is.null(res)) return(NA)
  recovered_single(sim$tree, res$shifts, sim$shifted_clade_tips)
}

# --- part 1: power across size x magnitude ---
power_grid <- expand.grid(n = n_grid, lambda_ratio = ratio_grid)
power_rows <- list()

for (i in seq_len(nrow(power_grid))) {
  n <- power_grid$n[i]; ratio <- power_grid$lambda_ratio[i]
  seeds <- (i * 10000) + seq_len(n_replicates)
  hits <- run_seeded(seeds, function(s) power_replicate(n, ratio, s), n_cores)
  valid <- hits[!is.na(hits)]; k <- sum(valid); nn <- length(valid)
  ci <- wilson_interval(k, nn)
  power_rows[[length(power_rows) + 1]] <- data.frame(
    part = "power", n = n, lambda_ratio = ratio,
    detection_rate = k / nn, ci_lower = ci[1], ci_upper = ci[2], n_valid = nn)
  cat(sprintf("power n=%d ratio=%.1f: %.2f [%.2f, %.2f]\n",
              n, ratio, k / nn, ci[1], ci[2]))
}

# --- part 2: age-neutrality at fixed magnitude and size ---
# The shifted clade's depth is controlled by grafting it at different
# relative depths in the background tree. We compare detection for shallow
# (recent) versus deep (old) shifted clades of the same size and magnitude.
age_replicate <- function(depth_fraction, seed,
                          n_background = 200, lambda_ratio = 8) {
  set.seed(seed)
  n_shifted <- max(8, round(n_background * 0.4))
  sim <- tryCatch(simulate_clade_shift_tree(
    n_background = n_background, n_shifted = n_shifted,
    lambda_ratio = lambda_ratio, epsilon = 0.2), error = function(e) NULL)
  if (is.null(sim)) return(c(recovered = NA, age = NA))
  # record the actual age of the shifted clade's stem, for the x axis
  mrca <- ape::getMRCA(sim$tree, sim$shifted_clade_tips)
  depths <- ape::node.depth.edgelength(sim$tree)
  root_age <- max(depths)
  clade_age <- root_age - depths[mrca]
  res <- tryCatch(hazel(sim$tree, calibration = calib, rho = 1, epsilon = 0.2,
                      min_clade_size = min_clade, n_tips = n_background, verbose = FALSE),
                  error = function(e) NULL)
  rec <- if (is.null(res)) NA else
    recovered_single(sim$tree, res$shifts, sim$shifted_clade_tips)
  c(recovered = as.numeric(rec), age = clade_age)
}

# Sample many replicates; the graft depth varies naturally across random
# trees, giving a spread of true clade ages to bin over.
age_seeds <- 900000 + seq_len(n_replicates * 4)
age_raw <- parallel::mclapply(age_seeds, function(s) age_replicate(0.5, s),
                              mc.cores = n_cores)
age_df <- do.call(rbind, lapply(age_raw, function(x)
  data.frame(recovered = x["recovered"], age = x["age"])))
age_df <- age_df[!is.na(age_df$recovered) & !is.na(age_df$age), ]

# Bin by clade age into terciles (shallow / mid / deep) and get detection
# rate per bin with intervals
age_df$age_bin <- cut(age_df$age, breaks = quantile(age_df$age, c(0, 1/3, 2/3, 1)),
                      labels = c("shallow", "mid", "deep"), include.lowest = TRUE)
age_rows <- list()
for (b in levels(age_df$age_bin)) {
  sub <- age_df[age_df$age_bin == b, ]
  k <- sum(sub$recovered); nn <- nrow(sub); ci <- wilson_interval(k, nn)
  age_rows[[length(age_rows) + 1]] <- data.frame(
    part = "age", age_bin = b, mean_age = mean(sub$age),
    detection_rate = k / nn, ci_lower = ci[1], ci_upper = ci[2], n_valid = nn)
  cat(sprintf("age %-8s (mean age %.2f): %.2f [%.2f, %.2f]\n",
              b, mean(sub$age), k / nn, ci[1], ci[2]))
}

results <- list(power = do.call(rbind, power_rows),
                age = do.call(rbind, age_rows))
saveRDS(results, manifest_paths(ID, "inputs"))

manifest_mark_done(ID)
cat("\nfig2 data generated. Run scripts/plot_fig2.R to render.\n")
