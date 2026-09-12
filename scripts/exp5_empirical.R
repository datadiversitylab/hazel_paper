# Experiment 5: empirical application.
#
# Runs the full pipeline on a set of real phylogenies, producing the
# branch-colored figure (fig4) and the summary table (tab1). Each tree is
# analysed with the shipped calibration and across a few plausible
# extinction values, keeping shifts robust across them, exactly the
# workflow a user follows.
#
# To use real trees, edit EMPIRICAL_TREES below: give each a name, a path
# to a Newick/Nexus file, and the group's described richness (for the
# sampling fraction). Until then, this runs on simulated stand-ins spanning
# a small and a large tree, so the pipeline is exercised end to end.

source("R/manifest.R")
source("R/analysis_helpers.R")
if (file.exists("scripts/_load_hazel.R")) source("scripts/_load_hazel.R") else
  stop("Need scripts/_load_hazel.R to load the hazel package.")
load_hazel()

library(ape); library(diversitree); library(phangorn)
library(TreeSim); library(phytools)

ID <- "fig4"
manifest_set_status(ID, "running")
set.seed(manifest_seed(ID))

# --- configure the empirical trees here ---
# Each entry: name, tree (a phylo object or a file path), and the group's
# total described richness. Replace the simulated stand-ins with real trees.
EMPIRICAL_TREES <- list(
  list(name = "small_example",
       tree = simulate_multi_shift_tree(
         n_background = 40,
         shifts = list(list(n_shifted = 15, lambda_ratio = 6)),
         epsilon = 0.2)$tree,
       described_richness = 70),
  list(name = "large_example",
       tree = simulate_multi_shift_tree(
         n_background = 250,
         shifts = list(list(n_shifted = 40, lambda_ratio = 8),
                        list(n_shifted = 30, lambda_ratio = 5)),
         epsilon = 0.2)$tree,
       described_richness = 400)
)

EPSILON_VALUES <- c(0, 0.25, 0.5)   # robustness across extinction assumptions
MIN_CLADE <- 5

load_tree <- function(x) if (inherits(x, "phylo")) x else ape::read.tree(x)

analyse_one <- function(entry) {
  tree <- load_tree(entry$tree)
  n_sampled <- length(tree$tip.label)
  rho <- min(1, n_sampled / entry$described_richness)

  # run across extinction values, keep shifts detected under all of them
  runs <- lapply(EPSILON_VALUES, function(eps)
    hazel(tree, rho = rho, epsilon = eps, min_clade_size = MIN_CLADE,
        verbose = FALSE))
  robust_shifts <- Reduce(intersect, lapply(runs, function(r) r$shifts))

  # use the central-epsilon run for reported rates
  central <- runs[[ceiling(length(runs) / 2)]]

  list(name = entry$name, tree = tree, rho = rho,
       n_sampled = n_sampled, described = entry$described_richness,
       robust_shifts = robust_shifts, result = central,
       n_robust = length(robust_shifts))
}

analyses <- lapply(EMPIRICAL_TREES, analyse_one)

# --- summary table (tab1) ---
summary_tab <- do.call(rbind, lapply(analyses, function(a) {
  rates <- a$result$rates
  shift_rates <- rates$net_diversification[rates$regime != "background"]
  data.frame(
    tree = a$name,
    tips = a$n_sampled,
    described_richness = a$described,
    sampling_fraction = round(a$rho, 3),
    shifts_detected = a$n_robust,
    background_rate = round(rates$net_diversification[rates$regime == "background"], 4),
    shift_rate_range = if (length(shift_rates) > 0)
      sprintf("%.3f - %.3f", min(shift_rates), max(shift_rates)) else "-",
    stringsAsFactors = FALSE)
}))

saveRDS(analyses, manifest_paths(ID, "inputs"))
utils::write.csv(summary_tab, manifest_paths("tab1", "output"), row.names = FALSE)

cat("\n=== EMPIRICAL SUMMARY (tab1) ===\n")
print(summary_tab, row.names = FALSE)

manifest_mark_done(ID)
manifest_mark_done("tab1")
cat("\nfig4 data and tab1 generated. Run scripts/plot_fig4.R to render the figure.\n")
