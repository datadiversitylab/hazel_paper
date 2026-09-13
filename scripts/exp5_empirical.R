# Experiment 5: empirical application.
#
# Runs the full pipeline on a set of real phylogenies, producing the
# branch-colored figure (fig4) and the summary table (tab1). Each tree is
# analysed with the shipped calibration and across a few plausible
# extinction values, keeping shifts robust across them, exactly the
# workflow a user follows.

source("R/manifest.R")
source("R/analysis_helpers.R")
if (file.exists("scripts/_load_rze.R")) source("scripts/_load_hazel.R") else
  stop("Need scripts/_load_rze.R to load the rze package.")
load_rze()

library(ape); library(diversitree); library(phangorn)
library(TreeSim); library(phytools)

ID <- "fig4"
manifest_set_status(ID, "running")
set.seed(manifest_seed(ID))

# --- configure the empirical trees here ---
# Each entry: name, tree (a phylo object or a file path), and the group's
# total described richness. Replace the simulated stand-ins with real trees.
EMPIRICAL_TREES <- list(
  list(name = "whales",
       tree = force.ultrametric(read.tree("trees/whaletree.tre")),
       described_richness = 94),
  list(name = "anoles",
       tree = read.tree("trees/Patton_Anolis_Trimmed.tre"),
       described_richness = 400)
)

EPSILON_VALUES <- c(0, 0.25, 0.5)   # robustness across extinction assumptions
MIN_CLADE <- 5

load_tree <- function(x) if (inherits(x, "phylo")) x else ape::read.tree(x)

analyse_one <- function(entry) {
  tree <- load_tree(entry$tree)
  n_sampled <- length(tree$tip.label)
  rho <- min(1, n_sampled / entry$described_richness)
  
  # Run across extinction values, keeping every run so we can show the user
  # exactly which extinction assumptions detected which shift, rather than
  # collapsing to a single set.
  runs <- lapply(EPSILON_VALUES, function(eps)
    rze(tree, rho = rho, epsilon = eps, min_clade_size = MIN_CLADE,
        verbose = FALSE))
  names(runs) <- paste0("eps_", EPSILON_VALUES)
  
  # Build a per-shift support table. Shifts are matched across runs by clade
  # overlap (tip-set), not exact node identity, so a shift found at a
  # slightly different node under one epsilon is still recognized as the
  # same shift. Each distinct shift becomes a row; each epsilon a column,
  # marked TRUE where that epsilon detected it.
  tips_of <- function(nd) tree$tip.label[
    phangorn::Descendants(tree, nd, type = "tips")[[1]]]
  
  same_shift <- function(a_tips, b_tips, overlap = 0.7) {
    j <- length(intersect(a_tips, b_tips)) /
      length(union(a_tips, b_tips))
    j >= overlap
  }
  
  # collect every detected shift across all runs, with its epsilon and tips
  detected <- list()
  for (k in seq_along(runs)) {
    for (nd in runs[[k]]$shifts) {
      detected[[length(detected) + 1]] <- list(
        eps = EPSILON_VALUES[k], node = nd, tips = tips_of(nd))
    }
  }
  
  # cluster detections into distinct shifts by clade overlap
  clusters <- list()
  for (d in detected) {
    placed <- FALSE
    for (c in seq_along(clusters)) {
      if (same_shift(d$tips, clusters[[c]]$tips)) {
        clusters[[c]]$eps <- c(clusters[[c]]$eps, d$eps)
        clusters[[c]]$nodes <- c(clusters[[c]]$nodes, d$node)
        placed <- TRUE
        break
      }
    }
    if (!placed) clusters[[length(clusters) + 1]] <-
        list(tips = d$tips, eps = d$eps, nodes = d$node)
  }
  
  # per-shift support table: one row per distinct shift, one logical column
  # per epsilon, plus a representative node and the support count
  support <- NULL
  if (length(clusters) > 0) {
    support <- do.call(rbind, lapply(seq_along(clusters), function(c) {
      cl <- clusters[[c]]
      row <- data.frame(shift = c,
                        representative_node = cl$nodes[[1]],
                        clade_size = length(cl$tips),
                        n_epsilon_detected = length(unique(cl$eps)))
      for (e in EPSILON_VALUES)
        row[[paste0("eps_", e)]] <- e %in% cl$eps
      row
    }))
  }
  
  # central-epsilon run for reported rates
  central <- runs[[ceiling(length(runs) / 2)]]
  
  list(name = entry$name, tree = tree, rho = rho,
       n_sampled = n_sampled, described = entry$described_richness,
       runs = runs, support = support, result = central,
       n_shifts = if (is.null(support)) 0 else nrow(support),
       epsilon_values = EPSILON_VALUES)
}

analyses <- lapply(EMPIRICAL_TREES, analyse_one)

# --- summary table (tab1) ---
# One row per tree: total shifts, and how consistently they were detected
# across extinction assumptions (the support count), so the summary itself
# reflects sensitivity to epsilon rather than hiding it.
summary_tab <- do.call(rbind, lapply(analyses, function(a) {
  rates <- a$result$rates
  shift_rates <- rates$net_diversification[rates$regime != "background"]
  n_eps <- length(a$epsilon_values)
  fully_robust <- if (is.null(a$support)) 0 else
    sum(a$support$n_epsilon_detected == n_eps)
  data.frame(
    tree = a$name,
    tips = a$n_sampled,
    described_richness = a$described,
    sampling_fraction = round(a$rho, 3),
    shifts_detected = a$n_shifts,
    shifts_in_all_epsilon = fully_robust,
    background_rate = round(rates$net_diversification[rates$regime == "background"], 4),
    shift_rate_range = if (length(shift_rates) > 0)
      sprintf("%.3f - %.3f", min(shift_rates), max(shift_rates)) else "-",
    stringsAsFactors = FALSE)
}))

# --- per-shift support tables, one per tree, written to supplementary data ---
# This is the raw "which epsilon detected which shift" record the user wants.
for (a in analyses) {
  if (!is.null(a$support)) {
    path <- file.path("tables", paste0("empirical_support_", a$name, ".csv"))
    utils::write.csv(a$support, path, row.names = FALSE)
    cat(sprintf("\nSupport table for %s (which epsilon detected each shift):\n", a$name))
    print(a$support, row.names = FALSE)
  }
}

saveRDS(analyses, manifest_paths(ID, "inputs"))
utils::write.csv(summary_tab, manifest_paths("tab1", "output"), row.names = FALSE)

cat("\n=== EMPIRICAL SUMMARY (tab1) ===\n")
print(summary_tab, row.names = FALSE)

manifest_mark_done(ID)
manifest_mark_done("tab1")
cat("\nfig4 data and tab1 generated. Run scripts/plot_fig4.R to render the figure.\n")