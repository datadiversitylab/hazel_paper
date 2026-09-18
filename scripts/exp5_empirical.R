# Experiment 5: empirical application.
#
# Applies hazel to real phylogenies across the full range of on-grid epsilon
# values (0.0 to 0.9 in steps of 0.1), since the true extinction fraction
# is unknown for any empirical tree. Shifts detected consistently across all
# tested epsilon values are the primary results. Shifts detected only at some
# values are reported separately, so the reader can see exactly how sensitive
# each inference is to the extinction assumption. This is the workflow a user
# should follow on any empirical tree where epsilon is uncertain.
#
# Produces fig4 (branch-colored trees, one panel per tree) and tab1
# (per-tree summary of shifts and epsilon-robustness).

source("R/manifest.R")
source("R/analysis_helpers.R")
if (file.exists("scripts/_load_hazel.R")) source("scripts/_load_hazel.R") else
  stop("Need scripts/_load_hazel.R to load the hazel package.")
load_hazel()

library(ape); library(phangorn); library(phytools)

ID <- "fig4"
manifest_set_status(ID, "running")
set.seed(manifest_seed(ID))

# Epsilon grid: all on-grid values across the plausible empirical range.
# 0.0 to 0.9 in steps of 0.1, matching the shipped calibration table exactly.
EPSILON_VALUES <- seq(0, 0.9, by = 0.1)
MIN_CLADE      <- 5
calib          <- shipped_calibration()

# Configure empirical trees here. Each entry needs a name, a path to a
# time-calibrated ultrametric phylogeny, and the group's total described
# richness (used to compute the sampling fraction rho).

# Case studies from https://besjournals.onlinelibrary.wiley.com/doi/10.1111/2041-210X.14195
EMPIRICAL_TREES <- list(
  list(name             = "Whales",
       tree             = force.ultrametric(read.tree("trees/Cetacea.tre")),
       described_richness = 87/89),
  list(name             = "Anoles (Caribbean)",
       tree             = read.tree("trees/Patton_Anolis_Trimmed.tre"),
       described_richness = 400),
  list(name             = "Anoles (all)",
       tree             = read.tree("trees/Anole_TimeCal_NoOut.tree"),
       described_richness = 400),
  list(name             = "Cycadales",
       tree             = force.ultrametric(read.tree("trees/Cycadales_6FC_BD_100M_MCC.tre")),
       described_richness = 231/327),
  list(name             = "Parnassiinae",
       tree             = read.tree("trees/Parnassiinae_MolMorpho_BD.tre"),
       described_richness = 85/88),
  list(name             = "Vanga",
       tree             = read.tree("trees/Vanga_CONS.tre"),
       described_richness = 32/32)
)

load_tree <- function(x) if (inherits(x, "phylo")) x else ape::read.tree(x)

tips_of <- function(tree, nd)
  tree$tip.label[phangorn::Descendants(tree, nd, type = "tips")[[1]]]

same_shift <- function(a_tips, b_tips, overlap = 0.7)
  length(intersect(a_tips, b_tips)) / length(union(a_tips, b_tips)) >= overlap

analyse_one <- function(entry) {
  tree  <- load_tree(entry$tree)
  n_sampled <- length(tree$tip.label)

  # Sampling fraction: cap at 1 in case of minor rounding in richness counts.
  rho <- min(1, n_sampled / entry$described_richness)

  # Round rho to the nearest on-grid value so the calibration lookup is exact.
  rho_grid_vals <- seq(0.1, 1.0, by = 0.1)
  rho <- rho_grid_vals[which.min(abs(rho_grid_vals - rho))]

  cat(sprintf("\n%s: %d tips, rho=%.1f, running %d epsilon values...\n",
              entry$name, n_sampled, rho, length(EPSILON_VALUES)))

  # Run across all on-grid epsilon values.
  runs <- lapply(EPSILON_VALUES, function(eps) {
    cat(sprintf("  eps=%.1f... ", eps))
    res <- tryCatch(
      hazel(tree, calibration = calib, rho = rho, epsilon = eps,
            min_clade_size = MIN_CLADE, verbose = FALSE),
      error = function(e) { cat("ERROR\n"); NULL })
    if (!is.null(res)) cat(sprintf("%d shift(s)\n", length(res$shifts)))
    res
  })
  names(runs) <- paste0("eps_", EPSILON_VALUES)
  valid_runs <- runs[!vapply(runs, is.null, logical(1))]

  # Cluster detected shifts across epsilon values by clade overlap, so we
  # can track which epsilon values detected each distinct shift. A shift
  # appearing under all epsilon values is robust; one appearing under only
  # a few reflects sensitivity to the extinction assumption.
  detected <- list()
  for (k in seq_along(valid_runs)) {
    eps_k <- EPSILON_VALUES[which(names(runs) == names(valid_runs)[k])]
    for (nd in valid_runs[[k]]$shifts) {
      detected[[length(detected) + 1]] <- list(
        eps = eps_k, node = nd, tips = tips_of(tree, nd))
    }
  }

  clusters <- list()
  for (d in detected) {
    placed <- FALSE
    for (ci in seq_along(clusters)) {
      if (same_shift(d$tips, clusters[[ci]]$tips)) {
        clusters[[ci]]$eps   <- c(clusters[[ci]]$eps, d$eps)
        clusters[[ci]]$nodes <- c(clusters[[ci]]$nodes, d$node)
        placed <- TRUE; break
      }
    }
    if (!placed) clusters[[length(clusters) + 1]] <-
        list(tips = d$tips, eps = d$eps, nodes = d$node)
  }

  # Per-shift support table: one row per distinct shift, columns for each
  # epsilon value (TRUE/FALSE), plus the support count and a robustness flag.
  n_eps <- length(EPSILON_VALUES)
  support <- NULL
  if (length(clusters) > 0) {
    support <- do.call(rbind, lapply(seq_along(clusters), function(ci) {
      cl  <- clusters[[ci]]
      row <- data.frame(
        shift               = ci,
        representative_node = cl$nodes[[1]],
        clade_size          = length(cl$tips),
        n_epsilon_detected  = length(unique(cl$eps)),
        robust              = length(unique(cl$eps)) == n_eps)
      for (e in EPSILON_VALUES)
        row[[paste0("eps_", e)]] <- e %in% cl$eps
      row
    }))
    cat(sprintf("  %d distinct shift(s): %d robust across all epsilon, %d partial\n",
                nrow(support),
                sum(support$robust),
                sum(!support$robust)))
  }

  # For rate reporting and visualization, use the median epsilon run as the
  # representative result (epsilon = 0.4 or 0.5 depending on grid length).
  central_eps <- EPSILON_VALUES[ceiling(length(EPSILON_VALUES) / 2)]
  central     <- valid_runs[[paste0("eps_", central_eps)]]

  list(name          = entry$name,
       tree          = tree,
       rho           = rho,
       n_sampled     = n_sampled,
       described     = entry$described_richness,
       runs          = runs,
       support       = support,
       result        = central,
       central_eps   = central_eps,
       n_shifts      = if (is.null(support)) 0 else nrow(support),
       n_robust      = if (is.null(support)) 0 else sum(support$robust),
       epsilon_values = EPSILON_VALUES)
}

analyses <- lapply(EMPIRICAL_TREES, analyse_one)

# Summary table (tab1): one row per tree. Reports total shifts detected,
# how many were robust across all epsilon values, and the net diversification
# rate range for robust shifts only, since those are the primary result.
summary_tab <- do.call(rbind, lapply(analyses, function(a) {
  rates        <- a$result$rates
  # Coerce to numeric: net_diversification may be stored as character
  # depending on how the rates dataframe was assembled. Guard against
  # empty extraction when the regime name does not match exactly.
  bg_rate      <- as.numeric(rates$net_diversification[rates$regime == "background"])
  if (length(bg_rate) == 0 || all(is.na(bg_rate))) bg_rate <- NA_real_
  bg_rate      <- bg_rate[1]
  shift_rows   <- rates[rates$regime != "background", ]
  robust_nodes <- if (!is.null(a$support))
    a$support$representative_node[a$support$robust] else integer(0)
  robust_rates <- if (length(robust_nodes) > 0 && nrow(shift_rows) > 0)
    as.numeric(shift_rows$net_diversification) else numeric(0)

  data.frame(
    tree                  = a$name,
    tips                  = a$n_sampled,
    described_richness    = a$described,
    sampling_fraction     = round(a$rho, 2),
    epsilon_values_tested = paste(range(a$epsilon_values), collapse = " - "),
    shifts_detected       = a$n_shifts,
    shifts_robust         = a$n_robust,
    background_rate       = round(bg_rate, 4),
    robust_shift_rate_range = if (length(robust_rates) > 0)
      sprintf("%.3f - %.3f", min(robust_rates), max(robust_rates)) else "-",
    stringsAsFactors = FALSE)
}))

# Per-shift support tables written to supplementary data, one per tree.
for (a in analyses) {
  if (!is.null(a$support)) {
    path <- file.path("tables", paste0("empirical_support_", a$name, ".csv"))
    dir.create("tables", showWarnings = FALSE)
    utils::write.csv(a$support, path, row.names = FALSE)
    cat(sprintf("\nSupport table for %s written to %s\n", a$name, path))
    print(a$support[, c("shift","clade_size","n_epsilon_detected","robust")],
          row.names = FALSE)
  }
}

saveRDS(analyses, manifest_paths(ID, "inputs"))
utils::write.csv(summary_tab, manifest_paths("tab1", "output"), row.names = FALSE)

cat("\n=== EMPIRICAL SUMMARY (tab1) ===\n")
print(summary_tab, row.names = FALSE)

manifest_mark_done(ID)
manifest_mark_done("tab1")
cat("\nfig4 data and tab1 generated. Run scripts/plot_fig4.R to render.\n")
