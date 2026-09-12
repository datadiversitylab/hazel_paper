# Supporting analysis: do the simulated validation trees resemble real
# ones? Compares simulated trees to the empirical trees on standard
# structural statistics (imbalance, external/internal branch-length ratio,
# tree height), to preempt the objection that validation trees are
# unrealistically clean. Produces figS4.

source("R/manifest.R")
source("R/analysis_helpers.R")
if (file.exists("scripts/_load_hazel.R")) source("scripts/_load_hazel.R") else
  stop("Need scripts/_load_hazel.R to load the hazel package.")
load_hazel()

library(ape); library(TreeSim); library(phytools)

ID <- "figS4"
manifest_set_status(ID, "running")
set.seed(manifest_seed(ID))

# structural statistics for one tree
tree_stats <- function(tree) {
  el <- tree$edge.length
  tips <- tree$edge[, 2] <= length(tree$tip.label)
  ext <- sum(el[tips]); int <- sum(el[!tips])
  data.frame(
    n_tips = length(tree$tip.label),
    height = max(ape::node.depth.edgelength(tree)),
    ext_int_ratio = ext / int,
    imbalance = colless_imbalance(tree)
  )
}

# Colless imbalance computed directly, using phangorn (already a
# dependency) to count tips below each node. Sum over internal nodes of the
# absolute difference in tip counts between the two child clades,
# normalized by the maximum for the tree size.
colless_imbalance <- function(tree) {
  n <- length(tree$tip.label)
  if (n < 3 || !ape::is.binary(tree)) return(NA_real_)
  internal <- (n + 1):(n + tree$Nnode)
  imbalance_sum <- sum(vapply(internal, function(nd) {
    kids <- tree$edge[tree$edge[, 1] == nd, 2]
    if (length(kids) != 2) return(0)
    left <- length(phangorn::Descendants(tree, kids[1], type = "tips")[[1]])
    right <- length(phangorn::Descendants(tree, kids[2], type = "tips")[[1]])
    abs(left - right)
  }, numeric(1)))
  imbalance_sum / ((n - 1) * (n - 2) / 2)
}

# simulated set spanning the validation range
sim_sizes <- c(50, 100, 200, 400)
sim_trees <- lapply(rep(sim_sizes, each = 20), function(n)
  simulate_null_tree(n = n, rho = 1, epsilon = 0.2))
sim_stats <- do.call(rbind, lapply(sim_trees, tree_stats))
sim_stats$source <- "simulated"

# empirical trees, if the empirical experiment has run
emp_stats <- NULL
emp_path <- manifest_paths("fig4", "inputs")
if (length(emp_path) && file.exists(emp_path)) {
  analyses <- readRDS(emp_path)
  emp_stats <- do.call(rbind, lapply(analyses, function(a) {
    s <- tree_stats(a$tree); s$source <- "empirical"; s
  }))
}

results <- rbind(sim_stats, emp_stats)
saveRDS(results, manifest_paths(ID, "inputs"))
manifest_mark_done(ID)
cat("figS4 data generated.\n")
