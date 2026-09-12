# Shared helpers for the paper's analysis scripts.
#
# Kept small and factored out so each experiment script reads as its own
# logic, not boilerplate. Everything stochastic is seeded from the manifest,
# every rate carries a Wilson interval, and every plot draws from one style.

# Wilson score interval for a proportion. Well-behaved at 0 and 1, unlike the
# normal approximation, which matters since detection rates hit both ends.
wilson_interval <- function(k, n, conf = 0.95) {
  if (n == 0) return(c(lower = NA_real_, upper = NA_real_))
  z <- stats::qnorm(1 - (1 - conf) / 2)
  p <- k / n
  denom <- 1 + z^2 / n
  center <- (p + z^2 / (2 * n)) / denom
  half <- (z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))) / denom
  c(lower = max(0, center - half), upper = min(1, center + half))
}

# Run one function across seeds in parallel, returning a plain vector. Cores
# default to all but one. Every call is seeded, so results are reproducible
# regardless of how work is distributed across cores.
run_seeded <- function(seeds, fun, n_cores = max(1, parallel::detectCores() - 1)) {
  unlist(parallel::mclapply(seeds, fun, mc.cores = n_cores))
}

# A tip-set overlap test for scoring single-shift recovery: does any detected
# clade cover the true clade above the threshold?
recovered_single <- function(tree, detected_nodes, true_tips, overlap = 0.7) {
  if (length(detected_nodes) == 0) return(FALSE)
  detected_tips <- lapply(detected_nodes, function(nd)
    tree$tip.label[phangorn::Descendants(tree, nd, type = "tips")[[1]]])
  any(vapply(detected_tips, function(dt)
    length(intersect(dt, true_tips)) / length(true_tips) >= overlap, logical(1)))
}

# ---- shared plotting style (matches the rze package palette) ----

paper_palette <- function(n = 256) {
  anchors <- c("#1a1040", "#5b1d8c", "#a11a9c", "#e03b8b",
               "#f96e3d", "#ffb020", "#ffe94d")
  grDevices::colorRampPalette(anchors)(n)
}

paper_map_color <- function(values, palette = paper_palette(256),
                            zlim = range(values, na.rm = TRUE)) {
  if (diff(zlim) == 0) zlim <- zlim + c(-1, 1) * 0.5
  idx <- round((values - zlim[1]) / diff(zlim) * (length(palette) - 1)) + 1
  idx[idx < 1] <- 1; idx[idx > length(palette)] <- length(palette)
  cols <- palette[idx]; cols[is.na(values)] <- "#cccccc"; cols
}

# Colors for the two lines in the keystone figure, and a neutral reference
col_calibrated   <- function() "#1a1040"
col_uncalibrated <- function() "#e03b8b"
col_reference    <- function() "#888888"

# Open a PDF device sized for a journal column, run the plotting expression,
# close it. Keeps every figure script from repeating device management.
to_pdf <- function(path, width = 6.5, height = 5, expr) {
  grDevices::pdf(path, width = width, height = height)
  on.exit(grDevices::dev.off())
  force(expr)
  invisible(path)
}
