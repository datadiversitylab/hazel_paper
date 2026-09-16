# Render fig4: empirical results.
#
# One row per tree. Left panel: the phylogeny colored by regime at the
# median epsilon (the representative run), with detected shifts marked.
# Right panel: epsilon-robustness profile, showing which epsilon values
# detected each distinct shift. Robust shifts (detected across all epsilon
# values) read as a full row of filled circles; epsilon-sensitive shifts
# show a partial row. Together the two panels show both the biological
# result and its sensitivity to the extinction assumption.
#
# No titles on panels. Tree name as left-margin label.

source("R/manifest.R")
source("R/analysis_helpers.R")
if (file.exists("scripts/_load_hazel.R")) source("scripts/_load_hazel.R") else
  stop("Need scripts/_load_hazel.R to load the hazel package.")
load_hazel()

ID       <- "fig4"
analyses <- readRDS(manifest_paths(ID, "inputs"))
out      <- manifest_paths(ID, "output")

n_trees    <- length(analyses)
eps_values <- analyses[[1]]$epsilon_values
n_eps      <- length(eps_values)

# Layout: for each tree, two panels side by side (tree | robustness profile).
# Rows = trees.
to_pdf(out, width = 9, height = 4 * n_trees, {

  graphics::layout(
    matrix(seq_len(n_trees * 2), nrow = n_trees, ncol = 2, byrow = TRUE),
    widths = c(2.2, 1))

  graphics::par(oma = c(2, 3, 1, 1), bg = "white")

  for (i in seq_len(n_trees)) {
    a   <- analyses[[i]]
    res <- a$result   # representative run at median epsilon

    # --- left: branch-colored tree at median epsilon ---
    graphics::par(mar = c(1, 0.5, 1, 0.5))
    plot(res, legend = TRUE)
    graphics::mtext(sprintf("epsilon = %.1f", a$central_eps),
                    side = 1, line = 0, cex = 0.7, col = hazel_ink())

    # tree name in left outer margin, centered on this row
    y_at <- 1 - (i - 0.5) / n_trees
    graphics::mtext(a$name, side = 2, outer = TRUE, at = y_at,
                    line = 1, cex = 0.9, col = hazel_ink(), las = 0)

    # --- right: epsilon robustness dot matrix ---
    graphics::par(mar = c(1, 0.5, 1, 1))

    sup <- a$support
    if (is.null(sup) || nrow(sup) == 0) {
      # no shifts detected under any epsilon: blank panel with a note
      graphics::plot.new()
      graphics::text(0.5, 0.5, "no shifts detected",
                     cex = 0.8, col = hazel_ink(), adj = c(0.5, 0.5))
    } else {
      n_shifts <- nrow(sup)
      graphics::plot(NA, xlim = c(0.5, n_eps + 0.5),
                     ylim = c(0.5, n_shifts + 0.5),
                     xaxt = "n", yaxt = "n", xlab = "", ylab = "",
                     bty = "n")

      # x axis: epsilon values
      graphics::axis(1, at = seq_len(n_eps), labels = eps_values,
                     cex.axis = 0.6, col.axis = hazel_ink(), tick = FALSE)

      # y axis: shift labels (clade size)
      graphics::axis(2, at = seq_len(n_shifts), las = 1,
                     labels = sprintf("shift %d\n(%d tips)", sup$shift,
                                      sup$clade_size),
                     cex.axis = 0.65, col.axis = hazel_ink(), tick = FALSE)

      pal <- hazel_regime_colors()

      for (j in seq_len(n_shifts)) {
        col_j <- pal[((j - 1) %% length(pal)) + 1]
        robust_j <- sup$robust[j]
        for (k in seq_len(n_eps)) {
          eps_col <- paste0("eps_", eps_values[k])
          detected <- isTRUE(sup[[eps_col]][j])
          graphics::points(k, n_shifts - j + 1,
                           pch = if (detected) 19 else 1,
                           col = if (detected) col_j else "#cccccc",
                           cex = 1.4)
        }
      }

      # horizontal line separating robust from partial shifts
      n_robust <- sum(sup$robust)
      if (n_robust > 0 && n_robust < n_shifts)
        graphics::abline(h = n_shifts - n_robust + 0.5,
                         lty = 2, col = "#aaaaaa", lwd = 0.8)
    }
  }

  graphics::mtext(
    "filled circle = shift detected; open circle = not detected; dashed line = robust / partial boundary",
    side = 1, outer = TRUE, line = 0.5, cex = 0.65, col = "#888888")
})

cat("Wrote", out, "\n")
