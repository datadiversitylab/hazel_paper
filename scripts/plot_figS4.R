# Render figS4: simulated vs empirical trees on structural statistics,
# showing the simulated set spans the empirical range.

source("R/manifest.R"); source("R/analysis_helpers.R")
ID <- "figS4"
res <- readRDS(manifest_paths(ID, "inputs"))
out <- manifest_paths(ID, "output")

stats <- c("ext_int_ratio", "imbalance", "height")
labels <- c("external/internal branch ratio", "imbalance (Colless)", "tree height")

to_pdf(out, width = 7.5, height = 3, {
  graphics::par(mfrow = c(1, 3), mar = c(4, 4, 2.5, 1), bg = "white")
  for (s in seq_along(stats)) {
    st <- stats[s]
    sim <- res[[st]][res$source == "simulated"]
    emp <- res[[st]][res$source == "empirical"]
    rng <- range(c(sim, emp), na.rm = TRUE)
    graphics::boxplot(sim, ylim = rng, col = "#d8cfe8", border = col_calibrated(),
                      main = labels[s], ylab = "", names = "sim",
                      col.main = "#111111", font.main = 1, cex.main = 0.95)
    if (length(emp)) graphics::points(rep(1, length(emp)), emp, pch = 19,
                                      col = col_uncalibrated(), cex = 1.2)
  }
})
cat("Wrote", out, "\n")
