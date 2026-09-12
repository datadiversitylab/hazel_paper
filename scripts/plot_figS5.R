# Render figS5: calibrated threshold versus number of null replicates,
# showing it stabilizes.

source("R/manifest.R"); source("R/analysis_helpers.R")
ID <- "figS5"
res <- readRDS(manifest_paths(ID, "inputs"))
out <- manifest_paths(ID, "output")

to_pdf(out, width = 5, height = 4, {
  graphics::par(mar = c(4, 4.5, 2.5, 1), bg = "white")
  plot(res$n_replicates, res$threshold, type = "l", lwd = 2,
       col = col_calibrated(), xlab = "null replicates",
       ylab = "calibrated AIC threshold (95th pct)",
       main = "Threshold stability", col.main = "#111111", font.main = 1,
       cex.main = 1.1, col.axis = "#444444", col.lab = "#222222")
  graphics::points(res$n_replicates, res$threshold, pch = 19,
                   col = col_calibrated(), cex = 0.6)
})
cat("Wrote", out, "\n")
