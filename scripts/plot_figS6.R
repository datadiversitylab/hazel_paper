# Render figS6: agreement between greedy stepwise and exhaustive search on
# small trees.

source("R/manifest.R"); source("R/analysis_helpers.R")
ID <- "figS6"
res <- readRDS(manifest_paths(ID, "inputs"))
out <- manifest_paths(ID, "output")

to_pdf(out, width = 5, height = 4, {
  graphics::par(mar = c(4, 4.5, 2.5, 1), bg = "white")
  plot(res$n, res$agreement_rate, type = "b", pch = 19, col = col_calibrated(),
       lwd = 2, ylim = c(0, 1), xlab = "tree size (tips)",
       ylab = "greedy vs exhaustive agreement",
       main = "Search agreement", col.main = "#111111", font.main = 1,
       cex.main = 1.1, col.axis = "#444444", col.lab = "#222222")
  graphics::arrows(res$n, res$ci_lower, res$n, res$ci_upper, angle = 90,
                   code = 3, length = 0.03, col = col_calibrated())
})
cat("Wrote", out, "\n")
