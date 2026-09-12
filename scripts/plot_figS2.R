# Render figS2: detection rate as the assumed extinction is varied away
# from the true value, showing sensitivity to the epsilon assumption.

source("R/manifest.R"); source("R/analysis_helpers.R")
ID <- "figS2"
res <- readRDS(manifest_paths("figS1", "inputs"))$misspec
out <- manifest_paths(ID, "output")
res <- res[order(res$assumed_epsilon), ]

to_pdf(out, width = 5, height = 4, {
  graphics::par(mar = c(4.5, 4.5, 2.5, 1), bg = "white")
  plot(res$assumed_epsilon, res$detection_rate, type = "b", pch = 19,
       col = col_calibrated(), lwd = 2, ylim = c(0, 1),
       xlab = "assumed extinction fraction", ylab = "detection rate",
       main = sprintf("Robustness to misspecification (true = %.2f)",
                      res$true_epsilon[1]),
       col.main = "#111111", font.main = 1, cex.main = 1,
       col.axis = "#444444", col.lab = "#222222")
  graphics::arrows(res$assumed_epsilon, res$ci_lower, res$assumed_epsilon,
                   res$ci_upper, angle = 90, code = 3, length = 0.03,
                   col = col_calibrated())
  graphics::abline(v = res$true_epsilon[1], col = col_reference(), lty = 2)
  graphics::text(res$true_epsilon[1], 0.05, "true", col = col_reference(),
                 cex = 0.7, pos = 4)
})
cat("Wrote", out, "\n")
