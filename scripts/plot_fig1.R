# Render fig1, the keystone figure: realized Type I error rate for the
# calibrated and uncalibrated rules, against tree size, with the target
# rate marked. The calibrated line should track the target; the
# uncalibrated line should sit well above it. One panel per (rho, epsilon)
# combination so the reader sees the pattern holds across conditions.

source("R/manifest.R")
source("R/analysis_helpers.R")

ID <- "fig1"
results <- readRDS(manifest_paths(ID, "inputs"))
target <- attr(results, "target_alpha")
if (is.null(target)) target <- 0.05
out <- manifest_paths(ID, "output")

conditions <- unique(results[, c("rho", "epsilon")])
conditions <- conditions[order(conditions$rho, conditions$epsilon), ]
n_panels <- nrow(conditions)

to_pdf(out, width = 7, height = 2.6 * ceiling(n_panels / 2), {

  graphics::par(mfrow = c(ceiling(n_panels / 2), 2),
                mar = c(4, 4, 2.5, 1), bg = "white")

  for (j in seq_len(n_panels)) {
    rho <- conditions$rho[j]; eps <- conditions$epsilon[j]
    sub <- results[results$rho == rho & results$epsilon == eps, ]
    cal <- sub[sub$mode == "calibrated", ]
    unc <- sub[sub$mode == "uncalibrated", ]
    cal <- cal[order(cal$n), ]; unc <- unc[order(unc$n), ]

    ylim <- c(0, max(0.15, max(unc$ci_upper, na.rm = TRUE)))

    plot(NA, xlim = range(sub$n), ylim = ylim,
         xlab = "tree size (tips)", ylab = "Type I error rate",
         main = sprintf("sampling %.2f, extinction %.2f", rho, eps),
         col.main = "#111111", font.main = 1, cex.main = 1,
         col.axis = "#444444", col.lab = "#222222")

    # target reference
    graphics::abline(h = target, col = col_reference(), lty = 2, lwd = 1.5)
    graphics::text(max(sub$n), target, labels = sprintf("target %.2f", target),
                   col = col_reference(), cex = 0.7, pos = 3, offset = 0.2)

    # uncalibrated
    graphics::arrows(unc$n, unc$ci_lower, unc$n, unc$ci_upper,
                     angle = 90, code = 3, length = 0.03, col = col_uncalibrated())
    graphics::lines(unc$n, unc$false_positive_rate, type = "b", pch = 17,
                    col = col_uncalibrated(), lwd = 2)

    # calibrated
    graphics::arrows(cal$n, cal$ci_lower, cal$n, cal$ci_upper,
                     angle = 90, code = 3, length = 0.03, col = col_calibrated())
    graphics::lines(cal$n, cal$false_positive_rate, type = "b", pch = 19,
                    col = col_calibrated(), lwd = 2)

    if (j == 1) {
      graphics::legend("topright", legend = c("uncalibrated", "calibrated"),
                       col = c(col_uncalibrated(), col_calibrated()),
                       pch = c(17, 19), lwd = 2, bty = "n", cex = 0.8)
    }
  }
})

cat("Wrote", out, "\n")
