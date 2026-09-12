# Render fig2: single-shift detection power (left) and age-neutrality
# (right). The left panel shows detection rate rising with tree size, one
# line per shift magnitude. The right panel shows detection rate across
# clade age at fixed magnitude, flat lines mean detection is age-neutral.

source("R/manifest.R")
source("R/analysis_helpers.R")

ID <- "fig2"
res <- readRDS(manifest_paths(ID, "inputs"))
out <- manifest_paths(ID, "output")

power <- res$power
age <- res$age

to_pdf(out, width = 7, height = 3.2, {

  graphics::par(mfrow = c(1, 2), mar = c(4, 4, 2.5, 1), bg = "white")

  # --- left: power across size x magnitude ---
  ratios <- sort(unique(power$lambda_ratio))
  pal <- paper_palette(length(ratios) + 1)[seq_along(ratios)]

  plot(NA, xlim = range(power$n), ylim = c(0, 1),
       xlab = "tree size (tips)", ylab = "detection rate",
       main = "Single-shift power", col.main = "#111111", font.main = 1,
       cex.main = 1, col.axis = "#444444", col.lab = "#222222")

  for (r in seq_along(ratios)) {
    sub <- power[power$lambda_ratio == ratios[r], ]
    sub <- sub[order(sub$n), ]
    graphics::arrows(sub$n, sub$ci_lower, sub$n, sub$ci_upper,
                     angle = 90, code = 3, length = 0.02, col = pal[r])
    graphics::lines(sub$n, sub$detection_rate, type = "b", pch = 19,
                    col = pal[r], lwd = 2)
  }
  graphics::legend("bottomright",
                   legend = sprintf("%gx", ratios), col = pal, pch = 19,
                   lwd = 2, bty = "n", cex = 0.8, title = "shift magnitude")

  # --- right: age-neutrality ---
  age <- age[order(age$mean_age), ]
  plot(age$mean_age, age$detection_rate, type = "b", pch = 19,
       col = col_calibrated(), lwd = 2, ylim = c(0, 1),
       xlab = "clade age (time before present)", ylab = "detection rate",
       main = "Age-neutrality", col.main = "#111111", font.main = 1,
       cex.main = 1, col.axis = "#444444", col.lab = "#222222")
  graphics::arrows(age$mean_age, age$ci_lower, age$mean_age, age$ci_upper,
                   angle = 90, code = 3, length = 0.03, col = col_calibrated())
  graphics::text(age$mean_age, age$ci_upper, labels = age$age_bin,
                 pos = 3, cex = 0.7, col = "#444444")
})

cat("Wrote", out, "\n")
