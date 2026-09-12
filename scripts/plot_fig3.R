# Render fig3: recovery of multiple simultaneous shifts. Detection rate
# (all shifts recovered) against tree size, one line per shift count. A
# second, lighter line shows the mean fraction recovered, so partial
# recovery is visible alongside the stricter all-or-nothing rate. The
# rightward shift of each successive line is the tips-per-shift scaling.

source("R/manifest.R")
source("R/analysis_helpers.R")

ID <- "fig3"
res <- readRDS(manifest_paths(ID, "inputs"))
out <- manifest_paths(ID, "output")

ks <- sort(unique(res$k))
pal <- paper_palette(length(ks) + 1)[seq_along(ks)]

to_pdf(out, width = 5.5, height = 4.2, {

  graphics::par(mar = c(4, 4, 2.5, 1), bg = "white")

  plot(NA, xlim = range(res$n), ylim = c(0, 1),
       xlab = "tree size (tips)", ylab = "rate",
       main = "Recovery of multiple shifts", col.main = "#111111",
       font.main = 1, cex.main = 1.1, col.axis = "#444444", col.lab = "#222222")

  for (j in seq_along(ks)) {
    sub <- res[res$k == ks[j], ]
    sub <- sub[order(sub$n), ]
    # all-recovered rate, solid, with intervals
    graphics::arrows(sub$n, sub$ci_lower, sub$n, sub$ci_upper,
                     angle = 90, code = 3, length = 0.02, col = pal[j])
    graphics::lines(sub$n, sub$all_recovered_rate, type = "b", pch = 19,
                    col = pal[j], lwd = 2)
    # mean fraction recovered, dashed, lighter
    graphics::lines(sub$n, sub$mean_fraction_recovered, type = "l", lty = 3,
                    col = pal[j], lwd = 1.5)
  }

  graphics::legend("bottomright",
                   legend = sprintf("%d shifts", ks), col = pal, pch = 19,
                   lwd = 2, bty = "n", cex = 0.8)
  graphics::legend("topleft",
                   legend = c("all recovered", "mean fraction"),
                   lty = c(1, 3), lwd = c(2, 1.5), col = "#333333",
                   bty = "n", cex = 0.75)
})

cat("Wrote", out, "\n")
