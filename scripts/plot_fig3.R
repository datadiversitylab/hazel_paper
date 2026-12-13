# Render fig3: recovery of multiple shifts, two panels.
#
# Left: independent shifts. All-recovered rate and mean fraction recovered
# across tree size, one line per shift count.
#
# Right: nested shifts. Outer and inner recovery across tree size. Outer
# recovery tracks near 1.0; inner recovery tracks near 0, reflecting that
# the outer regime's rate estimate absorbs the inner clade's signal and the
# marginal AIC improvement from a second partition is at or below zero.

source("R/manifest.R")
source("R/analysis_helpers.R")

ID  <- "fig3"
res <- readRDS(manifest_paths(ID, "inputs"))
out <- manifest_paths(ID, "output")

independent <- res$independent
nested      <- res$nested

ks  <- sort(unique(independent$k))
pal <- paper_palette(length(ks) + 1)[seq_along(ks)]

to_pdf(out, width = 9, height = 4, {
  
  graphics::par(mfrow = c(1, 2), mar = c(4, 4, 2, 1), bg = "white")
  
  # --- left: independent shifts ---
  plot(NA, xlim = range(independent$n), ylim = c(0, 1),
       xlab = "Tree size", ylab = "Recovery rate",
       col.axis = "#4a4a4a", col.lab = "#2a2a2a")
  
  for (j in seq_along(ks)) {
    sub <- independent[independent$k == ks[j], ]
    sub <- sub[order(sub$n), ]
    graphics::arrows(sub$n, sub$ci_lower, sub$n, sub$ci_upper,
                     angle = 90, code = 3, length = 0.02, col = pal[j])
    graphics::lines(sub$n, sub$all_recovered_rate, type = "b", pch = 19,
                    col = pal[j], lwd = 2)
    graphics::lines(sub$n, sub$mean_fraction_recovered, type = "l",
                    lty = 3, col = pal[j], lwd = 1.4)
  }
  graphics::legend("bottomright", legend = sprintf("%d shifts", ks),
                   col = pal, pch = 19, lwd = 2, bty = "n", cex = 0.78)
  graphics::legend("right", legend = c("All recovered", "Mean fraction"),
                   lty = c(1, 3), lwd = c(2, 1.4), col = "#444444",
                   bty = "n", cex = 0.72)
  graphics::mtext("A. Independent", side = 3, line = 0.3, adj = 0,
                  cex = 0.85, col = "#2a2a2a")
  
  # --- right: nested shifts ---
  nested <- nested[order(nested$n), ]
  col_outer <- paper_palette(3)[1]
  col_inner <- "#7fa5db" # paper_palette(3)[3]
  
  
  plot(NA, xlim = range(nested$n), ylim = c(0, 1),
       xlab = "Tree size", ylab = "Recovery rate",
       col.axis = "#4a4a4a", col.lab = "#2a2a2a")
  
  graphics::arrows(nested$n, nested$outer_ci_lower,
                   nested$n, nested$outer_ci_upper,
                   angle = 90, code = 3, length = 0.02, col = col_outer)
  graphics::arrows(nested$n, nested$inner_ci_lower,
                   nested$n, nested$inner_ci_upper,
                   angle = 90, code = 3, length = 0.02, col = col_inner)
  graphics::lines(nested$n, nested$outer_recovery, type = "b", pch = 17,
                  col = col_outer, lwd = 2)
  graphics::lines(nested$n, nested$inner_recovery, type = "b", pch = 19,
                  col = col_inner, lwd = 2)
  
  graphics::legend("right",
                   legend = c("Outer shift", "Inner shift"),
                   col = c(col_outer, col_inner),
                   pch = c(17, 19), lwd = 2, bty = "n", cex = 0.78)
  graphics::mtext("B. Nested", side = 3, line = 0.3, adj = 0,
                  cex = 0.85, col = "#2a2a2a")
})

cat("Wrote", out, "\n")
