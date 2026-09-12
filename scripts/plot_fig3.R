# Render fig3: recovery of multiple shifts, in two panels. Left, independent
# shifts: all-recovered rate against tree size, one line per shift count,
# with mean fraction recovered as a lighter dashed line. Right, nested
# shifts: outer, inner, and both-recovered rates against tree size, showing
# how the harder nested case compares. No titles; panels are labeled by a
# short tag in the corner.

source("R/manifest.R")
source("R/analysis_helpers.R")

ID <- "fig3"
res <- readRDS(manifest_paths(ID, "inputs"))
out <- manifest_paths(ID, "output")

independent <- res$independent
nested <- res$nested
contrast <- res$nested_contrast

ks <- sort(unique(independent$k))
pal <- paper_palette(length(ks) + 1)[seq_along(ks)]

to_pdf(out, width = 12, height = 4, {

  graphics::par(mfrow = c(1, 3), mar = c(4, 4, 2, 1), bg = "white")

  # --- left: independent shifts ---
  plot(NA, xlim = range(independent$n), ylim = c(0, 1),
       xlab = "tree size (tips)", ylab = "recovery rate",
       col.axis = "#4a4a4a", col.lab = "#2a2a2a")
  for (j in seq_along(ks)) {
    sub <- independent[independent$k == ks[j], ]
    sub <- sub[order(sub$n), ]
    graphics::arrows(sub$n, sub$ci_lower, sub$n, sub$ci_upper,
                     angle = 90, code = 3, length = 0.02, col = pal[j])
    graphics::lines(sub$n, sub$all_recovered_rate, type = "b", pch = 19,
                    col = pal[j], lwd = 2)
    graphics::lines(sub$n, sub$mean_fraction_recovered, type = "l", lty = 3,
                    col = pal[j], lwd = 1.4)
  }
  graphics::legend("bottomright", legend = sprintf("%d shifts", ks),
                   col = pal, pch = 19, lwd = 2, bty = "n", cex = 0.78)
  graphics::legend("topleft", legend = c("all recovered", "mean fraction"),
                   lty = c(1, 3), lwd = c(2, 1.4), col = "#444444",
                   bty = "n", cex = 0.72)
  graphics::mtext("independent", side = 3, line = 0.3, adj = 0,
                  cex = 0.85, col = "#2a2a2a")

  # --- middle: nested shifts across tree size ---
  nested <- nested[order(nested$n), ]
  cols3 <- paper_palette(4)[c(1, 3, 4)]
  plot(NA, xlim = range(nested$n), ylim = c(0, 1),
       xlab = "tree size (tips)", ylab = "recovery rate",
       col.axis = "#4a4a4a", col.lab = "#2a2a2a")
  graphics::lines(nested$n, nested$outer_recovery, type = "b", pch = 17,
                  col = cols3[1], lwd = 2)
  graphics::lines(nested$n, nested$inner_recovery, type = "b", pch = 15,
                  col = cols3[2], lwd = 2)
  graphics::arrows(nested$n, nested$ci_lower, nested$n, nested$ci_upper,
                   angle = 90, code = 3, length = 0.02, col = cols3[3])
  graphics::lines(nested$n, nested$both_recovery, type = "b", pch = 19,
                  col = cols3[3], lwd = 2)
  graphics::legend("right", legend = c("outer shift", "inner shift", "both"),
                   col = cols3, pch = c(17, 15, 19), lwd = 2, bty = "n", cex = 0.78)
  graphics::mtext("nested (by size)", side = 3, line = 0.3, adj = 0,
                  cex = 0.85, col = "#2a2a2a")

  # --- right: nested inner-shift recovery vs inner/outer contrast ---
  contrast <- contrast[order(contrast$contrast), ]
  plot(contrast$contrast, contrast$inner_recovery, type = "b", pch = 19,
       col = cols3[2], lwd = 2, ylim = c(0, 1),
       xlab = "inner / outer rate contrast", ylab = "inner-shift recovery",
       col.axis = "#4a4a4a", col.lab = "#2a2a2a")
  graphics::arrows(contrast$contrast, contrast$ci_lower,
                   contrast$contrast, contrast$ci_upper,
                   angle = 90, code = 3, length = 0.02, col = cols3[2])
  graphics::mtext(sprintf("nested (by contrast, n=%d)", contrast$n[1]),
                  side = 3, line = 0.3, adj = 0, cex = 0.85, col = "#2a2a2a")
})

cat("Wrote", out, "\n")
