# Render figS3: detection runtime versus tree size, one line per shift
# count, single-threaded. Hardware is noted in the caption via the stored
# metadata.

source("R/manifest.R"); source("R/analysis_helpers.R")
ID <- "figS3"
obj <- readRDS(manifest_paths(ID, "inputs"))
res <- obj$timing; hw <- obj$hardware
out <- manifest_paths(ID, "output")

ks <- sort(unique(res$k))
pal <- paper_palette(length(ks) + 1)[seq_along(ks)]

to_pdf(out, width = 5.5, height = 4.2, {
  graphics::par(mar = c(4, 4.5, 2.5, 1), bg = "white")
  plot(NA, xlim = range(res$n), ylim = c(0, max(res$max_seconds)),
       xlab = "tree size (tips)", ylab = "detection time (s), single-threaded",
       main = "Runtime scaling", col.main = "#111111", font.main = 1,
       cex.main = 1.1, col.axis = "#444444", col.lab = "#222222")
  for (j in seq_along(ks)) {
    sub <- res[res$k == ks[j], ]; sub <- sub[order(sub$n), ]
    graphics::arrows(sub$n, sub$min_seconds, sub$n, sub$max_seconds,
                     angle = 90, code = 3, length = 0.02, col = pal[j])
    graphics::lines(sub$n, sub$median_seconds, type = "b", pch = 19,
                    col = pal[j], lwd = 2)
  }
  graphics::legend("topleft", legend = sprintf("%d shift(s)", ks),
                   col = pal, pch = 19, lwd = 2, bty = "n", cex = 0.8)
  graphics::mtext(sprintf("%s, %s", hw$sysname, hw$machine),
                  side = 1, line = 3, adj = 1, cex = 0.65, col = "#888888")
})
cat("Wrote", out, "\n")
