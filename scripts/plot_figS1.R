# Render figS1: detection-rate surface across sampling fraction and
# extinction fraction, with the numeric rate in each cell.

source("R/manifest.R"); source("R/analysis_helpers.R")
ID <- "figS1"
res <- readRDS(manifest_paths(ID, "inputs"))$surface
out <- manifest_paths(ID, "output")

rhos <- sort(unique(res$rho)); epss <- sort(unique(res$epsilon))
mat <- matrix(NA, length(rhos), length(epss))
for (i in seq_len(nrow(res)))
  mat[match(res$rho[i], rhos), match(res$epsilon[i], epss)] <- res$detection_rate[i]

to_pdf(out, width = 5.5, height = 4.5, {
  graphics::par(mar = c(4.5, 4.5, 2.5, 1), bg = "white")
  graphics::image(seq_along(epss), seq_along(rhos), t(mat),
                  col = paper_palette(256), zlim = c(0, 1), axes = FALSE,
                  xlab = "extinction fraction", ylab = "sampling fraction",
                  main = "Detection across sampling and extinction",
                  col.main = "#111111", font.main = 1)
  graphics::axis(1, seq_along(epss), epss, col.axis = "#444444")
  graphics::axis(2, seq_along(rhos), rhos, las = 1, col.axis = "#444444")
  for (i in seq_along(rhos)) for (j in seq_along(epss)) {
    v <- mat[i, j]
    if (!is.na(v)) graphics::text(j, i, sprintf("%.2f", v),
      col = ifelse(v > 0.5, "#111111", "#ffffff"), cex = 0.9)
  }
})
cat("Wrote", out, "\n")
