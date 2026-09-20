# Render figS5: calibration threshold stability across the grid.
#
# One panel per epsilon value. Lines colored by rho. Each point shows the
# threshold estimate (95th percentile of null AIC improvements) with a
# bootstrap 95% CI as an error bar. Wide intervals at small n and high
# epsilon show where the calibration is least precise; tight intervals at
# large n and low epsilon show where it is reliable. The pattern connects
# directly to the elevated Type I error at high epsilon in Experiment 1.

source("R/manifest.R")
source("R/analysis_helpers.R")

ID  <- "figS5"
res <- readRDS(manifest_paths(ID, "inputs"))
out <- manifest_paths(ID, "output")

eps_vals <- sort(unique(res$epsilon))
rho_vals <- sort(unique(res$rho), decreasing = TRUE)
n_eps    <- length(eps_vals)
pal      <- paper_palette(length(rho_vals))

pal[2] <- "#7fa5db"

to_pdf(out, width = 4 * n_eps, height = 4, {
  
  graphics::par(mfrow = c(1, n_eps), mar = c(4, 4, 2, 1),
                oma = c(0, 0, 0, 6), bg = "white")
  
  ylim <- range(c(res$ci_lo, res$ci_hi), na.rm = TRUE)
  ylim <- ylim + c(-1, 1) * diff(ylim) * 0.08
  
  for (ei in seq_along(eps_vals)) {
    eps  <- eps_vals[ei]
    sub  <- res[res$epsilon == eps, ]

    plot(NA, xlim = range(res$n), ylim = ylim,
         xlab = "Tree size",
         ylab = if (ei == 1) "AIC threshold (95th pct)" else "",
         col.axis = "#4a4a4a", col.lab = "#2a2a2a")
    graphics::mtext(sprintf("epsilon = %.1f", eps), side = 3, line = 0.3,
                    adj = 0, cex = 0.85, col = "#2a2a2a")
    
    for (ri in seq_along(rho_vals)) {
      rho_i <- rho_vals[ri]
      d     <- sub[sub$rho == rho_i, ]
      d     <- d[order(d$n), ]
      col_i <- pal[ri]
      
      # error bars first so lines sit on top
      graphics::arrows(d$n, d$ci_lo, d$n, d$ci_hi,
                       angle = 90, code = 3, length = 0.03,
                       col = col_i, lwd = 1.2)
      graphics::lines(d$n, d$threshold, col = col_i, lwd = 1.8)
      graphics::points(d$n, d$threshold, pch = 19, col = col_i, cex = 0.9)
    }
  }
  
  # legend in right outer margin
  graphics::par(xpd = NA)
  legend_x <- graphics::par("usr")[2] + graphics::par("csi") * 2
  legend_y <- mean(graphics::par("usr")[3:4])
  graphics::legend(legend_x, legend_y,
                   legend = sprintf("rho = %.1f", rho_vals),
                   col = pal, lwd = 2, pch = 19, bty = "n",
                   cex = 0.78, yjust = 0.5, xjust = 0)
})

cat("Wrote", out, "\n")