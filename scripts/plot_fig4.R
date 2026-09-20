# Render fig4: the empirical trees, each drawn once per extinction (epsilon)
# assumption, so the reader sees how detected shifts respond to that
# assumption. Rows are trees, columns are epsilon values. Reading across a
# row shows a shift's sensitivity to extinction; reading down a column
# compares trees at a fixed assumption. Each cell is a branch-colored
# phylogeny drawn with the hazel package's own plot method, so the figure
# matches what a user sees.

source("R/manifest.R")
source("R/analysis_helpers.R")
if (file.exists("scripts/_load_hazel.R")) source("scripts/_load_hazel.R") else
  stop("Need scripts/_load_hazel.R to load the hazel package.")
load_hazel()

ID <- "fig4"
analyses <- readRDS(manifest_paths(ID, "inputs"))
out <- manifest_paths(ID, "output")

n_trees <- length(analyses)
eps_values <- analyses[[1]]$epsilon_values
n_eps <- length(eps_values)

to_pdf(out, width = 3.2 * n_eps, height = 3.6 * n_trees, {
  
  # one row per tree, one column per epsilon; no per-panel legend so the
  # grid stays clean, a single shared note explains the marks
  graphics::par(mfrow = c(n_trees, n_eps), mar = c(1, 0.5, 2.5, 0.5),
                oma = c(2, 3, 2, 0), bg = "white")
  
  for (a in analyses) {
    for (k in seq_len(n_eps)) {
      res <- a$runs[[k]]
      plot(res, legend = FALSE)
      # column headers (epsilon) on the top row of trees only
      graphics::title(main = sprintf("epsilon = %.2f", eps_values[k]),
                      col.main = "#111111", font.main = 1, cex.main = 1)
      # how many shifts this epsilon found, as a small subtitle
      graphics::mtext(sprintf("%d shift(s)", length(res$shifts)),
                      side = 1, line = 0, cex = 0.7, col = "#666666")
    }
  }
  
  # row labels (tree names) down the left margin, one per tree row
  for (t in seq_len(n_trees)) {
    # place each label at the vertical center of its row
    y <- 1 - (t - 0.5) / n_trees
    graphics::mtext(analyses[[t]]$name, side = 2, outer = TRUE,
                    at = y, line = 1, cex = 0.9, col = "#222222", las = 0)
  }
  
  #graphics::mtext("branch color = net diversification rate; marked nodes = detected shifts",
  #                side = 1, outer = TRUE, line = 0.5, cex = 0.75, col = "#888888")
})

cat("Wrote", out, "\n")