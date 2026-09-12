# Render fig4: the empirical trees, each drawn as a branch-colored
# phylogeny with detected shifts marked, using the hazel package's own plot
# method so the figure matches what a user sees. One panel per tree.

source("R/manifest.R")
source("R/analysis_helpers.R")
if (file.exists("scripts/_load_hazel.R")) source("scripts/_load_hazel.R") else
  stop("Need scripts/_load_hazel.R to load the hazel package.")
load_hazel()

ID <- "fig4"
analyses <- readRDS(manifest_paths(ID, "inputs"))
out <- manifest_paths(ID, "output")

n_trees <- length(analyses)

to_pdf(out, width = 4 * n_trees, height = 5, {
  graphics::par(mfrow = c(1, n_trees))
  for (a in analyses) {
    # the package plot method colors branches by regime rate and marks shifts
    plot(a$result, legend = TRUE)
    graphics::title(sub = sprintf("%s: %d tips, rho = %.2f, %d shift(s)",
                                  a$name, a$n_sampled, a$rho, a$n_robust),
                    cex.sub = 0.8, col.sub = "#444444")
  }
})

cat("Wrote", out, "\n")
