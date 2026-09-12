# Figure and table manifest helpers.
#
# The manifest (manifest/figure_manifest.csv) is the single source of truth
# mapping every figure, table, and data artifact in the paper to the script
# and seed that produce it. Every analysis script should:
#   1. read its own entry with manifest_entry(), to get its seed and paths
#   2. mark its outputs done with manifest_mark_done() when finished
#
# This keeps the figure-to-script mapping maintained as analyses run, rather
# than reconstructed before submission, which is what makes the repository
# genuinely reproducible.

MANIFEST_PATH <- file.path("manifest", "figure_manifest.csv")

read_manifest <- function(path = MANIFEST_PATH) {
  utils::read.csv(path, stringsAsFactors = FALSE)
}

# Return the row(s) for a given id, e.g. manifest_entry("fig1")
manifest_entry <- function(id, path = MANIFEST_PATH) {
  m <- read_manifest(path)
  row <- m[m$id == id, ]
  if (nrow(row) == 0) stop("No manifest entry for id: ", id)
  row
}

# Convenience: get the seed a given figure/table must use, so seeding is
# never ad hoc. Scripts call set.seed(manifest_seed("fig1")).
manifest_seed <- function(id, path = MANIFEST_PATH) {
  s <- manifest_entry(id, path)$seed
  if (is.na(s) || s == "NA") {
    stop("Manifest entry ", id, " has no seed (NA). If this artifact is ",
         "stochastic, assign it a seed in the manifest.")
  }
  as.integer(s)
}

# Split the semicolon-separated inputs/output fields into a vector
manifest_paths <- function(id, field = c("inputs", "output"), path = MANIFEST_PATH) {
  field <- match.arg(field)
  val <- manifest_entry(id, path)[[field]]
  if (is.na(val) || val == "NA" || val == "") return(character(0))
  trimws(strsplit(val, ";")[[1]])
}

# Mark an artifact's status (planned -> running -> done, or failed)
manifest_set_status <- function(id, status, path = MANIFEST_PATH) {
  stopifnot(status %in% c("planned", "running", "done", "failed"))
  m <- read_manifest(path)
  if (!id %in% m$id) stop("No manifest entry for id: ", id)
  m$status[m$id == id] <- status
  utils::write.csv(m, path, row.names = FALSE)
  invisible(status)
}

manifest_mark_done <- function(id, path = MANIFEST_PATH) {
  manifest_set_status(id, "done", path)
}

# Report which artifacts are still outstanding, for a progress overview
manifest_status <- function(path = MANIFEST_PATH) {
  m <- read_manifest(path)
  tab <- table(factor(m$status,
                       levels = c("planned", "running", "done", "failed")))
  cat("Manifest status:\n")
  print(tab)
  cat("\nMain-text artifacts:\n")
  print(m[m$tier == "main", c("id", "label", "status")], row.names = FALSE)
  invisible(m)
}

# Verify every 'done' artifact's output file actually exists, a guard
# against a manifest that claims completion the filesystem does not support
manifest_verify <- function(path = MANIFEST_PATH) {
  m <- read_manifest(path)
  done <- m[m$status == "done", ]
  missing <- done[!file.exists(done$output), ]
  if (nrow(missing) > 0) {
    cat("Artifacts marked done but missing their output file:\n")
    print(missing[, c("id", "output")], row.names = FALSE)
  } else {
    cat("All 'done' artifacts have their output files.\n")
  }
  invisible(missing)
}
