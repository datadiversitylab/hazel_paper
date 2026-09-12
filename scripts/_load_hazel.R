# Load the hazel package for the paper's analysis scripts.
#
# Prefers the installed package (so analyses use hazel exactly as released).
# Falls back to sourcing the package source tree if hazel is not installed;
# set HAZEL_SRC to the package source root in that case (default ../hazel).
#
# Also exposes shipped_calibration(), the calibration table bundled with
# hazel, which every experiment uses so the paper measures the method as
# delivered.

load_hazel <- function() {
  if (requireNamespace("hazel", quietly = TRUE)) {
    library(hazel)
    message("Loaded installed hazel package.")
    return(invisible("installed"))
  }
  src <- Sys.getenv("HAZEL_SRC", unset = "../hazel")
  r_dir <- file.path(src, "R")
  if (!dir.exists(r_dir)) {
    stop("hazel is not installed and its source was not found at ", src,
         ". Install the package or set HAZEL_SRC to its source root.")
  }
  for (f in list.files(r_dir, pattern = "\\.R$", full.names = TRUE)) source(f)
  message("Sourced hazel from ", r_dir, " (package not installed).")
  invisible("sourced")
}

# The calibration table shipped with hazel. Benchmarks and paper analyses use
# this rather than building their own, so results reflect the released method.
shipped_calibration <- function() {
  calib <- resolve_calibration(NULL, verbose = FALSE)
  if (is.null(calib)) {
    stop("No shipped calibration table found. Install hazel with its data, ",
         "or ensure the package source has data/calibration_default.rda.")
  }
  calib
}
