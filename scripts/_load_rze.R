# Load the rze package for the paper's analysis scripts.
#
# Prefers the installed package (so analyses use rze exactly as released).
# Falls back to sourcing the package source tree if rze is not installed;
# set RZE_SRC to the package source root in that case (default ../rze).
#
# Also exposes shipped_calibration(), the calibration table bundled with
# rze, which every experiment uses so the paper measures the method as
# delivered.

load_rze <- function() {
  if (requireNamespace("rze", quietly = TRUE)) {
    library(rze)
    message("Loaded installed rze package.")
    return(invisible("installed"))
  }
  src <- Sys.getenv("RZE_SRC", unset = "../rze")
  r_dir <- file.path(src, "R")
  if (!dir.exists(r_dir)) {
    stop("rze is not installed and its source was not found at ", src,
         ". Install the package or set RZE_SRC to its source root.")
  }
  for (f in list.files(r_dir, pattern = "\\.R$", full.names = TRUE)) source(f)
  message("Sourced rze from ", r_dir, " (package not installed).")
  invisible("sourced")
}

# The calibration table shipped with rze. Benchmarks and paper analyses use
# this rather than building their own, so results reflect the released method.
shipped_calibration <- function() {
  calib <- resolve_calibration(NULL, verbose = FALSE)
  if (is.null(calib)) {
    stop("No shipped calibration table found. Install rze with its data, ",
         "or ensure the package source has data/calibration_default.rda.")
  }
  calib
}
