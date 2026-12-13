# Export the shipped calibration table as a human-readable CSV supplement
# (dataS1).

source("R/manifest.R")
if (file.exists("scripts/_load_hazel.R")) source("scripts/_load_hazel.R") else
  stop("Need scripts/_load_hazel.R")
load_hazel()

ID <- "dataS1"
calib <- shipped_calibration()
utils::write.csv(calib, manifest_paths(ID, "output"), row.names = FALSE)
manifest_mark_done(ID)
cat("Wrote calibration table to", manifest_paths(ID, "output"), "\n")
