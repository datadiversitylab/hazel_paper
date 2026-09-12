# Generate the supplementary tables that back each experiment's figure.
# Each reads the experiment's saved results and writes a tidy CSV of the
# underlying numbers (rates and confidence intervals per cell), so every
# figure has a table a reader can check or re-analyze. Registered in the
# manifest as tabS2 through tabS7.

source("R/manifest.R")

fmt <- function(x, d = 3) formatC(x, format = "f", digits = d)

# tabS2 — Type I error (exp1): calibrated vs uncalibrated per cell
make_tabS2 <- function() {
  r <- readRDS("results/exp1_null_detections.rds")
  r$false_positive_rate <- fmt(r$false_positive_rate)
  r$ci_lower <- fmt(r$ci_lower); r$ci_upper <- fmt(r$ci_upper)
  utils::write.csv(r[, c("n","rho","epsilon","mode","false_positive_rate",
                         "ci_lower","ci_upper","n_valid")],
                   manifest_paths("tabS2","output"), row.names = FALSE)
  manifest_mark_done("tabS2")
}

# tabS3 — single-shift power (exp2), power part and age part
make_tabS3 <- function() {
  r <- readRDS("results/exp2_single_shift.rds")
  power <- r$power
  power$detection_rate <- fmt(power$detection_rate)
  power$ci_lower <- fmt(power$ci_lower); power$ci_upper <- fmt(power$ci_upper)
  utils::write.csv(power, manifest_paths("tabS3","output"), row.names = FALSE)
  manifest_mark_done("tabS3")
}

# tabS4 — multiple shifts (exp3), both scenarios
make_tabS4 <- function() {
  r <- readRDS("results/exp3_multi_shift.rds")
  ind <- r$independent
  ind$mean_fraction_recovered <- fmt(ind$mean_fraction_recovered)
  ind$all_recovered_rate <- fmt(ind$all_recovered_rate)
  ind$ci_lower <- fmt(ind$ci_lower); ind$ci_upper <- fmt(ind$ci_upper)
  ind$mean_false_positives <- fmt(ind$mean_false_positives)
  utils::write.csv(ind, manifest_paths("tabS4","output"), row.names = FALSE)

  nes <- r$nested
  nes$outer_recovery <- fmt(nes$outer_recovery)
  nes$inner_recovery <- fmt(nes$inner_recovery)
  nes$both_recovery <- fmt(nes$both_recovery)
  nes$ci_lower <- fmt(nes$ci_lower); nes$ci_upper <- fmt(nes$ci_upper)
  utils::write.csv(nes, manifest_paths("tabS5","output"), row.names = FALSE)

  con <- r$nested_contrast
  con$outer_recovery <- fmt(con$outer_recovery)
  con$inner_recovery <- fmt(con$inner_recovery)
  con$ci_lower <- fmt(con$ci_lower); con$ci_upper <- fmt(con$ci_upper)
  utils::write.csv(con, manifest_paths("tabS9","output"), row.names = FALSE)
  manifest_mark_done("tabS4"); manifest_mark_done("tabS5"); manifest_mark_done("tabS9")
}

# tabS6 — sampling x extinction (exp4), surface and misspecification
make_tabS6 <- function() {
  r <- readRDS("results/exp4_sampling_extinction.rds")
  surf <- r$surface
  surf$detection_rate <- fmt(surf$detection_rate)
  surf$ci_lower <- fmt(surf$ci_lower); surf$ci_upper <- fmt(surf$ci_upper)
  utils::write.csv(surf, manifest_paths("tabS6","output"), row.names = FALSE)

  mis <- r$misspec
  mis$detection_rate <- fmt(mis$detection_rate)
  mis$ci_lower <- fmt(mis$ci_lower); mis$ci_upper <- fmt(mis$ci_upper)
  utils::write.csv(mis, manifest_paths("tabS7","output"), row.names = FALSE)
  manifest_mark_done("tabS6"); manifest_mark_done("tabS7")
}

# tabS8 — runtime (exp6)
make_tabS8 <- function() {
  r <- readRDS("results/exp6_runtime.rds")
  tm <- r$timing
  tm$median_seconds <- fmt(tm$median_seconds, 2)
  tm$min_seconds <- fmt(tm$min_seconds, 2)
  tm$max_seconds <- fmt(tm$max_seconds, 2)
  utils::write.csv(tm, manifest_paths("tabS8","output"), row.names = FALSE)
  manifest_mark_done("tabS8")
}

run_one <- function(id, fn, needs) {
  if (all(file.exists(needs))) {
    tryCatch({ fn(); cat("wrote", id, "\n") },
             error = function(e) cat("skip", id, ":", conditionMessage(e), "\n"))
  } else {
    cat("skip", id, ": inputs not yet present\n")
  }
}

run_one("tabS2", make_tabS2, "results/exp1_null_detections.rds")
run_one("tabS3", make_tabS3, "results/exp2_single_shift.rds")
run_one("tabS4/5", make_tabS4, "results/exp3_multi_shift.rds")
run_one("tabS6/7", make_tabS6, "results/exp4_sampling_extinction.rds")
run_one("tabS8", make_tabS8, "results/exp6_runtime.rds")

cat("\nSupplementary tables generated where inputs exist.\n")
