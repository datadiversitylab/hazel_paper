# Run the full paper pipeline, end to end.
#
# Sources each experiment in turn, then each plotting script, then verifies
# the manifest against the filesystem. Experiments are independent and can
# also be run individually; this is the one-command path that regenerates
# everything from scratch.
#
# The heavy experiments take real time. To rebuild only figures from
# existing results, skip the exp_* sources and run the plot_* ones.

source("R/manifest.R")

message("=== hazel-paper: full pipeline ===\n")

experiments <- c(
  "scripts/exp1_type_I_error.R",       # fig1  (keystone)
  "scripts/exp2_single_shift_power.R", # fig2
  "scripts/exp3_multi_shift.R",        # fig3
  "scripts/exp5_empirical.R",          # fig4 + tab1
  "scripts/exp4_sampling_extinction.R",# figS1, figS2
  "scripts/exp6_runtime.R",            # figS3
  "scripts/supp_tree_realism.R",       # figS4
  "scripts/supp_calibration_stability.R", # figS5
  "scripts/supp_stepwise_vs_exhaustive.R" # figS6
)

plots <- c(
  "scripts/plot_fig1.R", "scripts/plot_fig2.R", "scripts/plot_fig3.R",
  "scripts/plot_fig4.R", "scripts/plot_figS1.R", "scripts/plot_figS2.R",
  "scripts/plot_figS3.R", "scripts/plot_figS4.R", "scripts/plot_figS5.R",
  "scripts/plot_figS6.R", "scripts/supp_operating_range.R"
)

run_if_present <- function(paths, phase) {
  for (p in paths) {
    if (!file.exists(p)) {
      message(sprintf("[%s] skipping (not present): %s", phase, p))
      next
    }
    message(sprintf("[%s] running: %s", phase, p))
    ok <- tryCatch({ source(p); TRUE },
                   error = function(e) {
                     message("  ERROR: ", conditionMessage(e)); FALSE })
    if (!ok) message("  (continuing; see error above)")
  }
}

run_if_present(experiments, "analysis")
run_if_present(plots, "figures")

# Supplementary tables: the numbers behind each figure
run_if_present(c("scripts/make_tables.R"), "tables")

message("\n=== manifest status ===")
manifest_status()
message("\n=== output verification ===")
manifest_verify()
message("\nPipeline complete.")

# Record the environment for reproducibility
writeLines(capture.output(sessionInfo()), "results/sessionInfo.txt")
message("Session info written to results/sessionInfo.txt")
