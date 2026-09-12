# rze-paper

Reproducible analyses for the manuscript. Every figure, table, and data
artifact is produced by a seeded, version-pinned script and tracked in a
single manifest, so the whole paper regenerates from one command.

## Layout

- `manifest/figure_manifest.csv` — the source of truth. One row per
  artifact: its tier (main text, supplementary figure, supplementary
  data), the experiment it belongs to, the claim it supports, the script
  and seed that produce it, its inputs, and its output path.
- `R/manifest.R` — helpers to read the manifest, pull an artifact's seed,
  and mark it done. Scripts use these so seeding and the figure-to-script
  mapping are maintained as analyses run, never reconstructed afterward.
- `R/analysis_helpers.R` — shared pieces: Wilson intervals, a seeded
  parallel runner, the plotting palette. Kept small so each script reads
  as its own logic.
- `scripts/` — one analysis script per experiment (`exp*`, `supp_*`), one
  plotting script per figure (`plot_*`).
- `results/`, `figures/`, `tables/` — outputs, all regenerable.
- `run_all.R` — runs the full pipeline end to end.

## Requirements

The `rze` package must be installed, or its source reachable. Scripts load
it through `scripts/_load_rze.R`, which prefers the installed package and
falls back to the source tree (set `RZE_SRC` to the package root). Every
experiment uses the calibration table shipped with rze, so the paper
measures the method exactly as released.

## Running

From the repo root:

```r
source("run_all.R")             # everything
source("scripts/exp1_type_I_error.R")   # or one experiment at a time
```

Rebuild only figures from existing results by running the `plot_*` scripts
without re-running the `exp_*` ones. Check progress at any time:

```r
source("R/manifest.R"); manifest_status()
```

## Figures and tables

Main text:

- `fig1` — Type I error, calibrated vs uncalibrated (the keystone).
- `fig2` — single-shift power, and age-neutrality.
- `fig3` — recovery of multiple simultaneous shifts.
- `fig4` — empirical application.
- `tab1` — empirical results summary.

Supplement:

- `figS1`, `figS2` — sampling and extinction; robustness to a misspecified
  extinction assumption.
- `figS3` — runtime scaling.
- `figS4` — simulated-tree realism against the empirical trees.
- `figS5` — calibration threshold stability.
- `figS6` — greedy vs exhaustive search agreement.
- `tabS1` — operating-range guide.

Supplementary data: the shipped calibration table, raw per-replicate
results, and empirical tree provenance.

## Empirical trees

`scripts/exp5_empirical.R` runs on simulated stand-ins until real trees are
supplied. To use your own, edit the `EMPIRICAL_TREES` block at the top of
that script: give each a name, a tree (a phylo object or a file path), and
the group's described richness for the sampling fraction.

## Regenerating the shipped calibration table

`scripts/generate_shipped_calibration.R` regenerates the calibration table
that ships with the rze package. It is only needed if the method changes or
you want a different grid. It writes `data/calibration_default.rda` into the
package source (set `RZE_SRC` to the package root), so rebuild or reinstall
the package afterward. The run is resumable: partial results are saved after
every cell, so a multi-day job survives interruption. This produces package
data rather than a paper figure, so it is not tracked as a manifest artifact;
the human-readable CSV copy for supplementary data (`dataS1`) is written
separately by `scripts/data_calibration_table.R`.

## Reproducibility

Every stochastic script seeds from the manifest, so reruns reproduce.
Record `sessionInfo()` alongside results, and regenerate the shipped
calibration table only through its documented script if the method changes.
