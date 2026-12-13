## Layout

`manifest/figure_manifest.csv` Details for each artifact, including tier, experiment it belongs to, the claim it supports, the script and seed that produce it, its inputs, and its output path.

`R/manifest.R` Reads the manifest, passes the seed, and marks artifacts done when completed.

`R/analysis_helpers.R` Generates Wilson intervals, a seeded parallel runner, and the plotting palette.

`scripts/` Script per experiment and figures.

`results/`, `figures/` and `tables/` hold the outputs.

## Running

From the repo root:

```r
source("run_all.R")                      # everything
source("scripts/exp1_type_I_error.R")    # or one experiment
```