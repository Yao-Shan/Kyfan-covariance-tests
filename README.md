# Ky–Fan covariance tests

R code for testing equality of two covariance matrices with a prespecified
Ky–Fan order. Includes simulations, method comparisons, and reports for your data.

## Choose a task

| Task | R script | R Markdown report |
|:--|:--|:--|
| Simulate Ky–Fan tests for Tables 1–3 | `simulation/kyfan_simulation.R` | `reports/kyfan_simulation.Rmd` |
| Compare Ky–Fan, LC, CLX, CZZW, and WZZ under equal covariance | `simulation/test_comparison.R` | `reports/test_comparison.Rmd` |
| Draw the eight Appendix C figures from saved results | `simulation/appendix_figures.R` | `reports/appendix_figures.Rmd` |
| Test two samples you supply | — | `reports/kyfan_test.Rmd` |

Scripts and reports use the same functions in `R/`. Reports add explanations and
formatted results. Open `Kyfan-covariance-tests.Rproj` in RStudio, or run commands
from the project root. Relative paths resolve from that root.

## Run simulations

The scripts use base R (checked with R 4.5.1):

```sh
Rscript simulation/kyfan_simulation.R --smoke
Rscript simulation/test_comparison.R --smoke
Rscript simulation/appendix_figures.R
```

`--smoke` checks execution with 3 repetitions, 39 draws, and one worker; it does
not estimate test size. Remove it for the full design. The figure script reads
saved results without running simulations. Absolute script paths also work.

Edit the `params` list at the top of each script:

| Parameter | Meaning | Default |
|:--|:--|:--|
| `R` | Independent repetitions per scenario | 1,000 |
| `B` | Permutations or multiplier draws per test | 1,000 |
| `alpha` | Significance level | 0.05 |
| `seed` | Master random seed | 20260925 |
| `workers` | Parallel workers, at most 7 | 1 for Ky–Fan; 7 for comparisons |
| `output_root` | Directory for run outputs | `results/tables` or `results/comparison` |

The design uses `(p,m) = (10,50), (10,150), (40,150)`, four covariance structures,
and 15 distribution pairs from N, T, E, G, and L. The Ky–Fan orders are 1 and 3.
This gives 360 Ky–Fan summary rows or 1,080 rows for the six-method comparison.
Appendix C uses the 720 comparison rows with `m=150`.

Runs save summaries, replicate results, checkpoints, configuration, and source
snapshots. Matching runs can resume. Any source edit, including comments or file
renames, changes the run ID; use a run's `source_snapshot/` to resume that version.
Workers use one BLAS thread each; the Ky–Fan table runner is serial on Windows.

## Test your data

Supply two numeric matrices/data frames, or two CSV files with matching columns.
Rows are observations. Groups must have equal sample sizes. Choose `k` before
inspecting the data; multiple orders return separate, unadjusted p-values.

For calculations in R:

```r
source("R/simulation_core.R")
source("R/kyfan_test.R")
fit <- method_kyfan(X, Y, k = 1, B = 1000)
fit$summary
```

For an HTML report:

```r
rmarkdown::render(
  "reports/kyfan_test.Rmd",
  params = list(x_csv = "/path/group_x.csv", y_csv = "/path/group_y.csv",
                k = 1, B = 1000)
)
# Alternatively, pass X = X_data and Y = Y_data instead of CSV paths.
```

The report gives the Ky–Fan norm, its scaled statistic, and the plus-one p-value.
Results and permutation statistics are saved under `results/data_test/`.
With no input, it displays a guide. Both interfaces include numerical ties using
`100 * .Machine$double.eps` times the larger of the observed statistic and the
pooled cross-product scale. This also handles differences close to zero.
`fit$summary$tie_tolerance` reports the tolerance; `relative_tolerance=0` selects
strict comparisons when calling either test function directly.

The manuscript assumes independent samples with a common population mean.
Under equal covariance and different population laws, validity is asymptotic
under its stated conditions; exchangeability gives finite-sample validity.

## Reports and saved results

HTML reports require `rmarkdown`, `knitr`, and Pandoc (included with RStudio).
PDF reports also need LaTeX. Appendix figures use R's built-in PDF device.

```r
rmarkdown::render(
  "reports/test_comparison.Rmd",
  params = list(profile = "smoke", R = 3, B = 39, workers = 1)
)
rmarkdown::render("reports/appendix_figures.Rmd")
```

| File in `data/` | Contents |
|:--|:--|
| `comparison_summary.csv` | 1,080 comparison results with counts, MCSEs, and Wilson intervals; `R=B=1000` |
| `manuscript_reference.csv` | 360 Table 1–3 rates from the October 6, 2026 rerun |
| `table_archive.csv` | Those 360 rates plus 660 historical extension results |

These are summary estimates, not observations. Fresh simulations do not need
saved CSVs. The Ky–Fan simulation accepts an optional `reference_csv` for comparison;
`mode="archived"` displays saved tables. Appendix figures use
`data/comparison_summary.csv` and are written to `results/figures/`.

## Code map

| File in `R/` | Purpose |
|:--|:--|
| `simulation_core.R` | Data generators, seeds, and Ky–Fan permutations |
| `kyfan_test.R` | Input checks and `method_kyfan()` for supplied data |
| `lc_test.R` | Li–Chen test: `method_lc(X, Y)` |
| `clx_test.R` | Cai–Liu–Xia test: `method_clx(X, Y)` |
| `czzw_test.R` | Chang–Zhou–Zhou–Wang test: `method_czzw(X, Y, B)` |
| `wzz_test.R` | Wang–Zhu–Zhang test: `method_wzz(X, Y)` |
| `test_helpers.R` | Shared checks and CLX/CZZW covariance products |
| `table_reproduction.R`, `comparison_runner.R` | Simulation designs, runners, and summaries |
| `appendix_plots.R` | Saved-result validation and figure drawing |
| `load_workflow.R`, `entrypoint.R`, `workflows.R` | Module loading and shared script/report workflows |
| `runtime.R` | Source hashes and snapshots |

When loading LC, CLX, or CZZW directly, source `R/test_helpers.R` first.
The comparison workflow loads dependencies automatically. Tests return a
statistic, p-value, status, and diagnostics.

Each method keeps its own calibration. Some simulation settings fall outside
competing methods' sufficient conditions; the reports explain these cases.
WZZ follows the authors' 2022 manuscript corresponding to their 2024 article;
the final journal formulas have not been audited. Failed evaluations are
recorded separately, not counted as non-rejections.

## Check the implementation

Run the base-R regression checks from the project root:

```sh
Rscript tests/test_kyfan.R
Rscript tests/test_runner_inputs.R
```

These check exact small-sample permutations, numerical ties, and simulation
parameter validation. They do not assess statistical power or test size.
