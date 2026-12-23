# Multi-application HAL backend benchmark

This bundle compares the `glmnet` and tokenized `tokglmnet` backends of
`poissonsuperlearner::Learner_hal()` on four simulated clinical applications.
It is designed to be copied to a Slurm cloud, unzipped, and launched in a
detached `tmux` session.

## Benchmark design

The production run uses sample sizes 500, 2,000, and 5,000, with 10 independent
training replicates at each sample size. Every application has one separately
simulated, fixed test set of 200 observations shared by all training
replicates, configurations, and backends.

The six HAL configurations are:

| Maximum degree | Knots by degree |
|---:|:---|
| 2 | `c(10, 5)` |
| 2 | `c(20, 10)` |
| 2 | `c(40, 20)` |
| 3 | `c(10, 5, 5)` |
| 3 | `c(20, 10, 5)` |
| 3 | `c(40, 20, 10)` |

Each is fitted with both backends. Thus the production grid contains 4 x 3 x
10 x 6 x 2 = 1,440 fits. Both backends receive the same simulated training
data, nodes, fitting seed, cross-validation settings, and regularization path
settings (`nlambda = 10`, `lambda.min.ratio = 0.05`, 10 folds,
`standardize = FALSE`). Both backends penalize the time-node main effects.
This keeps the penalty consistent across backends when a cause has sparse
events and very little exposure in the reference interval.

## Applications, outcomes, and covariates

All scores are cause-1 Brier scores computed with
`riskRegression::Score(..., cause = 1)`. The pipeline validates the available
status codes before fitting.

| Application | Time/status | Cause 1 | Evaluation times | Baseline covariates |
|:---|:---|:---|:---|:---|
| Melanoma | `time`, `status` | melanoma event | 5 and 10 years (1,826.25 and 3,652.5 days) | ulceration, epithelial-cell indicator, sex, age, log thickness, ICI category |
| Primary biliary cholangitis (PBC) | `time`, `status` | liver transplant (cause 2 is death) | 5 and 10 years | sex, age, treatment, log bilirubin, log prothrombin time, stage, prothrombin-time group |
| Prostate cancer active surveillance | `time`, `event` | cause 1 progression event | 2 and 7 years | age, log PSA density, percent positive biopsies, maximum cancer length, clinical T stage, diagnostic Gleason score, ERG status |
| Steno type 1 diabetes | `time_cvd`, `status_cvd` | CVD event | 5 and 10 years | sex, age, diabetes duration, SBP, LDL, HbA1c, smoking, physical activity, albuminuria, eGFR |

The simulator sometimes returns both a source variable and an exact transform
or dummy encoding. The benchmark retains all baseline clinical information but
does not duplicate it: melanoma uses `logthick` instead of its exact
`exp(logthick)` copy `thick`; PBC uses the full `stage` and `protimegrp` factors
instead of also adding their exact dummy columns. Latent event/censoring times,
identifiers, and outcome-derived fields are excluded.

Five- and ten-year horizons are standard prognostic reporting points in
melanoma (see the [AJCC melanoma staging evidence](https://pmc.ncbi.nlm.nih.gov/articles/PMC2793035/))
and PBC (the [UK-PBC risk score](https://doi.org/10.1002/hep.28017) explicitly
predicts 5-, 10-, and 15-year transplant or liver-related death risk). The
2- and 7-year prostate active-surveillance horizons cover early and longer-term
progression while remaining within the simulator's follow-up range.

## Failure isolation and target graph

Simulation, fitting, prediction, scoring, aggregation, CSV writing, and plotting
are separate targets. Each simulated training set is its own branch; each fit,
prediction, and score is a smaller downstream branch. Expected learner,
prediction, and scoring errors are caught and recorded in `failures.csv` and as
`NA` metrics, so an individual failed configuration does not stop the grid.
Fit and prediction branches run their heavy work in separate R processes.
An R allocation error or a child process killed by the OS is recorded in
`failures.csv`. A SIGKILL is reported as a possible out-of-memory kill.
On Linux under Slurm, each child has a virtual-memory limit that defaults to
75% of `HAL_TOKEN_MEMORY_GB`, leaving room for the supervising worker.
Set `HAL_TOKEN_CHILD_MEMORY_GB` to override the limit, or set it to `0` to
disable the limit. The worker must survive to record a failure. A Slurm
configuration that kills the entire job or cgroup can also kill the supervisor.
Rerunning resumes from completed targets, including recorded failures.

The fit child measures object size while the fitted object is in memory.
`replication_results.csv` includes R-managed bytes, native token-index bytes,
and their total for each fit. `benchmark_summary.csv` summarizes total size
separately by backend and configuration. Failed fits have missing size
metrics. Timings cover `fit_learner()`; child startup and serialization are
outside the timing. Cached models and fit status files live under
`results/fit-artifacts/` on the shared filesystem.

## Cloud requirements

Install the updated `poissonsuperlearner` containing `tokglmnet` and
`cv.tokglmnet`, plus:

```r
install.packages(c(
  "targets", "crew", "crew.cluster", "data.table", "ggplot2", "glmnet",
  "Matrix", "processx", "prodlim", "riskRegression", "survival"
))
```

The launch scripts require Slurm (`sbatch`) and `tmux`. The default Slurm
partition is `long`; set `HAL_TOKEN_PARTITION` to change it.

## Unpack and run

```sh
unzip hal-tokglmnet-grid.zip
cd hal-tokglmnet-grid

# Load R/modules here first if your cluster requires them.
HAL_TOKEN_WORKERS=6 \
HAL_TOKEN_MEMORY_GB=8 \
HAL_TOKEN_PARTITION=long \
bash start_hal_token_grid_slurm.sh
```

The controller runs in the detached `hal-token-grid` tmux session and submits
at most six simultaneous one-CPU Slurm workers, each requesting 8 GB.

```sh
tmux attach -t hal-token-grid
tail -f logs/controller-hal-token-grid.log
squeue -u "$USER"
```

Detach with `Ctrl-b`, then `d`. The target store is
`_targets_hal_token_grid`. To run directly without the tmux wrapper, use
`bash run_hal_token_grid_slurm.sh`.

## Results

Outputs are written to `results/`:

- `replication_results.csv`: one row per fit, including status, timing, and size;
- `brier_by_time.csv`: one row per fit and evaluation time;
- `benchmark_summary.csv`: means, standard deviations, and success counts;
- `failures.csv`: isolated fitting, prediction, or scoring failures;
- `by-dataset/<dataset>/`: dataset-specific replication and Brier CSV files;
- `plots/`: dataset-specific boxplots for Brier score, fitting time, and object
  size, faceted by sample size (and evaluation time for Brier score);
- `settings.R` and `session_info.txt`: exact configuration and software versions.

## Local smoke test

From the bundle directory:

```sh
Rscript run_smoke.R
```

Smoke mode exercises all four simulators, both backends, maximum degrees 2 and
3, prediction, cause-1 Brier scoring, CSV output, and plotting. It uses reduced
`c(3, 2)` and `c(3, 2, 2)` smoke-only knot vectors, one training sample of 60,
and a test sample of 80 per application; it also disables cross-validation and
uses three lambdas. The production settings above are unchanged. Smoke outputs
go to `results-smoke/` and the target store is `_targets_hal_token_grid_smoke`.
