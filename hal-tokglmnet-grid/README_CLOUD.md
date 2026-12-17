# HAL glmnet versus tokglmnet benchmark

This bundle compares the two `Learner_hal` backends and includes one XGBoost
reference learner. The production grid uses non-competing-risk
`simulateStenoT1()` data with:

- sample sizes 500, 1,500, and 5,000;
- three independently simulated replicates per sample size;
- HAL knot settings `c(10, 5)`, `c(30, 20)`, and `c(50, 20)`;
- `backend = "glmnet"` and `backend = "tokglmnet"` for every knot setting;
- one `Learner_xgboost` fit per sample-size/replicate scenario.

This gives 54 HAL tasks and 9 XGBoost tasks, or 63 tasks in total. Every task
records fitting time, fitted-object size, and held-out Brier score. Failed fits
remain in all result tables with `NA` metrics and a recorded failure reason.

The HAL comparison deliberately keeps the simple path configuration:

```r
nlambda = 10L
lambda.min.ratio = 0.05
```

Both HAL backends use cross-validation, `standardize = FALSE`,
`max_degree = 2L`, `maxit = 100000L`, the same simulated data, the same nodes,
and the same per-scenario fitting RNG seed. Nodes are training-data quantiles
that do not use the sample minimum as an internal boundary, avoiding a
singleton reference node. XGBoost is fitted once per scenario because it does
not use HAL knot settings.

Object size is reported as:

1. R-managed bytes from `object.size()`;
2. native tokglmnet token-index bytes; and
3. their sum in bytes and MiB.

This avoids under-reporting memory held behind tokglmnet's external pointer.

## Cloud requirements

Install the updated `poissonsuperlearner` containing `tokglmnet` and
`cv.tokglmnet`, plus these packages:

```r
install.packages(c(
  "targets", "crew", "crew.cluster", "data.table", "glmnet", "Matrix",
  "prodlim", "riskRegression", "survival", "xgboost"
))
```

The cluster must provide Slurm (`sbatch`) and `tmux`. The default Slurm
partition is `long`; override it with `HAL_TOKEN_PARTITION` if necessary.

## Unpack and run

```sh
unzip hal-tokglmnet-grid.zip
cd hal-tokglmnet-grid

# Load R/modules here if your cluster requires them, then start the detached
# controller. crew will submit six concurrent one-CPU Slurm workers.
bash start_hal_token_grid_slurm.sh
```

The defaults are six simultaneous workers and 8 GB per worker. They can be
overridden explicitly:

```sh
HAL_TOKEN_WORKERS=6 \
HAL_TOKEN_MEMORY_GB=8 \
HAL_TOKEN_PARTITION=long \
bash start_hal_token_grid_slurm.sh
```

The detached tmux session is called `hal-token-grid`. Monitor it with:

```sh
squeue -u "$USER"
tail -f logs/controller-hal-token-grid.log
tmux attach -t hal-token-grid
```

Detach from tmux with `Ctrl-b`, then `d`. The `targets` store is
`_targets_hal_token_grid`; rerunning the start command after an interruption
continues from completed targets. Remove or rename an old tmux session before
starting another controller.

To run without the tmux wrapper:

```sh
bash run_hal_token_grid_slurm.sh
```

## Results

Final files are written to `results/`:

- `replication_results.csv`: one row for each of the 63 tasks;
- `brier_by_time.csv`: one row per task and evaluation time;
- `benchmark_summary.csv` and `.md`: averages by sample size, learner, and
  knot setting;
- `failures.csv`: failed fitting, prediction, or scoring tasks and reasons;
- `settings.R`: exact benchmark configuration;
- `session_info.txt`: package and R versions.

`replication_results.csv` contains the separate R/native/total object sizes.
Summary means ignore `NA`, while success counts show how many replicates
contributed.

## Local structural smoke test

From the bundle directory, run:

```sh
Rscript run_smoke.R
```

Smoke mode runs 60 observations, one replicate, one small knot setting, both
HAL backends and XGBoost without Slurm. It retains `nlambda = 10` and
`lambda.min.ratio = 0.05` but disables cross-validation for speed. Smoke
outputs go to `results-smoke/` and its target store is
`_targets_hal_token_grid_smoke`.

