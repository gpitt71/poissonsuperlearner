# HAL fitter comparison with targets, crew, and Slurm

This pipeline compares the `glmnet`, `hal9001`, and `picasso` backends of
`poissonsuperlearner::Learner_hal()` on the experiment specified in
`hal-fitters.R`.

## Production experiment

The production grid contains 90 granular comparison targets:

- sample sizes 1,000, 3,000, and 5,000;
- five independently simulated training replicates at each sample size;
- feature sets C1, C2, and C3;
- `num_knots` equal to `c(10, 5)` or `c(30, 20)`.

There are 15 reusable training-data branches. They are crossed with six
feature/knot configurations to form the 90 worker branches. Each branch fits
all three backends, evaluates Brier scores at times 5 and 10 on the same fixed
5,000-row test set (seed 2), and prints this timing table:

```r
data.frame(
  glmnet = time_hal1[1:3],
  hal9001 = time_hal2[1:3],
  picasso = time_hal3[1:3]
)
```

The rows are `user.self`, `sys.self`, and `elapsed`. If a backend fails before
timing starts, its column contains `NA`; the error is retained in
`results/failures.csv`.

## Requirements

Install the current `poissonsuperlearner` package and these packages in the R
library visible on the cluster nodes: `targets`, `crew`, `crew.cluster`,
`data.table`, `glmnet`, `hal9001`, `Matrix`, `picasso`, `prodlim`,
`riskRegression`, and `survival`.

The controller and workers must see this directory at the same shared path.
The cluster must permit the login-node controller to submit crew worker jobs
with `sbatch`.

## Start the full pipeline

From this directory, run:

```sh
bash start_hal_fitters_slurm.sh
```

This starts the targets controller in a detached `tmux` session, matching the
launch pattern in `hals-189`. The controller uses `crew.cluster` to submit and
maintain four concurrent one-CPU Slurm worker jobs, each requesting 8 GB. The
workers default to the `long` partition and a seven-day limit.

Settings used by the crew workers can be overridden when starting, for example:

```sh
HAL_FITTERS_WORKERS=4 \
HAL_FITTERS_MEMORY_GB=8 \
HAL_FITTERS_PARTITION=compute \
bash start_hal_fitters_slurm.sh
```

The controller itself stays in `tmux`; the granular comparison tasks are the
jobs submitted with `sbatch` by `crew.cluster`.

Monitor the controller and workers with:

```sh
squeue -u "$USER"
tail -f logs/controller-hal-fitters.log
tmux attach -t hal-fitters
```

The targets store is `_targets_hal_fitters`. Completed branches are cached, so
restarting the controller resumes rather than reruns valid work.

## Outputs

Validated files are written under `results/`:

- `timing_results.csv`: one row per scenario and backend (270 rows);
- `brier_results.csv`: Brier scores at times 5 and 10 for successful fits;
- `failures.csv`: construction, fitting, or scoring failures and their reasons;
- `summary_results.csv`: mean timing and Brier score by sample size, feature
  set, knot configuration, and backend;
- `settings.R` and `session_info.txt`: reproducibility metadata.

Worker output and errors, including the per-branch timing tables, are stored in
`logs/slurm/`.

## Local structural smoke test

From this directory, run:

```sh
Rscript run_smoke.R
```

Smoke mode uses two tiny sample sizes, two replicates, all three feature sets,
one small knot configuration, and no cross-validation. It does not use Slurm.
