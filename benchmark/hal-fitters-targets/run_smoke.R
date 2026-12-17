Sys.setenv(
  HAL_FITTERS_SMOKE = "true",
  HAL_FITTERS_USE_SLURM = "false",
  R_DATATABLE_NUM_THREADS = "1",
  OMP_NUM_THREADS = "1",
  OPENBLAS_NUM_THREADS = "1",
  MKL_NUM_THREADS = "1"
)

targets::tar_make(
  script = "_targets.R",
  store = "_targets_hal_fitters_small_smoke"
)
stopifnot(targets::tar_read(
  validated,
  store = "_targets_hal_fitters_small_smoke"
))
print(
  targets::tar_read(
    summary_results,
    store = "_targets_hal_fitters_small_smoke"
  ),
  row.names = FALSE
)
