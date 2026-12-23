Sys.setenv(
  HAL_TOKEN_SMOKE = "true",
  HAL_TOKEN_USE_SLURM = "false"
)

targets::tar_make(
  script = "_targets.R",
  store = "_targets_hal_token_grid_smoke"
)

summary <- targets::tar_read(
  summary_table,
  store = "_targets_hal_token_grid_smoke"
)
validated <- targets::tar_read(
  validated,
  store = "_targets_hal_token_grid_smoke"
)

print(summary, row.names = FALSE)
stopifnot(isTRUE(validated))
stopifnot(nrow(summary) == 16L)
cat("LOCAL SMOKE TEST VALIDATED\n")
