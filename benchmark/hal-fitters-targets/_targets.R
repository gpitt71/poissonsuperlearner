library(targets)

source("R/benchmark_functions.R")

settings <- benchmark_settings()
use_slurm <- env_flag("HAL_FITTERS_USE_SLURM", FALSE)

controller <- NULL
if (use_slurm) {
  if (!requireNamespace("crew", quietly = TRUE) ||
      !requireNamespace("crew.cluster", quietly = TRUE)) {
    stop("Install crew and crew.cluster before running this pipeline on Slurm.")
  }

  dir.create("logs/slurm", recursive = TRUE, showWarnings = FALSE)
  dir.create("logs/slurm-scripts", recursive = TRUE, showWarnings = FALSE)

  controller <- crew.cluster::crew_controller_slurm(
    name = "hal_fitters_small",
    workers = env_integer("HAL_FITTERS_WORKERS", 8L),
    tls = crew::crew_tls(mode = "none"),
    seconds_launch = env_number("HAL_FITTERS_SECONDS_LAUNCH", 604800),
    seconds_idle = env_number("HAL_FITTERS_SECONDS_IDLE", 600),
    tasks_max = env_number("HAL_FITTERS_TASKS_MAX", Inf),
    garbage_collection = TRUE,
    options_cluster = crew.cluster::crew_options_slurm(
      script_directory = "logs/slurm-scripts",
      log_output = "logs/slurm/%x_%A.out",
      log_error = "logs/slurm/%x_%A.err",
      partition = Sys.getenv("HAL_FITTERS_PARTITION", "long"),
      cpus_per_task = 1L,
      n_tasks = 1L,
      memory_gigabytes_required = env_number("HAL_FITTERS_MEMORY_GB", 8),
      time_minutes = env_number("HAL_FITTERS_WORKER_TIME_MINUTES", 10080)
    )
  )
}

tar_option_set(
  controller = controller,
  deployment = "main",
  packages = c(
    "data.table", "glmnet", "hal9001", "Matrix", "picasso",
    "poissonsuperlearner", "prodlim", "riskRegression", "survival"
  ),
  error = "stop",
  garbage_collection = TRUE,
  memory = "transient",
  seed = 7122026L
)

list(
  tar_target(config, settings),
  tar_target(
    training_case,
    make_training_cases(config),
    iteration = "list"
  ),
  tar_target(
    training_data,
    simulate_training_data(training_case),
    pattern = map(training_case),
    iteration = "list"
  ),
  tar_target(
    model_case,
    make_model_cases(config),
    iteration = "list"
  ),
  tar_target(test_data, simulate_test_data(config)),
  tar_target(
    comparison_result,
    run_comparison_branch(training_data, model_case, test_data, config),
    pattern = cross(training_data, model_case),
    iteration = "list",
    deployment = if (use_slurm) "worker" else "main"
  ),
  tar_target(timing_results, combine_component(comparison_result, "timings")),
  tar_target(brier_results, combine_component(comparison_result, "brier")),
  tar_target(failures, combine_component(comparison_result, "failures")),
  tar_target(summary_results, summarise_results(timing_results, brier_results)),
  tar_target(
    validated,
    validate_results(
      timing_results, brier_results, failures, summary_results, config
    )
  ),
  tar_target(
    timing_results_file,
    write_csv_target(
      timing_results,
      file.path(config$output_directory, "timing_results.csv"),
      validated
    ),
    format = "file"
  ),
  tar_target(
    brier_results_file,
    write_csv_target(
      brier_results,
      file.path(config$output_directory, "brier_results.csv"),
      validated
    ),
    format = "file"
  ),
  tar_target(
    failures_file,
    write_csv_target(
      failures,
      file.path(config$output_directory, "failures.csv"),
      validated
    ),
    format = "file"
  ),
  tar_target(
    summary_results_file,
    write_csv_target(
      summary_results,
      file.path(config$output_directory, "summary_results.csv"),
      validated
    ),
    format = "file"
  ),
  tar_target(
    settings_file,
    write_settings_target(
      config,
      file.path(config$output_directory, "settings.R"),
      validated
    ),
    format = "file"
  ),
  tar_target(
    session_info_file,
    write_session_info_target(
      file.path(config$output_directory, "session_info.txt"),
      validated
    ),
    format = "file"
  )
)
