library(targets)

source("R/benchmark_functions.R")

settings <- benchmark_settings()
use_slurm <- env_flag("HAL_TOKEN_USE_SLURM", FALSE)

controller <- NULL
if (use_slurm) {
  if (!requireNamespace("crew", quietly = TRUE) ||
      !requireNamespace("crew.cluster", quietly = TRUE)) {
    stop("Install crew and crew.cluster before running on Slurm.")
  }
  dir.create("logs/slurm", recursive = TRUE, showWarnings = FALSE)
  dir.create("logs/slurm-scripts", recursive = TRUE, showWarnings = FALSE)
  controller <- crew.cluster::crew_controller_slurm(
    name = "hal_tokglmnet_grid",
    workers = env_integer("HAL_TOKEN_WORKERS", 6L),
    tls = crew::crew_tls(mode = "none"),
    seconds_launch = env_number("HAL_TOKEN_SECONDS_LAUNCH", 604800),
    seconds_idle = env_number("HAL_TOKEN_SECONDS_IDLE", 600),
    tasks_max = env_number("HAL_TOKEN_TASKS_MAX", Inf),
    garbage_collection = TRUE,
    options_cluster = crew.cluster::crew_options_slurm(
      script_directory = "logs/slurm-scripts",
      log_output = "logs/slurm/%x_%A.out",
      log_error = "logs/slurm/%x_%A.err",
      partition = Sys.getenv("HAL_TOKEN_PARTITION", "long"),
      cpus_per_task = 1L,
      n_tasks = 1L,
      memory_gigabytes_required = env_number("HAL_TOKEN_MEMORY_GB", 8),
      time_minutes = env_number("HAL_TOKEN_TIME_MINUTES", 10080)
    )
  )
}

tar_option_set(
  controller = controller,
  deployment = "main",
  packages = c(
    "data.table", "ggplot2", "glmnet", "Matrix", "poissonsuperlearner",
    "prodlim", "riskRegression", "survival"
  ),
  error = "continue",
  garbage_collection = TRUE,
  memory = "transient",
  seed = 171226L
)

list(
  tar_target(config, settings),
  tar_target(
    worker_files, c("R/benchmark_functions.R", "R/run_branch_worker.R"),
    format = "file"
  ),
  tar_target(runtime_ok, validate_runtime(config)),
  tar_target(scenario, config$scenarios, iteration = "list"),
  tar_target(
    training_data,
    simulate_training_data(scenario, config, runtime_ok),
    pattern = map(scenario),
    iteration = "list"
  ),
  tar_target(test_datasets, simulate_test_datasets(config, runtime_ok)),
  tar_target(learner_spec, config$learners, iteration = "list"),
  tar_target(
    fit_artifact,
    run_fit_branch(training_data, learner_spec, config, worker_files),
    pattern = cross(training_data, learner_spec),
    format = "file",
    deployment = if (use_slurm) "worker" else "main"
  ),
  tar_target(
    prediction_result,
    run_prediction_branch(fit_artifact, test_datasets, config, worker_files),
    pattern = map(fit_artifact),
    iteration = "list",
    deployment = if (use_slurm) "worker" else "main"
  ),
  tar_target(
    score_result,
    run_score_branch(prediction_result, test_datasets, config),
    pattern = map(prediction_result),
    iteration = "list",
    deployment = if (use_slurm) "worker" else "main"
  ),
  tar_target(
    replication_row,
    make_replication_row(read_fit_status(fit_artifact), score_result),
    pattern = map(fit_artifact, score_result),
    iteration = "list"
  ),
  tar_target(replication_results, combine_rows(replication_row)),
  tar_target(brier_by_time, combine_rows(lapply(score_result, `[[`, "brier"))),
  tar_target(summary_table, summarise_benchmark(replication_results)),
  tar_target(failures, make_failure_table(replication_results)),
  tar_target(
    validated,
    validate_benchmark(replication_results, brier_by_time, summary_table, config)
  ),
  tar_target(
    replication_results_file,
    write_csv_target(replication_results,
      file.path(config$output_directory, "replication_results.csv"), validated),
    format = "file"
  ),
  tar_target(
    brier_by_time_file,
    write_csv_target(brier_by_time,
      file.path(config$output_directory, "brier_by_time.csv"), validated),
    format = "file"
  ),
  tar_target(
    summary_table_file,
    write_csv_target(summary_table,
      file.path(config$output_directory, "benchmark_summary.csv"), validated),
    format = "file"
  ),
  tar_target(
    failures_file,
    write_csv_target(failures,
      file.path(config$output_directory, "failures.csv"), validated),
    format = "file"
  ),
  tar_target(
    dataset_csv_files,
    write_dataset_csvs(replication_results, brier_by_time,
      config$output_directory, validated),
    format = "file"
  ),
  tar_target(
    boxplot_files,
    save_dataset_boxplots(replication_results, brier_by_time,
      config$output_directory, validated),
    format = "file"
  ),
  tar_target(
    settings_file,
    write_settings(config, file.path(config$output_directory, "settings.R"), validated),
    format = "file"
  ),
  tar_target(
    session_info_file,
    write_session_info(file.path(config$output_directory, "session_info.txt"), validated),
    format = "file"
  )
)
