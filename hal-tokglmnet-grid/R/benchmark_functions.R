env_flag <- function(name, default = FALSE) {
  value <- tolower(Sys.getenv(name, if (default) "true" else "false"))
  if (!value %in% c("true", "false")) stop(name, " must be true or false.")
  identical(value, "true")
}

env_number <- function(name, default) {
  value <- suppressWarnings(as.numeric(Sys.getenv(name, as.character(default))))
  if (length(value) != 1L || is.na(value)) stop(name, " must be numeric.")
  value
}

env_integer <- function(name, default) {
  value <- env_number(name, default)
  if (!is.finite(value) || value < 1 || value != as.integer(value)) {
    stop(name, " must be a positive integer.")
  }
  as.integer(value)
}

dataset_settings <- function() {
  list(
    list(
      id = "melanoma", label = "Melanoma",
      simulator = "simMelanoma", simulator_package = "riskRegression",
      # thick is exp(logthick), so logthick retains the same information
      # without an exactly redundant predictor.
      covariates = c("ulcer", "epicel", "sex", "age", "logthick", "ici"),
      event_time = "time", status = "status", status_values = c(0L, 1L, 2L),
      cause = 1L, brier_times = c(5, 10) * 365.25, time_unit = "days"
    ),
    list(
      id = "pbc", label = "Primary biliary cholangitis",
      simulator = "simPBC", simulator_package = "riskRegression",
      # The factor forms contain the same information as their supplied dummy
      # columns; latent cause-specific times are deliberately excluded.
      covariates = c(
        "sex", "age", "trt", "logbili", "logprotime", "stage", "protimegrp"
      ),
      event_time = "time", status = "status", status_values = c(0L, 1L, 2L),
      cause = 1L, brier_times = c(5, 10) * 365.25, time_unit = "days"
    ),
    list(
      id = "active_surveillance", label = "Prostate cancer active surveillance",
      simulator = "simActiveSurveillance", simulator_package = "riskRegression",
      covariates = c(
        "age", "lpsaden", "ppb5", "lmax", "ct1", "diaggs", "erg.status"
      ),
      event_time = "time", status = "event", status_values = c(0L, 1L, 2L),
      cause = 1L, brier_times = c(2, 7), time_unit = "years"
    ),
    list(
      id = "steno_t1", label = "Steno type 1 diabetes",
      simulator = "simulateStenoT1", simulator_package = "poissonsuperlearner",
      covariates = c(
        "sex", "age", "diabetes_duration", "value_SBP", "value_LDL",
        "value_HBA1C", "value_Smoking", "value_Motion",
        "value_Albuminuria", "eGFR"
      ),
      event_time = "time_cvd", status = "status_cvd", status_values = c(0L, 1L),
      cause = 1L, brier_times = c(5, 10), time_unit = "years"
    )
  )
}

knot_settings <- function(smoke = FALSE) {
  if (smoke) {
    return(list(
      list(id = "d2_k3_2", max_degree = 2L, num_knots = c(3L, 2L)),
      list(id = "d3_k3_2_2", max_degree = 3L, num_knots = c(3L, 2L, 2L))
    ))
  }
  list(
    list(id = "d2_k10_5", max_degree = 2L, num_knots = c(10L, 5L)),
    list(id = "d2_k20_10", max_degree = 2L, num_knots = c(20L, 10L)),
    list(id = "d2_k40_20", max_degree = 2L, num_knots = c(40L, 20L)),
    list(id = "d3_k10_5_5", max_degree = 3L, num_knots = c(10L, 5L, 5L)),
    list(id = "d3_k20_10_5", max_degree = 3L, num_knots = c(20L, 10L, 5L)),
    list(id = "d3_k40_20_10", max_degree = 3L, num_knots = c(40L, 20L, 10L))
  )
}

make_learner_specs <- function(settings) {
  unlist(lapply(settings, function(setting) {
    lapply(c("glmnet", "tokglmnet"), function(backend) {
      list(
        id = paste(backend, setting$id, sep = "__"),
        learner = paste0("HAL-", backend), backend = backend,
        configuration = setting$id, max_degree = setting$max_degree,
        num_knots = setting$num_knots
      )
    })
  }), recursive = FALSE)
}

make_scenarios <- function(datasets, sample_sizes, replicates) {
  scenarios <- list()
  dataset_ids <- vapply(datasets, `[[`, "", "id")
  for (dataset in datasets) for (sample_size in sample_sizes) for (replicate in replicates) {
    scenarios[[length(scenarios) + 1L]] <- list(
      id = sprintf("%s__n%d__rep%02d", dataset$id, sample_size, replicate),
      dataset = dataset, sample_size = as.integer(sample_size),
      replicate = as.integer(replicate),
      simulation_seed = as.integer(
        170000L + match(dataset$id, dataset_ids) * 10000L + sample_size * 10L + replicate
      )
    )
  }
  scenarios
}

benchmark_settings <- function() {
  smoke <- env_flag("HAL_TOKEN_SMOKE", FALSE)
  datasets <- dataset_settings()
  sample_sizes <- if (smoke) 60L else c(500L, 2000L, 5000L)
  replicates <- if (smoke) 1L else 1:10
  knots <- knot_settings(smoke)
  default_limit <- if (env_flag("HAL_TOKEN_USE_SLURM")) {
    0.75 * env_number("HAL_TOKEN_MEMORY_GB", 8)
  } else 0
  child_memory_gb <- env_number("HAL_TOKEN_CHILD_MEMORY_GB", default_limit)
  stopifnot(is.finite(child_memory_gb), child_memory_gb >= 0)
  list(
    smoke = smoke, datasets = datasets, sample_sizes = sample_sizes,
    replicates = replicates, knot_settings = knots,
    scenarios = make_scenarios(datasets, sample_sizes, replicates),
    learners = make_learner_specs(knots),
    test_size = if (smoke) 80L else 200L,
    test_seed = 220000L, fit_seed_offset = 181100L,
    number_of_nodes = if (smoke) 3L else 5L,
    cross_validation = !smoke, nfolds = if (smoke) 3L else 10L,
    nlambda = if (smoke) 3L else 10L, lambda_min_ratio = 0.05,
    maxit = 100000L,
    penalize_node_main_effects = TRUE,
    child_memory_gb = child_memory_gb,
    output_directory = if (smoke) "results-smoke" else "results"
  )
}

validate_runtime <- function(settings) {
  required <- c(
    "data.table", "ggplot2", "glmnet", "Matrix", "poissonsuperlearner",
    "processx", "prodlim", "riskRegression", "survival"
  )
  missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Missing required package(s): ", paste(missing, collapse = ", "))
  needed <- c("Learner_hal", "fit_learner", "simulateStenoT1", "tokglmnet", "cv.tokglmnet")
  absent <- setdiff(needed, getNamespaceExports("poissonsuperlearner"))
  if (length(absent)) stop("poissonsuperlearner is missing: ", paste(absent, collapse = ", "))
  stopifnot(length(settings$datasets) == 4L, length(settings$learners) >= 4L)
  TRUE
}

clean_simulated_data <- function(data) {
  data <- as.data.frame(data)
  for (name in names(data)) if (is.matrix(data[[name]]) && ncol(data[[name]]) == 1L) {
    data[[name]] <- as.vector(data[[name]])
  }
  data
}

simulate_dataset <- function(dataset, n, seed) {
  set.seed(seed)
  data <- if (identical(dataset$simulator_package, "riskRegression")) {
    getExportedValue("riskRegression", dataset$simulator)(n)
  } else {
    poissonsuperlearner::simulateStenoT1(n, competing_risks = FALSE)
  }
  clean_simulated_data(data)
}

validate_dataset <- function(data, dataset, expected_n) {
  required <- unique(c(dataset$covariates, dataset$event_time, dataset$status))
  missing <- setdiff(required, names(data))
  if (length(missing)) stop(dataset$id, " is missing: ", paste(missing, collapse = ", "))
  if (nrow(data) != expected_n) stop(dataset$id, " returned the wrong sample size.")
  times <- data[[dataset$event_time]]
  status <- data[[dataset$status]]
  if (any(!is.finite(times)) || any(times < 0)) stop(dataset$id, " has invalid times.")
  unexpected <- setdiff(unique(status), dataset$status_values)
  if (length(unexpected)) stop(dataset$id, " has unexpected status: ", paste(unexpected, collapse = ", "))
  if (!dataset$cause %in% status) stop(dataset$id, " contains no cause-1 events.")
  data
}

make_node_grid <- function(event_time, number_of_nodes) {
  probabilities <- seq(1 / number_of_nodes, 1, length.out = number_of_nodes)
  nodes <- unique(c(0, as.numeric(stats::quantile(
    event_time, probs = probabilities, type = 1, names = FALSE
  ))))
  if (length(nodes) < 3L) stop("The data produced too few unique time nodes.")
  nodes
}

simulate_training_data <- function(scenario, settings, runtime_ok) {
  stopifnot(isTRUE(runtime_ok))
  data <- validate_dataset(
    simulate_dataset(scenario$dataset, scenario$sample_size, scenario$simulation_seed),
    scenario$dataset, scenario$sample_size
  )
  list(scenario = scenario, data = data,
       nodes = make_node_grid(data[[scenario$dataset$event_time]], settings$number_of_nodes))
}

simulate_test_datasets <- function(settings, runtime_ok) {
  stopifnot(isTRUE(runtime_ok))
  result <- lapply(seq_along(settings$datasets), function(i) {
    dataset <- settings$datasets[[i]]
    validate_dataset(
      simulate_dataset(dataset, settings$test_size, settings$test_seed + i),
      dataset, settings$test_size
    )
  })
  names(result) <- vapply(settings$datasets, `[[`, "", "id")
  result
}

make_benchmark_learner <- function(spec, dataset, settings) {
  arguments <- list(
    covariates = dataset$covariates, backend = spec$backend,
    cross_validation = settings$cross_validation, standardize = FALSE,
    penalize_node_main_effects = settings$penalize_node_main_effects,
    max_degree = spec$max_degree, num_knots = spec$num_knots,
    nlambda = settings$nlambda, lambda.min.ratio = settings$lambda_min_ratio,
    maxit = settings$maxit
  )
  if (settings$cross_validation) arguments$nfolds <- settings$nfolds
  do.call(poissonsuperlearner::Learner_hal, arguments)
}

task_metadata <- function(training_data, spec) {
  scenario <- training_data$scenario
  knots <- rep(NA_integer_, 3L)
  knots[seq_along(spec$num_knots)] <- spec$num_knots
  data.frame(
    branch_id = paste(scenario$id, spec$id, sep = "__"),
    dataset_id = scenario$dataset$id, dataset = scenario$dataset$label,
    sample_size = scenario$sample_size, replicate = scenario$replicate,
    simulation_seed = scenario$simulation_seed, learner = spec$learner,
    backend = spec$backend, configuration = spec$configuration,
    max_degree = spec$max_degree, knots_degree_1 = knots[1L],
    knots_degree_2 = knots[2L], knots_degree_3 = knots[3L],
    stringsAsFactors = FALSE
  )
}

fit_failure_reason <- function(fit) {
  if (inherits(fit, "psl_failed_fit") || inherits(fit, "psl_fit_stub")) {
    return(if (!is.null(fit$reason)) fit$reason else "unknown fitting error")
  }
  if (is.null(fit$learner_fit) || !length(fit$learner_fit)) return("No fitted cause model.")
  failed <- vapply(fit$learner_fit, function(model) {
    inherits(model, "psl_failed_fit") || inherits(model, "psl_fit_stub")
  }, logical(1))
  if (!any(failed)) return(NULL)
  paste(vapply(fit$learner_fit[failed], function(model) {
    if (!is.null(model$reason)) as.character(model$reason) else "unknown fitting error"
  }, character(1)), collapse = " | ")
}

native_token_bytes <- function(fit) {
  if (is.null(fit$learner_fit)) return(0)
  bytes <- vapply(fit$learner_fit, function(model) {
    if (inherits(model, "psl_failed_fit") || is.null(model$tokens)) return(0)
    value <- model$tokens$native_index_bytes
    if (is.null(value) || !is.finite(value)) 0 else as.numeric(value)
  }, numeric(1))
  if (length(bytes)) max(bytes) else 0
}

run_branch_process <- function(operation, arguments, settings, worker_files) {
  input <- tempfile(fileext = ".rds")
  output <- tempfile(fileext = ".rds")
  on.exit(unlink(c(input, output)), add = TRUE)
  tryCatch({
    saveRDS(list(operation = operation, arguments = arguments,
                 lib_paths = .libPaths()), input)
    command <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") {
      "Rscript.exe"
    } else "Rscript")
    args <- c(worker_files[[2L]], worker_files[[1L]], input, output)
    if (settings$child_memory_gb > 0 && Sys.info()[["sysname"]] == "Linux") {
      limit_kib <- format(floor(settings$child_memory_gb * 1024^2),
                          scientific = FALSE, trim = TRUE)
      args <- c("-c", 'ulimit -v "$1" || exit 125; shift; exec "$@"',
                "hal-branch", limit_kib, command, args)
      command <- "bash"
    }
    child <- processx::run(command, args, error_on_status = FALSE)
    if (child$status != 0L) {
      reason <- paste0("Child R process exited with status ", child$status)
      if (child$status %in% c(-9L, 137L)) {
        reason <- paste0(reason, " (SIGKILL, possible out-of-memory kill)")
      }
      stderr <- trimws(child$stderr)
      if (nzchar(stderr)) reason <- paste0(reason, ": ", substr(stderr, 1L, 2000L))
      return(list(error = reason))
    }
    if (!file.exists(output)) return(list(error = "Child R process returned no result."))
    readRDS(output)
  }, error = function(error) list(error = conditionMessage(error)))
}

fit_model <- function(training_data, learner_spec, settings, model_path) {
  dataset <- training_data$scenario$dataset
  learner <- make_benchmark_learner(learner_spec, dataset, settings)
  set.seed(settings$fit_seed_offset + training_data$scenario$simulation_seed)
  timing <- system.time({
    fit <- poissonsuperlearner::fit_learner(
      data = training_data$data, learner = learner, nodes = training_data$nodes,
      status = dataset$status, event_time = dataset$event_time
    )
  })
  problem <- fit_failure_reason(fit)
  if (!is.null(problem)) stop(problem)
  r_bytes <- as.numeric(utils::object.size(fit))
  native_bytes <- native_token_bytes(fit)
  saveRDS(fit, model_path, compress = FALSE)
  list(
    fit_user_seconds = unname(timing[["user.self"]]),
    fit_system_seconds = unname(timing[["sys.self"]]),
    fit_elapsed_seconds = unname(timing[["elapsed"]]),
    r_object_size_bytes = r_bytes, native_token_index_bytes = native_bytes,
    total_object_size_bytes = r_bytes + native_bytes,
    total_object_size_mb = (r_bytes + native_bytes) / 1024^2
  )
}

run_fit_branch <- function(training_data, learner_spec, settings, worker_files) {
  metadata <- task_metadata(training_data, learner_spec)
  artifact <- file.path(settings$output_directory, "fit-artifacts", metadata$branch_id)
  dir.create(artifact, recursive = TRUE, showWarnings = FALSE)
  model_path <- file.path(artifact, "model.rds")
  attempt <- run_branch_process("fit_model", list(
    training_data = training_data, learner_spec = learner_spec,
    settings = settings, model_path = model_path
  ), settings, worker_files)
  if (is.null(attempt$error)) {
    result <- c(list(
      metadata = metadata, fit_status = "ok",
      failure_stage = NA_character_, failure_reason = NA_character_
    ), attempt$value)
  } else {
    unlink(model_path)
    message("FAILED fit branch=", metadata$branch_id, " reason=", attempt$error)
    result <- list(
      metadata = metadata, fit_status = "failed",
      failure_stage = "fit", failure_reason = attempt$error,
      fit_user_seconds = NA_real_, fit_system_seconds = NA_real_,
      fit_elapsed_seconds = NA_real_, r_object_size_bytes = NA_real_,
      native_token_index_bytes = NA_real_, total_object_size_bytes = NA_real_,
      total_object_size_mb = NA_real_
    )
  }
  saveRDS(result, file.path(artifact, "status.rds"))
  artifact
}

read_fit_status <- function(artifact) {
  readRDS(file.path(artifact, "status.rds"))
}

find_dataset <- function(dataset_id, settings) {
  settings$datasets[[match(dataset_id, vapply(settings$datasets, `[[`, "", "id"))]]
}

predict_model <- function(model_path, test_data, dataset) {
  loadNamespace("poissonsuperlearner")
  fit <- readRDS(model_path)
  riskRegression::predictRisk(
    fit, newdata = test_data, times = dataset$brier_times, cause = dataset$cause
  )
}

run_prediction_branch <- function(artifact, test_datasets, settings, worker_files) {
  fit_result <- read_fit_status(artifact)
  dataset <- find_dataset(fit_result$metadata$dataset_id, settings)
  if (fit_result$fit_status != "ok") return(list(
    metadata = fit_result$metadata, prediction = NULL,
    prediction_status = "not_attempted", failure_stage = fit_result$failure_stage,
    failure_reason = fit_result$failure_reason
  ))
  test_data <- test_datasets[[dataset$id]]
  attempt <- run_branch_process("predict_model", list(
    model_path = file.path(artifact, "model.rds"), test_data = test_data,
    dataset = dataset
  ), settings, worker_files)
  prediction <- attempt$value
  problem <- if (!is.null(attempt$error)) attempt$error else if (
    !is.matrix(prediction) ||
      !identical(dim(prediction), c(nrow(test_data), length(dataset$brier_times)))
  ) "predictRisk() returned an unexpected shape." else if (
    any(!is.finite(prediction))
  ) "predictRisk() returned non-finite values." else NULL
  if (!is.null(problem)) {
    message("FAILED prediction branch=", fit_result$metadata$branch_id, " reason=", problem)
    return(list(
      metadata = fit_result$metadata, prediction = NULL,
      prediction_status = "failed", failure_stage = "prediction",
      failure_reason = problem
    ))
  }
  list(metadata = fit_result$metadata, prediction = prediction,
       prediction_status = "ok", failure_stage = NA_character_,
       failure_reason = NA_character_)
}

extract_brier_scores <- function(score, learner_label, expected_times) {
  scores <- as.data.frame(score$Brier$score)
  model_column <- names(scores)[tolower(names(scores)) == "model"]
  brier_column <- names(scores)[tolower(names(scores)) == "brier"]
  time_column <- names(scores)[tolower(names(scores)) %in% c("times", "time")]
  if (length(model_column) != 1L || length(brier_column) != 1L || length(time_column) != 1L) {
    stop("Unexpected Brier score table from riskRegression::Score().")
  }
  scores <- scores[as.character(scores[[model_column]]) == learner_label, , drop = FALSE]
  result <- data.frame(
    evaluation_time = as.numeric(scores[[time_column]]),
    brier_score = as.numeric(scores[[brier_column]]), stringsAsFactors = FALSE
  )
  result <- result[order(result$evaluation_time), , drop = FALSE]
  if (nrow(result) != length(expected_times) ||
      !isTRUE(all.equal(result$evaluation_time, sort(expected_times))) ||
      any(!is.finite(result$brier_score))) stop("Invalid or incomplete cause-1 Brier scores.")
  result
}

time_labels <- function(times, dataset) {
  years <- times / if (dataset$time_unit == "days") 365.25 else 1
  paste0(format(years, trim = TRUE, scientific = FALSE), " years")
}

empty_brier_rows <- function(metadata, dataset) {
  result <- metadata[rep(1L, length(dataset$brier_times)), , drop = FALSE]
  result$evaluation_time <- dataset$brier_times
  result$evaluation_time_label <- time_labels(dataset$brier_times, dataset)
  result$brier_score <- NA_real_
  result
}

run_score_branch <- function(prediction_result, test_datasets, settings) {
  dataset <- find_dataset(prediction_result$metadata$dataset_id, settings)
  if (prediction_result$prediction_status != "ok") return(list(
    metadata = prediction_result$metadata, score_status = "not_attempted",
    failure_stage = prediction_result$failure_stage,
    failure_reason = prediction_result$failure_reason,
    brier = empty_brier_rows(prediction_result$metadata, dataset)
  ))
  test_data <- test_datasets[[dataset$id]]
  Hist <- prodlim::Hist
  Surv <- survival::Surv
  formula <- stats::as.formula(sprintf("Hist(%s, %s) ~ 1", dataset$event_time, dataset$status))
  score <- tryCatch(riskRegression::Score(
    object = stats::setNames(list(prediction_result$prediction), prediction_result$metadata$learner),
    formula = formula, data = test_data, times = dataset$brier_times,
    cause = dataset$cause, metrics = "brier", summary = "risk", conf.int = FALSE
  ), error = function(error) error)
  brier <- if (inherits(score, "error")) score else tryCatch(
    extract_brier_scores(score, prediction_result$metadata$learner, dataset$brier_times),
    error = function(error) error
  )
  if (inherits(brier, "error")) {
    reason <- conditionMessage(brier)
    message("FAILED score branch=", prediction_result$metadata$branch_id, " reason=", reason)
    return(list(
      metadata = prediction_result$metadata, score_status = "failed",
      failure_stage = "score", failure_reason = reason,
      brier = empty_brier_rows(prediction_result$metadata, dataset)
    ))
  }
  brier$evaluation_time_label <- time_labels(brier$evaluation_time, dataset)
  brier <- cbind(prediction_result$metadata[rep(1L, nrow(brier)), , drop = FALSE], brier)
  list(metadata = prediction_result$metadata, score_status = "ok",
       failure_stage = NA_character_, failure_reason = NA_character_, brier = brier)
}

make_replication_row <- function(fit_result, score_result) {
  row <- fit_result$metadata
  row$fit_status <- fit_result$fit_status
  row$score_status <- score_result$score_status
  row$failure_stage <- score_result$failure_stage
  row$failure_reason <- score_result$failure_reason
  for (name in c(
    "fit_user_seconds", "fit_system_seconds", "fit_elapsed_seconds",
    "r_object_size_bytes", "native_token_index_bytes",
    "total_object_size_bytes", "total_object_size_mb"
  )) row[[name]] <- fit_result[[name]]
  row$average_brier_score <- if (score_result$score_status == "ok") {
    mean(score_result$brier$brier_score)
  } else NA_real_
  row
}

combine_rows <- function(rows) {
  result <- do.call(rbind, rows)
  rownames(result) <- NULL
  result
}

safe_mean <- function(x) if (any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
safe_sd <- function(x) if (sum(is.finite(x)) >= 2L) stats::sd(x[is.finite(x)]) else NA_real_

summarise_benchmark <- function(replication_results) {
  data <- data.table::as.data.table(replication_results)
  result <- data[, .(
    requested_replicates = .N, successful_fits = sum(fit_status == "ok"),
    successful_scores = sum(score_status == "ok"),
    mean_fit_elapsed_seconds = safe_mean(fit_elapsed_seconds),
    sd_fit_elapsed_seconds = safe_sd(fit_elapsed_seconds),
    mean_object_size_mb = safe_mean(total_object_size_mb),
    sd_object_size_mb = safe_sd(total_object_size_mb),
    mean_brier_score = safe_mean(average_brier_score),
    sd_brier_score = safe_sd(average_brier_score)
  ), by = .(
    dataset_id, dataset, sample_size, learner, backend, configuration,
    max_degree, knots_degree_1, knots_degree_2, knots_degree_3
  )]
  data.table::setorder(result, dataset_id, sample_size, max_degree, configuration, backend)
  as.data.frame(result)
}

make_failure_table <- function(replication_results) {
  replication_results[!is.na(replication_results$failure_stage), c(
    "branch_id", "dataset_id", "sample_size", "replicate", "learner",
    "configuration", "failure_stage", "failure_reason"
  ), drop = FALSE]
}

validate_benchmark <- function(replication_results, brier_by_time, summary_table, settings) {
  expected <- length(settings$scenarios) * length(settings$learners)
  stopifnot(
    nrow(replication_results) == expected,
    nrow(brier_by_time) == expected * 2L,
    !anyDuplicated(replication_results$branch_id),
    !anyDuplicated(paste(brier_by_time$branch_id, brier_by_time$evaluation_time)),
    all(replication_results$fit_status %in% c("ok", "failed")),
    all(replication_results$score_status %in% c("ok", "failed", "not_attempted")),
    nrow(summary_table) == length(settings$datasets) * length(settings$sample_sizes) * length(settings$learners)
  )
  TRUE
}

write_csv_target <- function(x, path, validated) {
  stopifnot(isTRUE(validated))
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  data.table::fwrite(x, path, na = "NA")
  path
}

write_dataset_csvs <- function(replication_results, brier_by_time, output_directory, validated) {
  stopifnot(isTRUE(validated))
  paths <- character()
  for (dataset_id in unique(replication_results$dataset_id)) {
    directory <- file.path(output_directory, "by-dataset", dataset_id)
    dir.create(directory, recursive = TRUE, showWarnings = FALSE)
    replication_path <- file.path(directory, "replication_results.csv")
    brier_path <- file.path(directory, "brier_by_time.csv")
    data.table::fwrite(replication_results[replication_results$dataset_id == dataset_id, ], replication_path, na = "NA")
    data.table::fwrite(brier_by_time[brier_by_time$dataset_id == dataset_id, ], brier_path, na = "NA")
    paths <- c(paths, replication_path, brier_path)
  }
  paths
}

plot_theme <- function() {
  ggplot2::theme_bw(base_size = 11) + ggplot2::theme(
    axis.text.x = ggplot2::element_text(angle = 35, hjust = 1),
    legend.position = "top", panel.grid.minor = ggplot2::element_blank()
  )
}

save_dataset_boxplots <- function(replication_results, brier_by_time,
                                  output_directory, validated) {
  stopifnot(isTRUE(validated))
  plot_directory <- file.path(output_directory, "plots")
  dir.create(plot_directory, recursive = TRUE, showWarnings = FALSE)
  paths <- character()
  for (dataset_id in unique(replication_results$dataset_id)) {
    replication <- replication_results[replication_results$dataset_id == dataset_id, ]
    brier <- brier_by_time[brier_by_time$dataset_id == dataset_id, ]
    title <- unique(replication$dataset)
    configuration_levels <- unique(replication$configuration[
      order(replication$max_degree, replication$knots_degree_1)
    ])
    replication$configuration <- factor(
      replication$configuration, levels = configuration_levels
    )
    brier$configuration <- factor(brier$configuration, levels = configuration_levels)
    time_level_order <- unique(brier$evaluation_time_label[order(brier$evaluation_time)])
    brier$evaluation_time_label <- factor(
      brier$evaluation_time_label, levels = time_level_order
    )
    replication$sample_size <- factor(replication$sample_size)
    brier$sample_size <- factor(brier$sample_size)
    plots <- list(
      fit_time = ggplot2::ggplot(replication, ggplot2::aes(
        x = configuration, y = fit_elapsed_seconds, fill = backend
      )) + ggplot2::geom_boxplot(na.rm = TRUE) + ggplot2::facet_wrap(~sample_size, scales = "free_y") +
        ggplot2::labs(title = paste(title, "fit time"), x = "HAL configuration", y = "Elapsed seconds", fill = "Backend") + plot_theme(),
      object_size = ggplot2::ggplot(replication, ggplot2::aes(
        x = configuration, y = total_object_size_mb, fill = backend
      )) + ggplot2::geom_boxplot(na.rm = TRUE) + ggplot2::facet_wrap(~sample_size, scales = "free_y") +
        ggplot2::labs(title = paste(title, "fitted-object size"), x = "HAL configuration", y = "Total MiB", fill = "Backend") + plot_theme(),
      brier = ggplot2::ggplot(brier, ggplot2::aes(
        x = configuration, y = brier_score, fill = backend
      )) + ggplot2::geom_boxplot(na.rm = TRUE) + ggplot2::facet_grid(evaluation_time_label ~ sample_size, scales = "free_y") +
        ggplot2::labs(title = paste(title, "cause-1 Brier score"), x = "HAL configuration", y = "Brier score", fill = "Backend") + plot_theme()
    )
    for (metric in names(plots)) {
      path <- file.path(plot_directory, paste(dataset_id, metric, "boxplot.png", sep = "_"))
      ggplot2::ggsave(path, plots[[metric]], width = 12,
                      height = if (metric == "brier") 7.5 else 5.5, dpi = 180)
      paths <- c(paths, path)
    }
  }
  paths
}

write_settings <- function(settings, path, validated) {
  stopifnot(isTRUE(validated))
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  dput(settings, file = path)
  path
}

write_session_info <- function(path, validated) {
  stopifnot(isTRUE(validated))
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), path)
  path
}
