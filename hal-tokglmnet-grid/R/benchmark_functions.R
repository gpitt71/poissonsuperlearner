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

make_scenarios <- function(sample_sizes, replicates) {
  grid <- expand.grid(
    sample_size = as.integer(sample_sizes),
    replicate = as.integer(replicates),
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )
  lapply(seq_len(nrow(grid)), function(i) {
    sample_size <- grid$sample_size[i]
    replicate <- grid$replicate[i]
    list(
      id = sprintf("n%d_rep%d", sample_size, replicate),
      sample_size = sample_size,
      replicate = replicate,
      simulation_seed = as.integer(170000L + sample_size * 10L + replicate)
    )
  })
}

make_learner_specs <- function(knot_settings) {
  specs <- unlist(lapply(names(knot_settings), function(knot_label) {
    knots <- as.integer(knot_settings[[knot_label]])
    list(
      list(
        id = paste0("glmnet_", knot_label),
        learner = "glmnet",
        label = "HAL-glmnet",
        knot_label = knot_label,
        num_knots = knots
      ),
      list(
        id = paste0("tokglmnet_", knot_label),
        learner = "tokglmnet",
        label = "HAL-tokglmnet",
        knot_label = knot_label,
        num_knots = knots
      )
    )
  }), recursive = FALSE)
  c(specs, list(list(
    id = "xgboost_reference",
    learner = "xgboost",
    label = "XGBoost",
    knot_label = "not_applicable",
    num_knots = c(NA_integer_, NA_integer_)
  )))
}

benchmark_settings <- function() {
  smoke <- env_flag("HAL_TOKEN_SMOKE", FALSE)
  knot_settings <- if (smoke) {
    list(k03_02 = c(3L, 2L))
  } else {
    list(k10_05 = c(10L, 5L), k30_20 = c(30L, 20L), k50_20 = c(50L, 20L))
  }
  sample_sizes <- if (smoke) 60L else c(500L, 1500L, 5000L)
  replicates <- if (smoke) 1L else 1:3

  list(
    smoke = smoke,
    scenarios = make_scenarios(sample_sizes, replicates),
    learners = make_learner_specs(knot_settings),
    sample_sizes = sample_sizes,
    replicates = replicates,
    knot_settings = knot_settings,
    test_seed = 2L,
    test_size = if (smoke) 60L else 1000L,
    fit_seed_offset = 181100L,
    number_of_nodes = if (smoke) 3L else 5L,
    cross_validation = !smoke,
    nfolds = if (smoke) 3L else 10L,
    nlambda = 10L,
    lambda_min_ratio = 0.05,
    maxit = 100000L,
    max_degree = 2L,
    brier_times = if (smoke) c(1, 2) else c(5, 10),
    covariates = c(
      "sex", "age", "diabetes_duration", "value_SBP", "value_LDL",
      "value_HBA1C", "value_Smoking", "value_Motion",
      "value_Albuminuria", "eGFR"
    ),
    status = "status_cvd",
    event_time = "time_cvd",
    output_directory = if (smoke) "results-smoke" else "results"
  )
}

validate_runtime <- function(settings) {
  required <- c(
    "data.table", "glmnet", "Matrix", "poissonsuperlearner", "prodlim",
    "riskRegression", "survival", "xgboost"
  )
  missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) {
    stop("Missing required package(s): ", paste(missing, collapse = ", "))
  }
  exports <- getNamespaceExports("poissonsuperlearner")
  needed_exports <- c(
    "Learner_hal", "Learner_xgboost", "fit_learner", "simulateStenoT1",
    "tokglmnet", "cv.tokglmnet"
  )
  absent <- setdiff(needed_exports, exports)
  if (length(absent)) {
    stop(
      "The installed poissonsuperlearner is too old; missing export(s): ",
      paste(absent, collapse = ", ")
    )
  }
  stopifnot(length(settings$scenarios) >= 1L, length(settings$learners) >= 3L)
  TRUE
}

make_node_grid <- function(event_time, number_of_nodes) {
  event_time <- as.numeric(event_time)
  if (any(!is.finite(event_time)) || any(event_time < 0)) {
    stop("Event times must be finite and nonnegative.")
  }
  # Do not use the sample minimum as an internal boundary: that creates a
  # singleton reference node and an ill-conditioned unpenalised baseline.
  probabilities <- seq(
    1 / number_of_nodes, 1, length.out = number_of_nodes
  )
  nodes <- unique(c(
    0,
    as.numeric(stats::quantile(
      event_time, probs = probabilities, type = 1, names = FALSE
    ))
  ))
  if (length(nodes) < 3L) stop("The simulated data produced too few unique nodes.")
  nodes
}

simulate_training_data <- function(scenario, settings, runtime_ok) {
  stopifnot(isTRUE(runtime_ok))
  set.seed(scenario$simulation_seed)
  data <- poissonsuperlearner::simulateStenoT1(
    scenario$sample_size,
    competing_risks = FALSE
  )
  list(
    scenario = scenario,
    data = data,
    nodes = make_node_grid(
      data[[settings$event_time]], settings$number_of_nodes
    )
  )
}

simulate_test_data <- function(settings, runtime_ok) {
  stopifnot(isTRUE(runtime_ok))
  set.seed(settings$test_seed)
  poissonsuperlearner::simulateStenoT1(
    settings$test_size,
    competing_risks = FALSE
  )
}

make_benchmark_learner <- function(spec, settings) {
  if (identical(spec$learner, "xgboost")) {
    return(poissonsuperlearner::Learner_xgboost(
      covariates = settings$covariates,
      cross_validation = settings$cross_validation,
      nfold = settings$nfolds,
      verbose = 0
    ))
  }

  arguments <- list(
    covariates = settings$covariates,
    backend = spec$learner,
    cross_validation = settings$cross_validation,
    standardize = FALSE,
    max_degree = settings$max_degree,
    num_knots = spec$num_knots,
    nlambda = settings$nlambda,
    lambda.min.ratio = settings$lambda_min_ratio,
    maxit = settings$maxit
  )
  # nfolds belongs to cv.glmnet()/cv.tokglmnet(), not their path fitters.
  if (settings$cross_validation) arguments$nfolds <- settings$nfolds
  do.call(poissonsuperlearner::Learner_hal, arguments)
}

task_metadata <- function(training_data, spec) {
  scenario <- training_data$scenario
  data.frame(
    branch_id = paste(scenario$id, spec$id, sep = "__"),
    sample_size = as.integer(scenario$sample_size),
    replicate = as.integer(scenario$replicate),
    simulation_seed = as.integer(scenario$simulation_seed),
    learner_id = spec$id,
    learner = spec$label,
    backend = spec$learner,
    knot_label = spec$knot_label,
    knots_main = as.integer(spec$num_knots[1L]),
    knots_interaction = as.integer(spec$num_knots[2L]),
    stringsAsFactors = FALSE
  )
}

fit_failure_reason <- function(fit) {
  if (inherits(fit, "psl_failed_fit") || inherits(fit, "psl_fit_stub")) {
    return(if (!is.null(fit$reason)) fit$reason else "unknown fitting error")
  }
  if (is.null(fit$learner_fit) || !length(fit$learner_fit)) {
    return("fit_learner() returned no fitted cause model.")
  }
  failed <- vapply(
    fit$learner_fit,
    function(model) inherits(model, "psl_failed_fit") ||
      inherits(model, "psl_fit_stub"),
    logical(1)
  )
  if (!any(failed)) return(NULL)
  reasons <- vapply(fit$learner_fit[failed], function(model) {
    if (!is.null(model$reason)) as.character(model$reason) else "unknown fitting error"
  }, character(1))
  paste(reasons, collapse = " | ")
}

native_token_bytes <- function(fit) {
  if (is.null(fit$learner_fit)) return(0)
  bytes <- vapply(fit$learner_fit, function(model) {
    if (inherits(model, "psl_failed_fit") || is.null(model$tokens)) return(0)
    value <- model$tokens$native_index_bytes
    if (is.null(value) || !is.finite(value)) 0 else as.numeric(value)
  }, numeric(1))
  # Cause-specific tokglmnet fits share one native token index. Count it once.
  if (length(bytes)) max(bytes) else 0
}

validate_risk_predictions <- function(prediction, test_data, expected_times) {
  if (is.null(prediction)) return("predictRisk() returned NULL.")
  if (!is.matrix(prediction)) return("predictRisk() did not return a matrix.")
  expected <- c(nrow(test_data), length(expected_times))
  if (!identical(dim(prediction), expected)) {
    return(sprintf(
      "predictRisk() returned dimensions %s; expected %s.",
      paste(dim(prediction), collapse = " x "),
      paste(expected, collapse = " x ")
    ))
  }
  if (any(!is.finite(prediction))) {
    return(sprintf(
      "predictRisk() returned %d non-finite value(s).",
      sum(!is.finite(prediction))
    ))
  }
  NULL
}

extract_brier_scores <- function(score_object, learner_label, expected_times) {
  scores <- as.data.frame(score_object$Brier$score)
  if (!nrow(scores)) stop("riskRegression::Score returned no Brier scores.")
  model_column <- names(scores)[tolower(names(scores)) == "model"]
  brier_column <- names(scores)[tolower(names(scores)) == "brier"]
  time_column <- names(scores)[tolower(names(scores)) %in% c("times", "time")]
  if (length(model_column) != 1L || length(brier_column) != 1L ||
      length(time_column) != 1L) {
    stop("Unexpected Brier score table returned by riskRegression::Score.")
  }
  scores <- scores[
    as.character(scores[[model_column]]) == learner_label, , drop = FALSE
  ]
  result <- data.frame(
    evaluation_time = as.numeric(scores[[time_column]]),
    brier_score = as.numeric(scores[[brier_column]]),
    stringsAsFactors = FALSE
  )
  result <- result[order(result$evaluation_time), , drop = FALSE]
  rownames(result) <- NULL
  if (nrow(result) != length(expected_times) ||
      !setequal(result$evaluation_time, expected_times) ||
      any(!is.finite(result$brier_score))) {
    stop("Invalid or incomplete Brier scores for ", learner_label, ".")
  }
  result
}

na_brier_rows <- function(metadata, expected_times) {
  out <- metadata[rep(1L, length(expected_times)), , drop = FALSE]
  out$evaluation_time <- as.numeric(expected_times)
  out$brier_score <- NA_real_
  rownames(out) <- NULL
  out
}

failed_branch_result <- function(metadata, expected_times, stage, reason) {
  message(
    "FAILED branch=", metadata$branch_id,
    " stage=", stage, " reason=", reason
  )
  replication <- metadata
  replication$fit_status <- "failed"
  replication$score_status <- "not_attempted"
  replication$failure_stage <- stage
  replication$failure_reason <- reason
  replication$fit_user_seconds <- NA_real_
  replication$fit_system_seconds <- NA_real_
  replication$fit_elapsed_seconds <- NA_real_
  replication$r_object_size_bytes <- NA_real_
  replication$native_token_index_bytes <- NA_real_
  replication$total_object_size_bytes <- NA_real_
  replication$total_object_size_mb <- NA_real_
  replication$average_brier_score <- NA_real_
  list(
    replication = replication,
    brier_by_time = na_brier_rows(metadata, expected_times)
  )
}

run_benchmark_branch <- function(training_data, learner_spec, test_data, settings) {
  metadata <- task_metadata(training_data, learner_spec)
  learner <- tryCatch(
    make_benchmark_learner(learner_spec, settings),
    error = function(error) error
  )
  if (inherits(learner, "error")) {
    return(failed_branch_result(
      metadata, settings$brier_times, "learner_construction",
      conditionMessage(learner)
    ))
  }

  # Identical fit seed for all learners within a sample-size/replicate
  # scenario, giving glmnet and tokglmnet the same randomly generated folds.
  set.seed(settings$fit_seed_offset + training_data$scenario$simulation_seed)
  fit_attempt <- tryCatch({
    timing <- system.time({
      fit <- poissonsuperlearner::fit_learner(
        data = training_data$data,
        learner = learner,
        nodes = training_data$nodes,
        status = settings$status,
        event_time = settings$event_time
      )
    })
    list(fit = fit, timing = timing)
  }, error = function(error) list(error = conditionMessage(error)))

  if (!is.null(fit_attempt$error)) {
    return(failed_branch_result(
      metadata, settings$brier_times, "fit_learner", fit_attempt$error
    ))
  }
  fit <- fit_attempt$fit
  fit_problem <- fit_failure_reason(fit)
  if (!is.null(fit_problem)) {
    return(failed_branch_result(
      metadata, settings$brier_times, "fit_learner", fit_problem
    ))
  }

  timing <- fit_attempt$timing
  r_bytes <- as.numeric(utils::object.size(fit))
  native_bytes <- native_token_bytes(fit)
  total_bytes <- r_bytes + native_bytes

  replication <- metadata
  replication$fit_status <- "ok"
  replication$score_status <- "pending"
  replication$failure_stage <- NA_character_
  replication$failure_reason <- NA_character_
  replication$fit_user_seconds <- unname(timing[["user.self"]])
  replication$fit_system_seconds <- unname(timing[["sys.self"]])
  replication$fit_elapsed_seconds <- unname(timing[["elapsed"]])
  replication$r_object_size_bytes <- r_bytes
  replication$native_token_index_bytes <- native_bytes
  replication$total_object_size_bytes <- total_bytes
  replication$total_object_size_mb <- total_bytes / 1024^2
  replication$average_brier_score <- NA_real_

  prediction <- tryCatch(
    riskRegression::predictRisk(
      fit,
      newdata = test_data,
      times = settings$brier_times,
      cause = 1L
    ),
    error = function(error) error
  )
  prediction_problem <- if (inherits(prediction, "error")) {
    conditionMessage(prediction)
  } else {
    validate_risk_predictions(prediction, test_data, settings$brier_times)
  }
  if (!is.null(prediction_problem)) {
    replication$score_status <- "failed"
    replication$failure_stage <- "predictRisk"
    replication$failure_reason <- prediction_problem
    return(list(
      replication = replication,
      brier_by_time = na_brier_rows(metadata, settings$brier_times)
    ))
  }

  Hist <- prodlim::Hist
  Surv <- survival::Surv
  score_formula <- Hist(time_cvd, status_cvd) ~ 1
  score <- tryCatch(
    riskRegression::Score(
      object = stats::setNames(list(fit), learner_spec$label),
      times = settings$brier_times,
      formula = score_formula,
      data = test_data,
      metrics = "brier",
      summary = "risk",
      conf.int = FALSE
    ),
    error = function(error) error
  )
  if (inherits(score, "error")) {
    replication$score_status <- "failed"
    replication$failure_stage <- "Score"
    replication$failure_reason <- conditionMessage(score)
    return(list(
      replication = replication,
      brier_by_time = na_brier_rows(metadata, settings$brier_times)
    ))
  }

  brier <- tryCatch(
    extract_brier_scores(score, learner_spec$label, settings$brier_times),
    error = function(error) error
  )
  if (inherits(brier, "error")) {
    replication$score_status <- "failed"
    replication$failure_stage <- "Score"
    replication$failure_reason <- conditionMessage(brier)
    return(list(
      replication = replication,
      brier_by_time = na_brier_rows(metadata, settings$brier_times)
    ))
  }

  brier <- cbind(
    metadata[rep(1L, nrow(brier)), , drop = FALSE],
    brier
  )
  rownames(brier) <- NULL
  replication$score_status <- "ok"
  replication$average_brier_score <- mean(brier$brier_score)
  list(replication = replication, brier_by_time = brier)
}

combine_replication_results <- function(results) {
  out <- do.call(rbind, lapply(results, `[[`, "replication"))
  rownames(out) <- NULL
  out[order(
    out$sample_size, out$replicate, out$learner, out$knot_label
  ), , drop = FALSE]
}

combine_brier_results <- function(results) {
  out <- do.call(rbind, lapply(results, `[[`, "brier_by_time"))
  rownames(out) <- NULL
  out[order(
    out$sample_size, out$replicate, out$learner, out$knot_label,
    out$evaluation_time
  ), , drop = FALSE]
}

safe_mean <- function(x) {
  if (!any(is.finite(x))) return(NA_real_)
  mean(x[is.finite(x)])
}

safe_sd <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 2L) return(NA_real_)
  stats::sd(x)
}

summarise_benchmark <- function(replication_results) {
  data <- data.table::as.data.table(replication_results)
  out <- data[, .(
    requested_replicates = .N,
    successful_fits = sum(fit_status == "ok"),
    successful_scores = sum(score_status == "ok"),
    mean_fit_elapsed_seconds = safe_mean(fit_elapsed_seconds),
    sd_fit_elapsed_seconds = safe_sd(fit_elapsed_seconds),
    mean_object_size_mb = safe_mean(total_object_size_mb),
    sd_object_size_mb = safe_sd(total_object_size_mb),
    mean_brier_score = safe_mean(average_brier_score),
    sd_brier_score = safe_sd(average_brier_score)
  ), by = .(
    sample_size, learner, backend, knot_label,
    knots_main, knots_interaction
  )]
  data.table::setorder(out, sample_size, learner, knot_label)
  as.data.frame(out)
}

make_failure_table <- function(replication_results) {
  keep <- !is.na(replication_results$failure_stage)
  replication_results[keep, c(
    "branch_id", "sample_size", "replicate", "simulation_seed",
    "learner", "backend", "knot_label", "failure_stage", "failure_reason"
  ), drop = FALSE]
}

validate_benchmark <- function(replication_results, brier_by_time,
                               summary_table, settings) {
  expected_branches <- length(settings$scenarios) * length(settings$learners)
  expected_summary_rows <- length(unique(vapply(
    settings$learners,
    function(spec) paste(spec$label, spec$knot_label),
    character(1)
  ))) * length(settings$sample_sizes)
  keys <- replication_results$branch_id
  brier_keys <- paste(
    brier_by_time$branch_id, brier_by_time$evaluation_time, sep = "__"
  )
  stopifnot(
    nrow(replication_results) == expected_branches,
    nrow(brier_by_time) == expected_branches * length(settings$brier_times),
    nrow(summary_table) == expected_summary_rows,
    !anyDuplicated(keys),
    !anyDuplicated(brier_keys),
    all(replication_results$fit_status %in% c("ok", "failed")),
    all(replication_results$score_status %in%
          c("ok", "failed", "not_attempted")),
    all(brier_by_time$evaluation_time %in% settings$brier_times),
    all(is.finite(replication_results$fit_elapsed_seconds[
      replication_results$fit_status == "ok"
    ])),
    all(is.na(replication_results$fit_elapsed_seconds[
      replication_results$fit_status == "failed"
    ])),
    all(is.finite(replication_results$total_object_size_mb[
      replication_results$fit_status == "ok"
    ])),
    all(is.na(replication_results$total_object_size_mb[
      replication_results$fit_status == "failed"
    ])),
    all(is.finite(brier_by_time$brier_score[
      replication_results$score_status[
        match(brier_by_time$branch_id, replication_results$branch_id)
      ] == "ok"
    ])),
    all(is.na(brier_by_time$brier_score[
      replication_results$score_status[
        match(brier_by_time$branch_id, replication_results$branch_id)
      ] != "ok"
    ]))
  )
  TRUE
}

write_csv_target <- function(x, path, validated) {
  stopifnot(isTRUE(validated))
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  data.table::fwrite(x, path, na = "NA")
  path
}

format_markdown_number <- function(x, digits) {
  ifelse(is.finite(x), formatC(x, format = "f", digits = digits), "NA")
}

write_markdown_table <- function(x, path, validated) {
  stopifnot(isTRUE(validated))
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  lines <- c(
    "| n | Learner | Knots | Successful fits | Fit seconds | Object MB | Brier |",
    "|--:|:--|:--|--:|--:|--:|--:|",
    sprintf(
      "| %d | %s | %s | %d/%d | %s | %s | %s |",
      x$sample_size,
      x$learner,
      x$knot_label,
      x$successful_fits,
      x$requested_replicates,
      format_markdown_number(x$mean_fit_elapsed_seconds, 2L),
      format_markdown_number(x$mean_object_size_mb, 2L),
      format_markdown_number(x$mean_brier_score, 6L)
    )
  )
  writeLines(lines, path)
  path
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
