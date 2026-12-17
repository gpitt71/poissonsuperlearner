env_flag <- function(name, default = FALSE) {
  value <- tolower(Sys.getenv(name, if (default) "true" else "false"))
  if (!value %in% c("true", "false")) {
    stop(name, " must be true or false.")
  }
  identical(value, "true")
}

env_number <- function(name, default) {
  value <- suppressWarnings(as.numeric(Sys.getenv(name, as.character(default))))
  if (length(value) != 1L || is.na(value)) {
    stop(name, " must be numeric.")
  }
  value
}

env_integer <- function(name, default) {
  value <- env_number(name, default)
  if (!is.finite(value) || value < 1 || value != as.integer(value)) {
    stop(name, " must be a positive integer.")
  }
  as.integer(value)
}

benchmark_settings <- function() {
  smoke <- env_flag("HAL_FITTERS_SMOKE", FALSE)

  feature_sets <- list(
    C1 = c("sex", "age", "diabetes_duration"),
    C2 = c(
      "sex", "age", "diabetes_duration", "value_SBP", "value_LDL",
      "value_HBA1C", "value_Smoking", "value_Motion",
      "value_Albuminuria", "eGFR"
    )
  )

  list(
    sample_sizes = if (smoke) c(60L, 90L) else c(500L, 1000L, 1500L),
    replicates = if (smoke) 1:2 else 1:3,
    training_seed_base = 100000L,
    fitting_seed_base = 181100L,
    test_seed = 2L,
    test_size = if (smoke) 60L else 1000L,
    feature_sets = feature_sets,
    knot_sets = if (smoke) list(c(3L, 2L)) else list(c(10L, 5L), c(20L, 10L)),
    models = list(
      list(id = "glmnet_default", backend = "glmnet", arguments = list()),
      list(
        id = "glmnet_cheap",
        backend = "glmnet",
        arguments = list(lambda.min.ratio = 0.3, nlambda = 50L)
      ),
      list(
        id = "glmnet_picasso_settings",
        backend = "glmnet",
        arguments = list(
          lambda.min.ratio = 0.05,
          nlambda = 100L,
          maxit_prefit = 1000L
        )
      ),
      list(id = "hal9001", backend = "hal9001", arguments = list()),
      list(id = "picasso", backend = "picasso", arguments = list())
    ),
    cross_validation = !smoke,
    number_of_nodes = if (smoke) 3L else 5L,
    brier_times = if (smoke) c(1, 2) else 5,
    output_directory = if (smoke) "results-small-smoke" else "results-small"
  )
}

make_training_cases <- function(settings) {
  grid <- expand.grid(
    sample_size = settings$sample_sizes,
    replicate = settings$replicates,
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )

  lapply(seq_len(nrow(grid)), function(index) {
    sample_size <- as.integer(grid$sample_size[index])
    replicate <- as.integer(grid$replicate[index])
    list(
      sample_size = sample_size,
      replicate = replicate,
      training_seed = as.integer(
        settings$training_seed_base + sample_size * 10L + replicate
      )
    )
  })
}

make_model_cases <- function(settings) {
  cases <- list()
  index <- 0L
  for (feature_id in names(settings$feature_sets)) {
    for (knots in settings$knot_sets) {
      index <- index + 1L
      cases[[index]] <- list(
        feature_id = feature_id,
        covariates = unname(settings$feature_sets[[feature_id]]),
        num_knots = as.integer(knots),
        knots_id = paste(as.integer(knots), collapse = "-")
      )
    }
  }
  cases
}

simulate_training_data <- function(training_case) {
  set.seed(training_case$training_seed)
  list(
    sample_size = training_case$sample_size,
    replicate = training_case$replicate,
    training_seed = training_case$training_seed,
    data = poissonsuperlearner::simulateStenoT1(
      training_case$sample_size,
      competing_risks = TRUE
    )
  )
}

simulate_test_data <- function(settings) {
  set.seed(settings$test_seed)
  poissonsuperlearner::simulateStenoT1(
    settings$test_size,
    competing_risks = TRUE
  )
}

scenario_fields <- function(training_data, model_case) {
  data.frame(
    scenario_id = sprintf(
      "%s_n%d_rep%d_k%s",
      model_case$feature_id,
      training_data$sample_size,
      training_data$replicate,
      model_case$knots_id
    ),
    feature_set = model_case$feature_id,
    sample_size = training_data$sample_size,
    replicate = training_data$replicate,
    training_seed = training_data$training_seed,
    num_knots = model_case$knots_id,
    stringsAsFactors = FALSE
  )
}

make_learner <- function(model_spec, model_case, settings) {
  do.call(
    poissonsuperlearner::Learner_hal,
    c(
      list(
        covariates = model_case$covariates,
        backend = model_spec$backend,
        cross_validation = settings$cross_validation,
        num_knots = model_case$num_knots
      ),
      model_spec$arguments
    )
  )
}

failed_fit_reason <- function(fit) {
  if (inherits(fit, "psl_failed_fit") || inherits(fit, "psl_fit_stub")) {
    if (!is.null(fit$reason)) as.character(fit$reason) else "unknown fitting error"
  } else {
    NULL
  }
}

fit_one_model <- function(model_spec, training_data, model_case, settings) {
  learner <- tryCatch(
    make_learner(model_spec, model_case, settings),
    error = function(error) error
  )
  if (inherits(learner, "error")) {
    return(list(
      fit = NULL,
      timing = c(user.self = NA_real_, sys.self = NA_real_, elapsed = NA_real_),
      error = conditionMessage(learner),
      stage = "construct_learner"
    ))
  }

  # Reset to the same seed before each backend for a fair within-scenario fit.
  fitting_seed <- as.integer(
    settings$fitting_seed_base + training_data$sample_size * 10L +
      training_data$replicate
  )
  set.seed(fitting_seed)
  attempt <- NULL
  timing <- system.time({
    attempt <- tryCatch(
      poissonsuperlearner::fit_learner(
        data = training_data$data,
        learner = learner,
        number_of_nodes = settings$number_of_nodes,
        status = "status_cvd",
        event_time = "time_cvd"
      ),
      error = function(error) error
    )
  })
  timing <- unname(timing[c("user.self", "sys.self", "elapsed")])
  names(timing) <- c("user.self", "sys.self", "elapsed")

  if (inherits(attempt, "error")) {
    return(list(
      fit = NULL, timing = timing, error = conditionMessage(attempt),
      stage = "fit_learner"
    ))
  }
  reason <- failed_fit_reason(attempt)
  if (!is.null(reason)) {
    return(list(
      fit = NULL, timing = timing, error = reason, stage = "fit_learner"
    ))
  }

  list(fit = attempt, timing = timing, error = NULL, stage = NA_character_)
}

empty_failures <- function() {
  data.frame(
    scenario_id = character(), feature_set = character(), sample_size = integer(),
    replicate = integer(), training_seed = integer(), num_knots = character(),
    model = character(), backend = character(), stage = character(),
    reason = character(),
    stringsAsFactors = FALSE
  )
}

empty_brier <- function() {
  data.frame(
    scenario_id = character(), feature_set = character(), sample_size = integer(),
    replicate = integer(), training_seed = integer(), num_knots = character(),
    model = character(), backend = character(), evaluation_time = numeric(),
    brier_score = numeric(),
    stringsAsFactors = FALSE
  )
}

failure_row <- function(fields, model_spec, stage, reason) {
  cbind(
    fields,
    data.frame(
      model = model_spec$id,
      backend = model_spec$backend,
      stage = stage,
      reason = reason,
      stringsAsFactors = FALSE
    )
  )
}

extract_brier <- function(score, model_specs, expected_times, fields) {
  scores <- as.data.frame(score$Brier$score)
  model_column <- names(scores)[tolower(names(scores)) == "model"]
  brier_column <- names(scores)[tolower(names(scores)) == "brier"]
  time_column <- names(scores)[tolower(names(scores)) %in% c("times", "time")]
  if (length(model_column) != 1L || length(brier_column) != 1L ||
      length(time_column) != 1L) {
    stop("Unexpected Brier score table returned by riskRegression::Score().")
  }

  rows <- lapply(model_specs, function(model_spec) {
    selected <- scores[
      as.character(scores[[model_column]]) == model_spec$id,
      ,
      drop = FALSE
    ]
    if (nrow(selected) != length(expected_times)) {
      stop("Incomplete Brier scores for model ", model_spec$id, ".")
    }
    values <- data.frame(
      model = model_spec$id,
      backend = model_spec$backend,
      evaluation_time = as.numeric(selected[[time_column]]),
      brier_score = as.numeric(selected[[brier_column]]),
      stringsAsFactors = FALSE
    )
    values <- values[order(values$evaluation_time), , drop = FALSE]
    if (!setequal(values$evaluation_time, expected_times) ||
        any(!is.finite(values$brier_score))) {
      stop("Invalid Brier scores for model ", model_spec$id, ".")
    }
    cbind(fields[rep(1L, nrow(values)), , drop = FALSE], values)
  })
  do.call(rbind, rows)
}

score_fits <- function(fits, model_specs, test_data, settings, fields) {
  available <- !vapply(fits, is.null, logical(1))
  fits <- fits[available]
  model_specs <- model_specs[available]
  if (!length(fits)) {
    return(list(brier = empty_brier(), failures = empty_failures()))
  }

  Hist <- prodlim::Hist
  Surv <- survival::Surv
  score <- tryCatch(
    riskRegression::Score(
      object = fits,
      times = settings$brier_times,
      formula = Hist(time_cvd, status_cvd) ~ 1,
      data = test_data
    ),
    error = function(error) error
  )
  if (inherits(score, "error")) {
    failures <- do.call(rbind, lapply(model_specs, function(model_spec) {
      failure_row(fields, model_spec, "Score", conditionMessage(score))
    }))
    return(list(brier = empty_brier(), failures = failures))
  }

  brier <- tryCatch(
    extract_brier(score, model_specs, settings$brier_times, fields),
    error = function(error) error
  )
  if (inherits(brier, "error")) {
    failures <- do.call(rbind, lapply(model_specs, function(model_spec) {
      failure_row(fields, model_spec, "Score", conditionMessage(brier))
    }))
    return(list(brier = empty_brier(), failures = failures))
  }
  list(brier = brier, failures = empty_failures())
}

run_comparison_branch <- function(training_data, model_case, test_data, settings) {
  fields <- scenario_fields(training_data, model_case)
  cat("Starting granular comparison:", fields$scenario_id, "\n")

  model_ids <- vapply(settings$models, `[[`, character(1), "id")
  attempts <- setNames(lapply(settings$models, function(model_spec) {
    fit_one_model(model_spec, training_data, model_case, settings)
  }), model_ids)

  timing_matrix <- vapply(
    attempts,
    function(attempt) attempt$timing[c("user.self", "sys.self", "elapsed")],
    numeric(3)
  )
  timings <- do.call(rbind, lapply(settings$models, function(model_spec) {
    attempt <- attempts[[model_spec$id]]
    cbind(
      fields,
      data.frame(
        model = model_spec$id,
        backend = model_spec$backend,
        user_seconds = unname(attempt$timing[["user.self"]]),
        system_seconds = unname(attempt$timing[["sys.self"]]),
        elapsed_seconds = unname(attempt$timing[["elapsed"]]),
        fit_status = if (is.null(attempt$error)) "success" else "failure",
        stringsAsFactors = FALSE
      )
    )
  }))

  fit_failures <- do.call(rbind, lapply(settings$models, function(model_spec) {
    attempt <- attempts[[model_spec$id]]
    if (is.null(attempt$error)) return(NULL)
    failure_row(fields, model_spec, attempt$stage, attempt$error)
  }))
  if (is.null(fit_failures)) fit_failures <- empty_failures()

  fits <- setNames(lapply(attempts, `[[`, "fit"), model_ids)
  scored <- score_fits(fits, settings$models, test_data, settings, fields)
  failures <- rbind(fit_failures, scored$failures)
  rownames(timings) <- NULL
  rownames(failures) <- NULL
  rownames(scored$brier) <- NULL

  # Required end-of-run timing printout. Rows are user.self, sys.self, elapsed.
  print(data.frame(
    glmnet_default = timing_matrix[, "glmnet_default"],
    glmnet_cheap = timing_matrix[, "glmnet_cheap"],
    glmnet_picasso_settings = timing_matrix[, "glmnet_picasso_settings"],
    hal9001 = timing_matrix[, "hal9001"],
    picasso = timing_matrix[, "picasso"]
  ))

  list(timings = timings, brier = scored$brier, failures = failures)
}

combine_component <- function(results, component) {
  rows <- lapply(results, `[[`, component)
  rows <- Filter(function(x) nrow(x) > 0L, rows)
  if (!length(rows)) {
    if (identical(component, "brier")) return(empty_brier())
    if (identical(component, "failures")) return(empty_failures())
    stop("No timing results were produced.")
  }
  result <- do.call(rbind, rows)
  rownames(result) <- NULL
  result
}

summarise_results <- function(timings, brier) {
  keys <- c("feature_set", "sample_size", "num_knots", "model", "backend")
  groups <- unique(timings[keys])
  groups <- groups[do.call(order, groups), , drop = FALSE]

  attempted <- stats::aggregate(
    timings$scenario_id,
    timings[keys],
    length
  )
  names(attempted)[names(attempted) == "x"] <- "n_attempted_fits"
  result <- merge(groups, attempted, by = keys, all.x = TRUE, sort = TRUE)

  successful <- timings[timings$fit_status == "success", , drop = FALSE]
  if (nrow(successful)) {
    timing_summary <- stats::aggregate(
      successful$elapsed_seconds,
      successful[keys],
      function(x) c(mean = mean(x), sd = stats::sd(x), n = length(x))
    )
    timing_values <- as.matrix(timing_summary$x)
    timing_summary$x <- NULL
    timing_summary$mean_elapsed_seconds <- timing_values[, "mean"]
    timing_summary$sd_elapsed_seconds <- timing_values[, "sd"]
    timing_summary$n_successful_fits <- as.integer(timing_values[, "n"])
    result <- merge(result, timing_summary, by = keys, all.x = TRUE, sort = TRUE)
  } else {
    result$mean_elapsed_seconds <- NA_real_
    result$sd_elapsed_seconds <- NA_real_
    result$n_successful_fits <- 0L
  }
  result$n_successful_fits[is.na(result$n_successful_fits)] <- 0L

  if (!nrow(brier)) {
    result$mean_brier_score <- NA_real_
    return(result)
  }
  brier_summary <- stats::aggregate(
    brier$brier_score,
    brier[keys],
    mean
  )
  names(brier_summary)[names(brier_summary) == "x"] <- "mean_brier_score"
  merge(
    result,
    brier_summary,
    by = keys,
    all.x = TRUE,
    sort = TRUE
  )
}

validate_results <- function(timings, brier, failures, summary, settings) {
  expected_scenarios <- length(settings$sample_sizes) *
    length(settings$replicates) * length(settings$feature_sets) *
    length(settings$knot_sets)
  model_ids <- vapply(settings$models, `[[`, character(1), "id")
  expected_fits <- expected_scenarios * length(settings$models)
  expected_summary_rows <- length(settings$sample_sizes) *
    length(settings$feature_sets) * length(settings$knot_sets) *
    length(settings$models)
  timing_keys <- paste(timings$scenario_id, timings$model, sep = "::")
  brier_keys <- paste(
    brier$scenario_id, brier$model, brier$evaluation_time, sep = "::"
  )
  failure_keys <- paste(failures$scenario_id, failures$model, sep = "::")
  successful_keys <- timing_keys[timings$fit_status == "success"]
  scored_keys <- unique(paste(brier$scenario_id, brier$model, sep = "::"))

  stopifnot(
    nrow(timings) == expected_fits,
    length(unique(timings$scenario_id)) == expected_scenarios,
    !anyDuplicated(timing_keys),
    !anyDuplicated(brier_keys),
    all(timings$model %in% model_ids),
    all(timings$fit_status %in% c("success", "failure")),
    all(timings$sample_size %in% settings$sample_sizes),
    all(timings$replicate %in% settings$replicates),
    all(brier$evaluation_time %in% settings$brier_times),
    all(is.finite(brier$brier_score)),
    all(scored_keys %in% successful_keys),
    all(setdiff(successful_keys, scored_keys) %in% failure_keys),
    all(timing_keys[timings$fit_status == "failure"] %in% failure_keys),
    nrow(summary) == expected_summary_rows,
    all(summary$n_attempted_fits == length(settings$replicates)),
    all(summary$n_successful_fits <= summary$n_attempted_fits)
  )
  TRUE
}

write_csv_target <- function(x, path, validated) {
  stopifnot(isTRUE(validated))
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  data.table::fwrite(x, path)
  path
}

write_settings_target <- function(settings, path, validated) {
  stopifnot(isTRUE(validated))
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  dput(settings, file = path)
  path
}

write_session_info_target <- function(path, validated) {
  stopifnot(isTRUE(validated))
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), path)
  path
}
