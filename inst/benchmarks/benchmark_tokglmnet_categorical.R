# Before/after benchmark for categorical token handling in tokglmnet.
#
# Run from the package root. The script loads the local source tree, creates
# deterministic data once, and compares full Learner_hal fits using identical
# lambda paths. Set TOKGLMNET_BENCHMARK_LABEL to distinguish implementations.

suppressPackageStartupMessages({
  library(data.table)
  library(prodlim)
  library(riskRegression)
  library(survival)
})
devtools::load_all(quiet = TRUE)

label <- Sys.getenv("TOKGLMNET_BENCHMARK_LABEL", "current")
output <- Sys.getenv(
  "TOKGLMNET_BENCHMARK_OUTPUT",
  file.path("benchmark", paste0("tokglmnet-categorical-", label, ".rds"))
)
repetitions <- as.integer(Sys.getenv("TOKGLMNET_BENCHMARK_REPETITIONS", "3"))
n <- as.integer(Sys.getenv("TOKGLMNET_BENCHMARK_N", "500"))
lambda <- exp(seq(log(0.1), log(0.01), length.out = 10L))

make_categorical_case <- function(n) {
  set.seed(20261221)
  out <- riskRegression::sampleData(
    n, outcome = "survival",
    formula = ~ f(X1, 2) + f(X2, -0.033), intercept = 0
  )
  out$C1 <- out$X1
  out$C2 <- out$X2
  out$C3 <- interaction(out$X1, out$X2, drop = TRUE)
  level_counts <- c(4L, 5L, 8L, 10L)
  sources <- c("X6", "X7", "X8", "X9")
  for (j in seq_along(level_counts)) {
    score <- out[[sources[j]]] + stats::rnorm(n, sd = 0.05)
    breaks <- unique(stats::quantile(
      score, seq(0, 1, length.out = level_counts[j] + 1L),
      type = 1, names = FALSE
    ))
    breaks[c(1L, length(breaks))] <- c(-Inf, Inf)
    out[[paste0("C", j + 3L)]] <- cut(score, breaks, include.lowest = TRUE)
  }
  out
}

make_steno_case <- function(n) {
  poissonsuperlearner::simulateStenoT1(
    n, seed = 20261222L, competing_risks = FALSE
  )
}

fit_once <- function(data, covariates, status, event_time, backend) {
  learner <- poissonsuperlearner::Learner_hal(
    covariates = covariates, backend = backend,
    cross_validation = FALSE, standardize = FALSE,
    max_degree = 2L, num_knots = c(10L, 5L),
    lambda = lambda, thresh = 1e-7, maxit = 100000L
  )
  timing <- system.time({
    fit <- poissonsuperlearner::fit_learner(
      data, learner, status = status, event_time = event_time,
      number_of_nodes = 5L
    )
  })
  failed <- any(vapply(
    fit$learner_fit, poissonsuperlearner:::is_failed_fit, logical(1L)
  ))
  if (failed) stop("A ", backend, " fit failed.")
  list(fit = fit, elapsed = unname(timing[["elapsed"]]))
}

benchmark_case <- function(name, data, covariates, status, event_time) {
  # Warm both code paths before recording timings.
  invisible(fit_once(data, covariates, status, event_time, "glmnet"))
  invisible(fit_once(data, covariates, status, event_time, "tokglmnet"))
  recorded <- lapply(seq_len(repetitions), function(repetition) {
    order <- if (repetition %% 2L) c("glmnet", "tokglmnet") else
      c("tokglmnet", "glmnet")
    setNames(lapply(order, function(backend) {
      fit_once(data, covariates, status, event_time, backend)
    }), order)
  })
  elapsed <- do.call(rbind, lapply(seq_along(recorded), function(i) {
    data.frame(
      case = name, repetition = i,
      backend = c("glmnet", "tokglmnet"),
      elapsed = vapply(
        c("glmnet", "tokglmnet"),
        function(backend) recorded[[i]][[backend]]$elapsed,
        numeric(1L)
      )
    )
  }))
  reference <- recorded[[length(recorded)]][["glmnet"]]$fit
  token <- recorded[[length(recorded)]][["tokglmnet"]]$fit
  times <- as.numeric(stats::quantile(
    data[[event_time]], c(0.25, 0.5, 0.75), names = FALSE
  ))
  reference_risk <- riskRegression::predictRisk(
    reference, newdata = data, times = times, cause = 1L
  )
  token_risk <- riskRegression::predictRisk(
    token, newdata = data, times = times, cause = 1L
  )
  Hist <- prodlim::Hist
  score_formula <- stats::as.formula(
    sprintf("Hist(%s, %s) ~ 1", event_time, status)
  )
  score <- riskRegression::Score(
    list(glmnet = reference, tokglmnet = token),
    formula = score_formula, data = data, times = times, cause = 1L,
    metrics = "brier", summary = "risk", conf.int = FALSE
  )
  token_model <- token$learner_fit[[1L]]
  diagnostics <- data.frame(
    case = name,
    max_risk_difference = max(abs(reference_risk - token_risk)),
    max_kkt = tail(token_model$max_kkt, 1L),
    tokglmnet_passes = token_model$npasses,
    token_index_bytes = token_model$tokens$native_index_bytes,
    solver_total_ms = sum(token_model$timing_ms[, "total"]),
    solver_curvature_ms = sum(token_model$timing_ms[, "curvature"]),
    solver_kkt_ms = sum(token_model$timing_ms[, "final_kkt"])
  )
  list(elapsed = elapsed, diagnostics = diagnostics,
       brier = as.data.frame(score$Brier$score))
}

categorical <- make_categorical_case(n)
steno <- make_steno_case(n)
cases <- list(
  categorical = benchmark_case(
    "categorical", categorical, paste0("C", 1:7), "event", "time"
  ),
  steno = benchmark_case(
    "steno", steno,
    c("sex", "age", "diabetes_duration", "value_SBP", "value_LDL",
      "value_HBA1C", "value_Smoking", "value_Motion",
      "value_Albuminuria", "eGFR"),
    "status_cvd", "time_cvd"
  )
)
result <- list(
  label = label, n = n, repetitions = repetitions, lambda = lambda,
  elapsed = do.call(rbind, lapply(cases, `[[`, "elapsed")),
  diagnostics = do.call(rbind, lapply(cases, `[[`, "diagnostics")),
  brier = lapply(cases, `[[`, "brier"),
  session_info = utils::sessionInfo()
)
dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
saveRDS(result, output)
print(aggregate(elapsed ~ case + backend, result$elapsed,
                function(x) c(median = median(x), min = min(x))))
print(result$diagnostics)
print(result$brier)
cat("Saved:", normalizePath(output, mustWork = FALSE), "\n")
