# Reproducible first-pass comparison of Learner_hal_sgd and Learner_hal.
# Run after installing the package. Increase n/max_epochs for a substantive run.

library(poissonsuperlearner)
library(riskRegression)

set.seed(20261208)
n <- 300L
training <- riskRegression::sampleData(
  n, outcome = "competing.risks",
  formula = ~ f(X1, 2) + f(X2, -0.033), intercept = 0)
test <- riskRegression::sampleData(
  1000L, outcome = "competing.risks",
  formula = ~ f(X1, 2) + f(X2, -0.033), intercept = 0)

# Supplying one path ensures both optimizers see the same lambda values. Both
# learners use the package's HAL knot enumeration; test-hal-sgd.R checks every
# token support against Learner_hal's explicit sparse basis.
lambda <- exp(seq(log(0.12), log(0.012), length.out = 15L))
common <- list(
  covariates = c("X1", "X2"), cross_validation = FALSE,
  max_degree = 2L, num_knots = c(10L, 5L), lambda = lambda)

reference_learner <- do.call(Learner_hal, common)
sgd_learner <- do.call(Learner_hal_sgd, c(common, list(
  batch_size = 256L, learning_rate = NULL, learning_rate_decay = 0.01,
  max_epochs = 2000L, tol = 1e-4, seed = 1402L, kkt_every = 10L)))

reference_time <- system.time({
  reference <- fit_learner(
    training, reference_learner, status = "event", event_time = "time",
    number_of_nodes = 5L)
})
sgd_time <- system.time({
  sgd <- fit_learner(
    training, sgd_learner, status = "event", event_time = "time",
    number_of_nodes = 5L)
})

token_data_frame <- function(tokens) {
  values <- setNames(vector("list", length(tokens$vars)), tokens$vars)
  for (variable_index in seq_along(tokens$vars)) {
    variable <- tokens$vars[variable_index]
    levels <- tokens$levels_used[[variable]]
    if (length(levels)) {
      code <- tokens$cat_data[, variable_index]
      values[[variable]] <- factor(levels[code], levels = levels)
    } else {
      values[[variable]] <- tokens$numeric_data[, variable_index]
    }
  }
  as.data.frame(values)
}

diagnostics <- do.call(rbind, lapply(seq_along(sgd$learner_fit), function(cause) {
  fit <- sgd$learner_fit[[cause]]
  token_data <- token_data_frame(fit$tokens)
  explicit_basis <- vapply(seq_len(fit$tokens$ncol), function(column) {
    as.numeric(poissonsuperlearner:::hal3_token_indicator(
      fit$tokens, token_data, column))
  }, numeric(nrow(token_data)))
  reference_fit <- reference$learner_fit[[cause]]
  reference_objective <- vapply(fit$lambda, function(lambda_value) {
    coefficient <- as.numeric(stats::coef(reference_fit, s = lambda_value))
    eta <- as.numeric(
      fit$training_offset + coefficient[1L] +
        explicit_basis %*% coefficient[-1L])
    mean(exp(eta) - fit$training_response * eta) +
      lambda_value * sum(
        fit$effective_penalty_factor * abs(coefficient[-1L]))
  }, numeric(1L))
  data.frame(
    cause = cause, lambda = fit$lambda,
    sgd_objective = fit$objective,
    reference_objective = reference_objective,
    objective_gap = fit$objective - reference_objective,
    max_kkt = fit$max_kkt,
    epochs = fit$epochs, converged = fit$converged)
}))

# Brier scores are useful predictive diagnostics, but are reported alongside
# (and never used in place of) the full-gradient KKT diagnostics above.
score <- riskRegression::Score(
  object = list(Learner_hal = reference, Learner_hal_sgd = sgd),
  formula = prodlim::Hist(time, event) ~ 1, data = test,
  times = c(1, 2, 5), metrics = "brier")

comparison <- list(
  timing_seconds = rbind(
    Learner_hal = reference_time[c("user.self", "sys.self", "elapsed")],
    Learner_hal_sgd = sgd_time[c("user.self", "sys.self", "elapsed")]),
  fitted_object_bytes = c(
    Learner_hal = as.numeric(object.size(reference)),
    Learner_hal_sgd = as.numeric(object.size(sgd))),
  sgd_diagnostics = diagnostics,
  brier = score$Brier$score)

print(comparison)
