# End-to-end competing-risks validation for Learner_hal.
# Run after installing the package:
#   Rscript inst/validation/validate_tokglmnet_learner.R

library(poissonsuperlearner)
library(riskRegression)
library(data.table)
library(prodlim)
library(survival)

set.seed(20261217)
data <- riskRegression::sampleData(
  180L, outcome = "competing.risks",
  formula = ~ f(X1, 2) + f(X2, -0.033), intercept = 0
)
lambda <- c(0.1, 0.05, 0.02)
common <- list(
  covariates = c("X1", "X2"), max_degree = 2L,
  num_knots = c(6L, 3L), cross_validation = FALSE,
  standardize = FALSE, lambda = lambda, thresh = 1e-8
)
learner_glmnet <- do.call(Learner_hal, c(common, list(backend = "glmnet")))
learner_tokens <- do.call(Learner_hal, c(common, list(backend = "tokglmnet")))

fit_glmnet <- fit_learner(
  data, learner_glmnet, status = "event", event_time = "time",
  number_of_nodes = 6L
)
fit_tokens <- fit_learner(
  data, learner_tokens, status = "event", event_time = "time",
  number_of_nodes = 6L
)
stopifnot(!any(vapply(fit_tokens$learner_fit,
                      poissonsuperlearner:::is_failed_fit, logical(1))))

# Compare cause-specific hazards on every interval up to each subject's chosen
# terminal node. The learner prediction contract uses a zero prediction offset.
prediction_rows <- as.data.table(data[1:20, c("X1", "X2")])
prediction_rows[, node := max(fit_glmnet$data_info$nodes)]
hazard_differences <- numeric(length(fit_glmnet$learner_fit))
for (cause in seq_along(hazard_differences)) {
  hazard_glmnet <- fit_glmnet$model$private_predictor(
    fit_glmnet$learner_fit[[cause]], prediction_rows,
    fit_glmnet$data_info$nodes
  )
  hazard_tokens <- fit_tokens$model$private_predictor(
    fit_tokens$learner_fit[[cause]], prediction_rows,
    fit_tokens$data_info$nodes
  )
  hazard_differences[cause] <- max(abs(hazard_glmnet - hazard_tokens))
}

evaluation_times <- as.numeric(quantile(data$time, c(0.25, 0.5, 0.75)))
risk_glmnet <- predictRisk(
  fit_glmnet, newdata = data, times = evaluation_times, cause = 1L
)
risk_tokens <- predictRisk(
  fit_tokens, newdata = data, times = evaluation_times, cause = 1L
)
max_risk_difference <- max(abs(risk_glmnet - risk_tokens))

brier <- riskRegression::Score(
  list(glmnet = fit_glmnet, tokglmnet = fit_tokens),
  formula = Hist(time, event) ~ 1,
  data = data, times = evaluation_times, cause = 1L,
  metrics = "brier", summary = "risk", conf.int = FALSE
)
print(data.frame(
  cause = seq_along(hazard_differences),
  max_hazard_difference = hazard_differences
))
message(sprintf("maximum cumulative-incidence difference: %.6g",
                max_risk_difference))
print(brier$Brier$score)
stopifnot(max(hazard_differences) < 5e-3, max_risk_difference < 5e-3)
message("tokglmnet Learner_hal validation passed")
