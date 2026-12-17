# Reproducible numerical validation of tokglmnet against glmnet.
# Run after installing the package:
#   Rscript inst/validation/validate_tokglmnet.R

library(poissonsuperlearner)
library(glmnet)

set.seed(20261216)
n <- 400L
dat <- data.frame(
  continuous = rnorm(n),
  bounded = runif(n),
  category = factor(sample(c("a", "b", "c"), n, TRUE)),
  node = factor(sample(paste0("n", 1:5), n, TRUE),
                levels = paste0("n", 1:5))
)
variables <- c("continuous", "bounded", "category", "node")
learner <- Learner_hal(
  covariates = variables[-4L], backend = "glmnet",
  max_degree = 2L, num_knots = c(8L, 4L),
  cross_validation = FALSE, standardize = FALSE
)
matrix_basis <- learner$hal_basis(
  variables, data.table::as.data.table(dat), 2L, c(8L, 4L)
)
tokens <- poissonsuperlearner:::tokglmnet_basis(
  dat, variables, 2L, c(8L, 4L)
)
stopifnot(identical(matrix_basis$colnames, tokens$colnames))

offset <- log(runif(n, 0.1, 3))
weights <- runif(n, 0.2, 2)
y <- rpois(n, exp(-1 + 0.6 * (dat$continuous >= 0) -
                       0.4 * (dat$category == "c") + offset))
lambda <- c(0.15, 0.08, 0.04, 0.02)

run_case <- function(penalize_node, intercept, use_weights) {
  penalty <- if (penalize_node) rep(1, tokens$ncol) else
    tokens$default_penalty_factor
  case_weights <- if (use_weights) weights else rep(1, n)
  reference <- glmnet(
    matrix_basis$X, y, family = "poisson", offset = offset,
    weights = case_weights, lambda = lambda, penalty.factor = penalty,
    intercept = intercept, standardize = FALSE,
    thresh = 1e-10, maxit = 1e6
  )
  candidate <- tokglmnet(
    tokens, y, offset, weights = case_weights, lambda = lambda,
    penalty.factor = penalty, intercept = intercept, standardize = FALSE,
    thresh = 1e-9, maxit = 100000L
  )
  link_reference <- as.numeric(predict(
    reference, matrix_basis$X, newoffset = offset,
    s = tail(lambda, 1), type = "link"
  ))
  link_candidate <- as.numeric(predict(
    candidate, dat, newoffset = offset,
    s = tail(lambda, 1), type = "link"
  ))
  data.frame(
    penalize_node = penalize_node,
    intercept = intercept,
    weighted = use_weights,
    max_link_difference = max(abs(link_reference - link_candidate)),
    max_kkt_violation = tail(candidate$max_kkt, 1),
    objective = tail(candidate$objective, 1),
    deviance = tail(candidate$deviance, 1),
    converged = tail(candidate$converged, 1)
  )
}

results <- do.call(rbind, list(
  run_case(FALSE, TRUE, FALSE),
  run_case(TRUE, TRUE, TRUE),
  run_case(TRUE, FALSE, TRUE)
))
print(results)
stopifnot(all(results$converged),
          max(results$max_link_difference) < 5e-4,
          max(results$max_kkt_violation) < 5e-7)

automatic <- tokglmnet(
  tokens, y, offset, weights = weights,
  penalty.factor = tokens$default_penalty_factor,
  nlambda = 25L, standardize = FALSE
)
automatic_reference <- glmnet(
  matrix_basis$X, y, family = "poisson", offset = offset, weights = weights,
  penalty.factor = tokens$default_penalty_factor, nlambda = 25L,
  lambda.min.ratio = 1e-4, intercept = TRUE, standardize = FALSE
)
message(sprintf("automatic lambda_max: tokglmnet=%.12g glmnet=%.12g ratio=%.12g",
                automatic$lambda[1L], automatic_reference$lambda[1L],
                automatic$lambda[1L] / automatic_reference$lambda[1L]))
stopifnot(length(automatic$lambda) >= 5L,
          length(automatic$lambda) <= 25L,
          all(diff(automatic$lambda) <= 0),
          all(automatic$strong_kkt_reentries >= 0),
          abs(automatic$lambda[1L] / automatic_reference$lambda[1L] - 1) < 2e-5)
message("tokglmnet numerical validation passed")
