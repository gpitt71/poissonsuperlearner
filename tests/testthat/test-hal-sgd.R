make_hal_sgd_fixture <- function(n = 120L, seed = 883L) {
  set.seed(seed)
  data <- data.table::data.table(
    x1 = runif(n), x2 = runif(n),
    category = factor(sample(letters[1:3], n, TRUE)),
    node = factor(sample(paste0("n", 1:3), n, TRUE),
                  levels = paste0("n", 1:3)))
  variables <- c("x1", "x2", "category", "node")
  tokens <- hal3_tokens(data, variables, 2L, c(4L, 3L))
  matrix_basis <- Learner_hal(
    covariates = variables[-4L], cross_validation = FALSE,
    max_degree = 2L, num_knots = c(4L, 3L))$hal_basis(
      variables, data, 2L, c(4L, 3L))$X
  y <- rpois(n, exp(-1.2 + 0.6 * (data$x1 > 0.5)))
  offset <- log(runif(n, 0.5, 2))
  list(data = data, tokens = tokens, X = matrix_basis, y = y,
       offset = offset)
}

test_that("tokenized SGD basis and gradients equal explicit HAL calculations", {
  fixture <- make_hal_sgd_fixture()
  tokens <- fixture$tokens
  expect_equal(tokens$ncol, ncol(fixture$X))
  for (column in seq_len(ncol(fixture$X))) {
    expect_identical(
      which(hal3_token_indicator(tokens, fixture$data, column)),
      which(as.numeric(fixture$X[, column]) != 0))
  }

  set.seed(91)
  beta <- rnorm(tokens$ncol, sd = 0.04)
  intercept <- -0.2
  explicit_eta <- as.numeric(
    fixture$offset + intercept + fixture$X %*% beta)
  explicit_residual <- exp(explicit_eta) - fixture$y
  gradient <- hal_token_gradient_cpp(
    tokens$numeric_data, tokens$cat_data, tokens$token_offsets,
    tokens$token_var, tokens$token_kind, tokens$token_cut,
    tokens$token_level, fixture$y, fixture$offset, beta, intercept)
  expect_equal(
    gradient$gradient,
    as.numeric(Matrix::crossprod(fixture$X, explicit_residual)) /
      nrow(fixture$X),
    tolerance = 1e-11)
  expect_equal(gradient$intercept_gradient, mean(explicit_residual),
               tolerance = 1e-11)

  rows <- c(2L, 7L, 11L, 40L, 51L)
  batch <- hal_token_gradient_cpp(
    tokens$numeric_data, tokens$cat_data, tokens$token_offsets,
    tokens$token_var, tokens$token_kind, tokens$token_cut,
    tokens$token_level, fixture$y, fixture$offset, beta, intercept,
    rows = rows)
  expect_equal(
    batch$gradient,
    as.numeric(Matrix::crossprod(fixture$X[rows, , drop = FALSE],
                                 explicit_residual[rows])) / length(rows),
    tolerance = 1e-11)
})

test_that("full-batch proximal SGD approaches the glmnet Poisson objective", {
  skip_if_not_installed("glmnet")
  fixture <- make_hal_sgd_fixture(n = 100L, seed = 19L)
  lambda <- 0.04
  fit <- hal_sgd_fit_tokens(
    fixture$tokens, fixture$y, fixture$offset, lambda = lambda,
    penalty_factor = fixture$tokens$default_penalty_factor,
    standardize = TRUE, batch_size = nrow(fixture$X),
    learning_rate = 0.02, learning_rate_decay = 0,
    max_epochs = 5000L, tol = 2e-3, kkt_every = 10L, seed = 7L)
  reference <- glmnet::glmnet(
    fixture$X, fixture$y, family = "poisson", alpha = 1,
    lambda = lambda, offset = fixture$offset,
    penalty.factor = fixture$tokens$default_penalty_factor,
    intercept = TRUE, standardize = TRUE, thresh = 1e-11)
  theta <- as.numeric(stats::coef(reference, s = lambda))
  eta_reference <- as.numeric(
    fixture$offset + theta[1L] + fixture$X %*% theta[-1L])
  effective <- fit$effective_penalty_factor
  objective_reference <- mean(
    exp(eta_reference) - fixture$y * eta_reference) +
    lambda * sum(effective * abs(theta[-1L]))
  eta_sgd <- predict(
    fit, fixture$data, s = lambda, type = "link",
    newoffset = fixture$offset)
  expect_lt(abs(fit$objective[1L] - objective_reference), 5e-3)
  expect_lt(fit$max_kkt[1L], 1e-2)
  expect_lt(max(abs(eta_sgd - eta_reference)), 0.25)
  expect_lte(tail(fit$kkt_history[[1L]], 1L),
             fit$kkt_history[[1L]][1L])
})

test_that("automatic lambda paths are decreasing and logarithmically spaced", {
  fixture <- make_hal_sgd_fixture(n = 70L, seed = 121L)
  lambda <- hal_sgd_lambda_sequence(
    fixture$tokens, fixture$y, fixture$offset,
    penalty_factor = fixture$tokens$default_penalty_factor,
    standardize = TRUE, nlambda = 5L, lambda_min_ratio = 0.1,
    learning_rate = NULL, max_epochs = 1500L, tol = 5e-3,
    seed = 19L, kkt_every = 10L)
  expect_length(lambda, 5L)
  expect_true(all(is.finite(lambda)))
  expect_true(all(diff(lambda) < 0))
  expect_equal(lambda[5L] / lambda[1L], 0.1, tolerance = 1e-12)
  expect_equal(diff(log(lambda)), rep(diff(log(lambda))[1L], 4L),
               tolerance = 1e-12)
})

test_that("Learner_hal_sgd exposes reproducible optimization controls", {
  learner <- Learner_hal_sgd(
    covariates = c("age", "sex"), cross_validation = FALSE,
    batch_size = 32L, learning_rate = 0.03, max_epochs = 20L,
    seed = 41L)
  expect_s4_class(learner, "Learner_hal_sgd")
  expect_identical(learner$fit_arguments$batch_size, 32L)
  expect_equal(learner$fit_arguments$learning_rate, 0.03)
  expect_identical(learner$fit_arguments$seed, 41L)
})

test_that("Learner_hal_sgd fits competing-risks piecewise hazards", {
  skip_if_not_installed("riskRegression")
  set.seed(1402)
  data <- riskRegression::sampleData(
    45L, outcome = "competing.risks",
    formula = ~ f(X1, 2) + f(X2, -0.033), intercept = 0)
  learner <- Learner_hal_sgd(
    covariates = c("X1", "X2"), cross_validation = FALSE,
    max_degree = 2L, num_knots = c(3L, 2L), lambda = c(0.08, 0.04),
    batch_size = 512L, learning_rate = 0.02, learning_rate_decay = 0,
    max_epochs = 1000L, tol = 0.02, seed = 12L, kkt_every = 10L,
    standardize = FALSE)
  fit <- fit_learner(
    data, learner = learner, status = "event", event_time = "time",
    number_of_nodes = 3L)
  expect_s3_class(fit, "base_learner")
  expect_length(fit$learner_fit, 2L)
  expect_false(any(vapply(fit$learner_fit, is_failed_fit, logical(1L))))
  for (cause_fit in fit$learner_fit) {
    expect_s3_class(cause_fit, "hal_token_sgd_fit")
    expect_true(all(is.finite(cause_fit$objective)))
    expect_true(all(is.finite(cause_fit$max_kkt)))
  }
  prediction <- riskRegression::predictRisk(
    fit, newdata = data[1:4, ], times = stats::median(data$time), cause = 1L)
  expect_equal(dim(prediction), c(4L, 1L))
  expect_true(all(is.finite(prediction)))
})
