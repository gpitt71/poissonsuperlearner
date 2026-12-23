test_that("token basis exactly matches Learner_hal column enumeration", {
  set.seed(11)
  n <- 80L
  data <- data.frame(
    x1 = rnorm(n),
    x2 = runif(n),
    group = factor(sample(c("a", "b", "c"), n, TRUE)),
    node = factor(sample(paste0("n", 1:4), n, TRUE),
                  levels = paste0("n", 1:4))
  )
  learner <- Learner_hal(
    c("x1", "x2", "group"), backend = "glmnet",
    cross_validation = FALSE, max_degree = 2L, num_knots = c(5, 3)
  )
  matrix_basis <- learner$hal_basis(
    c("x1", "x2", "group", "node"), data.table::as.data.table(data),
    2L, c(5, 3)
  )
  token_basis <- tokglmnet_basis(
    data, c("x1", "x2", "group", "node"), 2L, c(5, 3)
  )
  expect_identical(token_basis$colnames, matrix_basis$colnames)
  expect_equal(token_basis$ncol, ncol(matrix_basis$X))
  expect_false(any(vapply(token_basis, inherits, logical(1), "Matrix")))
})

test_that("categorical binary grids equal explicit HAL column sums", {
  set.seed(1121)
  n <- 120L
  data <- data.frame(
    c2 = factor(sample(letters[1:2], n, TRUE)),
    c4 = factor(sample(LETTERS[1:4], n, TRUE)),
    c7 = factor(sample(paste0("l", 1:7), n, TRUE)),
    node = factor(sample(paste0("n", 1:5), n, TRUE),
                  levels = paste0("n", 1:5))
  )
  variables <- names(data)
  learner <- Learner_hal(
    variables[-length(variables)], backend = "glmnet",
    cross_validation = FALSE, max_degree = 2L,
    num_knots = c(5L, 3L), standardize = FALSE
  )
  matrix_basis <- learner$hal_basis(
    variables, data.table::as.data.table(data), 2L, c(5L, 3L)
  )
  tokens <- tokglmnet_basis(data, variables, 2L, c(5L, 3L))
  weights <- runif(n, 0.1, 2)
  signal <- rnorm(n)
  sums <- hal_token_sums_cached_cpp(
    tokens$index, tokens$numeric_data, tokens$cat_data, weights, signal
  )
  explicit <- as.matrix(matrix_basis$X)
  expect_identical(tokens$colnames, matrix_basis$colnames)
  expect_equal(
    as.numeric(sums$curvature),
    as.numeric(crossprod(explicit, weights)) / n,
    tolerance = 1e-14
  )
  expect_equal(
    as.numeric(sums$gradient),
    as.numeric(crossprod(explicit, signal)) / n,
    tolerance = 1e-14
  )

  # A training fold can omit the highest factor levels from either axis.
  rows <- data$c2 != "b" & data$c4 != "d"
  fold <- tokglmnet_subset_basis(tokens, rows)
  sums <- hal_token_sums_cached_cpp(
    fold$index, fold$numeric_data, fold$cat_data, weights[rows], signal[rows]
  )
  expect_equal(
    as.numeric(sums$curvature),
    as.numeric(crossprod(explicit[rows, , drop = FALSE], weights[rows])) / sum(rows),
    tolerance = 1e-14
  )
  expect_equal(
    as.numeric(sums$gradient),
    as.numeric(crossprod(explicit[rows, , drop = FALSE], signal[rows])) / sum(rows),
    tolerance = 1e-14
  )
})

test_that("tokglmnet agrees with glmnet for a supplied weighted path", {
  skip_if_not_installed("glmnet")
  set.seed(12)
  n <- 150L
  data <- data.frame(
    x1 = rnorm(n),
    x2 = runif(n),
    group = factor(sample(c("a", "b", "c"), n, TRUE)),
    node = factor(sample(paste0("n", 1:4), n, TRUE),
                  levels = paste0("n", 1:4))
  )
  learner <- Learner_hal(
    c("x1", "x2", "group"), backend = "glmnet",
    cross_validation = FALSE, max_degree = 2L, num_knots = c(5, 3)
  )
  matrix_basis <- learner$hal_basis(
    c("x1", "x2", "group", "node"), data.table::as.data.table(data),
    2L, c(5, 3)
  )
  tokens <- tokglmnet_basis(
    data, c("x1", "x2", "group", "node"), 2L, c(5, 3)
  )
  offset <- log(runif(n, 0.25, 2))
  weights <- runif(n, 0.25, 2)
  y <- rpois(n, exp(-0.7 + 0.5 * (data$x1 > 0) -
                         0.3 * (data$group == "c") + offset))
  penalty <- tokens$default_penalty_factor
  lambda <- c(0.12, 0.06, 0.025)
  reference <- glmnet::glmnet(
    matrix_basis$X, y, family = "poisson", offset = offset,
    weights = weights, lambda = lambda, penalty.factor = penalty,
    intercept = TRUE, standardize = FALSE, thresh = 1e-9, maxit = 1e6
  )
  token_fit <- tokglmnet(
    tokens, y, offset, weights = weights, lambda = lambda,
    penalty.factor = penalty, intercept = TRUE, standardize = FALSE,
    thresh = 1e-9, maxit = 100000L
  )
  reference_link <- as.numeric(predict(
    reference, newx = matrix_basis$X, newoffset = offset,
    s = tail(lambda, 1), type = "link"
  ))
  token_link <- as.numeric(predict(
    token_fit, newdata = data, newoffset = offset,
    s = tail(lambda, 1), type = "link"
  ))
  expect_lt(max(abs(reference_link - token_link)), 1e-10)
  # This is the same residual attained by glmnet at the same `thresh`; KKT
  # residuals are not themselves bounded by the user convergence threshold.
  expect_lt(tail(token_fit$max_kkt, 1), 5e-6)
  expect_equal(token_fit$npasses, reference$npasses)
  expect_true(tail(token_fit$converged, 1))
})

test_that("tokglmnet recovers from an overflowing Poisson IRLS step", {
  data <- data.frame(group = factor(rep(c("baseline", "rare"), each = 10L)))
  rare <- data$group == "rare"
  offset <- ifelse(rare, -14, 0)
  y <- as.numeric(rare)
  lambda <- 0.05
  tokens <- tokglmnet_basis(data, "group", 1L, 2L)

  fit <- tokglmnet(tokens, y, offset, lambda = lambda, intercept = FALSE,
                   thresh = 1e-10)
  expected <- ifelse(rare, 1 - nrow(data) * lambda / sum(rare), 1)

  expect_identical(fit$jerr, 0L)
  expect_gt(fit$irls_backtracks[[1L]], 0L)
  expect_equal(
    as.numeric(predict(fit, newdata = data, type = "response", newoffset = offset)),
    expected, tolerance = 1e-5
  )
})

test_that("tokglmnet validates unsupported modes and creates an automatic path", {
  skip_if_not_installed("glmnet")
  data <- data.frame(x = seq_len(30), node = factor(rep(c("n1", "n2"), 15)))
  tokens <- tokglmnet_basis(data, c("x", "node"), 1L, 4L)
  y <- rep(c(0, 1, 0), 10)
  fit <- tokglmnet(
    tokens, y, rep(0, 30), nlambda = 6L,
    penalty.factor = tokens$default_penalty_factor,
    standardize = FALSE
  )
  expect_gte(length(fit$lambda), 5L)
  expect_lte(length(fit$lambda), 6L)
  expect_true(all(diff(fit$lambda) <= 0))

  learner <- Learner_hal("x", backend = "glmnet", cross_validation = FALSE,
                         max_degree = 1L, num_knots = 4L,
                         standardize = FALSE)
  matrix_basis <- learner$hal_basis(
    c("x", "node"), data.table::as.data.table(data), 1L, 4L
  )
  reference <- glmnet::glmnet(
    matrix_basis$X, y, family = "poisson", offset = rep(0, 30),
    nlambda = 6L, penalty.factor = tokens$default_penalty_factor,
    intercept = TRUE, standardize = FALSE
  )
  expect_equal(fit$lambda, reference$lambda, tolerance = 2e-6)

  fixed_lambda <- c(0.1, 0.03)
  no_intercept_reference <- glmnet::glmnet(
    matrix_basis$X, y, family = "poisson", offset = rep(0, 30),
    lambda = fixed_lambda, penalty.factor = tokens$default_penalty_factor,
    intercept = FALSE, standardize = FALSE, thresh = 1e-9
  )
  no_intercept_token <- tokglmnet(
    tokens, y, rep(0, 30), lambda = fixed_lambda,
    penalty.factor = tokens$default_penalty_factor,
    intercept = FALSE, standardize = FALSE, thresh = 1e-9
  )
  expect_equal(
    as.numeric(predict(no_intercept_token, newdata = data,
                       s = tail(fixed_lambda, 1), type = "link")),
    as.numeric(predict(no_intercept_reference, newx = matrix_basis$X,
                       newoffset = rep(0, 30), s = tail(fixed_lambda, 1),
                       type = "link")),
    tolerance = 1e-9
  )
  expect_equal(no_intercept_token$npasses, no_intercept_reference$npasses)
  expect_error(tokglmnet(tokens, y, rep(0, 30), standardize = TRUE),
               "does not yet support")
  expect_error(tokglmnet(tokens, y, rep(0, 30), alpha = 0.5), "Lasso")
  expect_s4_class(
    Learner_hal("x", backend = "tokglmnet", cross_validation = TRUE,
                standardize = FALSE),
    "Learner_hal"
  )
  expect_error(predict(fit, transform(data, node = "unseen")), "unseen level")
})

test_that("cv.tokglmnet agrees with cv.glmnet and passes path controls", {
  skip_if_not_installed("glmnet")
  set.seed(1201)
  n <- 90L
  data <- data.frame(
    x1 = rnorm(n),
    x2 = runif(n),
    node = factor(sample(paste0("n", 1:3), n, TRUE),
                  levels = paste0("n", 1:3))
  )
  learner <- Learner_hal(
    c("x1", "x2"), backend = "glmnet", cross_validation = FALSE,
    max_degree = 2L, num_knots = c(4L, 2L), standardize = FALSE
  )
  matrix_basis <- learner$hal_basis(
    c("x1", "x2", "node"), data.table::as.data.table(data),
    2L, c(4L, 2L)
  )
  tokens <- tokglmnet_basis(
    data, c("x1", "x2", "node"), 2L, c(4L, 2L)
  )
  offset <- log(runif(n, 0.4, 1.8))
  weights <- runif(n, 0.5, 2)
  y <- rpois(n, exp(-0.5 + 0.4 * (data$x1 > 0) + offset))
  foldid <- sample(rep(1:5, length.out = n))
  lambda <- c(0.12, 0.07, 0.04, 0.02)
  penalty <- tokens$default_penalty_factor

  reference <- glmnet::cv.glmnet(
    matrix_basis$X, y, family = "poisson", offset = offset,
    weights = weights, lambda = lambda, penalty.factor = penalty,
    intercept = TRUE, standardize = FALSE, foldid = foldid,
    type.measure = "deviance", grouped = TRUE, keep = TRUE,
    thresh = 1e-9, maxit = 100000L
  )
  token_fit <- cv.tokglmnet(
    tokens, y, offset = offset, weights = weights, lambda = lambda,
    penalty.factor = penalty, intercept = TRUE, standardize = FALSE,
    foldid = foldid, type.measure = "deviance", grouped = TRUE,
    keep = TRUE, thresh = 1e-9, maxit = 100000L
  )
  expect_equal(token_fit$lambda, reference$lambda, tolerance = 1e-12)
  expect_equal(token_fit$cvm, reference$cvm, tolerance = 2e-8)
  expect_equal(token_fit$cvsd, reference$cvsd, tolerance = 2e-8)
  expect_equal(token_fit$lambda.min, reference$lambda.min)
  expect_equal(token_fit$lambda.1se, reference$lambda.1se)
  expect_equal(token_fit$fit.preval, reference$fit.preval, tolerance = 2e-7,
               ignore_attr = TRUE)
  expect_equal(
    as.numeric(predict(token_fit, newdata = data[1:8, ],
                       newoffset = offset[1:8], s = "lambda.1se")),
    as.numeric(predict(reference, newx = matrix_basis$X[1:8, ],
                       newoffset = offset[1:8], s = "lambda.1se")),
    tolerance = 2e-7
  )

  automatic <- cv.tokglmnet(
    tokens, y, offset = offset, weights = weights,
    penalty.factor = penalty, intercept = TRUE, standardize = FALSE,
    foldid = foldid, nlambda = 8L, lambda.min.ratio = 0.15,
    thresh = 1e-8, control = list(fdev = 0, devmax = 1)
  )
  expect_length(automatic$lambda, 8L)
  expect_equal(
    tail(automatic$lambda, 1L) / automatic$lambda[1L],
    0.15, tolerance = 2e-6
  )
  expect_true(is.finite(automatic$lambda.min))
  expect_true(is.finite(automatic$lambda.1se))
})

test_that("Learner_hal tokglmnet fits and predicts competing risks", {
  skip_if_not_installed("riskRegression")
  set.seed(1403)
  data <- riskRegression::sampleData(
    55L, outcome = "competing.risks",
    formula = ~ f(X1, 2) + f(X2, -0.033), intercept = 0
  )
  learner <- Learner_hal(
    covariates = c("X1", "X2"), backend = "tokglmnet",
    cross_validation = FALSE, standardize = FALSE,
    max_degree = 2L, num_knots = c(4L, 2L),
    lambda = c(0.08, 0.04), thresh = 1e-8
  )
  fit <- fit_learner(
    data, learner = learner, status = "event", event_time = "time",
    number_of_nodes = 3L
  )
  expect_s3_class(fit, "base_learner")
  expect_length(fit$learner_fit, 2L)
  expect_false(any(vapply(fit$learner_fit, is_failed_fit, logical(1L))))
  expect_true(all(vapply(fit$learner_fit, inherits, logical(1L), "tokglmnet")))
  # Both cause fits must share the same token external pointer, demonstrating
  # that multi-cause preprocessing constructs the token representation once.
  expect_identical(fit$learner_fit[[1L]]$tokens$index,
                   fit$learner_fit[[2L]]$tokens$index)
  prediction <- riskRegression::predictRisk(
    fit, newdata = data[1:5, ], times = stats::median(data$time), cause = 1L
  )
  expect_equal(dim(prediction), c(5L, 1L))
  expect_true(all(is.finite(prediction)))

  cv_learner <- Learner_hal(
    covariates = c("X1", "X2"), backend = "tokglmnet",
    cross_validation = TRUE, standardize = FALSE,
    max_degree = 1L, num_knots = 3L,
    nfolds = 3L, nlambda = 6L, lambda.min.ratio = 0.2,
    thresh = 1e-8
  )
  cv_fit <- fit_learner(
    data, learner = cv_learner, status = "event", event_time = "time",
    number_of_nodes = 3L
  )
  expect_false(any(vapply(cv_fit$learner_fit, is_failed_fit, logical(1L))))
  expect_true(all(vapply(
    cv_fit$learner_fit, inherits, logical(1L), "cv.tokglmnet"
  )))
  expect_true(all(vapply(
    cv_fit$learner_fit,
    function(model) length(model$lambda) <= 6L &&
      is.finite(model$lambda.min) && is.finite(model$lambda.1se),
    logical(1L)
  )))
  cv_prediction <- riskRegression::predictRisk(
    cv_fit, newdata = data[1:5, ], times = stats::median(data$time), cause = 1L
  )
  expect_equal(dim(cv_prediction), c(5L, 1L))
  expect_true(all(is.finite(cv_prediction)))
})
