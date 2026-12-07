test_that("Learner_hal validates and records its backend", {
  expect_identical(
    Learner_hal(covariates = "age", backend = "glmnet")$backend,
    "glmnet"
  )
  expect_identical(
    Learner_hal(covariates = "age", backend = "hal9001")$backend,
    "hal9001"
  )
  expect_error(
    Learner_hal(covariates = "age", backend = "not-a-backend"),
    "should be one of"
  )

  if (requireNamespace("picasso", quietly = TRUE)) {
    expect_identical(
      Learner_hal(covariates = "age", backend = "picasso")$backend,
      "picasso"
    )
  }
})

test_that("Learner_hal fits and predicts with each backend", {
  set.seed(1402)
  data <- simulateStenoT1(80, competing_risks = TRUE)
  nodes <- seq(1, 9, by = 2)
  backends <- c("glmnet", "hal9001")
  if (requireNamespace("picasso", quietly = TRUE)) {
    backends <- c(backends, "picasso")
  }

  for (backend in backends) {
    extra <- if (identical(backend, "picasso")) {
      list(standardize = FALSE)
    } else {
      list()
    }
    learner <- do.call(Learner_hal, c(list(
      covariates = c("sex", "age"),
      backend = backend,
      cross_validation = FALSE,
      max_degree = 2L,
      num_knots = c(3, 2),
      lambda = 0.05
    ), extra))

    fitted <- fit_learner(
      data, learner, nodes = nodes,
      status = "status_cvd", event_time = "time_cvd"
    )
    risk <- predictRisk(fitted, data[1:5, ], times = c(5, 9))

    expect_equal(dim(risk), c(5L, 2L), info = backend)
    expect_true(all(is.finite(risk)), info = backend)

    if (identical(backend, "hal9001")) {
      # Encoding metadata, rather than Learner_hal basis metadata, confirms
      # that fit_hal received raw encoded covariates and built its own basis.
      fit_meta <- get_psl_fit_meta(fitted$learner_fit[[1L]])
      expect_true("encoding" %in% names(fit_meta))
      expect_false("meta" %in% names(fit_meta))
    }
  }
})
