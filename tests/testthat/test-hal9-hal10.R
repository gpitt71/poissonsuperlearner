test_that("Learner_hal9 and Learner_hal10 retain the same HAL predictions", {
  skip_if_not_installed("picasso")
  set.seed(913)
  data <- simulateStenoT1(180, competing_risks = TRUE)
  arguments <- list(
    covariates = c("sex", "age", "value_SBP"),
    cross_validation = FALSE, num_knots = c(5, 3),
    standardize = FALSE,
    lambda = exp(seq(log(.1), log(.02), length.out = 5L))
  )
  fit9 <- fit_learner(
    data, do.call(Learner_hal9, arguments), nodes = seq(1, 10, by = 2),
    status = "status_cvd", event_time = "time_cvd"
  )
  fit10 <- fit_learner(
    data, do.call(Learner_hal10, arguments), nodes = seq(1, 10, by = 2),
    status = "status_cvd", event_time = "time_cvd"
  )
  risk9 <- predictRisk(fit9, data[1:20, ], times = c(5, 10))
  risk10 <- predictRisk(fit10, data[1:20, ], times = c(5, 10))
  expect_equal(risk10, risk9, tolerance = 1e-9)
  expect_identical(fit9$learner_fit[[1]]$alg, "actnewton-binary")
  expect_identical(fit10$learner_fit[[1]]$alg,
                   "actnewton-binary-grouped")
})
