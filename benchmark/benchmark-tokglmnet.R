# Reproducible construction, fitting, prediction, and memory benchmark.
# Requires bench: install.packages("bench")

library(poissonsuperlearner)
library(bench)

set.seed(20261216)
make_case <- function(n, p) {
  x <- replicate(p, rnorm(n), simplify = FALSE)
  names(x) <- paste0("x", seq_len(p))
  data <- as.data.frame(x)
  data$node <- factor(sample(paste0("n", 1:8), n, TRUE),
                      levels = paste0("n", 1:8))
  offset <- log(runif(n, 0.2, 2))
  y <- rpois(n, exp(-1 + 0.5 * (data$x1 >= 0) + offset))
  list(data = data, y = y, offset = offset,
       variables = c(names(x), "node"))
}

benchmark_case <- function(n, p, knots = c(10L, 5L), degree = 2L) {
  case <- make_case(n, p)
  learner <- Learner_hal(
    case$variables[-length(case$variables)], backend = "glmnet",
    cross_validation = FALSE, max_degree = degree,
    num_knots = knots, standardize = FALSE
  )
  construction <- bench::mark(
    matrix = learner$hal_basis(
      case$variables, data.table::as.data.table(case$data), degree, knots),
    tokens = poissonsuperlearner:::tokglmnet_basis(
      case$data, case$variables, degree, knots),
    iterations = 3, check = FALSE
  )
  matrix_basis <- learner$hal_basis(
    case$variables, data.table::as.data.table(case$data), degree, knots)
  tokens <- poissonsuperlearner:::tokglmnet_basis(
    case$data, case$variables, degree, knots)
  lambda <- exp(seq(log(0.1), log(0.01), length.out = 10L))
  fitting <- bench::mark(
    glmnet = glmnet::glmnet(
      matrix_basis$X, case$y, family = "poisson", offset = case$offset,
      lambda = lambda, standardize = FALSE),
    tokglmnet = tokglmnet(
      tokens, case$y, case$offset, lambda = lambda, standardize = FALSE),
    iterations = 3, check = FALSE
  )
  total <- bench::mark(
    matrix_glmnet = {
      basis <- learner$hal_basis(
        case$variables, data.table::as.data.table(case$data), degree, knots)
      glmnet::glmnet(
        basis$X, case$y, family = "poisson", offset = case$offset,
        lambda = lambda, standardize = FALSE)
    },
    tokens_tokglmnet = {
      basis <- poissonsuperlearner:::tokglmnet_basis(
        case$data, case$variables, degree, knots)
      tokglmnet(
        basis, case$y, case$offset, lambda = lambda, standardize = FALSE)
    },
    iterations = 3, check = FALSE
  )
  glm_fit <- glmnet::glmnet(
    matrix_basis$X, case$y, family = "poisson", offset = case$offset,
    lambda = lambda, standardize = FALSE)
  token_fit <- tokglmnet(
    tokens, case$y, case$offset, lambda = lambda, standardize = FALSE)
  prediction <- bench::mark(
    glmnet = predict(glm_fit, matrix_basis$X, newoffset = rep(0, n),
                     s = tail(lambda, 1), type = "response"),
    tokglmnet = predict(token_fit, case$data, newoffset = rep(0, n),
                        s = tail(lambda, 1), type = "response"),
    iterations = 5, check = FALSE
  )
  list(
    dimensions = c(n = n, variables = p, basis = tokens$ncol),
    construction = construction,
    fitting = fitting,
    total = total,
    prediction = prediction,
    representation_bytes = c(
      sparse_matrix = as.numeric(object.size(matrix_basis$X)),
      tokens_R = as.numeric(object.size(tokens)),
      tokens_native_index = tokens$native_index_bytes
    ),
    # peakRAM measures process peak rather than bench's cumulative allocation.
    # It is optional so that the core benchmark remains runnable with `bench`
    # alone.
    peak_memory = if (requireNamespace("peakRAM", quietly = TRUE)) {
      peakRAM::peakRAM(
        matrix_glmnet = {
          basis <- learner$hal_basis(
            case$variables, data.table::as.data.table(case$data), degree, knots)
          glmnet::glmnet(
            basis$X, case$y, family = "poisson", offset = case$offset,
            lambda = lambda, standardize = FALSE)
        },
        tokens_tokglmnet = {
          basis <- poissonsuperlearner:::tokglmnet_basis(
            case$data, case$variables, degree, knots)
          tokglmnet(
            basis, case$y, case$offset, lambda = lambda, standardize = FALSE)
        }
      )
    } else NULL
  )
}

results <- lapply(list(c(500L, 5L), c(2000L, 10L)), function(z) {
  benchmark_case(z[1L], z[2L])
})
print(results)
