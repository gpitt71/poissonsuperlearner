# Tokenized proximal-SGD support for Learner_hal_sgd.  The token dictionary and
# cached full-data index are provided by the recovered hal3 implementation in
# R/hal_token_irls.R; mini-batches are evaluated directly by the native solver.

hal_sgd_effective_penalty <- function(tokens, penalty_factor = NULL,
                                      intercept = TRUE,
                                      rescale_penalty_factor = TRUE,
                                      standardize = TRUE) {
  p <- tokens$ncol
  if (is.null(penalty_factor)) penalty_factor <- rep(1, p)
  penalty_factor <- as.numeric(penalty_factor)
  if (length(penalty_factor) != p || any(!is.finite(penalty_factor)) ||
      any(penalty_factor < 0)) {
    stop("Invalid `penalty_factor`.", call. = FALSE)
  }
  if (!any(penalty_factor > 0))
    stop("At least one penalty factor must be positive.", call. = FALSE)

  penalty_scale <- if (isTRUE(rescale_penalty_factor))
    p / sum(penalty_factor) else 1
  column_scale <- rep(1, p)
  if (isTRUE(standardize)) {
    n <- nrow(tokens$numeric_data)
    prevalence <- hal_token_sums_cached_cpp(
      tokens$index, tokens$numeric_data, tokens$cat_data,
      rep(1, n), rep(0, n))$curvature
    column_scale <- if (isTRUE(intercept)) {
      sqrt(pmax(0, prevalence - prevalence^2))
    } else {
      sqrt(pmax(0, prevalence))
    }
  }
  list(
    effective = penalty_factor * penalty_scale * column_scale,
    penalty_factor = penalty_factor,
    penalty_factor_scale = penalty_scale,
    column_scale = column_scale
  )
}

.hal_sgd_native <- function(tokens, y, offset, lambda, effective_penalty,
                            intercept, batch_size, learning_rate,
                            learning_rate_decay, max_epochs, tol, seed,
                            kkt_every, max_eta, max_gradient_norm) {
  hal_token_sgd_cpp(
    tokens$numeric_data, tokens$cat_data, tokens$token_offsets,
    tokens$token_var, tokens$token_kind, tokens$token_cut,
    tokens$token_level, as.numeric(y), as.numeric(offset),
    as.numeric(lambda), as.numeric(effective_penalty), isTRUE(intercept),
    as.integer(batch_size),
    if (is.null(learning_rate)) NA_real_ else as.numeric(learning_rate),
    as.numeric(learning_rate_decay), as.integer(max_epochs), as.numeric(tol),
    as.integer(seed), as.integer(kkt_every), as.numeric(max_eta),
    as.numeric(max_gradient_norm)
  )
}

hal_sgd_lambda_sequence <- function(tokens, y, offset,
                                    penalty_factor = NULL,
                                    intercept = TRUE,
                                    rescale_penalty_factor = TRUE,
                                    standardize = TRUE,
                                    nlambda = 100L,
                                    lambda_min_ratio = NULL,
                                    learning_rate = NULL,
                                    max_epochs = 1000L,
                                    tol = 1e-4,
                                    seed = 1L,
                                    kkt_every = 5L,
                                    max_eta = 30,
                                    max_gradient_norm = 1e4) {
  n <- nrow(tokens$numeric_data)
  penalty <- hal_sgd_effective_penalty(
    tokens, penalty_factor, intercept, rescale_penalty_factor, standardize)
  penalized <- penalty$effective > 0
  p_penalized <- sum(penalized)
  if (!p_penalized) stop("No penalized token columns.", call. = FALSE)
  if (length(nlambda) != 1L || is.na(nlambda) || nlambda < 1L ||
      nlambda != as.integer(nlambda))
    stop("`nlambda` must be one positive integer.", call. = FALSE)
  nlambda <- as.integer(nlambda)
  if (is.null(lambda_min_ratio))
    lambda_min_ratio <- if (n >= p_penalized) 1e-4 else 1e-2
  if (length(lambda_min_ratio) != 1L || !is.finite(lambda_min_ratio) ||
      lambda_min_ratio <= 0 || lambda_min_ratio > 1)
    stop("`lambda_min_ratio` must be in (0, 1].", call. = FALSE)

  # A full-batch proximal fit at an effectively infinite lambda estimates the
  # intercept and all zero-penalty columns while keeping penalized columns zero.
  null_fit <- .hal_sgd_native(
    tokens, y, offset, lambda = 1e30,
    effective_penalty = penalty$effective, intercept = intercept,
    batch_size = n, learning_rate = learning_rate,
    learning_rate_decay = 0, max_epochs = max_epochs, tol = tol,
    seed = seed, kkt_every = kkt_every, max_eta = max_eta,
    max_gradient_norm = max_gradient_norm)
  if (!isTRUE(null_fit$converged[1L])) {
    warning(sprintf(
      "The unpenalized null fit did not meet the KKT tolerance (maximum violation %.3g).",
      null_fit$max_kkt[1L]), call. = FALSE)
  }
  score <- hal_token_score_cpp(
    tokens$index, tokens$numeric_data, tokens$cat_data, as.numeric(y),
    as.numeric(offset), null_fit$beta[, 1L], null_fit$a0[1L])
  lambda_max <- max(abs(score[penalized]) / penalty$effective[penalized])
  if (!is.finite(lambda_max))
    stop("Could not calculate a finite `lambda_max`.", call. = FALSE)
  if (lambda_max <= sqrt(.Machine$double.eps)) return(rep(0, nlambda))
  if (nlambda == 1L) return(lambda_max)
  exp(seq(log(lambda_max), log(lambda_max * lambda_min_ratio),
          length.out = nlambda))
}

#' Fit a tokenized Poisson HAL model by proximal mini-batch SGD
#'
#' This low-level fitter uses the token dictionary produced by `hal3_tokens()`
#' and never constructs a HAL design matrix. The reported objective is the
#' average Poisson negative log-likelihood plus the L1 penalty.
#'
#' @keywords internal
hal_sgd_fit_tokens <- function(tokens, y, offset, lambda = NULL,
                               penalty_factor = NULL, intercept = TRUE,
                               standardize = TRUE,
                               rescale_penalty_factor = TRUE,
                               nlambda = 100L,
                               lambda_min_ratio = NULL,
                               batch_size = 256L,
                               learning_rate = NULL,
                               learning_rate_decay = 0.01,
                               max_epochs = 1000L,
                               tol = 1e-4,
                               seed = 1L,
                               kkt_every = 5L,
                               max_eta = 30,
                               max_gradient_norm = 1e4) {
  n <- nrow(tokens$numeric_data)
  if (length(y) != n || length(offset) != n)
    stop("Mismatched response or offset length.", call. = FALSE)
  penalty <- hal_sgd_effective_penalty(
    tokens, penalty_factor, intercept, rescale_penalty_factor, standardize)
  if (is.null(lambda) || !length(lambda)) {
    lambda <- hal_sgd_lambda_sequence(
      tokens, y, offset, penalty_factor, intercept,
      rescale_penalty_factor, standardize, nlambda, lambda_min_ratio,
      learning_rate, max_epochs, tol, seed, kkt_every, max_eta,
      max_gradient_norm)
  }
  fit <- .hal_sgd_native(
    tokens, y, offset, lambda, penalty$effective, intercept, batch_size,
    learning_rate, learning_rate_decay, max_epochs, tol, seed, kkt_every,
    max_eta, max_gradient_norm)
  rownames(fit$beta) <- tokens$colnames
  colnames(fit$beta) <- format(fit$lambda, digits = 10L)
  fit$tokens <- tokens
  fit$standardize <- isTRUE(standardize)
  fit$penalty_factor <- penalty$penalty_factor
  fit$penalty_factor_scale <- penalty$penalty_factor_scale
  fit$column_scale <- penalty$column_scale
  fit$effective_penalty_factor <- penalty$effective
  # Retained to make objective/KKT validation reproducible without rebuilding
  # the compressed competing-risks outcome outside the learner.
  fit$training_response <- as.numeric(y)
  fit$training_offset <- as.numeric(offset)
  fit$selected_lambda <- tail(fit$lambda, 1L)
  class(fit) <- "hal_token_sgd_fit"
  fit
}

.hal_sgd_lambda_index <- function(object, s = NULL) {
  if (is.character(s)) {
    if (length(s) != 1L || is.null(object[[s]]))
      stop("Unknown lambda selector.", call. = FALSE)
    s <- object[[s]]
  }
  if (is.null(s)) s <- object$selected_lambda
  if (length(s) != 1L || !is.finite(s))
    stop("`s` must select one finite lambda.", call. = FALSE)
  which.min(abs(object$lambda - as.numeric(s)))
}

#' @export
coef.hal_token_sgd_fit <- function(object, s = NULL, ...) {
  index <- .hal_sgd_lambda_index(object, s)
  out <- rbind(`(Intercept)` = object$a0[index],
               object$beta[, index, drop = FALSE])
  colnames(out) <- format(object$lambda[index], digits = 10L)
  out
}

#' @export
predict.hal_token_sgd_fit <- function(object, newdata, s = NULL,
                                      type = c("response", "link"),
                                      newoffset = NULL, ...) {
  type <- match.arg(type)
  index <- .hal_sgd_lambda_index(object, s)
  eta <- rep(object$a0[index], nrow(newdata))
  nonzero <- which(object$beta[, index] != 0)
  for (column in nonzero) {
    support <- hal3_token_indicator(object$tokens, newdata, column)
    eta[support] <- eta[support] + object$beta[column, index]
  }
  if (!is.null(newoffset)) {
    if (length(newoffset) != nrow(newdata))
      stop("`newoffset` has the wrong length.", call. = FALSE)
    eta <- eta + as.numeric(newoffset)
  }
  if (type == "response") exp(pmin(eta, 30)) else eta
}

hal_sgd_subset_tokens <- function(tokens, rows) {
  out <- tokens
  out$numeric_data <- tokens$numeric_data[rows, , drop = FALSE]
  out$cat_data <- tokens$cat_data[rows, , drop = FALSE]
  out$index <- hal_token_index_cpp(
    out$numeric_data, out$cat_data, out$token_offsets, out$token_var,
    out$token_kind, out$token_cut, out$token_level)
  out$native_index_bytes <- hal_token_index_bytes_cpp(out$index)
  out
}

cv_hal_sgd_fit_tokens <- function(tokens, data, y, offset, lambda = NULL,
                                  penalty_factor = NULL, intercept = TRUE,
                                  nfolds = 5L, foldid = NULL, seed = 1L, ...) {
  n <- nrow(tokens$numeric_data)
  if (nrow(data) != n || length(y) != n || length(offset) != n)
    stop("Mismatched cross-validation dimensions.", call. = FALSE)
  if (length(nfolds) != 1L || is.na(nfolds) || nfolds < 2L || nfolds > n ||
      nfolds != as.integer(nfolds))
    stop("`nfolds` must be between 2 and the sample size.", call. = FALSE)
  nfolds <- as.integer(nfolds)
  if (is.null(foldid)) {
    set.seed(seed)
    foldid <- sample(rep(seq_len(nfolds), length.out = n))
  }
  foldid <- as.integer(foldid)
  if (length(foldid) != n || !setequal(unique(foldid), seq_len(nfolds)))
    stop("`foldid` must use every requested fold.", call. = FALSE)

  full <- hal_sgd_fit_tokens(
    tokens, y, offset, lambda, penalty_factor, intercept, seed = seed, ...)
  cvraw <- matrix(NA_real_, nfolds, length(full$lambda))
  for (fold in seq_len(nfolds)) {
    training <- foldid != fold
    fold_tokens <- hal_sgd_subset_tokens(tokens, training)
    fit <- hal_sgd_fit_tokens(
      fold_tokens, y[training], offset[training], full$lambda,
      penalty_factor, intercept, seed = seed + fold, ...)
    validation <- which(!training)
    for (lambda_index in seq_along(full$lambda)) {
      mu <- predict(
        fit, data[validation, , drop = FALSE], s = full$lambda[lambda_index],
        type = "response", newoffset = offset[validation])
      cvraw[fold, lambda_index] <- mean(
        mu - y[validation] * log(pmax(mu, .Machine$double.xmin)))
    }
  }
  full$cvm <- colMeans(cvraw)
  full$cvsd <- apply(cvraw, 2L, stats::sd) / sqrt(nfolds)
  best <- which.min(full$cvm)
  eligible <- which(full$cvm <= full$cvm[best] + full$cvsd[best])
  full$lambda.min <- full$lambda[best]
  full$lambda.1se <- max(full$lambda[eligible])
  full$selected_lambda <- full$lambda.min
  full$foldid <- foldid
  full$cvraw <- cvraw
  class(full) <- c("cv_hal_token_sgd_fit", "hal_token_sgd_fit")
  full
}

hal_sgd_prepare_training_data <- function(data, basic_covariates, causes,
                                          grid_nodes) {
  needed <- unique(c(basic_covariates, "node", "tij", "deltaij"))
  terminal <- data.table::copy(data[, .SD, .SDcols = needed])
  if (length(basic_covariates)) {
    key <- unique(terminal[, .SD, .SDcols = basic_covariates])
    key[, gid := .I]
    terminal <- key[terminal, on = basic_covariates]
  } else {
    key <- data.table::data.table(gid = 1L)
    terminal[, gid := 1L]
  }
  terminal <- terminal[!is.na(gid) & !is.na(node) & is.finite(tij)]
  terminal[, node_ix := match(node, grid_nodes)]
  if (anyNA(terminal$node_ix)) stop("Training node is not in `grid_nodes`.")
  events <- terminal[deltaij %in% causes, .N, by = .(gid, node_ix, deltaij)]
  skeleton <- terminal[, .(tij = sum(tij), N_terminal = .N),
                       by = .(gid, node, node_ix)]
  data.table::setorder(skeleton, gid, node_ix)
  skeleton[, deltaij := 0]
  expanded <- data.table::as.data.table(expand_terminal_grouped_cpp(
    skeleton$gid, skeleton$node_ix, skeleton$tij, skeleton$deltaij,
    skeleton$N_terminal, c(diff(grid_nodes), 1)))
  expanded <- key[expanded, on = "gid"]
  data.table::setorder(expanded, gid, node_ix)
  expanded[, node := factor(
    node_ix, levels = seq_along(grid_nodes),
    labels = paste0("n", seq_along(grid_nodes)))]
  if (any(!is.finite(expanded$tij) | expanded$tij <= 0))
    stop("Learner_hal_sgd requires finite, positive aggregated exposure.")

  index <- expanded[, .(gid, node_ix)]
  wide <- if (nrow(events)) {
    data.table::dcast(events, gid + node_ix ~ deltaij,
                      value.var = "N", fill = 0L)
  } else unique(index)
  cause_names <- as.character(causes)
  missing <- setdiff(cause_names, names(wide))
  if (length(missing)) wide[, (missing) := 0L]
  wide <- wide[index, on = .(gid, node_ix)]
  y <- as.matrix(wide[, ..cause_names])
  y[is.na(y)] <- 0
  list(data = expanded, y = y)
}

#' Tokenized HAL learner fitted by proximal stochastic gradient descent
#'
#' `Learner_hal_sgd` fits the same zero-order HAL basis used by [Learner_hal()],
#' but stores the basis as compact threshold/category tokens and optimizes the
#' L1-penalized Poisson objective with shuffled mini-batch proximal SGD. Node
#' main effects and the intercept are unpenalized by default. Ordinary
#' cross-validation selects lambda when `cross_validation = TRUE`.
#'
#' @param covariates Character vector of covariates used in the HAL basis.
#' @param intercept Include an unpenalized intercept.
#' @param cross_validation Use ordinary cross-validation to select lambda.
#' @param max_degree Maximum HAL interaction degree.
#' @param num_knots Number of primitive knots by interaction order.
#' @param maxit_prefit Retained for compatibility with [Learner_hal()]; unused.
#' @param penalize_node_main_effects Penalize time-node main effects when `TRUE`.
#' @param standardize Apply the penalty equivalent to glmnet standardization
#'   while retaining the original binary token coordinates.
#' @param nlambda Number of automatically generated lambda values.
#' @param lambda_min_ratio Ratio of the smallest to largest automatic lambda.
#' @param lambda Optional explicit decreasing lambda sequence.
#' @param batch_size Mini-batch size.
#' @param learning_rate Positive initial learning rate, or `NULL` for an
#'   automatic conservative curvature-based value.
#' @param learning_rate_decay Nonnegative inverse-time decay parameter.
#' @param max_epochs Maximum epochs at each lambda.
#' @param tol Full-gradient KKT tolerance.
#' @param seed Seed used for fold construction and C++ mini-batch shuffling.
#' @param nfolds Number of ordinary cross-validation folds.
#' @param kkt_every Number of epochs between full-gradient KKT checks.
#' @param ... Additional low-level safeguards passed to the solver.
#' @return An initialized `Learner_hal_sgd` reference-class object.
#' @export Learner_hal_sgd
#' @exportClass Learner_hal_sgd
Learner_hal_sgd <- methods::setRefClass(
  "Learner_hal_sgd",
  contains = "Learner_hal",
  methods = list(
    initialize = function(covariates = NA_character_, intercept = TRUE,
                          cross_validation = TRUE, max_degree = 2L,
                          num_knots = c(10L, 5L), maxit_prefit = NA_real_,
                          penalize_node_main_effects = FALSE,
                          standardize = TRUE, nlambda = 100L,
                          lambda_min_ratio = NULL, lambda = NULL,
                          batch_size = 256L, learning_rate = NULL,
                          learning_rate_decay = 0.01,
                          max_epochs = 1000L, tol = 1e-4, seed = 1L,
                          nfolds = 5L, kkt_every = 5L, ...) {
      callSuper(
        covariates = covariates, intercept = intercept,
        cross_validation = cross_validation, max_degree = max_degree,
        maxit_prefit = maxit_prefit,
        penalize_node_main_effects = penalize_node_main_effects,
        num_knots = num_knots, backend = "glmnet")
      .self$fit_arguments <- c(list(
        standardize = isTRUE(standardize), nlambda = nlambda,
        lambda_min_ratio = lambda_min_ratio, lambda = lambda,
        batch_size = batch_size, learning_rate = learning_rate,
        learning_rate_decay = learning_rate_decay, max_epochs = max_epochs,
        tol = tol, seed = seed, nfolds = nfolds, kkt_every = kkt_every
      ), list(...))
    },

    private_fit = function(data, cause, grid_nodes, ...) {
      .self$private_fit_all_causes(
        data, causes = cause, grid_nodes = grid_nodes, ...)[[1L]]
    },

    private_fit_all_causes = function(data, causes, grid_nodes, ...) {
      tryCatch({
        prep <- hal_sgd_prepare_training_data(
          data, .self$basic_covariates, causes, grid_nodes)
        tokens <- hal3_tokens(
          prep$data, c(.self$basic_covariates, "node"),
          .self$max_degree, .self$num_knots)
        penalty_factor <- if (.self$penalize_node_main_effects)
          rep(1, tokens$ncol) else tokens$default_penalty_factor
        arguments <- .self$fit_arguments
        nfolds <- arguments$nfolds
        arguments$nfolds <- NULL
        output <- setNames(vector("list", length(causes)), as.character(causes))
        for (cause_index in seq_along(causes)) {
          common <- c(list(
            tokens = tokens, y = prep$y[, cause_index],
            offset = log(prep$data$tij), penalty_factor = penalty_factor,
            intercept = .self$intercept), arguments)
          if (.self$cross_validation) {
            fit <- do.call(cv_hal_sgd_fit_tokens, c(list(
              data = prep$data, nfolds = nfolds), common))
            .self$lambda_opt <- fit$lambda.min
          } else {
            fit <- do.call(hal_sgd_fit_tokens, common)
          }
          output[[cause_index]] <- fit
        }
        output
      }, error = function(error) {
        setNames(rep(list(make_failed_fit(conditionMessage(error))),
                     length(causes)), as.character(causes))
      })
    },

    private_predictor = function(model, newdata, grid_nodes, ...) {
      terminal_index <- match(newdata$node, grid_nodes)
      if (anyNA(terminal_index)) stop("Unexpected prediction time node.")
      if (is_failed_fit(model)) return(rep(NA_real_, sum(terminal_index)))
      expanded <- newdata[rep(seq_len(nrow(newdata)), times = terminal_index)]
      expanded$node <- factor(
        sequence(terminal_index), levels = seq_along(grid_nodes),
        labels = paste0("n", seq_along(grid_nodes)))
      dots <- list(...)
      selected <- dots$s
      if (is.null(selected)) selected <- model$selected_lambda
      predict(model, expanded, s = selected, type = "response",
              newoffset = rep(0, nrow(expanded)))
    }
  )
)
