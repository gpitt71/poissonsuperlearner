# Tokenised glmnet-style Poisson fitter ------------------------------------

.tokglmnet_check_basis <- function(x) {
  needed <- c(
    "numeric_data", "cat_data", "token_offsets", "token_var",
    "token_kind", "token_cut", "token_level", "index", "ncol"
  )
  if (!is.list(x) || !all(needed %in% names(x))) {
    stop("`x` must be a tokenised HAL basis from `tokglmnet_basis()`.",
         call. = FALSE)
  }
  invisible(x)
}

.tokglmnet_fast_computation <- function(fast_computation, max_degree) {
  if (is.null(fast_computation)) return(max_degree <= 3L)
  if (!is.logical(fast_computation) || length(fast_computation) != 1L ||
      is.na(fast_computation)) {
    stop("`fast_computation` must be TRUE, FALSE, or NULL.", call. = FALSE)
  }
  fast_computation
}

.tokglmnet_basis_degree <- function(x) {
  if (!is.null(x$max_degree)) return(x$max_degree)
  max(diff(x$token_offsets))
}

.tokglmnet_lambda_index <- function(object, s = NULL) {
  if (is.character(s)) {
    if (length(s) != 1L || !s %in% c("lambda.min", "lambda.1se")) {
      stop("Unknown lambda selector.", call. = FALSE)
    }
    s <- object[[s]]
    if (is.null(s)) s <- object$selected_lambda
  }
  if (is.null(s)) s <- object$selected_lambda
  if (!is.numeric(s) || length(s) != 1L || !is.finite(s)) {
    stop("`s` must select one finite lambda.", call. = FALSE)
  }
  which.min(abs(object$lambda - as.numeric(s)))
}

.tokglmnet_basis_data <- function(x, rows = seq_len(nrow(x$numeric_data))) {
  out <- stats::setNames(vector("list", length(x$vars)), x$vars)
  for (j in seq_along(x$vars)) {
    variable <- x$vars[j]
    variable_levels <- x$levels_used[[variable]]
    if (length(variable_levels)) {
      out[[variable]] <- factor(
        variable_levels[x$cat_data[rows, j]], levels = variable_levels
      )
    } else {
      out[[variable]] <- x$numeric_data[rows, j]
    }
  }
  as.data.frame(out, check.names = FALSE)
}

.tokglmnet_interpolate <- function(object, s) {
  lambda <- object$lambda
  s <- as.numeric(s)
  if (length(lambda) == 1L ||
      abs(lambda[1L] - tail(lambda, 1L)) < .Machine$double.eps) {
    left <- right <- rep(1L, length(s))
    fraction <- rep(1, length(s))
  } else {
    path <- (lambda[1L] - lambda) / (lambda[1L] - tail(lambda, 1L))
    target <- (lambda[1L] - s) / (lambda[1L] - tail(lambda, 1L))
    target <- pmin(max(path), pmax(min(path), target))
    coordinate <- stats::approx(path, seq_along(path), target,
                                ties = "ordered")$y
    left <- floor(coordinate)
    right <- ceiling(coordinate)
    fraction <- (target - path[right]) / (path[left] - path[right])
    fraction[left == right | abs(path[left] - path[right]) < .Machine$double.eps] <- 1
  }
  beta <- object$beta[, left, drop = FALSE] *
    rep(fraction, each = nrow(object$beta)) +
    object$beta[, right, drop = FALSE] *
    rep(1 - fraction, each = nrow(object$beta))
  a0 <- object$a0[left] * fraction + object$a0[right] * (1 - fraction)
  list(a0 = a0, beta = beta)
}

.tokglmnet_predict_path <- function(object, newdata, s, newoffset = NULL) {
  coefficients <- .tokglmnet_interpolate(object, s)
  eta <- matrix(rep(coefficients$a0, each = nrow(newdata)), nrow = nrow(newdata))
  used <- which(rowSums(coefficients$beta != 0) > 0)
  for (column in used) {
    present <- hal3_token_indicator(object$tokens, newdata, column)
    if (any(present)) {
      eta[present, ] <- sweep(
        eta[present, , drop = FALSE], 2L,
        coefficients$beta[column, ], `+`
      )
    }
  }
  if (!is.null(newoffset)) eta <- eta + as.numeric(newoffset)
  eta
}

.tokglmnet_null_loss <- function(y, offset, weights, intercept) {
  q <- weights / sum(weights)
  a0 <- if (intercept) {
    total <- sum(q * y)
    exposure <- sum(q * exp(offset))
    if (total <= 0 || exposure <= 0) 0 else log(total / exposure)
  } else 0
  eta <- offset + a0
  sum(q * (exp(eta) - y * eta))
}

.tokglmnet_deviance_from_loss <- function(loss, y, offset, weights,
                                           intercept) {
  q <- weights / sum(weights)
  saturated <- sum(q * ifelse(y > 0, y - y * log(y), 0))
  nulldev <- 2 * (.tokglmnet_null_loss(y, offset, weights, intercept) -
                    saturated)
  deviance <- pmax(0, 2 * (loss - saturated))
  list(
    deviance = deviance,
    nulldev = nulldev,
    dev.ratio = if (nulldev > 0) 1 - deviance / nulldev else rep(0, length(loss))
  )
}

#' Fit an L1-penalised Poisson model from a tokenised HAL basis
#'
#' `tokglmnet()` implements a specialised glmnet-style Poisson path solver.
#' The HAL design is evaluated from tokens during IRLS and coordinate descent;
#' no dense or sparse HAL design matrix is constructed.
#'
#' Observation weights and penalty factors are normalised using glmnet's
#' conventions. The first implementation supports the Lasso (`alpha = 1`) and
#' deliberately rejects standardisation.
#'
#' @param x A tokenised HAL basis from `tokglmnet_basis()`.
#' @param y Nonnegative Poisson response.
#' @param offset Poisson offset.
#' @param weights Optional nonnegative observation weights.
#' @param alpha Elastic-net mixing value; only `1` is supported.
#' @param lambda Optional decreasing lambda sequence.
#' @param nlambda Number of automatically generated lambda values.
#' @param lambda.min.ratio Ratio between the smallest and largest automatic
#'   lambda. Defaults to `1e-4` when observations outnumber penalised columns
#'   and `1e-2` otherwise, as in glmnet.
#' @param penalty.factor Nonnegative coefficient-specific penalty factors.
#' @param intercept Include an intercept.
#' @param standardize Must be `FALSE` in this version.
#' @param thresh Convergence tolerance.
#' @param maxit Maximum number of coordinate-descent passes over the complete
#'   regularisation path, using glmnet's path-wide convention.
#' @param control Optional per-call algorithm controls. The token solver accepts
#'   `fdev`, `devmax`, `eps`, `mnlam`, `thresh`, and `maxit`.
#' @param fast_computation Support-cache policy. `TRUE` retains more supports
#'   for reuse. `FALSE` limits copied row IDs to 256 MiB per solver call,
#'   including up to 64 MiB for coordinates that have never become nonzero.
#'   `NULL` defaults to
#'   `TRUE` for maximum interaction degrees 1 through 3 and `FALSE` for degree
#'   4 and above. Explicit values are honored at every degree. For wide
#'   degree-3 bases under a memory limit, consider `FALSE`.
#' @return A `tokglmnet` fit containing coefficient and diagnostic paths and
#'   the logical `fast_computation` setting used for the fit.
#' @export
tokglmnet <- function(x, y, offset, weights = NULL, alpha = 1,
                      lambda = NULL, nlambda = 100L,
                      lambda.min.ratio = NULL, penalty.factor = NULL,
                      intercept = TRUE, standardize = FALSE,
                      thresh = 1e-7, maxit = 100000L, control = list(),
                      fast_computation = NULL) {
  thresh_was_supplied <- !missing(thresh)
  maxit_was_supplied <- !missing(maxit)
  .tokglmnet_check_basis(x)
  fast_computation <- .tokglmnet_fast_computation(
    fast_computation, .tokglmnet_basis_degree(x)
  )
  n <- nrow(x$numeric_data)
  p <- x$ncol
  y <- as.numeric(y)
  offset <- as.numeric(offset)
  if (length(y) != n || any(!is.finite(y)) || any(y < 0)) {
    stop("`y` must contain one finite, nonnegative value per observation.",
         call. = FALSE)
  }
  if (length(offset) != n || any(!is.finite(offset))) {
    stop("`offset` must contain one finite value per observation.",
         call. = FALSE)
  }
  if (is.null(weights)) weights <- rep(1, n)
  weights <- as.numeric(weights)
  if (length(weights) != n || any(!is.finite(weights)) ||
      any(weights < 0) || sum(weights) <= 0) {
    stop("`weights` must be finite, nonnegative, and have a positive sum.",
         call. = FALSE)
  }
  if (length(alpha) != 1L || !is.finite(alpha) || alpha != 1) {
    stop("`tokglmnet` currently supports Lasso only (`alpha = 1`).",
         call. = FALSE)
  }
  if (length(intercept) != 1L || is.na(intercept)) {
    stop("`intercept` must be TRUE or FALSE.", call. = FALSE)
  }
  if (length(standardize) != 1L || is.na(standardize)) {
    stop("`standardize` must be TRUE or FALSE.", call. = FALSE)
  }
  if (isTRUE(standardize)) {
    stop("`tokglmnet` does not yet support `standardize = TRUE`; use FALSE.",
         call. = FALSE)
  }
  if (is.null(control)) control <- list()
  if (!is.list(control) || (length(control) && is.null(names(control)))) {
    stop("`control` must be a named list.", call. = FALSE)
  }
  supported_control <- c("fdev", "devmax", "eps", "mnlam", "thresh", "maxit")
  unsupported_control <- setdiff(names(control), supported_control)
  if (length(unsupported_control)) {
    stop(
      "Unsupported token-solver control parameter(s): ",
      paste(unsupported_control, collapse = ", "), ". Supported parameters: ",
      paste(supported_control, collapse = ", "), ".",
      call. = FALSE
    )
  }
  if (!thresh_was_supplied && !is.null(control$thresh)) {
    thresh <- control$thresh
  }
  if (!maxit_was_supplied && !is.null(control$maxit)) {
    maxit <- control$maxit
  }
  if (is.null(penalty.factor)) penalty.factor <- rep(1, p)
  penalty.factor <- as.numeric(penalty.factor)
  if (length(penalty.factor) != p || any(!is.finite(penalty.factor)) ||
      any(penalty.factor < 0) || !any(penalty.factor > 0)) {
    stop("`penalty.factor` must contain nonnegative finite values and at least one positive value.",
         call. = FALSE)
  }
  if (length(thresh) != 1L || !is.finite(thresh) || thresh <= 0 ||
      length(maxit) != 1L || is.na(maxit) || maxit < 1L) {
    stop("Invalid `thresh` or `maxit`.", call. = FALSE)
  }

  automatic_lambda <- is.null(lambda)
  glmnet_control <- glmnet::glmnet.control()
  for (name in intersect(names(control), c("fdev", "devmax", "eps", "mnlam"))) {
    glmnet_control[[name]] <- control[[name]]
  }
  if (length(glmnet_control$fdev) != 1L || !is.finite(glmnet_control$fdev) ||
      glmnet_control$fdev < 0 ||
      length(glmnet_control$devmax) != 1L ||
      !is.finite(glmnet_control$devmax) || glmnet_control$devmax <= 0 ||
      glmnet_control$devmax > 1 ||
      length(glmnet_control$eps) != 1L || !is.finite(glmnet_control$eps) ||
      glmnet_control$eps <= 0 || glmnet_control$eps > 1 ||
      length(glmnet_control$mnlam) != 1L || is.na(glmnet_control$mnlam) ||
      glmnet_control$mnlam < 1L) {
    stop("Invalid token-solver path control value.", call. = FALSE)
  }
  penalty_scale <- p / sum(penalty.factor)
  effective_penalty <- penalty.factor * penalty_scale
  if (is.null(lambda)) {
    nlambda <- as.integer(nlambda)
    if (length(nlambda) != 1L || is.na(nlambda) || nlambda < 1L) {
      stop("`nlambda` must be a positive integer.", call. = FALSE)
    }
    penalised <- effective_penalty > 0
    if (is.null(lambda.min.ratio)) {
      lambda.min.ratio <- if (n >= sum(penalised)) 1e-4 else 1e-2
    }
    if (length(lambda.min.ratio) != 1L || !is.finite(lambda.min.ratio) ||
        lambda.min.ratio <= 0 || lambda.min.ratio > 1) {
      stop("`lambda.min.ratio` must be in (0, 1].", call. = FALSE)
    }

    if (all(penalised)) {
      null_beta <- numeric(p)
      null_intercept <- 0
      if (intercept) {
        q <- weights / sum(weights)
        total <- sum(q * y)
        if (total <= 0) {
          stop("No finite intercept for all-zero response", call. = FALSE)
        }
        null_intercept <- log(total) - log(sum(q * exp(offset)))
      }
    } else {
      null_fit <- tokglmnet_cpp(
        x$index, x$numeric_data, x$cat_data, y, offset, weights,
        1e30, penalty.factor, isTRUE(intercept), as.numeric(thresh),
        100L, as.integer(maxit), TRUE, TRUE, TRUE,
        fast_computation = fast_computation
      )
      if (!isTRUE(null_fit$converged[1L])) {
        stop("The unpenalised null fit did not converge while computing `lambda_max`.",
             call. = FALSE)
      }
      null_beta <- null_fit$beta[, 1L]
      null_intercept <- null_fit$a0[1L]
    }
    score <- hal_token_score_weighted_cpp(
      x$index, x$numeric_data, x$cat_data, y, offset, weights,
      null_beta, null_intercept
    )
    lambda_max <- max(abs(score[penalised]) /
                        effective_penalty[penalised]) / alpha
    if (!is.finite(lambda_max)) {
      stop("Could not calculate a finite `lambda_max`.", call. = FALSE)
    }
    if (lambda_max <= sqrt(.Machine$double.eps)) {
      lambda <- rep(0, nlambda)
    } else if (nlambda == 1L) {
      lambda <- lambda_max
    } else {
      effective_lambda_min_ratio <- max(
        as.numeric(glmnet_control$eps), lambda.min.ratio
      )
      lambda <- exp(seq(log(lambda_max),
                        log(lambda_max * effective_lambda_min_ratio),
                        length.out = nlambda))
    }
  } else {
    lambda <- sort(unique(as.numeric(lambda)), decreasing = TRUE)
    if (!length(lambda) || any(!is.finite(lambda)) || any(lambda < 0)) {
      stop("`lambda` must contain finite, nonnegative values.", call. = FALSE)
    }
  }

  fit <- tokglmnet_cpp(
    x$index, x$numeric_data, x$cat_data, y, offset, weights,
    lambda, penalty.factor, isTRUE(intercept), as.numeric(thresh),
    100L, as.integer(maxit), TRUE, TRUE, TRUE,
    fast_computation = fast_computation
  )
  n_fitted <- as.integer(fit$n_fitted)
  if (n_fitted < 1L) {
    stop("The tokenised path exhausted `maxit` before fitting its first lambda.",
         call. = FALSE)
  }
  if (n_fitted < length(fit$lambda)) {
    path_vectors <- c(
      "a0", "lambda", "loss", "penalty", "objective", "max_kkt",
      "irls_iterations", "irls_backtracks", "cd_sweeps", "active_size", "converged",
      "cd_converged", "strong_candidates", "strong_excluded",
      "strong_kkt_reentries", "strong_rule_scans"
    )
    for (name in path_vectors) fit[[name]] <- fit[[name]][seq_len(n_fitted)]
    fit$beta <- fit$beta[, seq_len(n_fitted), drop = FALSE]
    fit$timing_ms <- fit$timing_ms[seq_len(n_fitted), , drop = FALSE]
    fit$profile_counts <- fit$profile_counts[seq_len(n_fitted), , drop = FALSE]
  }
  rownames(fit$beta) <- x$colnames
  colnames(fit$beta) <- format(fit$lambda, digits = 10L)
  dev <- .tokglmnet_deviance_from_loss(
    fit$loss, y, offset, weights, isTRUE(intercept))
  fit$deviance <- dev$deviance
  fit$nulldev <- dev$nulldev
  fit$dev.ratio <- dev$dev.ratio

  # Match glmnet's Poisson automatic-path termination. Poisson multiplies the
  # global fractional-deviance threshold (`fdev`) by ten; supplied paths are
  # always fitted in full.
  minimum_lambdas <- min(as.integer(glmnet_control$mnlam), length(fit$lambda))
  if (automatic_lambda && minimum_lambdas > 0L &&
      length(fit$lambda) >= minimum_lambdas) {
    keep_length <- length(fit$lambda)
    for (k in minimum_lambdas:length(fit$lambda)) {
      previous <- k - minimum_lambdas + 1L
      proportional_gain <- if (fit$dev.ratio[k] > 0) {
        (fit$dev.ratio[k] - fit$dev.ratio[previous]) / fit$dev.ratio[k]
      } else Inf
      if (proportional_gain < 10 * as.numeric(glmnet_control$fdev) ||
          fit$dev.ratio[k] > as.numeric(glmnet_control$devmax)) {
        keep_length <- k
        break
      }
    }
    if (keep_length < length(fit$lambda)) {
      path_vectors <- c(
        "a0", "lambda", "loss", "penalty", "objective", "max_kkt",
        "irls_iterations", "irls_backtracks", "cd_sweeps", "active_size", "converged",
        "cd_converged", "strong_candidates", "strong_excluded",
        "strong_kkt_reentries", "strong_rule_scans", "deviance", "dev.ratio"
      )
      for (name in path_vectors) fit[[name]] <- fit[[name]][seq_len(keep_length)]
      fit$beta <- fit$beta[, seq_len(keep_length), drop = FALSE]
      fit$timing_ms <- fit$timing_ms[seq_len(keep_length), , drop = FALSE]
      fit$profile_counts <- fit$profile_counts[seq_len(keep_length), , drop = FALSE]
    }
  }
  fit$df <- colSums(fit$beta != 0)
  fit$dim <- c(p, length(fit$lambda))
  fit$nobs <- n
  fit$npasses <- as.integer(fit$npasses)
  if (identical(fit$jerr, 0L) && !all(fit$converged)) {
    fit$jerr <- -which(!fit$converged)[1L]
  }
  fit$offset <- TRUE
  fit$call <- match.call()
  fit$tokens <- x
  fit$weights <- weights / sum(weights)
  fit$penalty.factor <- penalty.factor
  fit$effective.penalty.factor <- effective_penalty
  fit$alpha <- alpha
  fit$standardize <- FALSE
  fit$selected_lambda <- tail(fit$lambda, 1L)
  class(fit) <- c("tokglmnet", "glmnet")
  fit
}

#' Cross-validation for tokenised Poisson glmnet
#'
#' Fits a full-data tokenised Poisson path and one token-only path per fold.
#' Its path construction, fold alignment, loss summaries, and one-standard-
#' error selection follow `glmnet::cv.glmnet()` for the Poisson family.
#'
#' @param x A tokenised HAL basis from [tokglmnet_basis()].
#' @param y Nonnegative Poisson response.
#' @param weights Optional observation weights.
#' @param offset Poisson offset; defaults to zero.
#' @param lambda Optional master lambda sequence. When omitted, every fold
#'   computes its own path and is aligned to the full-data path.
#' @param type.measure One of `"deviance"`, `"mse"`, or `"mae"`.
#' @param nfolds Number of folds; at least three.
#' @param foldid Optional fold assignment.
#' @param alignment Either `"lambda"` or `"fraction"`, as in `cv.glmnet`.
#' @param grouped Compute uncertainty from fold-level summaries.
#' @param keep Retain the matrix of prevalidated linear predictors.
#' @param parallel Parallel fold fitting is not yet supported.
#' @param gamma Relaxation values used only by relaxed fits; accepted for
#'   interface compatibility, but `relax = TRUE` is not yet supported.
#' @param relax Relaxed fits are not supported.
#' @param trace.it Print fold progress when positive.
#' @param control Per-call token-solver controls forwarded to every full-data
#'   and fold fit; see [tokglmnet()].
#' @param fast_computation Support-cache policy used for the full-data fit
#'   and all folds. See [tokglmnet()].
#' @param ... Arguments passed to [tokglmnet()], including `nlambda`,
#'   `lambda.min.ratio`, `penalty.factor`, `intercept`, `thresh`, and `maxit`.
#' @return A `cv.tokglmnet` object that also inherits from `tokglmnet`.
#' @export
cv.tokglmnet <- function(x, y, weights = NULL, offset = NULL, lambda = NULL,
                         type.measure = c("default", "deviance", "mse", "mae"),
                         nfolds = 10L, foldid = NULL,
                         alignment = c("lambda", "fraction"), grouped = TRUE,
                         keep = FALSE, parallel = FALSE,
                         gamma = c(0, 0.25, 0.5, 0.75, 1), relax = FALSE,
                         trace.it = 0L, control = list(), ...,
                         fast_computation = NULL) {
  .tokglmnet_check_basis(x)
  fast_computation <- .tokglmnet_fast_computation(
    fast_computation, .tokglmnet_basis_degree(x)
  )
  type.measure <- match.arg(type.measure)
  if (identical(type.measure, "default")) type.measure <- "deviance"
  alignment <- match.arg(alignment)
  n <- nrow(x$numeric_data)
  y <- as.numeric(y)
  if (is.null(offset)) offset <- rep(0, n)
  offset <- as.numeric(offset)
  if (is.null(weights)) weights <- rep(1, n)
  weights <- as.numeric(weights)
  if (length(y) != n || length(offset) != n || length(weights) != n) {
    stop("Mismatched cross-validation dimensions.", call. = FALSE)
  }
  if (any(!is.finite(weights)) || any(weights < 0) || sum(weights) <= 0) {
    stop("`weights` must be finite, nonnegative, and have a positive sum.",
         call. = FALSE)
  }
  if (!is.null(lambda) && length(lambda) < 2L) {
    stop("Need more than one value of lambda for cross-validation.",
         call. = FALSE)
  }
  if (!is.null(lambda) && identical(alignment, "fraction")) {
    warning("Fraction alignment is unavailable with supplied `lambda`; using `alignment = 'lambda'`.",
            call. = FALSE)
    alignment <- "lambda"
  }
  if (isTRUE(parallel)) {
    stop("`parallel = TRUE` is not yet supported by `cv.tokglmnet`.",
         call. = FALSE)
  }
  if (isTRUE(relax)) {
    stop("Relaxed fits are not supported by `cv.tokglmnet`.", call. = FALSE)
  }
  gamma <- as.numeric(gamma)
  if (!length(gamma) || any(!is.finite(gamma)) || any(gamma < 0 | gamma > 1)) {
    stop("`gamma` must contain values in [0, 1].", call. = FALSE)
  }

  if (is.null(foldid)) {
    nfolds <- as.integer(nfolds)
    if (length(nfolds) != 1L || is.na(nfolds) || nfolds < 3L || nfolds > n) {
      stop("`nfolds` must be between 3 and the number of observations.",
           call. = FALSE)
    }
    foldid <- sample(rep(seq_len(nfolds), length.out = n))
  } else {
    foldid <- as.integer(foldid)
    if (length(foldid) != n || anyNA(foldid) || any(foldid < 1L)) {
      stop("`foldid` must contain one positive fold number per observation.",
           call. = FALSE)
    }
    nfolds <- max(foldid)
  }
  if (nfolds < 3L || !setequal(unique(foldid), seq_len(nfolds))) {
    stop("`foldid` must use every fold from 1 through `nfolds`, with at least three folds.",
         call. = FALSE)
  }

  fit_arguments <- list(...)
  fit_arguments$control <- control
  fit_arguments$fast_computation <- fast_computation
  full <- do.call(tokglmnet, c(list(
    x = x, y = y, offset = offset, weights = weights, lambda = lambda
  ), fit_arguments))
  master_lambda <- full$lambda
  prevalidated <- matrix(
    NA_real_, n, length(master_lambda),
    dimnames = list(NULL, paste0("s", seq_along(master_lambda) - 1L))
  )
  validation_data <- .tokglmnet_basis_data(x)

  for (fold in seq_len(nfolds)) {
    if (trace.it > 0) message("Training fold ", fold, " of ", nfolds)
    training <- foldid != fold
    fold_x <- tokglmnet_subset_basis(x, training)
    fold_fit <- do.call(tokglmnet, c(list(
      x = fold_x,
      y = y[training],
      offset = offset[training],
      weights = weights[training],
      lambda = if (is.null(lambda)) NULL else master_lambda
    ), fit_arguments))
    validation <- which(!training)
    if (identical(alignment, "lambda")) {
      prediction <- .tokglmnet_predict_path(
        fold_fit, validation_data[validation, , drop = FALSE], master_lambda,
        newoffset = offset[validation]
      )
    } else {
      prediction <- .tokglmnet_predict_path(
        fold_fit, validation_data[validation, , drop = FALSE], fold_fit$lambda,
        newoffset = offset[validation]
      )
      available <- min(ncol(prediction), length(master_lambda))
      prediction <- prediction[, seq_len(available), drop = FALSE]
      if (available < length(master_lambda)) {
        prediction <- cbind(
          prediction,
          matrix(prediction[, available], nrow(prediction),
                 length(master_lambda) - available)
        )
      }
    }
    prevalidated[validation, ] <- prediction
    # Both objects retain the fold's native index. Drop the references before
    # allocating the next fold's basis so R can reclaim the index.
    rm(fold_fit, fold_x)
  }

  cvraw <- switch(
    type.measure,
    mse = (y - exp(prevalidated))^2,
    mae = abs(y - exp(prevalidated)),
    deviance = {
      saturated <- y * log(y) - y
      saturated[y == 0] <- 0
      2 * (saturated - (y * prevalidated - exp(prevalidated)))
    }
  )
  if (isTRUE(grouped) && n / nfolds < 3) {
    warning("`grouped = FALSE` enforced because there are fewer than three observations per fold.",
            call. = FALSE)
    grouped <- FALSE
  }
  if (isTRUE(grouped)) {
    summarized <- matrix(NA_real_, nfolds, ncol(cvraw))
    fold_weights <- numeric(nfolds)
    for (fold in seq_len(nfolds)) {
      at <- foldid == fold
      fold_weights[fold] <- sum(weights[at])
      summarized[fold, ] <- apply(
        cvraw[at, , drop = FALSE], 2L, stats::weighted.mean, w = weights[at]
      )
    }
    cvm <- apply(summarized, 2L, stats::weighted.mean, w = fold_weights)
    cvsd <- sqrt(apply(
      sweep(summarized, 2L, cvm)^2, 2L,
      stats::weighted.mean, w = fold_weights
    ) / (nfolds - 1L))
  } else {
    cvm <- apply(cvraw, 2L, stats::weighted.mean, w = weights)
    cvsd <- sqrt(apply(
      sweep(cvraw, 2L, cvm)^2, 2L,
      stats::weighted.mean, w = weights
    ) / (n - 1L))
  }
  cvmin <- min(cvm, na.rm = TRUE)
  minimum_index <- match(max(master_lambda[cvm <= cvmin]), master_lambda)
  one_se_index <- match(
    max(master_lambda[cvm <= cvm[minimum_index] + cvsd[minimum_index]]),
    master_lambda
  )

  full$glmnet.fit <- full
  full$cvm <- cvm
  full$cvsd <- cvsd
  full$cvup <- cvm + cvsd
  full$cvlo <- cvm - cvsd
  full$nzero <- full$df
  full$name <- switch(
    type.measure, deviance = "Poisson Deviance",
    mse = "Mean-Squared Error", mae = "Mean Absolute Error"
  )
  full$lambda.min <- master_lambda[minimum_index]
  full$lambda.1se <- master_lambda[one_se_index]
  full$index <- matrix(
    c(minimum_index, one_se_index), ncol = 1L,
    dimnames = list(c("min", "1se"), "Lambda")
  )
  full$selected_lambda <- full$lambda.min
  full$foldid <- foldid
  full$cvraw <- cvraw
  if (isTRUE(keep)) full$fit.preval <- prevalidated
  full$grouped <- isTRUE(grouped)
  full$type.measure <- type.measure
  full$call <- match.call()
  class(full) <- c("cv.tokglmnet", class(full))
  full
}

#' @export
coef.tokglmnet <- function(object, s = NULL, ...) {
  index <- .tokglmnet_lambda_index(object, s)
  out <- rbind(`(Intercept)` = object$a0[index],
               object$beta[, index, drop = FALSE])
  colnames(out) <- format(object$lambda[index], digits = 10L)
  if (requireNamespace("Matrix", quietly = TRUE)) Matrix::Matrix(out, sparse = TRUE)
  else out
}

#' @export
predict.tokglmnet <- function(object, newdata = NULL, newx = NULL, s = NULL,
                              type = c("link", "response", "coefficients",
                                       "nonzero"),
                              newoffset = NULL, ...) {
  type <- match.arg(type)
  if (type == "coefficients") return(coef(object, s = s))
  index <- .tokglmnet_lambda_index(object, s)
  if (type == "nonzero") return(which(object$beta[, index] != 0))
  if (is.null(newdata)) newdata <- newx
  if (is.null(newdata)) stop("Supply `newdata` for token prediction.", call. = FALSE)
  if (!all(object$tokens$vars %in% names(newdata))) {
    stop("Prediction data are missing tokenised covariates.", call. = FALSE)
  }
  for (variable in object$tokens$vars) {
    training_levels <- object$tokens$levels_used[[variable]]
    if (length(training_levels)) {
      observed <- unique(as.character(newdata[[variable]]))
      unseen <- setdiff(observed[!is.na(observed)], training_levels)
      if (length(unseen)) {
        stop(sprintf("Prediction data contain unseen level(s) in %s: %s",
                     variable, paste(unseen, collapse = ", ")),
             call. = FALSE)
      }
    }
  }
  eta <- rep(object$a0[index], nrow(newdata))
  for (column in which(object$beta[, index] != 0)) {
    present <- hal3_token_indicator(object$tokens, newdata, column)
    eta[present] <- eta[present] + object$beta[column, index]
  }
  if (!is.null(newoffset)) {
    if (length(newoffset) != length(eta) || any(!is.finite(newoffset))) {
      stop("`newoffset` must contain one finite value per prediction row.",
           call. = FALSE)
    }
    eta <- eta + newoffset
  }
  if (type == "response") exp(eta) else eta
}

#' @export
deviance.tokglmnet <- function(object, ...) object$deviance
