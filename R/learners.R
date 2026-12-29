#' Penalized Poisson learner via `glmnet`
#'
#' `Learner_glmnet` is a Reference Class implementing the learner interface
#' used by [Superlearner()] and [fit_learner()].
#'
#' **User-facing API:** users are expected to **initialize** the learner (i.e.,
#' call `Learner_glmnet(...)`) and pass the resulting object to
#' [Superlearner()] or [fit_learner()]. The remaining methods documented below
#' are part of the internal learner interface and are **not meant to be called
#' directly by users**.
#'
#' **Wrapper role:** this class is a user-friendly wrapper around the existing
#' `glmnet` implementation. The package-specific contribution is to provide a
#' piecewise-constant hazard workflow: create the long-format Poisson data with
#' offsets for time at risk, include interval ("node") indicators for the
#' baseline hazard, and forward standard `glmnet` arguments supplied at
#' initialization to the backend fitter.
#'
#' @section Model:
#' Let \eqn{0=t_0 < t_1 < \cdots < t_m}{0=t0 < t1 < ... < tm} denote time knots and
#' define interval indicators \eqn{I_k(t)=1\{t\in(t_k,t_{k+1}]\}}{Ik(t)=I(t in (tk, t{k+1}])}.
#' The piecewise-constant hazard model is
#' \deqn{
#'   \lambda(t \mid x) = \sum_{k=0}^{m} I_k(t)\,\lambda_k(x),
#'   \qquad \lambda_k(x) = \exp(\beta^\top x + \gamma_k).
#' }{
#'   lambda(t|x) = sum_{k=0}^m Ik(t) * lambda_k(x),
#'   lambda_k(x) = exp(beta^T x + gamma_k).
#' }
#' Penalization is applied to the regression coefficients through the `glmnet`
#' elastic-net penalty. Node (baseline) terms are given zero penalty by default;
#' if this backend call fails, the learner retries with a fully penalized design.
#'
#' @section Fields:
#' \describe{
#'   \item{`covariates` (`character`)}{Names of covariate columns used in the model.}
#'   \item{`cross_validation` (`logical`)}{If `TRUE`, chooses `lambda` by `glmnet::cv.glmnet`.}
#'   \item{`intercept` (`logical`)}{Backend intercept flag; currently fixed to `TRUE`
#'     by the constructor.}
#'   \item{`lambda` (`numeric`)}{If `cross_validation=FALSE`, the `lambda` used in the final fit.}
#'   \item{`formula` (`character`)}{Formula string used to create the design matrix in long format.}
#'   \item{`learner` (`function`)}{Backend fitter (`glmnet::glmnet` or `glmnet::cv.glmnet`).}
#'   \item{`fit_arguments` (`list`)}{Additional arguments forwarded to the backend fitter.}
#' }
#'
#' @section Methods (internal learner interface):
#' \describe{
#'   \item{`initialize(...)`}{Construct and configure the learner. This is the only method users should call.}
#'   \item{`private_fit(data, ...)`}{Internal. Fits a Poisson model with offset `log(tij)` on long-format data.}
#'   \item{`private_fit_all_causes(data, ...)`}{Internal. Fits cause-specific Poisson models for all requested causes using a shared long-format data setup.}
#'   \item{`private_predictor(model, newdata, ...)`}{Internal. Predicts hazards on the response scale for long-format `newdata`.}
#' }
#'
#' @examples
#' lrn <- Learner_glmnet(covariates = c("age", "sex"), alpha = 1, cross_validation = TRUE)
#'
#' @export Learner_glmnet
#' @exportClass Learner_glmnet
Learner_glmnet <- setRefClass(
  "Learner_glmnet",
  fields = list(
    covariates = "character",
    cross_validation = "logical",
    intercept = "logical",
    formula = "character",
    learner = "function",
    lambda = "numeric",
    basic_covariates = "character",
    fit_arguments = "list"
  ),
  methods = list(
    initialize = function(covariates = NULL,
                          cross_validation = FALSE,
                          lambda = NA_real_,
                          ...) {

      covariates_use <- if (is.null(covariates)) {
        character(0L)
      } else {
        covariates
      }

      .self$covariates <- covariates_use

      .self$cross_validation <- cross_validation

      .self$intercept <- TRUE

      tmp <- lambda
      if (is.null(lambda))
        tmp <- NA_real_
      if (length(lambda) == 0L)
        tmp <- NA_real_
      tmp <- as.numeric(tmp)

      # create formula for competing risks. It is correct in the fit method if survival.
      .self$formula <- create_formula_glmnet(
        covariates = .self$covariates
      )



      .self$fit_arguments <- list(...)

      .self$fit_arguments[['family']] <- "poisson"

      .self$fit_arguments[['intercept']] <- .self$intercept

      if (.self$cross_validation) {
        .self$learner = glmnet::cv.glmnet

      } else{
        .self$learner = glmnet::glmnet
        .self$fit_arguments[['lambda']] <- tmp
      }

      .self$basic_covariates <- .self$basic_covariates_constructor(covariates_use)


    },


    basic_covariates_constructor= function(covs) {

      if (is.null(covs) || length(covs) == 0L) {
        return(character(0L))
      }

      covs <- covs[
        is.character(covs) &
          !is.na(covs) &
          nzchar(covs)
      ]

      out <- unlist(
        lapply(covs, function(term) {
          tryCatch(
            all.vars(str2lang(term)),
            error = function(e) {
              tryCatch(
                all.vars(stats::terms(stats::as.formula(paste("~", term)))),
                error = function(e2) character(0)
              )
            }
          )
        }),
        use.names = FALSE
      )

      unique(out)
    },

    private_fit = function(data, cause, grid_nodes,...) {



      fit <- tryCatch({

        ####################
        widths <- c(diff(grid_nodes), 1.0)

        needed_cols <- unique(c(.self$basic_covariates, "node", "tij", "deltaij"))

        train_d <- data.table::copy(
          data[, .SD, .SDcols = needed_cols]
        )

        if (length(.self$basic_covariates) > 0L) {
          train_d[, gid := .GRP, by = c(.self$basic_covariates)]

          group_key <- unique(
            train_d[, c(.self$basic_covariates, "gid"), with = FALSE]
          )
        } else {
          group_key <- data.table::data.table(gid = 1L)
          train_d[, gid := 1L]
        }

        train_d <- train_d[
          !is.na(gid) & !is.na(node) & !is.na(tij)
        ]

        train_d <- train_d[, .(
          tij        = sum(tij),
          deltaij    = sum(as.numeric(deltaij == cause)),
          N_terminal = .N
        ), by = .(gid, node)]


        # node labels are right endpoints: 1, 2, ..., 20
        node_support <- grid_nodes
        train_d[, node_ix := match(node, node_support)]


        setorder(train_d, gid, node_ix)


        ans <- expand_terminal_grouped_cpp(
          gid     = train_d$gid,
          node_ix = train_d$node_ix,
          tij     = train_d$tij,
          deltaij = train_d$deltaij,
          N       = train_d$N_terminal,
          widths  = widths
        )

        train_d <- as.data.table(ans)
        train_d[, node := node_support[node_ix]]

        train_d <- group_key[train_d, on = "gid"]

        setcolorder(
          train_d,
          c(.self$basic_covariates, "gid", "node", "node_ix", "deltaij", "tij", "N_terminal")
        )

        setorder(train_d, gid, node_ix)
        ##################

        node_labels <- paste0("n", seq_along(grid_nodes))

        train_d[, node := factor(
          node_ix,
          levels = seq_along(grid_nodes),
          labels = node_labels
        )]



        x <- Matrix::sparse.model.matrix(
          formula(.self$formula),
          train_d,
          contrasts.arg = NULL
        )[, -1, drop = FALSE]

        if (nrow(x) == 0L || ncol(x) == 0L) {
          return(make_failed_fit("Empty design matrix in Learner_glmnet::private_fit"))
        }

        pf <- 1 - grepl("node", colnames(x))

        if (.self$cross_validation) {
          cv_args <- .self$fit_arguments

          if (is.null(cv_args[["type.measure"]])) {
            cv_args[["type.measure"]] <- "deviance"
          }

          cv_fit <- tryCatch(
            suppressWarnings(
              do.call(glmnet::cv.glmnet, c(
                list(
                  x = x,
                  y = as.vector(train_d[["deltaij"]]),
                  offset = log(as.vector(train_d[["tij"]])),
                  penalty.factor = pf
                ),
                cv_args
              ))
            ),
            error = function(e1) {
              tryCatch(
                suppressWarnings(
                  do.call(glmnet::cv.glmnet, c(
                    list(
                      x = x,
                      y = as.vector(train_d[["deltaij"]]),
                      offset = log(as.vector(train_d[["tij"]])),
                      penalty.factor = rep(1, ncol(x))
                    ),
                    cv_args
                  ))
                ),
                error = function(e2) NULL
              )
            }
          )

          if (is.null(cv_fit) || length(cv_fit$lambda.min) == 0L || !is.finite(cv_fit$lambda.min)) {
            return(make_failed_fit("cv.glmnet failed in Learner_glmnet::private_fit"))
          }

          .self$lambda <- as.numeric(cv_fit$lambda.min)

          cv_fit

        } else {

          suppressWarnings(
            do.call(glmnet::glmnet, c(
              .self$fit_arguments,
              list(
                x = x,
                y = as.numeric(train_d[["deltaij"]]),
                offset = log(train_d[["tij"]])
              )
            ))
          )
        }

      }, error = function(e) {
        make_failed_fit(conditionMessage(e))
      })

      fit
    },

    private_fit_all_causes = function(data, causes, grid_nodes, ...) {

      fits <- tryCatch({

        n_causes <- length(causes)
        widths <- c(diff(grid_nodes), 1.0)
        node_support <- grid_nodes

        needed_cols <- unique(c(.self$basic_covariates, "node", "tij", "deltaij"))

        train_d <- data.table::copy(
          data[, .SD, .SDcols = needed_cols]
        )

        ## gid identifies covariate pattern only
        if (length(.self$basic_covariates) > 0L) {
          group_key <- unique(train_d[, .SD, .SDcols = .self$basic_covariates])
          group_key[, gid := .I]

          train_d <- group_key[train_d, on = (.self$basic_covariates)]
        } else {
          group_key <- data.table::data.table(gid = 1L)
          train_d[, gid := 1L]
        }

        train_d <- train_d[
          !is.na(gid) & !is.na(node) & !is.na(tij)
        ]

        train_d[, node_ix := match(node, node_support)]

        ## Event counts by cause are kept separately.
        ## This is the only cause-dependent part.
        event_counts <- train_d[
          deltaij %in% causes,
          .N,
          by = .(gid, node_ix, deltaij)
        ]

        ## Cause-independent terminal exposure skeleton.
        terminal_base <- train_d[, .(
          tij        = sum(tij),
          N_terminal = .N
        ), by = .(gid, node, node_ix)]

        data.table::setorder(terminal_base, gid, node_ix)

        terminal_base[, deltaij := 0.0]

        ans <- expand_terminal_grouped_cpp(
          gid     = terminal_base$gid,
          node_ix = terminal_base$node_ix,
          tij     = terminal_base$tij,
          deltaij = terminal_base$deltaij,
          N       = terminal_base$N_terminal,
          widths  = widths
        )

        train_long <- data.table::as.data.table(ans)
        train_long[, node := node_support[node_ix]]

        train_long <- group_key[train_long, on = "gid"]

        data.table::setcolorder(
          train_long,
          intersect(
            c(
              .self$basic_covariates,
              "gid",
              "node",
              "node_ix",
              "deltaij",
              "tij",
              "N_terminal"
            ),
            names(train_long)
          )
        )

        data.table::setorder(train_long, gid, node_ix)

        node_labels <- paste0("n", seq_along(grid_nodes))

        train_long[, node := factor(
          node_ix,
          levels = seq_along(grid_nodes),
          labels = node_labels
        )]


        x <- Matrix::sparse.model.matrix(
          formula(.self$formula),
          train_long,
          contrasts.arg = NULL
        )[, -1, drop = FALSE]

        if (nrow(x) == 0L || ncol(x) == 0L) {
          out <- vector("list", n_causes)
          names(out) <- as.character(causes)

          for (ii in seq_len(n_causes)) {
            out[[ii]] <- make_failed_fit(
              "Empty design matrix in Learner_glmnet::private_fit_all_causes"
            )
          }

          return(out)
        }

        offset <- log(train_long[["tij"]])

        out <- vector("list", n_causes)
        names(out) <- as.character(causes)
        ##############
        cause_names <- as.character(causes)

        train_index <- train_long[, .(gid, node_ix)]

        if (nrow(event_counts) > 0L) {
          event_wide <- data.table::dcast(
            event_counts,
            gid + node_ix ~ deltaij,
            value.var = "N",
            fill = 0L
          )
        } else {
          event_wide <- unique(train_index)
        }

        missing_causes <- setdiff(cause_names, names(event_wide))

        if (length(missing_causes) > 0L) {
          event_wide[, (missing_causes) := 0L]
        }

        event_wide <- event_wide[
          train_index,
          on = .(gid, node_ix)
        ]

        for (cc in cause_names) {
          ii_na <- which(is.na(event_wide[[cc]]))

          if (length(ii_na) > 0L) {
            data.table::set(event_wide, ii_na, cc, 0L)
          }
        }

        y_mat <- as.matrix(event_wide[, ..cause_names])

        ##############
        if (.self$cross_validation) {

          pf <- 1 - grepl("node", colnames(x))

          cv_args <- .self$fit_arguments

          if (is.null(cv_args[["type.measure"]])) {
            cv_args[["type.measure"]] <- "deviance"
          }

          for (ii in seq_len(n_causes)) {
            cause_i <- causes[ii]

            y <- as.numeric(y_mat[, ii])
            # cause_i <- causes[ii]
            #
            # y <- event_counts[
            #   deltaij == cause_i,
            #   .(gid, node_ix, N)
            # ][
            #   train_long,
            #   on = .(gid, node_ix)
            # ][["N"]]
            #
            # y[is.na(y)] <- 0.0

            cv_fit <- tryCatch(
              suppressWarnings(
                do.call(glmnet::cv.glmnet, c(
                  list(
                    x = x,
                    y = as.vector(y),
                    offset = offset,
                    penalty.factor = pf
                  ),
                  cv_args
                ))
              ),
              error = function(e1) {
                tryCatch(
                  suppressWarnings(
                    do.call(glmnet::cv.glmnet, c(
                      list(
                        x = x,
                        y = as.vector(y),
                        offset = offset,
                        penalty.factor = rep(1, ncol(x))
                      ),
                      cv_args
                    ))
                  ),
                  error = function(e2) NULL
                )
              }
            )

            if (
              is.null(cv_fit) ||
              length(cv_fit$lambda.min) == 0L ||
              !is.finite(cv_fit$lambda.min)
            ) {
              out[[ii]] <- make_failed_fit(
                paste0(
                  "cv.glmnet failed in Learner_glmnet::private_fit_all_causes for cause ",
                  as.character(cause_i)
                )
              )
            } else {
              out[[ii]] <- cv_fit
            }
          }

        } else {

          for (ii in seq_len(n_causes)) {

            # cause_i <- causes[ii]
            #
            # y <- event_counts[
            #   deltaij == cause_i,
            #   .(gid, node_ix, N)
            # ][
            #   train_long,
            #   on = .(gid, node_ix)
            # ][["N"]]
            #
            # y[is.na(y)] <- 0.0

            cause_i <- causes[ii]

            y <- as.numeric(y_mat[, ii])

            out[[ii]] <- tryCatch(
              suppressWarnings(
                do.call(glmnet::glmnet, c(
                  .self$fit_arguments,
                  list(
                    x = x,
                    y = as.numeric(y),
                    offset = offset
                  )
                ))
              ),
              error = function(e) {
                make_failed_fit(
                  paste0(
                    "glmnet failed in Learner_glmnet::private_fit_all_causes for cause ",
                    as.character(cause_i),
                    ": ",
                    conditionMessage(e)
                  )
                )
              }
            )
          }
        }

        out

      }, error = function(e) {

        out <- vector("list", length(causes))
        names(out) <- as.character(causes)

        for (ii in seq_along(out)) {
          out[[ii]] <- make_failed_fit(conditionMessage(e))
        }

        out
      })

      fits
    },

    private_predictor = function(model, newdata, grid_nodes, ...) {

      # Keep only learner-specific covariates + terminal node.
      # The likelihood skeleton is built elsewhere; this only returns Z predictions.
      pred_cols <- unique(c(.self$basic_covariates, "node"))

      x <- data.table::copy(
        newdata[, .SD, .SDcols = pred_cols]
      )

      data.table::setnames(x, "node", "terminal_node")

      x[, pred_id := .I]

      # terminal_node must be the node label used in the compressed validation data.
      # If terminal_node is the k-th element of grid_nodes, we predict for nodes 1,...,k.
      x[, terminal_node_ix := match(terminal_node, grid_nodes)]

      if (anyNA(x$terminal_node_ix)) {
        stop("Some terminal_node values are not exactly in grid_nodes.")
      }

      if (any(x$terminal_node_ix < 1L)) {
        stop("Some terminal_node_ix values are smaller than 1.")
      }

      n_expanded <- sum(x$terminal_node_ix)

      if (n_expanded == 0L) {
        return(numeric(0L))
      }

      if (is_failed_fit(model)) {
        return(rep(NA_real_, n_expanded))
      }

      # Expand each validation subject only up to its terminal node.
      idx <- rep.int(seq_len(nrow(x)), times = x$terminal_node_ix)

      pred_grid <- x[idx]

      pred_grid[, node_ix := sequence(x$terminal_node_ix)]

      pred_grid[, `:=`(
        tij = 1.0,
        deltaij = 0.0
      )]

      node_labels <- paste0("n", seq_along(grid_nodes))

      pred_grid[, node := factor(
        node_ix,
        levels = seq_along(grid_nodes),
        labels = node_labels
      )]

      x_new <- tryCatch(
        Matrix::sparse.model.matrix(
          formula(.self$formula),
          pred_grid,
          contrasts.arg = NULL
        )[, -1, drop = FALSE],
        error = function(e) NULL
      )

      if (is.null(x_new) || nrow(x_new) == 0L || ncol(x_new) == 0L) {
        return(rep(NA_real_, n_expanded))
      }

      pred_args <- list(
        object = model,
        newx = x_new,
        newoffset = rep(0.0, nrow(x_new)),  # log(1)
        type = "response"
      )

      dots <- list(...)

      if (inherits(model, "cv.glmnet") && is.null(dots[["s"]])) {
        pred_args[["s"]] <- "lambda.min"
      }

      out <- tryCatch(
        do.call(predict, c(pred_args, dots)),
        error = function(e) rep(NA_real_, n_expanded)
      )

      out <- as.numeric(out)

      if (length(out) != n_expanded) {
        out <- rep(NA_real_, n_expanded)
      }

      out
    }

  )
)

#' HAL learner for piecewise Poisson hazards
#'
#' `Learner_hal` is a Reference Class implementing the learner interface
#' used by [Superlearner()] and [fit_learner()].
#'
#' **User-facing API:** users should **only initialize** the learner and pass it
#' to [Superlearner()] / [fit_learner()]. The remaining methods documented below
#' are part of the internal learner interface and are **not meant to be called
#' directly by users**.
#'
#' **Wrapper role:** this class provides a piecewise-constant hazard wrapper around
#' a HAL-style indicator-basis construction, estimated by L1-penalized Poisson
#' regression using a selectable `glmnet`, `tokglmnet`, `hal9001`, or `picasso`
#' backend. The
#' package-specific contribution is to
#' (i) construct the long-format Poisson representation with offsets for time at
#' risk, (ii) generate indicator bases compatible with piecewise hazards, and
#' (iii) forward backend fitting arguments supplied via `...`.
#'
#' @section Model:
#' Let \eqn{0=t_0 < t_1 < \cdots < t_m}{0=t0 < t1 < ... < tm} denote time knots and
#' define interval indicators \eqn{I_k(t)=1\{t\in(t_k,t_{k+1}]\}}{Ik(t)=I(t in (tk, t{k+1}])}.
#' The HAL piecewise-constant hazard model is
#' \deqn{
#'   \lambda(t \mid x) = \sum_{k=0}^{m} I_k(t)\,\exp\{f(t,x)\},
#' }{
#'   lambda(t|x) = sum_{k=0}^m Ik(t) * exp(f(t,x)).
#' }
#' where \eqn{f(t,x)}{f(t,x)} is approximated by a finite linear combination of
#' indicator basis functions.
#'
#' @section Two-covariate illustration:
#' Let \eqn{x=(x_1,x_2)}{x=(x1,x2)} be two covariates and let
#' \eqn{t_0 < t_1 < \cdots < t_R}{t0 < t1 < ... < tR} be time grid points used to
#' create step functions in time. Choose covariate cutpoints
#' \eqn{c_{1,1},\ldots,c_{1,K_1}}{c1_1,...,c1_K1} for \eqn{x_1}{x1} and
#' \eqn{c_{2,1},\ldots,c_{2,K_2}}{c2_1,...,c2_K2} for \eqn{x_2}{x2}.
#'
#' Define indicator bases:
#' \deqn{B_r(t) = 1\{t_r \le t\}}{Br(t) = I(tr <= t),}
#' \deqn{B_{1,p}(x) = 1\{c_{1,p} \le x_1\}}{B1p(x) = I(c1p <= x1),}
#' \deqn{B_{2,q}(x) = 1\{c_{2,q} \le x_2\}}{B2q(x) = I(c2q <= x2).}
#'
#' A main-effects HAL approximation on the log-hazard scale can be written as:
#' \deqn{
#'   f_\beta(t,x) = \beta_0
#'   + \sum_{r=1}^R \beta_r B_r(t)
#'   + \sum_{r=1}^R\sum_{p=1}^{K_1} \beta_{r,1,p} B_r(t) B_{1,p}(x)
#'   + \sum_{r=1}^R\sum_{q=1}^{K_2} \beta_{r,2,q} B_r(t) B_{2,q}(x).
#' }{
#'   f_beta(t,x) = beta0
#'   + sum_{r=1}^R beta_r Br(t)
#'   + sum_{r=1}^R sum_{p=1}^K1 beta_{r,1,p} Br(t) B1p(x)
#'   + sum_{r=1}^R sum_{q=1}^K2 beta_{r,2,q} Br(t) B2q(x).
#' }
#' If `max_degree >= 2`, the learner additionally includes interaction bases such as
#' \deqn{
#'   \sum_{r=1}^R\sum_{p=1}^{K_1}\sum_{q=1}^{K_2}
#'   \beta_{r,12,pq} B_r(t) B_{1,p}(x) B_{2,q}(x).
#' }{
#'   sum_{r=1}^R sum_{p=1}^K1 sum_{q=1}^K2 beta_{r,12,pq} Br(t) B1p(x) B2q(x).
#' }
#'
#' @section How reference class parameters map to the model:
#' \describe{
#'   \item{`covariates`}{Covariate columns used to build covariate indicator bases.}
#'   \item{`num_knots`}{Controls the number of cutpoints per covariate used for indicator bases.}
#'   \item{`max_degree`}{Maximum interaction order included in the basis expansion.}
#'   \item{`intercept`}{Whether the backend penalized regression includes an intercept term.}
#'   \item{`cross_validation`}{If `TRUE`, asks the selected backend to choose
#'     the penalty level by cross-validation.}
#'   \item{`backend`}{Model-fitting backend. `"glmnet"` uses the package's
#'     precomputed sparse HAL basis, `"tokglmnet"` evaluates the same basis
#'     directly from tokens without constructing a design matrix,
#'     `"picasso"` uses the plain CRAN Picasso
#'     fitter, and `"hal9001"` passes the encoded
#'     covariates directly to `hal9001::fit_hal()`, which constructs its own
#'     basis internally.}
#'   \item{`maxit_prefit`}{Optional `maxit` value used for the initial HAL
#'     backend fit. Leave as `NA` to use the backend default.}
#'   \item{`penalize_node_main_effects`}{Whether the node main-effect basis
#'     columns receive the same L1 penalty as all other HAL basis columns.
#'     The default preserves the original HAL behavior. Set this to `TRUE`
#'     when comparing against a backend, such as PICASSO, that cannot exempt
#'     individual columns from penalization.}
#'   \item{`fast_computation`}{Support-cache policy for `backend = "tokglmnet"`.
#'     With `NULL`, degrees 1 through 3 use the faster cache and degrees 4
#'     and above use the bounded cache. Explicit values are honored at every
#'     degree. See [tokglmnet()].}
#'   \item{`fit_arguments`}{Additional arguments forwarded to the selected
#'     backend fitter (e.g. `nfolds`).}
#' }
#'
#' @section Fields:
#' \describe{
#'   \item{`covariates` (`character`)}{Names of covariate columns used in the basis.}
#'   \item{`cross_validation` (`logical`)}{Whether to use the backend's
#'     cross-validation procedure to select the penalty.}
#'   \item{`intercept` (`logical`)}{Backend intercept flag.}
#'   \item{`max_degree` (`integer`)}{Maximum interaction order.}
#'   \item{`num_knots` (`numeric`)}{Knots used for basis construction.}
#'   \item{`lambda_opt` (`numeric`)}{Selected penalty level when using cross-validation.}
#'   \item{`maxit_prefit` (`numeric`)}{Optional `maxit` value used for the initial
#'     HAL backend fit.}
#'   \item{`penalize_node_main_effects` (`logical`)}{Whether node main effects
#'     are penalized.}
#'   \item{`fit_arguments` (`list`)}{Extra arguments forwarded to the selected
#'     backend.}
#'   \item{`backend` (`character`)}{One of `"glmnet"`, `"tokglmnet"`,
#'     `"hal9001"`, or `"picasso"`.}
#' }
#'
#' @section Methods (internal learner interface):
#' \describe{
#'   \item{`initialize(...)`}{Construct and configure the learner. This is the only method users should call.}
#'   \item{`hal_basis(...)`}{Internal helper. Constructs HAL basis matrices and metadata for fitting.}
#'   \item{`hal_prepare_new(...)`}{Internal helper. Builds prediction-time HAL basis matrices from fitted basis metadata.}
#'   \item{`private_fit(data, ...)`}{Internal. Builds bases and fits the penalized Poisson model with offset `log(tij)`.}
#'   \item{`private_fit_all_causes(data, ...)`}{Internal. Fits penalized Poisson HAL models for all requested causes using a shared basis setup.}
#'   \item{`private_predictor(model, newdata, ...)`}{Internal. Evaluates the fitted approximation and returns hazards on the response scale.}
#' }
#'
#' @examples
#' lrn <- Learner_hal(covariates = c("age", "sex"), max_degree = 2L,
#'                    num_knots = c(10L, 5L), backend = "glmnet")
#'
#' @export Learner_hal
#' @exportClass Learner_hal
Learner_hal <- setRefClass(
  "Learner_hal",
  fields = list(
    covariates = "character",
    cross_validation = "logical",
    intercept = "logical",
    formula = "character",
    basic_covariates = "character",
    learner = "function",
    max_degree = "integer",
    lambda_opt = "numeric",
    maxit_prefit = "numeric",
    penalize_node_main_effects = "logical",
    fit_arguments = "list",
    num_knots = "numeric",
    backend = "character"
  ),
  methods = list(
    initialize = function(covariates = NA_character_,
                          intercept = TRUE,
                          cross_validation = TRUE,
                          max_degree = 2L,
                          maxit_prefit = NA_real_,
                          penalize_node_main_effects = FALSE,
                          num_knots = c(10L, 5L),
                          backend = c("glmnet", "tokglmnet", "hal9001", "picasso"),
                          ..., fast_computation = NULL) {

      backend_use <- match.arg(backend)

      max_degree_use <- as.integer(max_degree)

      if (
        length(max_degree_use) != 1L ||
        is.na(max_degree_use) ||
        max_degree_use < 1L
      ) {
        stop("max_degree must be a single positive integer.")
      }

      if (
        is.null(num_knots) ||
        length(num_knots) == 0L ||
        anyNA(num_knots)
      ) {
        stop("num_knots must be a non-empty vector without missing values.")
      }

      num_knots_use <- as.numeric(num_knots)

      if (length(num_knots_use) == max_degree_use) {
        ## all fine

      } else if (length(num_knots_use) > max_degree_use) {
        warning(
          sprintf(
            "length(num_knots) = %d is larger than max_degree = %d; truncating num_knots to length max_degree.",
            length(num_knots_use), max_degree_use
          ),
          call. = FALSE
        )

        num_knots_use <- num_knots_use[seq_len(max_degree_use)]

      } else {
        warning(
          sprintf(
            "length(num_knots) = %d is smaller than max_degree = %d; recycling num_knots to length max_degree.",
            length(num_knots_use), max_degree_use
          ),
          call. = FALSE
        )

        num_knots_use <- rep(num_knots_use, length.out = max_degree_use)
      }

      .self$covariates <- covariates
      .self$cross_validation <- cross_validation
      .self$intercept <- intercept
      .self$max_degree <- max_degree_use
      .self$num_knots <- num_knots_use
      .self$backend <- backend_use

      .self$maxit_prefit <- maxit_prefit

      if (length(penalize_node_main_effects) != 1L ||
          is.na(penalize_node_main_effects)) {
        stop("penalize_node_main_effects must be TRUE or FALSE.")
      }
      .self$penalize_node_main_effects <- isTRUE(penalize_node_main_effects)

      .self$formula <- create_formula_hal(
        covariates = .self$covariates,
        intercept = FALSE
      )

      .self$learner <- switch(
        .self$backend,
        glmnet = if (.self$cross_validation) glmnet::cv.glmnet else glmnet::glmnet,
        tokglmnet = if (.self$cross_validation) cv.tokglmnet else tokglmnet,
        hal9001 = hal9001::fit_hal,
        picasso = {
          if (!requireNamespace("picasso", quietly = TRUE)) {
            stop("backend = 'picasso' requires the 'picasso' package.")
          }
          if (.self$cross_validation) {
            picasso::cv.picasso
          } else {
            picasso::picasso
          }
        }
      )

      .self$fit_arguments <- list(...)

      if (identical(backend_use, "tokglmnet")) {
        .self$fit_arguments[["fast_computation"]] <-
          .tokglmnet_fast_computation(fast_computation, max_degree_use)
      } else if (!is.null(fast_computation)) {
        stop("`fast_computation` is available only for backend = 'tokglmnet'.",
             call. = FALSE)
      }

      .self$fit_arguments[["family"]] <- "poisson"
      .self$fit_arguments[["intercept"]] <- .self$intercept

      .self$basic_covariates <- .self$basic_covariates_constructor(covariates)
    },


    basic_covariates_constructor= function(covs) {


      covs <- covs[
        is.character(covs) &
          !is.na(covs) &
          nzchar(covs)
      ]

      out <- unlist(
        lapply(covs, function(term) {
          tryCatch(
            all.vars(str2lang(term)),
            error = function(e) {
              tryCatch(
                all.vars(stats::terms(stats::as.formula(paste("~", term)))),
                error = function(e2) character(0)
              )
            }
          )
        }),
        use.names = FALSE
      )

      unique(out)
    },

    hal_basis = function(vars,
                         DT,
                         max_interaction = 2L,
                         knots_per_order = rep(10L, 2L)) {
      stopifnot(requireNamespace("data.table", quietly = TRUE))
      stopifnot(requireNamespace("Matrix", quietly = TRUE))

      if (!data.table::is.data.table(DT))
        DT <- data.table::as.data.table(DT)
      if (length(knots_per_order) != max_interaction)
        stop("knots_per_order must have length max_interaction")
      if (!all(vars %in% names(DT)))
        stop("vars not all found in DT")

      n <- nrow(DT)

      DT_local <- DT[, ..vars]
      for (v in vars) {
        x <- DT_local[[v]]
        if (is.character(x) ||
            is.logical(x))
          DT_local[[v]] <- factor(x)
      }

      primitives <- setNames(vector("list", length(vars)), vars)
      meta_per_var <- setNames(vector("list", length(vars)), vars)

      for (v in vars) {
        res <- mk_main(DT_local[[v]], v, K = knots_per_order[1L])
        primitives[[v]] <- res
        meta_per_var[[v]] <- res$var_meta
      }

      # state for chunked construction (purely threaded)
      state <- list(
        I_chunks = vector("list", 0L),
        J_chunks = vector("list", 0L),
        P_chunks = vector("list", 0L),
        name_chunks = vector("list", 0L),
        colmeta_chunks = vector("list", 0L),
        chunk_used = 0L,
        p = 0L
      )

      # mains
      for (v in vars) {
        prim <- primitives[[v]]
        if (!length(prim$idxs))
          next
        mains_meta <- lapply(prim$prim_meta, function(m)
          c(list(type = "main"), m))
        p_before <- state$p
        state <- add_cols(state, prim$idxs, prim$names, mains_meta)
        if (state$p > p_before) {
          state$P_chunks[[state$chunk_used]] <- lengths(prim$idxs)[
            lengths(prim$idxs) > 0L
          ]
        }
      }

      # interactions
      if (max_interaction >= 2L) {
        for (d in 2:max_interaction) {
          if (length(vars) < d)
            break

          cmbs <- utils::combn(vars, d, simplify = FALSE)
          Kcap <- knots_per_order[d]

          for (cmb in cmbs) {
            prim_d <- lapply(cmb, function(v) {
              idxs <- primitives[[v]]$idxs
              pm   <- primitives[[v]]$prim_meta
              if (!length(idxs))
                return(list(
                  idxs = list(),
                  names = character(),
                  meta = list()
                ))

              is_num <- length(pm) > 0L &&
                identical(pm[[1]]$kind, "numeric")
              ncap <- if (is_num)
                min(length(idxs), Kcap)
              else
                length(idxs)

              list(idxs  = idxs[seq_len(ncap)],
                   names = primitives[[v]]$names[seq_len(ncap)],
                   meta  = pm[seq_len(ncap)])
            })

            if (any(vapply(prim_d, function(z)
              length(z$idxs), integer(1L)) == 0L))
              next

            batch <- inter_cols_batch_cpp(
              lapply(prim_d, `[[`, "idxs"),
              p_start = state$p
            )
            if (!batch$ncol)
              next

            selection <- batch$selection
            batch_names <- character(batch$ncol)
            batch_meta <- vector("list", batch$ncol)
            for (row in seq_len(batch$ncol)) {
              sel <- selection[row, ]
              nm_parts <- character(d)
              parts_meta <- vector("list", d)
              for (j in seq_len(d)) {
                nm_parts[j] <- prim_d[[j]]$names[[sel[j]]]
                parts_meta[[j]] <- prim_d[[j]]$meta[[sel[j]]]
              }
              batch_names[row] <- paste0(nm_parts, collapse = ":")
              batch_meta[[row]] <- list(
                type = "interaction",
                order = d,
                parts = parts_meta
              )
            }

            state$chunk_used <- state$chunk_used + 1L
            state$I_chunks[[state$chunk_used]] <- batch$i
            state$P_chunks[[state$chunk_used]] <- batch$col_nnz
            state$name_chunks[[state$chunk_used]] <- batch_names
            state$colmeta_chunks[[state$chunk_used]] <- batch_meta
            state$p <- state$p + batch$ncol
          }
        }
      }

      if (state$chunk_used == 0L)
        stop("No basis columns created.")

      I_chunks <- state$I_chunks
      P_chunks <- state$P_chunks
      name_chunks <- state$name_chunks
      colmeta_chunks <- state$colmeta_chunks

      i_vec <- unlist(I_chunks, use.names = FALSE)
      col_nnz <- unlist(P_chunks, use.names = FALSE)

      names_all <- unlist(name_chunks, use.names = FALSE)
      per_col_meta <- unlist(colmeta_chunks, recursive = FALSE, use.names = FALSE)

      X <- methods::new(
        "dgCMatrix",
        i = as.integer(i_vec - 1L),
        p = as.integer(c(0, cumsum(col_nnz))),
        x = rep.int(1, length(i_vec)),
        Dim = as.integer(c(n, length(col_nnz))),
        Dimnames = list(NULL, names_all)
      )

      list(
        X = X,
        colnames = names_all,
        meta = list(per_var = meta_per_var, per_col = per_col_meta)
      )
    },

    hal_prepare_new = function(DT_new, hal_obj, columns = NULL) {
      stopifnot(requireNamespace("data.table", quietly = TRUE))
      stopifnot(requireNamespace("Matrix", quietly = TRUE))

      if (!data.table::is.data.table(DT_new))
        DT_new <- data.table::as.data.table(DT_new)

      vars <- names(hal_obj$meta$per_var)
      if (!all(vars %in% names(DT_new)))
        stop("DT_new is missing required variables")

      DT_local <- DT_new[, ..vars]

      if (!exists("interN_cpp", mode = "function", inherits = TRUE)) {
        stop("interN_cpp() not found. Ensure the C++ code is compiled and loaded.")
      }

      n <- nrow(DT_local)
      colnames_tr <- hal_obj$colnames
      colmeta <- hal_obj$meta$per_col
      if (length(colmeta) != length(colnames_tr))
        stop("hal_obj meta mismatch")
      if (!is.null(columns)) {
        colnames_tr <- colnames_tr[columns]
        colmeta <- colmeta[columns]
      }

      # Stable key for numeric cutpoints (must be used consistently)
      key_num <- function(z)
        formatC(z, digits = 17, format = "fg")

      # --- coerce DT_local types using training meta_per_var ---
      for (v in vars) {
        per <- hal_obj$meta$per_var[[v]]

        if (!is.null(per$levels)) {
          # factor variables: enforce training levels
          x <- DT_local[[v]]

          if (is.character(x) || is.logical(x))
            x <- as.character(x)
          if (!is.factor(x))
            x <- as.character(x)

          lv_tr <- per$levels
          DT_local[[v]] <- factor(x, levels = lv_tr)

          if (anyNA(DT_local[[v]])) {
            bad <- unique(as.character(x[is.na(DT_local[[v]])]))
            stop(sprintf(
              "DT_new has unseen level(s) in %s: %s",
              v,
              paste(bad, collapse = ", ")
            ))
          }

        } else if (!is.null(per$cutpoints)) {
          DT_local[[v]] <- as.numeric(DT_local[[v]])
        } else {
          x <- DT_local[[v]]
          if (is.character(x) ||
              is.logical(x))
            DT_local[[v]] <- factor(x)
        }
      }
      # -------------------------------------------------------------

      # Precompute which primitives are needed (from per_col)
      need_num <- setNames(vector("list", length(vars)), vars)
      need_fac <- setNames(vector("list", length(vars)), vars)

      for (m in colmeta) {
        if (m$type == "main") {
          if (m$kind == "numeric") {
            need_num[[m$var]] <- c(need_num[[m$var]], m$cutpoint)
          } else {
            need_fac[[m$var]] <- c(need_fac[[m$var]], m$level)
          }
        } else if (m$type == "interaction") {
          for (p in m$parts) {
            if (p$kind == "numeric") {
              need_num[[p$var]] <- c(need_num[[p$var]], p$cutpoint)
            } else {
              need_fac[[p$var]] <- c(need_fac[[p$var]], p$level)
            }
          }
        } else {
          stop("Unknown column meta type")
        }
      }

      for (v in vars) {
        if (length(need_num[[v]]) > 0L) {
          need_num[[v]] <- unique(need_num[[v]])
        } else {
          need_num[[v]] <- numeric()
        }

        if (length(need_fac[[v]]) > 0L) {
          need_fac[[v]] <- unique(need_fac[[v]])
        } else {
          need_fac[[v]] <- character()
        }
      }

      # Build index maps: var -> key -> sorted row indices
      num_map <- vector("list", length(vars))
      names(num_map) <- vars
      fac_map <- vector("list", length(vars))
      names(fac_map) <- vars

      for (v in vars) {
        x <- DT_local[[v]]

        # numeric: STANDARD HAL uses I(x >= cut)
        if (is.numeric(x) && length(need_num[[v]])) {
          cuts <- sort(unique(need_num[[v]]))
          nn <- which(!is.na(x) & is.finite(x))

          if (length(nn)) {
            ord <- nn[order(x[nn])]
            xs <- x[ord]
            N <- length(ord)

            # k_lt[j] = number of xs < cuts[j]
            # (left.open=TRUE makes equality go to previous interval => strict <)
            k_lt <- findInterval(cuts, xs, left.open = TRUE)

            idxs <- lapply(k_lt, function(k) {
              start <- k + 1L
              if (start <= N)
                sort.int(ord[start:N], method = "quick")
              else
                integer()
            })

          } else {
            idxs <- lapply(cuts, function(.)
              integer())
          }

          names(idxs) <- key_num(cuts)
          num_map[[v]] <- idxs
        }

        # factor
        if (is.factor(x) && length(need_fac[[v]])) {
          chr <- as.character(x)
          lv_needed <- need_fac[[v]]

          ok <- !is.na(chr)

          idx_by_level <- split(
            seq_along(chr)[ok],
            chr[ok],
            drop = TRUE
          )

          idxs <- lapply(lv_needed, function(L) {
            z <- idx_by_level[[L]]

            if (is.null(z)) {
              integer()
            } else {
              z
            }
          })

          names(idxs) <- lv_needed
          fac_map[[v]] <- idxs
        }
      }

      # Assemble sparse triplets in training column order
      I_chunks <- vector("list", length(colmeta))
      J_chunks <- vector("list", length(colmeta))

      for (j in seq_along(colmeta)) {
        m <- colmeta[[j]]

        if (m$type == "main") {
          if (m$kind == "numeric") {
            idx <- num_map[[m$var]][[key_num(m$cutpoint)]]
          } else {
            idx <- fac_map[[m$var]][[m$level]]
          }

        } else {
          # interaction
          parts_idx <- vector("list", length(m$parts))
          ok <- TRUE

          for (k in seq_along(m$parts)) {
            p <- m$parts[[k]]
            if (p$kind == "numeric") {
              parts_idx[[k]] <- num_map[[p$var]][[key_num(p$cutpoint)]]
            } else {
              parts_idx[[k]] <- fac_map[[p$var]][[p$level]]
            }
            if (is.null(parts_idx[[k]]) ||
                !length(parts_idx[[k]])) {
              ok <- FALSE
              break
            }
          }

          if (!ok) {
            idx <- integer()
          } else if (length(parts_idx) == 1L) {
            idx <- parts_idx[[1L]]
          } else {
            idx <- interN_cpp(parts_idx)
          }
        }

        if (length(idx)) {
          I_chunks[[j]] <- idx
          J_chunks[[j]] <- rep.int(j, length(idx))
        } else {
          I_chunks[[j]] <- integer()
          J_chunks[[j]] <- integer()
        }
      }

      i_vec <- unlist(I_chunks, use.names = FALSE)
      j_vec <- unlist(J_chunks, use.names = FALSE)

      Matrix::sparseMatrix(
        i = if (length(i_vec))
          i_vec
        else
          integer(),
        j = if (length(j_vec))
          j_vec
        else
          integer(),
        x = if (length(i_vec))
          1L
        else
          integer(),
        dims = c(n, length(colnames_tr)),
        dimnames = list(NULL, colnames_tr)
      )
    },



    private_fit = function(data, cause, grid_nodes,...) {

      fit <- tryCatch({

        ####################
        widths <- c(diff(grid_nodes), 1.0)

        needed_cols <- unique(c(.self$basic_covariates, "node", "tij", "deltaij"))

        train_d <- data.table::copy(
          data[, .SD, .SDcols = needed_cols]
        )

        # gid must identify the covariate pattern only, not the covariate-pattern/node pair.
        if (length(.self$basic_covariates) > 0L) {
          train_d[, gid := .GRP, by = c(.self$basic_covariates)]

          group_key <- unique(
            train_d[, c(.self$basic_covariates, "gid"), with = FALSE]
          )
        } else {
          group_key <- data.table::data.table(gid = 1L)
          train_d[, gid := 1L]
        }

        train_d <- train_d[
          !is.na(gid) & !is.na(node) & !is.na(tij)
        ]

        train_d <- train_d[, .(
          tij        = sum(tij),
          deltaij    = sum(as.numeric(deltaij == cause)),
          N_terminal = .N
        ), by = .(gid, node)]


        # node labels are right endpoints: 1, 2, ..., 20
        node_support <- grid_nodes
        train_d[, node_ix := match(node, node_support)]


        setorder(train_d, gid, node_ix)


        ans <- expand_terminal_grouped_cpp(
          gid     = train_d$gid,
          node_ix = train_d$node_ix,
          tij     = train_d$tij,
          deltaij = train_d$deltaij,
          N       = train_d$N_terminal,
          widths  = widths
        )

        train_d <- as.data.table(ans)
        train_d[, node := node_support[node_ix]]

        train_d <- group_key[train_d, on = "gid"]

        setcolorder(
          train_d,
          c(.self$basic_covariates, "gid", "node", "node_ix", "deltaij", "tij", "N_terminal")
        )

        setorder(train_d, gid, node_ix)
        ##################

        node_labels <- paste0("n", seq_along(grid_nodes))

        train_d[, node := factor(
          node_ix,
          levels = seq_along(grid_nodes),
          labels = node_labels
        )]

        if (identical(.self$backend, "hal9001")) {
          variables <- c(.self$basic_covariates, "node")
          encoding <- stats::setNames(vector("list", length(variables)), variables)
          encoded <- list()

          for (variable in variables) {
            value <- train_d[[variable]]
            if (is.character(value) || is.logical(value)) value <- factor(value)
            if (is.factor(value)) {
              variable_levels <- levels(value)
              encoding[[variable]] <- list(
                type = "factor", levels = variable_levels
              )
              if (length(variable_levels) > 1L) {
                for (level in variable_levels[-1L]) {
                  column_name <- paste0(variable, "_", make.names(level))
                  encoded[[column_name]] <- as.numeric(value == level)
                }
              }
            } else {
              encoding[[variable]] <- list(type = "numeric")
              encoded[[variable]] <- as.numeric(value)
            }
          }

          X_raw <- do.call(cbind, encoded)
          if (is.null(dim(X_raw))) X_raw <- matrix(X_raw, ncol = 1L)
          storage.mode(X_raw) <- "double"
          if (nrow(X_raw) == 0L || ncol(X_raw) == 0L) {
            return(make_failed_fit("Empty input data in Learner_hal::private_fit"))
          }

          fit_args <- .self$fit_arguments
          lambda <- fit_args[["lambda"]]
          fit_args[c("family", "lambda", "offset", "weights")] <- NULL
          fit_args[["cv_select"]] <- .self$cross_validation
          fit_args[["prediction_bounds"]] <- c(-Inf, Inf)
          if (!is.na(.self$maxit_prefit) && .self$cross_validation) {
            fit_args[["maxit"]] <- .self$maxit_prefit
          }

          fit_obj <- suppressWarnings(hal9001::fit_hal(
            X = X_raw,
            Y = as.numeric(train_d[["deltaij"]]),
            max_degree = .self$max_degree,
            smoothness_orders = 0,
            num_knots = .self$num_knots,
            family = "poisson",
            lambda = lambda,
            offset = log(train_d[["tij"]]),
            fit_control = fit_args
          ))
          if (!.self$cross_validation && ncol(fit_obj$coefs) > 1L) {
            selected <- ncol(fit_obj$coefs)
            fit_obj$coefs <- fit_obj$coefs[, selected, drop = FALSE]
            fit_obj$lambda_star <- tail(fit_obj$lambda_star, 1L)
          }
          return(attach_psl_fit_meta(fit_obj, list(
            encoding = encoding,
            encoded_names = colnames(X_raw)
          )))
        }

        if (identical(.self$backend, "tokglmnet")) {
          tokens <- tokglmnet_basis(
            train_d, c(.self$basic_covariates, "node"),
            .self$max_degree, .self$num_knots
          )
          penalty_factor <- if (.self$penalize_node_main_effects) {
            rep(1, tokens$ncol)
          } else tokens$default_penalty_factor
          tok_args <- .self$fit_arguments
          tok_args[c("family", "intercept", "penalty.factor")] <- NULL
          if (.self$cross_validation && !is.na(.self$maxit_prefit)) {
            tok_args[["maxit"]] <- .self$maxit_prefit
          }
          fit_obj <- do.call(
            if (.self$cross_validation) cv.tokglmnet else tokglmnet,
            c(list(
            x = tokens,
            y = as.numeric(train_d[["deltaij"]]),
            offset = log(train_d[["tij"]]),
            penalty.factor = penalty_factor,
            intercept = .self$intercept
          ), tok_args))
          if (.self$cross_validation) {
            if (length(fit_obj$lambda.min) != 1L ||
                !is.finite(fit_obj$lambda.min)) {
              return(make_failed_fit("cv.tokglmnet failed in Learner_hal::private_fit"))
            }
            .self$lambda_opt <- as.numeric(fit_obj$lambda.min)
          }
          return(attach_psl_fit_meta(fit_obj, list(backend = "tokglmnet")))
        }

        x_pp <- .self$hal_basis(
          vars = c(.self$basic_covariates, "node"),
          DT = train_d,
          max_interaction = .self$max_degree,
          knots_per_order = .self$num_knots
        )

        if (nrow(x_pp$X) == 0L || ncol(x_pp$X) == 0L) {
          return(make_failed_fit("Empty HAL basis in Learner_hal::private_fit"))
        }

        pf <- if (.self$penalize_node_main_effects) {
          rep(1, ncol(x_pp$X))
        } else {
          1 - grepl("^I\\(\\s*node\\s*==[^)]*\\)$", x_pp$colnames)
        }


        ###########

        X_hal <- x_pp$X
        fit_meta <- x_pp[c("colnames", "meta")]
        y_fit <- as.numeric(train_d[["deltaij"]])
        offset <- log(train_d[["tij"]])
        pf_all <- rep(1, ncol(X_hal))

        ###########



        if (identical(.self$backend, "picasso")) {
          picasso_args <- .self$fit_arguments
          picasso_args[c("family", "intercept", "method")] <- NULL
          if (!is.null(picasso_args[["alpha"]])) {
            if (length(picasso_args$alpha) != 1L ||
                !isTRUE(picasso_args$alpha == 1)) {
              stop("The Picasso backend supports Lasso (`alpha = 1`) only.")
            }
            picasso_args[["alpha"]] <- NULL
          }
          if (!is.null(picasso_args[["penalty.factor"]])) {
            stop("The Picasso backend does not support `penalty.factor`.")
          }
          if (!is.null(picasso_args[["thresh"]]) &&
              is.null(picasso_args[["prec"]])) {
            picasso_args[["prec"]] <- picasso_args[["thresh"]]
          }
          picasso_args[["thresh"]] <- NULL
          if (!is.null(picasso_args[["maxit"]]) &&
              is.null(picasso_args[["max.ite"]])) {
            picasso_args[["max.ite"]] <- picasso_args[["maxit"]]
          }
          picasso_args[["maxit"]] <- NULL
          if (.self$cross_validation && !is.na(.self$maxit_prefit) &&
              is.null(picasso_args[["max.ite"]])) {
            picasso_args[["max.ite"]] <- .self$maxit_prefit
          }

          X_picasso <- as.matrix(X_hal)
          storage.mode(X_picasso) <- "double"
          fit_obj <- suppressWarnings(do.call(
            if (.self$cross_validation) picasso::cv.picasso else picasso::picasso,
            c(list(
              X = X_picasso, Y = y_fit, family = "poisson", method = "l1",
              intercept = .self$intercept, offset = offset
            ), picasso_args)
          ))
          if (.self$cross_validation) {
            if (length(fit_obj$lambda.min) != 1L ||
                !is.finite(fit_obj$lambda.min)) {
              return(make_failed_fit("cv.picasso failed in Learner_hal::private_fit"))
            }
            .self$lambda_opt <- as.numeric(fit_obj$lambda.min)
          } else {
            fit_obj$selected_lambda <- tail(fit_obj$lambda, 1L)
          }
          attach_psl_fit_meta(fit_obj, fit_meta)

        } else if (.self$cross_validation) {
          prefit_args <- .self$fit_arguments

          if (!is.na(.self$maxit_prefit)) {
            prefit_args[["maxit"]] <- .self$maxit_prefit
          }

          cv_fit <- tryCatch(
            suppressWarnings(
              do.call(glmnet::cv.glmnet, c(
                list(
                  x = X_hal,
                  y = y_fit,
                  offset = offset,
                  penalty.factor = pf
                ),
                prefit_args
              ))
            ),
            error = function(e1) {
              tryCatch(
                suppressWarnings(
                  do.call(glmnet::cv.glmnet, c(
                    list(
                      x = X_hal,
                      y = y_fit,
                      offset = offset,
                      penalty.factor = pf_all
                    ),
                    prefit_args
                  ))
                ),
                error = function(e2) NULL
              )
            }
          )

          if (is.null(cv_fit) || length(cv_fit$lambda.min) == 0L || !is.finite(cv_fit$lambda.min)) {
            return(make_failed_fit("cv.glmnet failed in Learner_hal::private_fit"))
          }

          .self$lambda_opt <- as.numeric(cv_fit$lambda.min)

          attach_psl_fit_meta(
            cv_fit,
            meta = fit_meta
          )

        } else {
          glmnet_args <- .self$fit_arguments
          glmnet_args[["penalty.factor"]] <- pf

          fit_obj <- suppressWarnings(
            do.call(glmnet::glmnet, c(
              glmnet_args,
              list(
                x = X_hal,
                y = y_fit,
                offset = offset
              )
            ))
          )

          # A non-CV glmnet fit may contain an entire lambda path.  Keep an
          # explicit default so higher-level prediction returns one hazard per
          # row, consistently with the other non-CV learners.
          fit_obj$selected_lambda <- tail(fit_obj$lambda, 1L)

          attach_psl_fit_meta(
            fit_obj,
            meta = fit_meta
          )
        }

      }, error = function(e) {
        make_failed_fit(conditionMessage(e))
      })

      fit
    },

    private_fit_all_causes = function(data, causes, grid_nodes, ...) {

      fits <- tryCatch({

        n_causes <- length(causes)
        widths <- c(diff(grid_nodes), 1.0)
        node_support <- grid_nodes

        needed_cols <- unique(c(.self$basic_covariates, "node", "tij", "deltaij"))

        train_d <- data.table::copy(
          data[, .SD, .SDcols = needed_cols]
        )

        ## gid identifies covariate pattern only
        if (length(.self$basic_covariates) > 0L) {
          group_key <- unique(train_d[, .SD, .SDcols = .self$basic_covariates])
          group_key[, gid := .I]

          train_d <- group_key[train_d, on = (.self$basic_covariates)]
        } else {
          group_key <- data.table::data.table(gid = 1L)
          train_d[, gid := 1L]
        }

        train_d <- train_d[
          !is.na(gid) & !is.na(node) & !is.na(tij)
        ]

        train_d[, node_ix := match(node, node_support)]

        ## Event counts by cause. This is the cause-dependent part.
        event_counts <- train_d[
          deltaij %in% causes,
          .N,
          by = .(gid, node_ix, deltaij)
        ]

        ## Cause-independent exposure / terminal-count skeleton.
        terminal_base <- train_d[, .(
          tij        = sum(tij),
          N_terminal = .N
        ), by = .(gid, node, node_ix)]

        data.table::setorder(terminal_base, gid, node_ix)

        terminal_base[, deltaij := 0.0]

        ans <- expand_terminal_grouped_cpp(
          gid     = terminal_base$gid,
          node_ix = terminal_base$node_ix,
          tij     = terminal_base$tij,
          deltaij = terminal_base$deltaij,
          N       = terminal_base$N_terminal,
          widths  = widths
        )

        train_long <- data.table::as.data.table(ans)
        train_long[, node := node_support[node_ix]]

        train_long <- group_key[train_long, on = "gid"]

        data.table::setcolorder(
          train_long,
          c(
            intersect(
              c(
                .self$basic_covariates,
                "gid",
                "node",
                "node_ix",
                "deltaij",
                "tij",
                "N_terminal"
              ),
              names(train_long)
            ),
            setdiff(
              names(train_long),
              c(
                .self$basic_covariates,
                "gid",
                "node",
                "node_ix",
                "deltaij",
                "tij",
                "N_terminal"
              )
            )
          )
        )

        data.table::setorder(train_long, gid, node_ix)

        node_labels <- paste0("n", seq_along(grid_nodes))

        train_long[, node := factor(
          node_ix,
          levels = seq_along(grid_nodes),
          labels = node_labels
        )]

        offset <- log(train_long[["tij"]])

        out <- vector("list", n_causes)
        names(out) <- as.character(causes)
        cause_names <- as.character(causes)

        train_index <- train_long[, .(gid, node_ix)]

        if (nrow(event_counts) > 0L) {
          event_wide <- data.table::dcast(
            event_counts,
            gid + node_ix ~ deltaij,
            value.var = "N",
            fill = 0L
          )
        } else {
          event_wide <- unique(train_index)
        }

        missing_causes <- setdiff(cause_names, names(event_wide))

        if (length(missing_causes) > 0L) {
          event_wide[, (missing_causes) := 0L]
        }

        event_wide <- event_wide[
          train_index,
          on = .(gid, node_ix)
        ]

        for (cc in cause_names) {
          ii_na <- which(is.na(event_wide[[cc]]))

          if (length(ii_na) > 0L) {
            data.table::set(event_wide, ii_na, cc, 0L)
          }
        }

        y_mat <- as.matrix(event_wide[, ..cause_names])

        if (identical(.self$backend, "hal9001")) {
          variables <- c(.self$basic_covariates, "node")
          encoding <- stats::setNames(vector("list", length(variables)), variables)
          encoded <- list()
          for (variable in variables) {
            value <- train_long[[variable]]
            if (is.character(value) || is.logical(value)) value <- factor(value)
            if (is.factor(value)) {
              variable_levels <- levels(value)
              encoding[[variable]] <- list(
                type = "factor", levels = variable_levels
              )
              if (length(variable_levels) > 1L) {
                for (level in variable_levels[-1L]) {
                  column_name <- paste0(variable, "_", make.names(level))
                  encoded[[column_name]] <- as.numeric(value == level)
                }
              }
            } else {
              encoding[[variable]] <- list(type = "numeric")
              encoded[[variable]] <- as.numeric(value)
            }
          }
          X_raw <- do.call(cbind, encoded)
          if (is.null(dim(X_raw))) X_raw <- matrix(X_raw, ncol = 1L)
          storage.mode(X_raw) <- "double"
          if (nrow(X_raw) == 0L || ncol(X_raw) == 0L) {
            stop("Empty input data in Learner_hal::private_fit_all_causes")
          }

          fit_args <- .self$fit_arguments
          lambda <- fit_args[["lambda"]]
          fit_args[c("family", "lambda", "offset", "weights")] <- NULL
          fit_args[["cv_select"]] <- .self$cross_validation
          fit_args[["prediction_bounds"]] <- c(-Inf, Inf)
          if (!is.na(.self$maxit_prefit) && .self$cross_validation) {
            fit_args[["maxit"]] <- .self$maxit_prefit
          }

          for (ii in seq_len(n_causes)) {
            out[[ii]] <- tryCatch({
              fit_obj <- suppressWarnings(hal9001::fit_hal(
                X = X_raw,
                Y = as.numeric(y_mat[, ii]),
                max_degree = .self$max_degree,
                smoothness_orders = 0,
                num_knots = .self$num_knots,
                family = "poisson",
                lambda = lambda,
                offset = offset,
                fit_control = fit_args
              ))
              if (!.self$cross_validation && ncol(fit_obj$coefs) > 1L) {
                selected <- ncol(fit_obj$coefs)
                fit_obj$coefs <- fit_obj$coefs[, selected, drop = FALSE]
                fit_obj$lambda_star <- tail(fit_obj$lambda_star, 1L)
              }
              attach_psl_fit_meta(fit_obj, list(
                encoding = encoding,
                encoded_names = colnames(X_raw)
              ))
            }, error = function(e) {
              make_failed_fit(paste0(
                "hal9001 failed in Learner_hal::private_fit_all_causes for cause ",
                causes[ii], ": ", conditionMessage(e)
              ))
            })
          }
          return(out)
        }

        if (identical(.self$backend, "tokglmnet")) {
          tokens <- tokglmnet_basis(
            train_long, c(.self$basic_covariates, "node"),
            .self$max_degree, .self$num_knots
          )
          penalty_factor <- if (.self$penalize_node_main_effects) {
            rep(1, tokens$ncol)
          } else tokens$default_penalty_factor
          tok_args <- .self$fit_arguments
          tok_args[c("family", "intercept", "penalty.factor")] <- NULL
          if (.self$cross_validation && !is.na(.self$maxit_prefit)) {
            tok_args[["maxit"]] <- .self$maxit_prefit
          }
          for (ii in seq_len(n_causes)) {
            out[[ii]] <- tryCatch({
              fit_obj <- do.call(
                if (.self$cross_validation) cv.tokglmnet else tokglmnet,
                c(list(
                x = tokens,
                y = as.numeric(y_mat[, ii]),
                offset = offset,
                penalty.factor = penalty_factor,
                intercept = .self$intercept
              ), tok_args))
              if (.self$cross_validation &&
                  (length(fit_obj$lambda.min) != 1L ||
                   !is.finite(fit_obj$lambda.min))) {
                stop("Cross-validated tokglmnet fit did not select a lambda.")
              }
              attach_psl_fit_meta(fit_obj, list(backend = "tokglmnet"))
            }, error = function(e) {
              make_failed_fit(paste0(
                "tokglmnet failed in Learner_hal::private_fit_all_causes for cause ",
                causes[ii], ": ", conditionMessage(e)
              ))
            })
          }
          return(out)
        }

        x_pp <- .self$hal_basis(
          vars = c(.self$basic_covariates, "node"),
          DT = train_long,
          max_interaction = .self$max_degree,
          knots_per_order = .self$num_knots
        )

        if (nrow(x_pp$X) == 0L || ncol(x_pp$X) == 0L) {
          stop("Empty HAL basis in Learner_hal::private_fit_all_causes")
        }
        X_hal <- x_pp$X
        fit_meta <- x_pp[c("colnames", "meta")]
        pf <- if (.self$penalize_node_main_effects) {
          rep(1, ncol(X_hal))
        } else {
          1 - grepl("^I\\(\\s*node\\s*==[^)]*\\)$", x_pp$colnames)
        }
        pf_all <- rep(1, ncol(X_hal))

        if (identical(.self$backend, "picasso")) {
          picasso_args <- .self$fit_arguments
          picasso_args[c("family", "intercept", "method")] <- NULL
          if (!is.null(picasso_args[["alpha"]])) {
            if (length(picasso_args$alpha) != 1L ||
                !isTRUE(picasso_args$alpha == 1)) {
              stop("The Picasso backend supports Lasso (`alpha = 1`) only.")
            }
            picasso_args[["alpha"]] <- NULL
          }
          if (!is.null(picasso_args[["penalty.factor"]])) {
            stop("The Picasso backend does not support `penalty.factor`.")
          }
          if (!is.null(picasso_args[["thresh"]]) &&
              is.null(picasso_args[["prec"]])) {
            picasso_args[["prec"]] <- picasso_args[["thresh"]]
          }
          picasso_args[["thresh"]] <- NULL
          if (!is.null(picasso_args[["maxit"]]) &&
              is.null(picasso_args[["max.ite"]])) {
            picasso_args[["max.ite"]] <- picasso_args[["maxit"]]
          }
          picasso_args[["maxit"]] <- NULL
          if (.self$cross_validation && !is.na(.self$maxit_prefit) &&
              is.null(picasso_args[["max.ite"]])) {
            picasso_args[["max.ite"]] <- .self$maxit_prefit
          }
          X_picasso <- as.matrix(X_hal)
          storage.mode(X_picasso) <- "double"

          for (ii in seq_len(n_causes)) {
            out[[ii]] <- tryCatch({
              fit_obj <- suppressWarnings(do.call(
                if (.self$cross_validation) {
                  picasso::cv.picasso
                } else {
                  picasso::picasso
                },
                c(list(
                  X = X_picasso, Y = as.numeric(y_mat[, ii]),
                  family = "poisson", method = "l1",
                  intercept = .self$intercept, offset = offset
                ), picasso_args)
              ))
              if (.self$cross_validation) {
                if (length(fit_obj$lambda.min) != 1L ||
                    !is.finite(fit_obj$lambda.min)) {
                  stop("Cross-validated Picasso fit did not select a lambda.")
                }
                .self$lambda_opt <- as.numeric(fit_obj$lambda.min)
              } else {
                fit_obj$selected_lambda <- tail(fit_obj$lambda, 1L)
              }
              attach_psl_fit_meta(fit_obj, fit_meta)
            }, error = function(e) {
              make_failed_fit(paste0(
                "Picasso failed in Learner_hal::private_fit_all_causes for cause ",
                causes[ii], ": ", conditionMessage(e)
              ))
            })
          }

        } else if (.self$cross_validation) {

          prefit_args <- .self$fit_arguments

          if (!is.na(.self$maxit_prefit)) {
            prefit_args[["maxit"]] <- .self$maxit_prefit
          }

          for (ii in seq_len(n_causes)) {
            cause_i <- causes[ii]

            y <- as.numeric(y_mat[, ii])


            cv_fit <- tryCatch(
              suppressWarnings(
                do.call(glmnet::cv.glmnet, c(
                  list(
                    x = X_hal,
                    y = as.numeric(y),
                    offset = offset,
                    penalty.factor = pf
                  ),
                  prefit_args
                ))
              ),
              error = function(e1) {
                tryCatch(
                  suppressWarnings(
                    do.call(glmnet::cv.glmnet, c(
                      list(
                        x = X_hal,
                        y = as.numeric(y),
                        offset = offset,
                        penalty.factor = pf_all
                      ),
                      prefit_args
                    ))
                  ),
                  error = function(e2) NULL
                )
              }
            )

            if (
              is.null(cv_fit) ||
              length(cv_fit$lambda.min) == 0L ||
              !is.finite(cv_fit$lambda.min)
            ) {
              out[[ii]] <- make_failed_fit(
                paste0(
                  "cv.glmnet failed in Learner_hal::private_fit_all_causes for cause ",
                  as.character(cause_i)
                )
              )
            } else {
              out[[ii]] <- attach_psl_fit_meta(
                cv_fit,
                meta = fit_meta
              )
            }
          }

        } else {

          glmnet_args <- .self$fit_arguments
          glmnet_args[["penalty.factor"]] <- pf

          for (ii in seq_len(n_causes)) {

            cause_i <- causes[ii]

            y <- as.numeric(y_mat[, ii])

            out[[ii]] <- tryCatch({

              fit_obj <- suppressWarnings(
                do.call(glmnet::glmnet, c(
                  glmnet_args,
                  list(
                    x = X_hal,
                    y = as.numeric(y),
                    offset = offset
                  )
                ))
              )

              fit_obj$selected_lambda <- tail(fit_obj$lambda, 1L)

              attach_psl_fit_meta(
                fit_obj,
                meta = fit_meta
              )

            }, error = function(e) {
              make_failed_fit(
                paste0(
                  "glmnet failed in Learner_hal::private_fit_all_causes for cause ",
                  as.character(cause_i),
                  ": ",
                  conditionMessage(e)
                )
              )
            })
          }
        }

        out

      }, error = function(e) {

        out <- vector("list", length(causes))
        names(out) <- as.character(causes)

        for (ii in seq_along(out)) {
          out[[ii]] <- make_failed_fit(conditionMessage(e))
        }

        out
      })

      fits
    },

    private_predictor = function(model, newdata, grid_nodes, ...) {

      pred_cols <- unique(c(.self$basic_covariates, "node"))

      x <- data.table::copy(
        newdata[, .SD, .SDcols = pred_cols]
      )

      data.table::setnames(x, "node", "terminal_node")

      x[, pred_id := .I]

      x[, terminal_node_ix := match(terminal_node, grid_nodes)]

      if (anyNA(x$terminal_node_ix)) {
        stop("Some terminal_node values are not exactly in grid_nodes.")
      }

      if (any(x$terminal_node_ix < 1L)) {
        stop("Some terminal_node_ix values are smaller than 1.")
      }

      n_expanded <- sum(x$terminal_node_ix)

      if (n_expanded == 0L) {
        return(numeric(0L))
      }

      if (is_failed_fit(model)) {
        return(rep(NA_real_, n_expanded))
      }

      fit_meta <- get_psl_fit_meta(model)

      if (is.null(fit_meta)) {
        return(rep(NA_real_, n_expanded))
      }

      idx <- rep.int(seq_len(nrow(x)), times = x$terminal_node_ix)

      pred_grid <- x[idx]

      # pred_grid[, node_ix := sequence(x$terminal_node_ix)]
      # pred_grid[, node_raw := grid_nodes[node_ix]]
      #
      # pred_grid[, `:=`(
      #   tij = 1.0,
      #   deltaij = 0.0
      # )]
      #
      # node_labels <- paste0("n", seq_along(grid_nodes))
      # names(node_labels) <- as.character(grid_nodes)
      #
      # pred_grid[, node := factor(
      #   node_labels[as.character(node_raw)],
      #   levels = node_labels
      # )]
      #
      # pred_grid[, node_raw := NULL]

      pred_grid[, node_ix := sequence(x$terminal_node_ix)]

      pred_grid[, `:=`(
        tij = 1.0,
        deltaij = 0.0
      )]

      node_labels <- paste0("n", seq_along(grid_nodes))

      pred_grid[, node := factor(
        node_ix,
        levels = seq_along(grid_nodes),
        labels = node_labels
      )]

      if (identical(.self$backend, "tokglmnet")) {
        pred_args <- list(
          object = model,
          newdata = pred_grid,
          newoffset = rep(0, nrow(pred_grid)),
          type = "response"
        )
        dots <- list(...)
        if (is.null(dots[["s"]])) pred_args[["s"]] <- model$selected_lambda
        out <- try(do.call(predict, c(pred_args, dots)), silent = TRUE)
        if (inherits(out, "try-error") || length(out) != n_expanded) {
          return(rep(NA_real_, n_expanded))
        }
        return(as.numeric(out))
      }

      if (identical(.self$backend, "hal9001")) {
        encoded <- list()
        for (variable in names(fit_meta$encoding)) {
          value <- pred_grid[[variable]]
          variable_encoding <- fit_meta$encoding[[variable]]
          if (identical(variable_encoding$type, "factor")) {
            value <- factor(value, levels = variable_encoding$levels)
            if (anyNA(value)) {
              return(rep(NA_real_, n_expanded))
            }
            if (length(variable_encoding$levels) > 1L) {
              for (level in variable_encoding$levels[-1L]) {
                column_name <- paste0(variable, "_", make.names(level))
                encoded[[column_name]] <- as.numeric(value == level)
              }
            }
          } else {
            encoded[[variable]] <- as.numeric(value)
          }
        }
        X_new <- do.call(cbind, encoded)
        if (is.null(dim(X_new))) X_new <- matrix(X_new, ncol = 1L)
        storage.mode(X_new) <- "double"
        X_new <- try(
          X_new[, fit_meta$encoded_names, drop = FALSE],
          silent = TRUE
        )
        if (inherits(X_new, "try-error")) {
          return(rep(NA_real_, n_expanded))
        }
        out <- try(stats::predict(
          model,
          new_data = X_new,
          offset = rep(0, nrow(X_new)),
          type = "response",
          ...
        ), silent = TRUE)
        if (inherits(out, "try-error")) {
          return(rep(NA_real_, n_expanded))
        }
        out <- as.numeric(out)
        if (length(out) != n_expanded) {
          return(rep(NA_real_, n_expanded))
        }
        return(out)
      }

      dots <- list(...)
      cv_model <- inherits(model, "cv.glmnet")
      poisson_model <- if (cv_model) model$glmnet.fit else model
      if (identical(.self$backend, "glmnet") &&
          inherits(poisson_model, "fishnet") &&
          (length(dots) == 0L || identical(names(dots), "s")) &&
          (!"s" %in% names(dots) || !is.null(dots$s))) {
        out <- try({
          coef_args <- list(object = model, type = "coefficients")
          if (!is.null(dots$s)) {
            coef_args$s <- dots$s
          } else if (cv_model) {
            coef_args$s <- "lambda.min"
          } else if (length(model$selected_lambda) == 1L &&
                     is.finite(model$selected_lambda)) {
            coef_args$s <- model$selected_lambda
          }
          beta <- do.call(stats::predict, coef_args)
          # A prediction covering several lambdas was rejected by the
          # original length check. Preserve that behavior.
          if (ncol(beta) != 1L || nrow(beta) != length(fit_meta$colnames) + 1L) {
            return(rep(NA_real_, n_expanded))
          }
          if (!anyNA(beta) && !any(is.infinite(beta))) {
            active <- Matrix::which(beta[-1L, , drop = FALSE] != 0)
            x_active <- .self$hal_prepare_new(pred_grid, fit_meta, active)
            # Keep the intercept first, as in predict.glmnet().
            exp(as.numeric(methods::cbind2(1, methods::as(x_active, "dMatrix")) %*%
              beta[c(1L, active + 1L), , drop = FALSE]))
          } else {
            NULL
          }
        }, silent = TRUE)
        if (inherits(out, "try-error")) {
          return(rep(NA_real_, n_expanded))
        }
        if (!is.null(out)) return(out)
      }

      X_new <- try(
        .self$hal_prepare_new(pred_grid, fit_meta),
        silent = TRUE
      )

      if (inherits(X_new, "try-error")) {
        return(rep(NA_real_, n_expanded))
      }

      if (is.null(X_new) || nrow(X_new) == 0L || ncol(X_new) == 0L) {
        return(rep(NA_real_, n_expanded))
      }

      if (identical(.self$backend, "picasso")) {
        X_new <- as.matrix(X_new)
        storage.mode(X_new) <- "double"
        dots <- list(...)
        prediction_model <- model
        if (inherits(model, "cv.picasso") &&
            is.numeric(dots[["s"]]) && length(dots[["s"]]) == 1L) {
          prediction_model <- model$picasso.fit
        }
        pred_args <- list(
          object = prediction_model,
          newdata = X_new,
          type = "response",
          newoffset = rep(0, nrow(X_new))
        )
        if (inherits(model, "cv.picasso") && is.null(dots[["s"]])) {
          pred_args[["s"]] <- "lambda.min"
        }
        if (!inherits(model, "cv.picasso") && is.null(dots[["s"]]) &&
            length(model$selected_lambda) == 1L &&
            is.finite(model$selected_lambda)) {
          pred_args[["s"]] <- model$selected_lambda
        }
        out <- try(do.call(stats::predict, c(pred_args, dots)), silent = TRUE)
        if (inherits(out, "try-error")) {
          return(rep(NA_real_, n_expanded))
        }
        out <- as.numeric(out)
        if (length(out) != n_expanded) {
          return(rep(NA_real_, n_expanded))
        }
        return(out)
      }

      pred_args <- list(
        object = model,
        newx = X_new,
        newoffset = rep(0.0, nrow(X_new)),
        type = "response"
      )

      dots <- list(...)

      if (inherits(model, "cv.glmnet") && is.null(dots[["s"]])) {
        pred_args[["s"]] <- "lambda.min"
      }

      if (!inherits(model, "cv.glmnet") && is.null(dots[["s"]]) &&
          length(model$selected_lambda) == 1L &&
          is.finite(model$selected_lambda)) {
        pred_args[["s"]] <- model$selected_lambda
      }

      out <- try(
        do.call(predict, c(pred_args, dots)),
        silent = TRUE
      )

      if (inherits(out, "try-error")) {
        return(rep(NA_real_, n_expanded))
      }

      out <- as.numeric(out)

      if (length(out) != n_expanded) {
        return(rep(NA_real_, n_expanded))
      }

      out
    }
  )
)


#' GAM learner via `mgcv::bam`
#'
#' `Learner_gam` is a Reference Class implementing the learner interface
#' used by [Superlearner()] and [fit_learner()].
#'
#' **User-facing API:** users should **only initialize** the learner and pass it
#' to [Superlearner()] / [fit_learner()]. The remaining methods documented below
#' are part of the internal learner interface and are **not meant to be called
#' directly by users**.
#'
#' **Wrapper role:** this class wraps `mgcv::bam` in a piecewise-constant hazard
#' workflow. The package-specific contribution is to provide a convenient
#' interface for the long-format Poisson likelihood with offsets for time at risk,
#' and optional node terms encoding the baseline hazard, while forwarding standard
#' `mgcv::bam` arguments supplied via `...`.
#'
#' @section Model:
#' Let \eqn{0=t_0 < t_1 < \cdots < t_m}{0=t0 < t1 < ... < tm} denote time knots and
#' define interval indicators \eqn{I_k(t)=1\{t\in(t_k,t_{k+1}]\}}{Ik(t)=I(t in (tk, t{k+1}])}.
#' The piecewise-constant hazard model with an additive predictor is
#' \deqn{
#'   \lambda(t \mid x) = \sum_{k=0}^{m} I_k(t)\,\exp\{\eta(x) + \gamma_k\}.
#' }{
#'   lambda(t|x) = sum_{k=0}^m Ik(t) * exp(eta(x) + gamma_k).
#' }
#' The additive predictor \eqn{\eta(x)}{eta(x)} is constructed from `covariates`
#' (smooth terms such as `s(age)` and/or linear terms) and estimated by `mgcv`.
#'
#' @param covariates `character`. Right-hand-side terms, including `mgcv` smooths
#'   (e.g. `"s(age)"`) and/or linear terms (e.g. `"value_LDL"`).
#' @param cross_validation `logical`. Included for compatibility with the learner
#'   interface; smoothing selection is controlled by `mgcv` and arguments in `...`.
#'
#' @section Fields:
#' \describe{
#'   \item{`covariates` (`character`)}{Terms used to build the additive predictor (may include `s()` terms).}
#'   \item{`cross_validation` (`logical`)}{Workflow flag; see Details.}
#'   \item{`intercept` (`logical`)}{Whether to include an intercept.}
#'   \item{`formula` (`character`)}{Formula string passed to `mgcv::bam`.}
#'   \item{`learner` (`function`)}{Backend fitter (`mgcv::bam`).}
#'   \item{`fit_arguments` (`list`)}{Additional arguments forwarded to `mgcv::bam`.}
#' }
#'
#' @section Methods (internal learner interface):
#' \describe{
#'   \item{`initialize(...)`}{Construct and configure the learner. This is the only method users should call.}
#'   \item{`private_fit(data, ...)`}{Internal. Fits a Poisson GAM with offset `log(tij)` on long-format data.}
#'   \item{`private_fit_all_causes(data, ...)`}{Internal. Fits cause-specific Poisson GAMs for all requested causes using a shared long-format data setup.}
#'   \item{`private_predictor(model, newdata, ...)`}{Internal. Predicts hazards on the response scale.}
#' }
#'
#' @examples
#' lrn <- Learner_gam(covariates = c("s(age)", "value_LDL"))
#'
#' @export Learner_gam
#' @exportClass Learner_gam
Learner_gam <- setRefClass(
  "Learner_gam",
  fields = list(
    covariates = "character",
    basic_covariates= "character",
    cross_validation = "logical",
    intercept = "logical",
    formula = "character",
    learner = "function",
    fit_arguments = "list"
  ),
  methods = list(
    initialize = function(covariates = NULL,
                          cross_validation = FALSE,
                          ...) {

      covariates_use <- if (is.null(covariates)) {
        character(0L)
      } else {
        covariates
      }

      .self$covariates <- covariates_use
      .self$cross_validation <- cross_validation
      .self$intercept <- TRUE

      .self$formula <- create_formula_gam(
        covariates = .self$covariates
      )

      .self$learner <- mgcv::bam

      .self$fit_arguments <- list(...)
      .self$fit_arguments[['family']] <- poisson()
      .self$basic_covariates <- .self$basic_covariates_constructor(covariates_use)


    },


    basic_covariates_constructor= function(covs) {

      if (is.null(covs) || length(covs) == 0L) {
        return(character(0L))
      }

      covs <- covs[
        is.character(covs) &
          !is.na(covs) &
          nzchar(covs)
      ]

      out <- unlist(
        lapply(covs, function(term) {
          tryCatch(
            all.vars(str2lang(term)),
            error = function(e) {
              tryCatch(
                all.vars(stats::terms(stats::as.formula(paste("~", term)))),
                error = function(e2) character(0)
              )
            }
          )
        }),
        use.names = FALSE
      )

      unique(out)
    },



    private_fit = function(data, cause, grid_nodes,...) {

      fit <- tryCatch({

        ####################
        widths <- c(diff(grid_nodes), 1.0)

        needed_cols <- unique(c(.self$basic_covariates, "node", "tij", "deltaij"))

        train_d <- data.table::copy(
          data[, .SD, .SDcols = needed_cols]
        )

        # gid must identify the covariate pattern only, not the covariate-pattern/node pair.
        if (length(.self$basic_covariates) > 0L) {
          train_d[, gid := .GRP, by = c(.self$basic_covariates)]

          group_key <- unique(
            train_d[, c(.self$basic_covariates, "gid"), with = FALSE]
          )
        } else {
          group_key <- data.table::data.table(gid = 1L)
          train_d[, gid := 1L]
        }

        train_d <- train_d[
          !is.na(gid) & !is.na(node) & !is.na(tij)
        ]

        train_d <- train_d[, .(
          tij        = sum(tij),
          deltaij    = sum(as.numeric(deltaij == cause)),
          N_terminal = .N
        ), by = .(gid, node)]


        # node labels are right endpoints: 1, 2, ..., 20
        node_support <- grid_nodes
        train_d[, node_ix := match(node, node_support)]


        setorder(train_d, gid, node_ix)


        ans <- expand_terminal_grouped_cpp(
          gid     = train_d$gid,
          node_ix = train_d$node_ix,
          tij     = train_d$tij,
          deltaij = train_d$deltaij,
          N       = train_d$N_terminal,
          widths  = widths
        )

        train_d <- as.data.table(ans)
        train_d[, node := node_support[node_ix]]

        train_d <- group_key[train_d, on = "gid"]

        setcolorder(
          train_d,
          c(.self$basic_covariates, "gid", "node", "node_ix", "deltaij", "tij", "N_terminal")
        )

        setorder(train_d, gid, node_ix)
        ##################

        node_labels <- paste0("n", seq_along(grid_nodes))

        train_d[, node := factor(
          node_ix,
          levels = seq_along(grid_nodes),
          labels = node_labels
        )]

        .self$fit_arguments$formula <- as.formula(.self$formula)

        do.call(.self$learner, c(
          .self$fit_arguments,
          list(
            data = train_d,
            offset = log(train_d[["tij"]])
          )
        ))

      }, error = function(e) {
        make_failed_fit(conditionMessage(e))
      })

      fit
    },

    private_fit_all_causes = function(data, causes, grid_nodes, ...) {

      fits <- tryCatch({

        n_causes <- length(causes)
        widths <- c(diff(grid_nodes), 1.0)
        node_support <- grid_nodes

        needed_cols <- unique(c(.self$basic_covariates, "node", "tij", "deltaij"))

        train_d <- data.table::copy(
          data[, .SD, .SDcols = needed_cols]
        )

        ## gid identifies covariate pattern only
        if (length(.self$basic_covariates) > 0L) {
          group_key <- unique(train_d[, .SD, .SDcols = .self$basic_covariates])
          group_key[, gid := .I]

          train_d <- group_key[train_d, on = (.self$basic_covariates)]
        } else {
          group_key <- data.table::data.table(gid = 1L)
          train_d[, gid := 1L]
        }

        train_d <- train_d[
          !is.na(gid) & !is.na(node) & !is.na(tij)
        ]

        train_d[, node_ix := match(node, node_support)]

        ## Event counts by cause. This is the only cause-dependent part.
        event_counts <- train_d[
          deltaij %in% causes,
          .N,
          by = .(gid, node_ix, deltaij)
        ]

        ## Cause-independent exposure / terminal-count skeleton.
        terminal_base <- train_d[, .(
          tij        = sum(tij),
          N_terminal = .N
        ), by = .(gid, node, node_ix)]

        data.table::setorder(terminal_base, gid, node_ix)

        terminal_base[, deltaij := 0.0]

        ans <- expand_terminal_grouped_cpp(
          gid     = terminal_base$gid,
          node_ix = terminal_base$node_ix,
          tij     = terminal_base$tij,
          deltaij = terminal_base$deltaij,
          N       = terminal_base$N_terminal,
          widths  = widths
        )

        train_long <- data.table::as.data.table(ans)
        train_long[, node := node_support[node_ix]]

        train_long <- group_key[train_long, on = "gid"]

        data.table::setcolorder(
          train_long,
          c(
            intersect(
              c(
                .self$basic_covariates,
                "gid",
                "node",
                "node_ix",
                "deltaij",
                "tij",
                "N_terminal"
              ),
              names(train_long)
            ),
            setdiff(
              names(train_long),
              c(
                .self$basic_covariates,
                "gid",
                "node",
                "node_ix",
                "deltaij",
                "tij",
                "N_terminal"
              )
            )
          )
        )

        data.table::setorder(train_long, gid, node_ix)

        node_labels <- paste0("n", seq_along(grid_nodes))

        train_long[, node := factor(
          node_ix,
          levels = seq_along(grid_nodes),
          labels = node_labels
        )]

        offset <- log(train_long[["tij"]])

        fit_args <- .self$fit_arguments
        fit_args[["formula"]] <- as.formula(.self$formula)

        out <- vector("list", n_causes)
        names(out) <- as.character(causes)
        cause_names <- as.character(causes)

        train_index <- train_long[, .(gid, node_ix)]

        if (nrow(event_counts) > 0L) {
          event_wide <- data.table::dcast(
            event_counts,
            gid + node_ix ~ deltaij,
            value.var = "N",
            fill = 0L
          )
        } else {
          event_wide <- unique(train_index)
        }

        missing_causes <- setdiff(cause_names, names(event_wide))

        if (length(missing_causes) > 0L) {
          event_wide[, (missing_causes) := 0L]
        }

        event_wide <- event_wide[
          train_index,
          on = .(gid, node_ix)
        ]

        for (cc in cause_names) {
          ii_na <- which(is.na(event_wide[[cc]]))

          if (length(ii_na) > 0L) {
            data.table::set(event_wide, ii_na, cc, 0L)
          }
        }

        y_mat <- as.matrix(event_wide[, ..cause_names])

        for (ii in seq_len(n_causes)) {

          cause_i <- causes[ii]

          y <- as.numeric(y_mat[, ii])

          train_long[, deltaij := y]

          out[[ii]] <- tryCatch(
            do.call(.self$learner, c(
              fit_args,
              list(
                data = train_long,
                offset = offset
              )
            )),
            error = function(e) {
              make_failed_fit(
                paste0(
                  "mgcv::bam failed in Learner_gam::private_fit_all_causes for cause ",
                  as.character(cause_i),
                  ": ",
                  conditionMessage(e)
                )
              )
            }
          )
        }

        out

      }, error = function(e) {

        out <- vector("list", length(causes))
        names(out) <- as.character(causes)

        for (ii in seq_along(out)) {
          out[[ii]] <- make_failed_fit(conditionMessage(e))
        }

        out
      })

      fits
    },

    private_predictor = function(model, newdata, grid_nodes, ...) {

      pred_cols <- unique(c(.self$basic_covariates, "node"))

      x <- data.table::copy(
        newdata[, .SD, .SDcols = pred_cols]
      )

      data.table::setnames(x, "node", "terminal_node")

      x[, pred_id := .I]

      x[, terminal_node_ix := match(terminal_node, grid_nodes)]

      if (anyNA(x$terminal_node_ix)) {
        stop("Some terminal_node values are not exactly in grid_nodes.")
      }

      if (any(x$terminal_node_ix < 1L)) {
        stop("Some terminal_node_ix values are smaller than 1.")
      }

      n_expanded <- sum(x$terminal_node_ix)

      if (n_expanded == 0L) {
        return(numeric(0L))
      }

      if (is_failed_fit(model)) {
        return(rep(NA_real_, n_expanded))
      }

      idx <- rep.int(seq_len(nrow(x)), times = x$terminal_node_ix)

      pred_grid <- x[idx]

      pred_grid[, node_ix := sequence(x$terminal_node_ix)]

      pred_grid[, `:=`(
        tij = 1.0,
        deltaij = 0.0
      )]

      node_labels <- paste0("n", seq_along(grid_nodes))

      pred_grid[, node := factor(
        node_ix,
        levels = seq_along(grid_nodes),
        labels = node_labels
      )]

      pred_grid[, pred_row_ix := .I]

      prediction_rows <- seq_len(nrow(pred_grid))

      if (!is.null(model$xlevels) && "node" %in% names(model$xlevels)) {
        pred_grid[, node := factor(
          as.character(node),
          levels = model$xlevels[["node"]]
        )]

        prediction_rows <- pred_grid[!is.na(node), pred_row_ix]
      }

      out <- rep(NA_real_, n_expanded)

      if (length(prediction_rows) == 0L) {
        return(out)
      }

      pred_input <- pred_grid[prediction_rows]

      pred <- try(
        predict(
          model,
          newdata = pred_input,
          type = "response",
          offset = log(1),
          ...
        ),
        silent = TRUE
      )

      if (inherits(pred, "try-error")) {
        return(rep(NA_real_, n_expanded))
      }

      pred <- as.numeric(pred)

      if (length(pred) != length(prediction_rows)) {
        return(rep(NA_real_, n_expanded))
      }

      out[prediction_rows] <- pred

      out
    }
  )
)


#' Piece-wise constant hazard via `xgboost`
#'
#' @export Learner_xgboost
#' @exportClass Learner_xgboost
Learner_xgboost <- setRefClass(
  "Learner_xgboost",
  fields = list(
    covariates = "character",
    cross_validation = "logical",
    rebalance = "logical",
    formula = "character",
    learner = "function",
    baseline_model = "list",
    basic_covariates = "character",
    fit_arguments = "list",
    params = "list",
    nrounds = "numeric",
    nfold = "numeric",
    early_stopping_rounds = "numeric",
    verbose = "numeric"
  ),
  methods = list(

    initialize = function(covariates = NA_character_,
                          cross_validation = TRUE,
                          params = list(),
                          nrounds = 800,
                          nfold = 5,
                          early_stopping_rounds = 20,
                          verbose = 0,
                          ...) {

      .self$covariates <- covariates
      .self$cross_validation <- cross_validation
      .self$baseline_model <- list()

      covariates_use <- covariates[
        is.character(covariates) &
          !is.na(covariates) &
          nzchar(covariates)
      ]

      rhs_terms <- c(
        covariates_use,
        "node"
      )

      ## Raw xgboost model:
      ## deltaij ~ covariates + node - 1 + offset(log(tij))
      .self$formula <- paste0(
        "deltaij ~ ",
        paste(rhs_terms, collapse = " + "),
        " - 1 + offset(log(tij))"
      )

      default_params <- list(
        objective = "count:poisson",
        eval_metric = "poisson-nloglik",
        eta = 0.01,
        max_depth = 2,
        alpha = 0.5,
        lambda = 0.5
      )

      if (length(params) > 0L) {
        default_params[names(params)] <- params
      }

      .self$params <- default_params

      .self$nrounds <- as.numeric(nrounds)
      .self$nfold <- as.numeric(nfold)
      .self$early_stopping_rounds <- as.numeric(early_stopping_rounds)
      .self$verbose <- as.numeric(verbose)

      .self$fit_arguments <- list(...)

      if (.self$cross_validation) {
        .self$learner <- xgboost::xgb.cv
      } else {
        .self$learner <- xgboost::xgb.train
      }

      .self$basic_covariates <- .self$basic_covariates_constructor(
        covariates
      )
    },

    basic_covariates_constructor = function(covs) {

      covs <- covs[
        is.character(covs) &
          !is.na(covs) &
          nzchar(covs)
      ]

      out <- unlist(
        lapply(covs, function(term) {
          tryCatch(
            all.vars(str2lang(term)),
            error = function(e) {
              tryCatch(
                all.vars(
                  stats::terms(
                    stats::as.formula(
                      paste("~", term)
                    )
                  )
                ),
                error = function(e2) character(0)
              )
            }
          )
        }),
        use.names = FALSE
      )

      unique(out)
    },

    private_fit = function(data, cause, grid_nodes, ...) {
      fit <- tryCatch({
        widths <- c(diff(grid_nodes), 1.0)
        node_support <- grid_nodes

        needed_cols <- unique(c(
          .self$basic_covariates,
          "node",
          "tij",
          "deltaij"
        ))

        train_d <- data.table::copy(
          data[, .SD, .SDcols = needed_cols]
        )

        if (length(.self$basic_covariates) > 0L) {
          group_key <- unique(
            train_d[, .SD, .SDcols = .self$basic_covariates]
          )
          group_key[, gid := .I]
          train_d <- group_key[train_d, on = (.self$basic_covariates)]
        } else {
          group_key <- data.table::data.table(gid = 1L)
          train_d[, gid := 1L]
        }

        train_d <- train_d[
          !is.na(gid) & !is.na(node) & !is.na(tij)
        ]

        train_d <- train_d[, .(
          tij = sum(tij),
          deltaij = sum(as.numeric(deltaij == cause)),
          N_terminal = .N
        ), by = .(gid, node)]

        train_d[, node_ix := match(node, node_support)]
        data.table::setorder(train_d, gid, node_ix)

        ans <- expand_terminal_grouped_cpp(
          gid = train_d$gid,
          node_ix = train_d$node_ix,
          tij = train_d$tij,
          deltaij = train_d$deltaij,
          N = train_d$N_terminal,
          widths = widths
        )

        train_d <- data.table::as.data.table(ans)
        train_d[, node := node_support[node_ix]]
        train_d <- group_key[train_d, on = "gid"]

        data.table::setcolorder(
          train_d,
          c(
            intersect(
              c(
                .self$basic_covariates,
                "gid", "node", "node_ix", "deltaij", "tij",
                "N_terminal"
              ),
              names(train_d)
            ),
            setdiff(
              names(train_d),
              c(
                .self$basic_covariates,
                "gid", "node", "node_ix", "deltaij", "tij",
                "N_terminal"
              )
            )
          )
        )
        data.table::setorder(train_d, gid, node_ix)

        node_labels <- paste0("n", seq_along(grid_nodes))
        train_d[, node := factor(
          node_ix,
          levels = seq_along(grid_nodes),
          labels = node_labels
        )]

        mf <- stats::model.frame(
          stats::as.formula(.self$formula),
          data = train_d,
          na.action = stats::na.pass
        )
        tt <- attr(mf, "terms")
        x <- stats::model.matrix(tt, data = mf)

        if (nrow(x) == 0L || ncol(x) == 0L) {
          return(make_failed_fit(
            "Empty design matrix in Learner_xgboost::private_fit"
          ))
        }

        dtrain <- xgboost::xgb.DMatrix(
          data = x,
          label = as.numeric(train_d[["deltaij"]])
        )
        xgboost::setinfo(
          dtrain,
          "base_margin",
          log(as.numeric(train_d[["tij"]]))
        )

        best_nrounds <- as.integer(.self$nrounds)

        if (isTRUE(.self$cross_validation)) {
          cv_args <- c(
            list(
              params = .self$params,
              data = dtrain,
              nrounds = as.integer(.self$nrounds),
              nfold = as.integer(.self$nfold),
              verbose = as.integer(.self$verbose),
              showsd = TRUE
            ),
            .self$fit_arguments
          )

          if (
            length(.self$early_stopping_rounds) == 1L &&
              is.finite(.self$early_stopping_rounds) &&
              .self$early_stopping_rounds > 0
          ) {
            cv_args[["early_stopping_rounds"]] <- as.integer(
              .self$early_stopping_rounds
            )
          }

          cv_fit <- tryCatch(
            suppressWarnings(do.call(xgboost::xgb.cv, cv_args)),
            error = function(e) NULL
          )

          if (is.null(cv_fit)) {
            return(make_failed_fit(
              "xgb.cv failed in Learner_xgboost::private_fit"
            ))
          }

          if (
            !is.null(cv_fit$best_iteration) &&
              length(cv_fit$best_iteration) == 1L &&
              is.finite(cv_fit$best_iteration)
          ) {
            best_nrounds <- as.integer(cv_fit$best_iteration)
          } else {
            ev <- cv_fit$evaluation_log
            test_cols <- grep(
              "test.*poisson.*mean",
              names(ev),
              value = TRUE
            )
            if (length(test_cols) > 0L) {
              best_nrounds <- which.min(ev[[test_cols[1L]]])
            }
          }
        }

        train_args <- c(
          list(
            params = .self$params,
            data = dtrain,
            nrounds = as.integer(best_nrounds),
            verbose = as.integer(.self$verbose)
          ),
          .self$fit_arguments
        )

        fit_xgb <- tryCatch(
          suppressWarnings(do.call(xgboost::xgb.train, train_args)),
          error = function(e) NULL
        )

        if (is.null(fit_xgb)) {
          return(make_failed_fit(
            "xgb.train failed in Learner_xgboost::private_fit"
          ))
        }

        model_obj <- list(
          booster = fit_xgb,
          terms = tt,
          colnames = colnames(x),
          xlevels = stats::.getXlevels(tt, mf),
          cause = as.character(cause),
          best_nrounds = best_nrounds,
          params = .self$params
        )
        class(model_obj) <- "psl_xgboost"
        attr(model_obj, "psl_cause") <- as.character(cause)

        model_obj
      }, error = function(e) {
        make_failed_fit(conditionMessage(e))
      })

      fit
    },

    private_fit_all_causes = function(data,
                                      causes,
                                      grid_nodes,
                                      ...) {

      fits <- tryCatch({

        # if (!requireNamespace("xgboost", quietly = TRUE)) {
        #   stop(
        #     "Package 'xgboost' is required for Learner_xgboost."
        #   )
        # }

        n_causes <- length(causes)
        widths <- c(diff(grid_nodes), 1.0)
        node_support <- grid_nodes

        needed_cols <- unique(
          c(
            .self$basic_covariates,
            "node",
            "tij",
            "deltaij"
          )
        )

        train_d <- data.table::copy(
          data[
            ,
            .SD,
            .SDcols = needed_cols
          ]
        )

        ## ------------------------------------------------------------
        ## gid identifies the covariate pattern only
        ## ------------------------------------------------------------

        if (length(.self$basic_covariates) > 0L) {

          group_key <- unique(
            train_d[
              ,
              .SD,
              .SDcols = .self$basic_covariates
            ]
          )

          group_key[, gid := .I]

          train_d <- group_key[
            train_d,
            on = (.self$basic_covariates)
          ]

        } else {

          group_key <- data.table::data.table(
            gid = 1L
          )

          train_d[, gid := 1L]
        }

        train_d <- train_d[
          !is.na(gid) &
            !is.na(node) &
            !is.na(tij)
        ]

        train_d[
          ,
          node_ix := match(
            node,
            node_support
          )
        ]

        ## ------------------------------------------------------------
        ## Event counts by covariate pattern, node and cause
        ## ------------------------------------------------------------

        event_counts <- train_d[
          deltaij %in% causes,
          .N,
          by = .(
            gid,
            node_ix,
            deltaij
          )
        ]

        ## ------------------------------------------------------------
        ## Cause-independent exposure skeleton
        ## ------------------------------------------------------------

        terminal_base <- train_d[
          ,
          .(
            tij = sum(tij),
            N_terminal = .N
          ),
          by = .(
            gid,
            node,
            node_ix
          )
        ]

        data.table::setorder(
          terminal_base,
          gid,
          node_ix
        )

        terminal_base[
          ,
          deltaij := 0.0
        ]

        ans <- expand_terminal_grouped_cpp(
          gid = terminal_base$gid,
          node_ix = terminal_base$node_ix,
          tij = terminal_base$tij,
          deltaij = terminal_base$deltaij,
          N = terminal_base$N_terminal,
          widths = widths
        )

        train_long <- data.table::as.data.table(
          ans
        )

        train_long[
          ,
          node := node_support[node_ix]
        ]

        train_long <- group_key[
          train_long,
          on = "gid"
        ]

        data.table::setcolorder(
          train_long,
          c(
            intersect(
              c(
                .self$basic_covariates,
                "gid",
                "node",
                "node_ix",
                "deltaij",
                "tij",
                "N_terminal"
              ),
              names(train_long)
            ),
            setdiff(
              names(train_long),
              c(
                .self$basic_covariates,
                "gid",
                "node",
                "node_ix",
                "deltaij",
                "tij",
                "N_terminal"
              )
            )
          )
        )

        data.table::setorder(
          train_long,
          gid,
          node_ix
        )

        node_labels <- paste0(
          "n",
          seq_along(grid_nodes)
        )

        train_long[
          ,
          node := factor(
            node_ix,
            levels = seq_along(grid_nodes),
            labels = node_labels
          )
        ]

        ## ------------------------------------------------------------
        ## Raw xgboost design matrix
        ## ------------------------------------------------------------

        mf <- stats::model.frame(
          stats::as.formula(
            .self$formula
          ),
          data = train_long,
          na.action = stats::na.pass
        )

        tt <- attr(
          mf,
          "terms"
        )

        x <- stats::model.matrix(
          tt,
          data = mf
        )

        if (
          nrow(x) == 0L ||
          ncol(x) == 0L
        ) {

          out <- vector(
            "list",
            n_causes
          )

          names(out) <- as.character(
            causes
          )

          for (ii in seq_len(n_causes)) {
            out[[ii]] <- make_failed_fit(
              paste0(
                "Empty design matrix in ",
                "Learner_xgboost::private_fit_all_causes"
              )
            )
          }

          return(out)
        }

        offset <- log(
          train_long[["tij"]]
        )

        ## ------------------------------------------------------------
        ## Cause-specific response matrix
        ## ------------------------------------------------------------

        out <- vector(
          "list",
          n_causes
        )

        names(out) <- as.character(
          causes
        )

        cause_names <- as.character(
          causes
        )

        train_index <- train_long[
          ,
          .(
            gid,
            node_ix
          )
        ]

        if (nrow(event_counts) > 0L) {

          event_wide <- data.table::dcast(
            event_counts,
            gid + node_ix ~ deltaij,
            value.var = "N",
            fill = 0L
          )

        } else {

          event_wide <- unique(
            train_index
          )
        }

        missing_causes <- setdiff(
          cause_names,
          names(event_wide)
        )

        if (length(missing_causes) > 0L) {
          event_wide[
            ,
            (missing_causes) := 0L
          ]
        }

        event_wide <- event_wide[
          train_index,
          on = .(
            gid,
            node_ix
          )
        ]

        for (cc in cause_names) {

          ii_na <- which(
            is.na(
              event_wide[[cc]]
            )
          )

          if (length(ii_na) > 0L) {
            data.table::set(
              event_wide,
              ii_na,
              cc,
              0L
            )
          }
        }

        y_mat <- as.matrix(
          event_wide[
            ,
            ..cause_names
          ]
        )


        ## ------------------------------------------------------------
        ## Fit one xgboost model per cause
        ## ------------------------------------------------------------

        for (ii in seq_len(n_causes)) {

          cause_i <- causes[ii]
          cause_key <- as.character(
            cause_i
          )

          y <- as.numeric(
            y_mat[
              ,
              ii
            ]
          )

          dtrain <- xgboost::xgb.DMatrix(
            data = x,
            label = y
          )

          ## Training offset: log(time at risk)
          xgboost::setinfo(
            dtrain,
            "base_margin",
            offset
          )

          best_nrounds <- as.integer(
            .self$nrounds
          )

          ## ----------------------------------------------------------
          ## Select number of boosting rounds using Poisson loss
          ## ----------------------------------------------------------

          if (isTRUE(.self$cross_validation)) {

            cv_args <- c(
              list(
                params = .self$params,
                data = dtrain,
                nrounds = as.integer(
                  .self$nrounds
                ),
                nfold = as.integer(
                  .self$nfold
                ),
                verbose = as.integer(
                  .self$verbose
                ),
                showsd = TRUE
              ),
              .self$fit_arguments
            )

            if (
              length(
                .self$early_stopping_rounds
              ) == 1L &&
              is.finite(
                .self$early_stopping_rounds
              ) &&
              .self$early_stopping_rounds > 0
            ) {

              cv_args[[
                "early_stopping_rounds"
              ]] <- as.integer(
                .self$early_stopping_rounds
              )
            }

            cv_fit <- tryCatch(
              suppressWarnings(
                do.call(
                  xgboost::xgb.cv,
                  cv_args
                )
              ),
              error = function(e) NULL
            )

            if (is.null(cv_fit)) {

              out[[ii]] <- make_failed_fit(
                paste0(
                  "xgb.cv failed in ",
                  "Learner_xgboost::private_fit_all_causes ",
                  "for cause ",
                  cause_key
                )
              )

              next
            }

            if (
              !is.null(
                cv_fit$best_iteration
              ) &&
              is.finite(
                cv_fit$best_iteration
              )
            ) {

              best_nrounds <- as.integer(
                cv_fit$best_iteration
              )

            } else {

              ev <- cv_fit$evaluation_log

              test_cols <- grep(
                "test.*poisson.*mean",
                names(ev),
                value = TRUE
              )

              if (length(test_cols) > 0L) {
                best_nrounds <- which.min(
                  ev[[test_cols[1L]]]
                )
              }
            }
          }

          ## ----------------------------------------------------------
          ## Final raw xgboost fit
          ## ----------------------------------------------------------

          train_args <- c(
            list(
              params = .self$params,
              data = dtrain,
              nrounds = as.integer(
                best_nrounds
              ),
              verbose = as.integer(
                .self$verbose
              )
            ),
            .self$fit_arguments
          )

          fit_xgb <- tryCatch(
            suppressWarnings(
              do.call(
                xgboost::xgb.train,
                train_args
              )
            ),
            error = function(e) NULL
          )

          if (is.null(fit_xgb)) {

            out[[ii]] <- make_failed_fit(
              paste0(
                "xgb.train failed in ",
                "Learner_xgboost::private_fit_all_causes ",
                "for cause ",
                cause_key
              )
            )

            next
          }

          model_obj <- list(
            booster = fit_xgb,
            terms = tt,
            colnames = colnames(x),
            xlevels = stats::.getXlevels(
              tt,
              mf
            ),
            cause = cause_key,
            best_nrounds = best_nrounds,
            params = .self$params
          )

          class(model_obj) <- "psl_xgboost"

          attr(
            model_obj,
            "psl_cause"
          ) <- cause_key

          out[[ii]] <- model_obj

          ## ----------------------------------------------------------
          ## Optional node-wise baseline rebalancing
          ##
          ## raw hazard:
          ##   raw_hazard_ik
          ##
          ## rebalanced hazard:
          ##   raw_hazard_ik * multiplier_k
          ##
          ## multiplier_k is fitted by an unpenalized Poisson glmnet
          ## with one node factor on the same grid as the raw model.
          ## ----------------------------------------------------------


        }

        out

      }, error = function(e) {

        out <- vector(
          "list",
          length(causes)
        )

        names(out) <- as.character(
          causes
        )

        for (ii in seq_along(out)) {
          out[[ii]] <- make_failed_fit(
            conditionMessage(e)
          )
        }

        out
      })

      fits
    },

    private_predictor = function(model,
                                 newdata,
                                 grid_nodes,
                                 ...) {

      pred_cols <- unique(
        c(
          .self$basic_covariates,
          "node"
        )
      )

      x <- data.table::copy(
        newdata[
          ,
          .SD,
          .SDcols = pred_cols
        ]
      )

      data.table::setnames(
        x,
        "node",
        "terminal_node"
      )

      x[
        ,
        pred_id := .I
      ]

      x[
        ,
        terminal_node_ix := match(
          terminal_node,
          grid_nodes
        )
      ]

      if (anyNA(x$terminal_node_ix)) {
        stop(
          "Some terminal_node values are not exactly in grid_nodes."
        )
      }

      if (any(x$terminal_node_ix < 1L)) {
        stop(
          "Some terminal_node_ix values are smaller than 1."
        )
      }

      n_expanded <- sum(
        x$terminal_node_ix
      )

      if (n_expanded == 0L) {
        return(
          numeric(0L)
        )
      }

      if (is_failed_fit(model)) {
        return(
          rep(
            NA_real_,
            n_expanded
          )
        )
      }

      if (!inherits(model, "psl_xgboost")) {
        return(
          rep(
            NA_real_,
            n_expanded
          )
        )
      }

      ## ------------------------------------------------------------
      ## Expand each endpoint over nodes 1, ..., terminal node
      ## ------------------------------------------------------------

      idx <- rep.int(
        seq_len(
          nrow(x)
        ),
        times = x$terminal_node_ix
      )

      pred_grid <- x[
        idx
      ]

      pred_grid[
        ,
        node_ix := sequence(
          x$terminal_node_ix
        )
      ]

      pred_grid[
        ,
        `:=`(
          tij = 1.0,
          deltaij = 0.0
        )
      ]

      node_labels <- paste0(
        "n",
        seq_along(grid_nodes)
      )

      pred_grid[
        ,
        node := factor(
          node_ix,
          levels = seq_along(grid_nodes),
          labels = node_labels
        )
      ]

      ## ------------------------------------------------------------
      ## Raw xgboost prediction matrix
      ## ------------------------------------------------------------

      mf_new <- tryCatch(
        stats::model.frame(
          model$terms,
          data = pred_grid,
          na.action = stats::na.pass,
          xlev = model$xlevels
        ),
        error = function(e) NULL
      )

      if (is.null(mf_new)) {
        return(
          rep(
            NA_real_,
            n_expanded
          )
        )
      }

      x_new <- tryCatch(
        stats::model.matrix(
          model$terms,
          data = mf_new
        ),
        error = function(e) NULL
      )

      if (
        is.null(x_new) ||
        nrow(x_new) == 0L ||
        ncol(x_new) == 0L
      ) {
        return(
          rep(
            NA_real_,
            n_expanded
          )
        )
      }

      missing_cols <- setdiff(
        model$colnames,
        colnames(x_new)
      )

      if (length(missing_cols) > 0L) {

        add <- matrix(
          0,
          nrow = nrow(x_new),
          ncol = length(missing_cols)
        )

        colnames(add) <- missing_cols

        x_new <- cbind(
          x_new,
          add
        )
      }

      extra_cols <- setdiff(
        colnames(x_new),
        model$colnames
      )

      if (length(extra_cols) > 0L) {

        x_new <- x_new[
          ,
          setdiff(
            colnames(x_new),
            extra_cols
          ),
          drop = FALSE
        ]
      }

      x_new <- x_new[
        ,
        model$colnames,
        drop = FALSE
      ]

      dnew <- xgboost::xgb.DMatrix(
        data = x_new
      )

      ## Predict the raw hazard rather than the Poisson mean.
      xgboost::setinfo(
        dnew,
        "base_margin",
        rep(
          0.0,
          nrow(x_new)
        )
      )

      out <- tryCatch(
        as.numeric(
          predict(
            model$booster,
            newdata = dnew
          )
        ),
        error = function(e) {
          rep(
            NA_real_,
            n_expanded
          )
        }
      )

      if (length(out) != n_expanded) {
        out <- rep(
          NA_real_,
          n_expanded
        )
      }



      out
    }
  )
)
