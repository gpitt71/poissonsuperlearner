#' HAL learner using Picasso's structural binary Poisson solver
#'
#' `Learner_hal9` preserves `Learner_hal8`'s HAL basis and hazard-data
#' construction, but passes the existing `dgCMatrix` directly to Picasso's
#' binary CSC coordinate-descent backend.
#' @inheritParams Learner_hal8
#' @return An initialized `Learner_hal9` Reference Class object.
#' @export Learner_hal9
#' @exportClass Learner_hal9
Learner_hal9 <- methods::setRefClass(
  "Learner_hal9",
  contains = "Learner_hal8",
  methods = list(
    initialize = function(...) {
      callSuper(...)
      .self$learner <- if (.self$cross_validation) {
        picasso::cv.picasso_binary
      } else {
        picasso::picasso_binary
      }
    },
    private_fit = function(data, cause, grid_nodes, ...) {
      hal_specialized_fit_one(.self, data, cause, grid_nodes, grouped = FALSE)
    },
    private_fit_all_causes = function(data, causes, grid_nodes, ...) {
      hal_specialized_fit_all(.self, data, causes, grid_nodes, grouped = FALSE)
    }
  )
)

#' HAL learner using Picasso's grouped structural binary Poisson solver
#'
#' `Learner_hal10` extends `Learner_hal9` with group-weight and group-residual
#' reductions for basis columns that do not involve the categorical time node.
#' @inheritParams Learner_hal8
#' @return An initialized `Learner_hal10` Reference Class object.
#' @export Learner_hal10
#' @exportClass Learner_hal10
Learner_hal10 <- methods::setRefClass(
  "Learner_hal10",
  contains = "Learner_hal9",
  methods = list(
    initialize = function(...) {
      callSuper(...)
      .self$learner <- if (.self$cross_validation) {
        picasso::cv.picasso_binary_grouped
      } else {
        picasso::picasso_binary_grouped
      }
    },
    private_fit = function(data, cause, grid_nodes, ...) {
      hal_specialized_fit_one(.self, data, cause, grid_nodes, grouped = TRUE)
    },
    private_fit_all_causes = function(data, causes, grid_nodes, ...) {
      hal_specialized_fit_all(.self, data, causes, grid_nodes, grouped = TRUE)
    }
  )
)

hal_specialized_arguments <- function(learner) {
  arguments <- hal8_picasso_arguments(
    learner$fit_arguments,
    maxit_prefit = learner$maxit_prefit,
    cross_validation = learner$cross_validation
  )
  if (isTRUE(arguments$standardize)) {
    stop(paste0(
      "Learner_hal9/10 require `standardize = FALSE`: centering a binary ",
      "column makes it dense and changes the structural binary kernel."
    ))
  }
  arguments$standardize <- FALSE
  arguments
}

hal_specialized_baseline_only <- function(per_col) {
  vapply(per_col, function(column) {
    if (identical(column$type, "main")) {
      return(!identical(column$var, "node"))
    }
    if (!identical(column$type, "interaction")) return(FALSE)
    !any(vapply(column$parts, function(part) {
      identical(part$var, "node")
    }, logical(1L)))
  }, logical(1L))
}

hal_specialized_prepare_one <- function(learner, data, cause, grid_nodes) {
  widths <- c(diff(grid_nodes), 1.0)
  needed <- unique(c(learner$basic_covariates, "node", "tij", "deltaij"))
  train <- data.table::copy(data[, .SD, .SDcols = needed])
  if (length(learner$basic_covariates)) {
    train[, gid := .GRP, by = learner$basic_covariates]
    key <- unique(train[, c(learner$basic_covariates, "gid"), with = FALSE])
  } else {
    key <- data.table::data.table(gid = 1L)
    train[, gid := 1L]
  }
  train <- train[!is.na(gid) & !is.na(node) & !is.na(tij)]
  train <- train[, .(
    tij = sum(tij), deltaij = sum(as.numeric(deltaij == cause)),
    N_terminal = .N
  ), by = .(gid, node)]
  train[, node_ix := match(node, grid_nodes)]
  data.table::setorder(train, gid, node_ix)
  expanded <- expand_terminal_grouped_cpp(
    gid = train$gid, node_ix = train$node_ix, tij = train$tij,
    deltaij = train$deltaij, N = train$N_terminal, widths = widths
  )
  train <- key[data.table::as.data.table(expanded), on = "gid"]
  data.table::setorder(train, gid, node_ix)
  train[, node := factor(
    node_ix, levels = seq_along(grid_nodes),
    labels = paste0("n", seq_along(grid_nodes))
  )]
  basis <- learner$hal_basis(
    vars = c(learner$basic_covariates, "node"), DT = train,
    max_interaction = learner$max_degree,
    knots_per_order = learner$num_knots
  )
  if (!nrow(basis$X) || !ncol(basis$X))
    stop("Empty HAL basis in specialized HAL learner.")
  list(
    X = basis$X, y = as.numeric(train$deltaij),
    offset = log(train$tij), gid = train$gid,
    baseline_only = hal_specialized_baseline_only(basis$meta$per_col),
    fit_meta = basis[c("colnames", "meta")]
  )
}

hal_specialized_finalize <- function(learner, fit, fit_meta, context) {
  if (learner$cross_validation) {
    if (length(fit$lambda.min) != 1L || !is.finite(fit$lambda.min))
      stop("Cross-validated specialized Picasso fit failed in ", context, ".")
    learner$lambda_opt <- as.numeric(fit$lambda.min)
  } else {
    fit$selected_lambda <- tail(fit$lambda, 1L)
  }
  attach_psl_fit_meta(fit, fit_meta)
}

hal_specialized_fit_prepared <- function(learner, prepared, y,
                                         grouped, context) {
  args <- c(list(
    X = prepared$X, Y = y, family = "poisson", method = "l1",
    intercept = learner$intercept, offset = prepared$offset
  ), hal_specialized_arguments(learner))
  if (grouped) {
    args$gid <- prepared$gid
    args$baseline_only <- prepared$baseline_only
  }
  fit <- suppressWarnings(do.call(learner$learner, args))
  hal_specialized_finalize(learner, fit, prepared$fit_meta, context)
}

hal_specialized_fit_one <- function(learner, data, cause, grid_nodes,
                                    grouped) {
  tryCatch({
    prepared <- hal_specialized_prepare_one(learner, data, cause, grid_nodes)
    hal_specialized_fit_prepared(
      learner, prepared, prepared$y, grouped,
      paste0("cause ", cause)
    )
  }, error = function(e) make_failed_fit(conditionMessage(e)))
}

hal_specialized_fit_all <- function(learner, data, causes, grid_nodes,
                                    grouped) {
  tryCatch({
    prepared8 <- hal8_prepare_all_causes(
      learner = learner, data = data, causes = causes,
      grid_nodes = grid_nodes
    )
    prepared <- list(
      X = prepared8$X, offset = prepared8$offset,
      gid = prepared8$gid,
      baseline_only = hal_specialized_baseline_only(
        prepared8$fit_meta$meta$per_col
      ),
      fit_meta = prepared8$fit_meta
    )
    fits <- lapply(seq_along(causes), function(index) {
      tryCatch(hal_specialized_fit_prepared(
        learner, prepared, as.numeric(prepared8$y[, index]), grouped,
        paste0("cause ", causes[index])
      ), error = function(e) make_failed_fit(conditionMessage(e)))
    })
    stats::setNames(fits, as.character(causes))
  }, error = function(e) {
    stats::setNames(
      rep(list(make_failed_fit(conditionMessage(e))), length(causes)),
      as.character(causes)
    )
  })
}
