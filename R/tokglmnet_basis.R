# Tokenised HAL basis -------------------------------------------------------

#' Construct the tokenised HAL basis used by tokglmnet
#'
#' This is the token-only counterpart of `Learner_hal$hal_basis()`. It retains
#' cutpoints, factor levels, interaction metadata, and compact primitive
#' indexes, but never materialises the HAL design matrix. Interaction supports
#' are evaluated from their tokens and are cached only after entering the
#' active coordinate-descent set.
#'
#' @param data A data frame or data-table-like object.
#' @param vars Variables from `data` used in the HAL basis.
#' @param max_degree Maximum interaction order.
#' @param num_knots Number of numeric knots by interaction order.
#' @return An internal `tokglmnet_basis` object.
#' @keywords internal
tokglmnet_basis <- function(data, vars, max_degree = 2L,
                            num_knots = c(10L, 5L)) {
  out <- hal3_tokens(data, vars, max_degree, num_knots)
  out$max_degree <- max_degree
  class(out) <- c("tokglmnet_basis", "hal_token_basis")
  out
}

# Subset observations while preserving the full-data basis definition and
# column order. This is the token equivalent of subsetting rows of the fixed X
# matrix supplied to cv.glmnet.
tokglmnet_subset_basis <- function(x, rows) {
  .tokglmnet_check_basis(x)
  rows <- as.logical(rows)
  if (length(rows) != nrow(x$numeric_data) || anyNA(rows)) {
    stop("Invalid token-basis row subset.", call. = FALSE)
  }
  out <- x
  out$numeric_data <- x$numeric_data[rows, , drop = FALSE]
  out$cat_data <- x$cat_data[rows, , drop = FALSE]
  out$index <- hal_token_index_cpp(
    out$numeric_data, out$cat_data, out$token_offsets, out$token_var,
    out$token_kind, out$token_cut, out$token_level
  )
  out$native_index_bytes <- hal_token_index_bytes_cpp(out$index)
  out
}
