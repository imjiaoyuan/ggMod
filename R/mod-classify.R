
#' Classify modification calls by dual-threshold
#'
#' @param x A data.frame with a 'probability' column
#' @param meth_thresh Modified base probability threshold (default: 0.8)
#' @param can_thresh Canonical base probability threshold (default: 0.8)
#' @return The data.frame with an added 'call' column
#' @keywords internal
classify_calls <- function(x, meth_thresh = 0.8, can_thresh = 0.8) {
  x$call <- classify_calls_cpp(x$probability, meth_thresh, can_thresh)
  x
}

#' Remove ambiguous calls
#'
#' @param x A data.frame with a 'call' column
#' @return The filtered data.frame
#' @keywords internal
filter_ambiguous <- function(x) {
  x <- x[x$call != "ambiguous", , drop = FALSE]
  x
}

#' Filter reads by modification call count or fraction
#'
#' @param x A data.frame with 'id' and 'call' columns
#' @param min_calls Minimum number of modification calls per read (NULL = no filter)
#' @param min_frac Minimum fraction of modified calls per read (NULL = no filter)
#' @param max_frac Maximum fraction of modified calls per read (NULL = no filter)
#' @return The filtered data.frame
#' @keywords internal
filter_by_read <- function(x, min_calls = NULL, min_frac = NULL, max_frac = NULL) {
  if (is.null(min_calls) && is.null(min_frac) && is.null(max_frac)) {
    return(x)
  }

  # Convert call to numeric: modified=1, canonical=-1, ambiguous=0
  # Single-pass lookup is faster than nested ifelse (3 vector scans → 1)
  code_map <- c("modified" = 1L, "canonical" = -1L, "ambiguous" = 0L)
  call_numeric <- code_map[as.character(x$call)]
  call_numeric[is.na(call_numeric)] <- 0L

  # Convert read_id to integer for C++. Readers produce "read_id"; some
  # internal paths (plot_locus meth_df) historically carried "id"
  id_col <- if (is.null(x$read_id)) x$id else x$read_id
  unique_ids <- unique(id_col)
  id_to_int <- setNames(seq_along(unique_ids) - 1L, unique_ids)
  ids <- as.integer(id_to_int[as.character(id_col)])

  # Call C++ implementation
  min_calls_val <- if (is.null(min_calls)) 0 else min_calls
  min_frac_val <- if (is.null(min_frac)) 0 else min_frac
  max_frac_val <- if (is.null(max_frac)) -1 else max_frac

  keep <- filter_by_read_cpp(ids, call_numeric, NULL,
    min_calls_val, min_frac_val, max_frac_val)

  x[keep, , drop = FALSE]
}
