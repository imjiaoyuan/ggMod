#' Kolmogorov-Smirnov test between two methylation distributions
#'
#' Compares two distributions of methylation fractions (e.g. per-position or
#' per-interval values from two samples) with the two-sample
#' Kolmogorov-Smirnov test, computed in C. The statistic matches
#' [stats::ks.test] exactly; the p-value uses the asymptotic Kolmogorov
#' distribution (equivalent to `ks.test(..., exact = FALSE)`).
#'
#' @param x,y Numeric vectors of methylation fractions in [0,1]; NA values
#'   are dropped.
#' @return List with \code{statistic} (sup|F1-F2|), \code{pvalue}, \code{n1},
#'   \code{n2}. NA statistics when either input is empty after NA removal.
#' @export
ks_test_meth <- function(x, y) {
  x <- x[!is.na(x)]
  y <- y[!is.na(y)]
  if (length(x) == 0 || length(y) == 0) {
    return(list(statistic = NA_real_, pvalue = NA_real_,
                n1 = length(x), n2 = length(y)))
  }
  out <- ks_test_cpp(x, y)
  list(statistic = out$statistic[1], pvalue = out$pvalue[1],
       n1 = out$n1[1], n2 = out$n2[1])
}


#' Kolmogorov-Smirnov test between two samples of a segmeth result
#'
#' Runs [ks_test_meth()] per modification type on the \code{_methfrac}
#' columns of a [run_segmeth()] result, comparing two samples.
#'
#' @param segmeth_data data.frame from [run_segmeth()]
#' @param sample1,sample2 Sample labels to compare
#' @param mods Modification types to test (NULL = all found)
#' @return data.frame with mod, statistic, pvalue, n1, n2 (one row per mod)
#' @export
ks_test_segmeth <- function(segmeth_data, sample1, sample2, mods = NULL) {
  parsed <- parse_segmeth_cols(names(segmeth_data))
  for (s in c(sample1, sample2)) {
    if (!s %in% parsed$samples)
      stop("sample '", s, "' not found in segmeth columns; available: ",
           paste(parsed$samples, collapse = ", "))
  }
  mods <- mods %||% parsed$mods

  rows <- list()
  for (mod in mods) {
    col1 <- paste0(sample1, "_", mod, "_methfrac")
    col2 <- paste0(sample2, "_", mod, "_methfrac")
    if (!all(c(col1, col2) %in% names(segmeth_data))) next
    res <- ks_test_meth(segmeth_data[[col1]], segmeth_data[[col2]])
    rows[[length(rows) + 1]] <- data.frame(
      mod = mod, statistic = res$statistic, pvalue = res$pvalue,
      n1 = res$n1, n2 = res$n2, stringsAsFactors = FALSE
    )
  }
  if (length(rows) == 0)
    stop("no comparable methfrac columns found for samples ",
         sample1, " / ", sample2)
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}
