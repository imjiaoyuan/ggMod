
#' Parse a CIGAR string into a data.frame of operations
#'
#' @param cigar CIGAR string (e.g., "100M2I50M")
#' @return data.frame with columns: op (operation letter), len (integer)
#' @keywords internal
parse_cigar <- function(cigar) {
  if (is.na(cigar) || cigar == "*") {
    return(data.frame(op = character(0), len = integer(0)))
  }
  parse_cigar_cpp(cigar)
}


#' Compute reference spans for a vector of CIGAR strings (batch version)
#'
#' Uses a single C++ call (\code{C_cigar_ref_span_batch}), summing operations
#' that consume reference bases (M, =, X, D, N). Avoids per-element R dispatch.
#'
#' @param cigars Character vector of CIGAR strings.
#' @return Integer vector of reference spans (0 for "*" or unparseable).
#' @keywords internal
cigar_ref_span_batch <- function(cigars) {
  .Call("C_cigar_ref_span_batch",
        as.character(cigars), PACKAGE = "ggMod")
}


#' Build a mapping from read positions to reference positions using CIGAR
#'
#' @param cigar CIGAR string
#' @param ref_start Reference start position (from POS field, 1-based)
#' @param seq_length Length of the read sequence
#' @return Integer vector of length seq_length, with reference positions
#' @keywords internal
read_to_ref_map <- function(cigar, ref_start, seq_length) {
  if (is.na(cigar) || cigar == "*") {
    return(rep(NA_integer_, seq_length))
  }
  read_to_ref_map_cpp(cigar, ref_start, seq_length)
}


#' Read a gene expression matrix for the bigwig side heatmap
#'
#' Tab- or comma-delimited table with a header; the first column is used as
#' row names when it is non-numeric (sample/gene ids). Row or column names
#' must match \code{bw_labels} — \code{build_bigwig_ht_panel()} detects the
#' orientation. Feeds \code{ht_matrix} in \code{\link{plot_bigwig}}.
#'
#' @param path Path to a .tsv/.txt/.csv file.
#' @return A data.frame with row names.
#' @export
read_expr_matrix <- function(path) {
  if (!file.exists(path)) {
    stop("Expression matrix file not found: ", path)
  }
  sep <- if (grepl("\\.csv$", path, ignore.case = TRUE)) "," else "\t"
  m <- utils::read.table(path, header = TRUE, sep = sep, quote = "",
                         comment.char = "#", check.names = FALSE,
                         stringsAsFactors = FALSE, fill = TRUE)
  # A leading id column (e.g. "sample") becomes the row names; R-exported
  # tables with one header field fewer are already handled by read.table.
  if (ncol(m) > 1L && !is.numeric(m[[1]])) {
    rownames(m) <- as.character(m[[1]])
    m <- m[, -1L, drop = FALSE]
  }
  m
}
