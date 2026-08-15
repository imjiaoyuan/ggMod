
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
