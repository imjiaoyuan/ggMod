# Transient call-scoped read cache: plot_bigwig_grid's fixed-scale pre-scan
# and its panel build loop read identical (file, chrom, range, bins) cells —
# the cache halves the decompress+parse work. Enabled/cleared by the grid
# assembler; NULL (off) everywhere else.
bigwig_read_cache <- NULL

#' Read bigwig signal for a genomic region
#'
#' Reads binned mean signal from a bigWig file for the specified region.
#' Uses the package's own C parser (no external dependencies beyond
#' standard C libraries).
#'
#' @param bw_file Path to a bigWig file (.bw or .bigwig).
#' @param chrom Chromosome name (e.g. \code{"chr10"}).
#' @param start Region start (1-based).
#' @param end Region end (1-based).
#' @param bins Number of bins across the region (default: region width
#'   divided by \code{bin_width}, clamped to [1, 100000]).
#' @return A data.frame with columns \code{start}, \code{end},
#'   \code{score}, or \code{NULL} if no data.
#' @export

read_bigwig <- function(bw_file, chrom, start, end, bins = NULL) {
  n_bins <- if (is.null(bins)) {
    min(max(ceiling((end - start + 1L) / 100), 1L), 100000L)
  } else {
    min(max(bins, 1L), 100000L)
  }

  key <- NULL
  if (!is.null(bigwig_read_cache)) {
    key <- paste(bw_file, chrom, start, end, n_bins, sep = "\r")
    if (exists(key, envir = bigwig_read_cache, inherits = FALSE))
      return(get(key, envir = bigwig_read_cache))
  }

  res <- .Call("C_read_bigwig_cpp",
        as.character(bw_file),
        as.character(chrom),
        as.integer(start),
        as.integer(end),
        as.integer(n_bins),
        PACKAGE = "ggMod")
  if (!is.null(key)) assign(key, res, envir = bigwig_read_cache)
  res
}


#' List chromosome names in a bigWig file
#'
#' Returns the chromosome names stored in the bigWig header's B+ tree. Used to
#' reconcile naming-style mismatches (e.g. Ensembl \code{"8"} vs UCSC
#' \code{"chr8"}) before querying signal.
#'
#' @param bw_file Path to a bigWig file (.bw or .bigwig).
#' @return Character vector of chromosome names (empty when the header has
#'   none; an unreadable file raises an error).
#' @export
bigwig_chroms <- function(bw_file) {
  s <- .Call("C_bigwig_chroms", as.character(bw_file), PACKAGE = "ggMod")
  if (is.null(s) || !nzchar(s)) character(0) else strsplit(s, ", ", fixed = TRUE)[[1]]
}


#' Resolve a chromosome name against a bigWig file's actual chromosomes
#'
#' Handles the common Ensembl (\code{"8"}) vs UCSC (\code{"chr8"}) style
#' mismatch: if \code{chrom} is absent, tries toggling the \code{chr} prefix.
#' Returns the best-matching name, or \code{chrom} unchanged when no file
#' chromosomes are available or neither form matches (so \code{read_bigwig}
#' emits its usual "not found" warning with the full list).
#'
#' @param chrom Query chromosome name.
#' @param bw_file Path to a bigWig file.
#' @return Chromosome name as present in the bigWig, or \code{chrom} unchanged.
#' @keywords internal
reconcile_chrom <- function(chrom, bw_file) {
  chrs <- bigwig_chroms(bw_file)
  if (length(chrs) == 0 || chrom %in% chrs) return(chrom)
  cand <- if (startsWith(chrom, "chr")) sub("^chr", "", chrom) else paste0("chr", chrom)
  if (cand %in% chrs) cand else chrom
}
