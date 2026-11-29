
#' Write genome-wide methylation data in standard formats
#'
#' Reads BAM MM/ML tags genome-wide and writes per-site methylation counts
#' in bedMethyl or DSS format. Uses \code{C_aggregate_mod_counts} for
#' high-performance aggregation.
#'
#' @param bam_path Path to a BAM file with MM/ML tags
#' @param mods Character vector of modification types to include (NULL = all)
#' @param chroms Character vector of chromosomes to include (NULL = all)
#' @param region One or more genomic regions "chr:start-end" restricting the
#'   indexed scan; see \code{\link[=read_mod_bam]{read_mod_bam()}}.
#' @param RNA_mode If \code{TRUE}, read as RNA modifications (renames mod codes
#'   to \code{m6A}/\code{m5C}/..., uses \code{\link{read_rna_bam}}) instead of
#'   the default DNA reader.
#' @param gtf_file Optional bgzip+tabix GTF; when \code{RNA_mode = TRUE} and
#'   supplied, calls are filtered to exon regions before aggregation.
#'
#' @param meth_thresh Modified base probability threshold (default: 0.8)
#' @param can_thresh Canonical base probability threshold (default: 0.8)
#' @param min_coverage Minimum total calls (modified + canonical) per site
#'
#' @param window Bin width in base pairs (default: 1 = per-base)
#' @param format Output format: "bedmethyl" or "dss"
#' @param output_path Optional file path for output TSV. If NULL, returns data.frame.
#'
#' @return Invisibly returns the output data.frame
#' @seealso [run_segmeth()], [read_mod_bam()], [read_rna_bam()]
#' @export
#' @param ... Deprecated RNA-family spellings (`rna_mode` etc.) still arrive
#'   here and redirect to the capitalised name with a warning; anything else
#'   is reported as an unknown argument.
write_wgmeth <- function(bam_path, mods = NULL, meth_thresh = 0.8,
                         can_thresh = 0.8, window = 1, min_coverage = 1,
                         chroms = NULL, region = NULL,
                         format = c("bedmethyl", "dss"),
                         output_path = NULL,
                         RNA_mode = FALSE, ..., gtf_file = NULL) {
  # RNA-family rename redirect (gxh 26-11-29): the old lower-case spellings
  # keep resolving through `...` with a deprecation warning.
  dots_rna <- list(...)
  dots_rna <- dots_rna[!vapply(dots_rna, is.null, logical(1))]
  rna_renamed <- c(rna_mode = "RNA_mode")
  rna_old <- intersect(names(dots_rna), names(rna_renamed))
  for (nm in rna_old)
    warning("`", nm, "` is deprecated; use `", rna_renamed[[nm]], "`.",
            call. = FALSE)
  if (length(rna_old) && !"RNA_mode" %in% names(match.call())[-1])
    RNA_mode <- dots_rna[[rna_old[1L]]]
  dots_rna[rna_old] <- NULL
  if (length(dots_rna))
    warning("Ignoring unknown write_wgmeth argument(s): ",
            paste(names(dots_rna), collapse = ", "), call. = FALSE)

  format <- match.arg(format)

  message("Reading genome-wide modification data from: ", bam_path)
  if (RNA_mode) {
    # RNA: read via the dedicated reader (renames mod codes to m6A/m5C/... and
    # optionally filters to exons). mods are matched on RNA names post-rename.
    md <- read_rna_bam(bam_path,
      chroms = chroms, region = region,
      meth_thresh = meth_thresh, can_thresh = can_thresh,
      mods = mods, gtf_file = gtf_file,
      Exon_filter = !is.null(gtf_file), verbose = TRUE
    )
  } else {
    md <- read_mod_bam(bam_path,
      chroms = chroms, region = region, meth_thresh = meth_thresh,
      can_thresh = can_thresh, verbose = TRUE,
      mods = mods
    )
  }

  if (is.null(md) || nrow(md) == 0) stop("No modification data found in BAM")

  # Aggregate per position per modification type (delegates to C, which bins
  # positions internally when window > 1, returning the 1-based bin start).
  if (window > 1) message("Binning to ", window, "bp windows")
  result <- aggregate_mod_counts_cpp(
    chr      = md$chr,
    pos      = md$pos,
    mod_name = md$mod_name,
    call     = md$call,
    bin_width = as.integer(window)
  )
  # 0-based, half-open [start, end) for BED/bedMethyl; end spans the bin.
  result$start <- result$pos - 1L
  result$end   <- result$start + as.integer(window)
  result$meth_frac <- ifelse(result$n_calls > 0,
                             round(result$n_mod / result$n_calls, 6), 0)

  # Filter by minimum coverage
  result <- result[result$n_calls >= min_coverage, , drop = FALSE]

  # Sort by chromosome and position
  result <- result[order(result$chr, result$pos), ]
  rownames(result) <- NULL

  # Format output
  if (format == "dss") {
    # DSS format: chr pos N X
    out <- data.frame(
      chr = result$chr,
      pos = result$pos,
      N = result$n_calls,
      X = result$n_mod,
      stringsAsFactors = FALSE
    )
  } else {
    # bedMethyl format — 0-based half-open coordinates (BED convention)
    out <- result[, c("chr", "start", "end", "mod_name", "n_calls", "n_mod", "meth_frac")]
    names(out)[names(out) == "chr"]     <- "chrom"
    names(out)[names(out) == "n_calls"] <- "n_valid"
  }

  # Write or return
  if (!is.null(output_path)) {
    write.table(out, output_path,
      sep = "\t", quote = FALSE,
      row.names = FALSE, col.names = TRUE
    )
    message(sprintf("Written: %s (%d rows)", output_path, nrow(out)))
  }

  invisible(out)
}


