# DNA BAM I/O — reads nanopore DNA modification BAM files.
# DNA-specific logic for reading MM/ML tags and classifying modified bases.
# Core parsing is delegated to io-bam-core.R; RNA BAM reading lives in io-rna-bam.R.

#' Read modification data from a nanopore DNA BAM file
#'
#' Reads nanopore BAM MM/ML tags and returns per-call modification data.
#' For C/T substitution data (EM-seq), set \code{ct_bam = TRUE}.
#'
#' @param bam_path Path to the BAM file; a character vector of several paths
#'   stacks them into one data.frame with a \code{sample} factor column
#'   (sample names from the paths' names or file basenames), ready for the
#'   multi-sample QC plots
#' @param chroms Chromosomes to include (NULL = all)
#' @param region One or more genomic regions "chr:start-end" (comma-separated
#'   in one string or a character vector; thousands separators tolerated).
#'   Restricts the scan to the indexed region(s) - far lighter on memory than
#'   whole-chromosome \code{chroms} scans of large BAMs. Takes precedence over
#'   \code{chroms} on a chromosome listed in both.
#' @param max_reads Maximum number of reads to process (NULL = all)
#' @param ct_bam If TRUE, parse as C/T substitution data (no MM/ML tags needed)
#' @param sample_labels Sample display names, one per path, used when several
#'   paths are stacked (NULL = path names or file basenames)
#' @param mods Optional character vector of modification types to keep (NULL = all)
#' @param meth_thresh Modified base probability threshold (default: 0.8).
#' @param can_thresh Canonical base probability threshold (default: 0.8).
#' @param keep_ambiguous If TRUE, also keep ambiguous calls (default: FALSE)
#' @param min_mapq Minimum mapping quality; reads below this are dropped at
#'   parse time (default 0 = keep all). Honored here because .modcalls replay
#'   cannot re-apply it.
#' @param duplex Dorado duplex read selection via the \code{dx} tag:
#'   "all" (default), "duplex" (dx == 1 only) or "simplex" (everything else).
#'   No effect on BAMs without the tag.
#' @param verbose Print progress information
#' @return A data.frame with columns: read_id, chr, pos, strand, read_pos,
#'   mod_name, call, probability, mod_code
#' @seealso [plot_locus()], [run_segmeth()], [write_wgmeth()]
#' @export
read_mod_bam <- function(bam_path, chroms = NULL, region = NULL, max_reads = NULL,
                         meth_thresh = 0.8, can_thresh = 0.8,
                         ct_bam = FALSE, mods = NULL,
                         keep_ambiguous = FALSE, min_mapq = 0L,
                         duplex = c("all", "duplex", "simplex"),
                         sample_labels = NULL,
                         verbose = TRUE) {
  # Vector dispatch: several BAM paths stack into one data.frame with a
  # `sample` factor column (the combine_mod_data() convention the QC family
  # splits on) — one call now feeds the multi-sample QC plots directly.
  if (length(bam_path) > 1L) {
    return(read_bams_stacked(bam_path, read_mod_bam,
      chroms = chroms, region = region, max_reads = max_reads,
      meth_thresh = meth_thresh, can_thresh = can_thresh,
      ct_bam = ct_bam, mods = mods,
      keep_ambiguous = keep_ambiguous, min_mapq = min_mapq,
      duplex = duplex, sample_labels = sample_labels, verbose = verbose))
  }
  bam_path <- as.character(bam_path)
  if (is.na(bam_path) || !file.exists(bam_path)) {
    stop("BAM file not found: ", bam_path)
  }

  assert_bam_index(bam_path)
  duplex <- match.arg(duplex)

  # Setup scan parameters - Windows-safe path handling
  what_fields <- c("qname", "flag", "rname", "pos", "cigar", "seq")
  # Include quality scores for CT substitution mode
  if (ct_bam) what_fields <- c(what_fields, "qual")
  # MAPQ filtering at parse time: downstream replay formats (.modcalls) carry
  # no mapq, so this is the only point where the filter can be honored.
  if (min_mapq > 0L) what_fields <- c(what_fields, "mapq")
  tag_fields <- if (ct_bam) "MD" else mod_tag_fields()
  if (duplex != "all") tag_fields <- c(tag_fields, "dx")
  sbp <- Rsamtools::ScanBamParam(
    what = what_fields,
    tag  = tag_fields
  )

  # Filter by chromosome/region if specified (NULL = all chromosomes). Regions
  # override chroms per chromosome and feed bamWhich so the index (not a
  # whole-chromosome stream) bounds the scan.
  region_parsed <- parse_region_bounds(region)
  which_gr <- build_which_granges(chroms, region_parsed)
  if (!is.null(which_gr)) Rsamtools::bamWhich(sbp) <- which_gr

  if (verbose) message("  Modification types expected: ",
                       paste(names(MOD_CONSTANTS$MOD_NAMES), collapse = ", "))

  result <- read_bam_chunked(
    bam_path, sbp, max_reads,
    process_chunk = function(chunk) {
      if (min_mapq > 0L && !is.null(chunk$mapq))
        chunk <- subset_scanbam_chunk(
          chunk, !is.na(chunk$mapq) & chunk$mapq >= min_mapq)
      process_bam_chunk(
        chunk, meth_thresh, can_thresh,
        ct_bam = ct_bam, mods = mods, keep_ambiguous = keep_ambiguous,
        duplex = duplex, bam_path = bam_path
      )
    },
    empty_result  = empty_mod_data(),
    empty_warn_msg = "No modification data found in BAM file",
    verbose = verbose,
    scan_msg = "Scanning BAM file: "
  )

  if (verbose && nrow(result) > 0) {
    message(
      "  Modification types found: ",
      paste(unique(result$mod_name), collapse = ", ")
    )
  }

  result
}
