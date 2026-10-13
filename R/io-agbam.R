#' Parse A/G substitution 6mA from a scanBam chunk
#'
#' The adenines are located from the **reference** (an MD tag is decoded
#' against the CIGAR for this) and the methylation state is read off the query
#' base of the adenine the molecule actually carries. A-to-G conversion is the
#' 6mA mirror of bisulfite C-to-T: an unconverted `A` on the read means 6mA,
#' a converted `G` means canonical. The molecular class is decided once per read
#' from the direction its conversions run (reference `A`->`G` vs reference
#' `T`->`C`), because a non-directional library puts both molecule classes in
#' the same BAM: a forward molecule carries its adenine at the reference `A`
#' (`A` = modified, `G` = canonical), a reverse molecule at the reference `T`
#' (`T` = modified, `C` = canonical). Calls land on the adenine they describe,
#' so the forward class contributes `strand = "+"` calls at reference `A` and
#' the reverse class `strand = "-"` calls at reference `T`. Reads without an MD
#' tag yield no calls; query bases other than the two expected ones (SNP or
#' sequencing error) are skipped.
#'
#' @param chunk A list from Rsamtools::scanBam()
#' @param meth_thresh Modified base probability threshold (default: 0.8)
#' @param can_thresh Canonical base probability threshold (default: 0.8)
#' @param min_qual Minimum base quality score (default: 0, no filter)
#' @param mds Optional character vector of MD tags, one per read. `NULL` (the
#'   default) takes `chunk$tag$MD`.
#' @return A data.frame with columns: id, pos, call, mod_name, probability,
#'   mod_code, strand (the called adenine's strand), read_pos (1-based query
#'   position of that adenine).
#' @keywords internal
parse_ag_bam_chunk <- function(chunk, meth_thresh = 0.8, can_thresh = 0.8,
                               min_qual = 0, mds = NULL) {
  n <- length(chunk$qname)
  if (n == 0) {
    return(data.frame(
      id = character(0), pos = integer(0), call = character(0),
      mod_name = character(0), probability = numeric(0),
      mod_code = character(0), strand = character(0),
      read_pos = integer(0),
      stringsAsFactors = FALSE
    ))
  }

  quals <- lapply(chunk$qual, function(q) {
    if (is.raw(q)) as.integer(q) else if (isS4(q)) as.integer(q) else q
  })

  if (is.null(mds)) mds <- chunk$tag$MD
  if (is.null(mds)) {
    warning("A/G BAM: no MD tag available; reads cannot be placed on the ",
            "reference and yield no A/G calls", call. = FALSE)
    mds <- rep(NA_character_, n)
  }

  result <- parse_ag_read_chunk_cpp(
    qnames      = as.character(chunk$qname),
    seqs        = as.character(chunk$seq),
    quals       = quals,
    cigars      = as.character(chunk$cigar),
    ref_starts  = chunk$pos,
    flags       = chunk$flag,
    mds         = as.character(mds),
    meth_thresh = meth_thresh,
    can_thresh  = can_thresh,
    min_qual    = min_qual
  )

  if (is.null(result) || nrow(result) == 0) {
    return(data.frame(
      id = character(0), pos = integer(0), call = character(0),
      mod_name = character(0), probability = numeric(0),
      mod_code = character(0), strand = character(0),
      read_pos = integer(0),
      stringsAsFactors = FALSE
    ))
  }

  result$mod_code <- "a"
  result$mod_name <- "6mA"

  result[, c("id", "pos", "call", "mod_name", "probability",
             "mod_code", "strand", "read_pos")]
}


#' Extract A/G substitution 6mA data from a BAM file
#'
#' Reads a BAM file from an A-to-G conversion library (DNA 6mA) and infers
#' 6mA status from A-to-G substitution patterns. No MM/ML tags are required --
#' the adenines are located at **reference** `A`/`T` positions (MD tag against
#' the CIGAR) and each molecule is scored on the adenine it actually carries:
#' the forward molecule at the reference `A` (`A` = 6mA, `G` = canonical), the
#' reverse molecule at the reference `T` (`T` = 6mA, `C` = canonical). Because
#' the two conversion directions may sit in separate BAM files, converting in
#' either direction is auto-detected per read rather than assumed per file.
#'
#' @param bam_path Path to the indexed BAM file (.bam + .bai required); a
#'   character vector of several paths stacks them into one data.frame with a
#'   \code{sample} factor column, as in read_mod_bam().
#' @param chroms Chromosomes to include (NULL = all).
#' @param region One or more genomic regions \code{"chr:start-end"}; see
#'   \code{\link[=read_mod_bam]{read_mod_bam()}}.
#' @param max_reads Maximum number of reads to process (NULL = all).
#' @param meth_thresh Modified base probability threshold (default: 0.8).
#' @param can_thresh Canonical base probability threshold (default: 0.8).
#' @param min_qual Minimum base quality score (default: 0, no filter).
#' @param keep_ambiguous If TRUE, also keep ambiguous calls (default: FALSE).
#' @param min_mapq Minimum mapping quality; reads below this are dropped at
#'   parse time (default 0 = keep all).
#' @param sample_labels Sample display names, one per path, used when several
#'   paths are stacked (NULL = path names or file basenames).
#' @param verbose Print progress information.
#' @return A data.frame with columns: read_id, chr, pos, strand (the called
#'   adenine's strand), mod_code, mod_name, probability, read_pos, call.
#' @export
read_ag_bam <- function(bam_path, chroms = NULL, region = NULL, max_reads = NULL,
                         meth_thresh = 0.8, can_thresh = 0.8,
                         min_qual = 0, keep_ambiguous = FALSE,
                         min_mapq = 0L,
                         sample_labels = NULL,
                         verbose = TRUE) {
  if (length(bam_path) > 1L) {
    return(read_bams_stacked(bam_path, read_ag_bam,
      chroms = chroms, region = region, max_reads = max_reads,
      meth_thresh = meth_thresh, can_thresh = can_thresh,
      min_qual = min_qual, keep_ambiguous = keep_ambiguous,
      min_mapq = min_mapq, sample_labels = sample_labels,
      verbose = verbose))
  }
  bam_path <- as.character(bam_path)
  if (is.na(bam_path) || !file.exists(bam_path)) {
    stop("BAM file not found: ", bam_path)
  }

  assert_bam_index(bam_path)

  # MD carries the reference bases an A/G read needs to find its adenines.
  what_fields <- c("qname", "flag", "rname", "pos", "cigar", "seq", "qual",
                    if (min_mapq > 0L) "mapq" else NULL)
  sbp <- Rsamtools::ScanBamParam(what = what_fields, tag = "MD")

  region_parsed <- parse_region_bounds(region)
  which_gr <- build_which_granges(chroms, region_parsed)
  if (!is.null(which_gr)) Rsamtools::bamWhich(sbp) <- which_gr

  result <- read_bam_chunked(
    bam_path, sbp, max_reads,
    process_chunk = function(chunk) {
      if (min_mapq > 0L && !is.null(chunk$mapq))
        chunk <- subset_scanbam_chunk(
          chunk, !is.na(chunk$mapq) & chunk$mapq >= min_mapq)
      ag_data <- parse_ag_bam_chunk(chunk,
        meth_thresh = meth_thresh,
        can_thresh  = can_thresh,
        min_qual    = min_qual
      )
      if (is.null(ag_data) || nrow(ag_data) == 0) return(NULL)

      if (!keep_ambiguous) {
        ag_data <- ag_data[ag_data$call != "ambiguous", , drop = FALSE]
        if (nrow(ag_data) == 0) return(NULL)
      }

      if (!is.null(chunk$rname) && length(chunk$rname) > 0) {
        chr_map <- setNames(
          as.character(chunk$rname), as.character(chunk$qname)
        )
        ag_data$chr <- as.character(chr_map[ag_data$id])
      } else {
        ag_data$chr <- "unknown"
      }

      data.frame(
        read_id     = ag_data$id,
        chr         = ag_data$chr,
        pos         = ag_data$pos,
        strand      = ag_data$strand,
        mod_code    = ag_data$mod_code,
        mod_name    = ag_data$mod_name,
        probability = ag_data$probability,
        read_pos    = ag_data$read_pos,
        call        = ag_data$call,
        stringsAsFactors = FALSE
      )
    },
    empty_result = data.frame(
      read_id = character(0), chr = character(0),
      pos = integer(0), strand = character(0), mod_code = character(0),
      mod_name = character(0), probability = numeric(0), read_pos = integer(0),
      call = character(0),
      stringsAsFactors = FALSE
    ),
    empty_warn_msg = "No A/G substitution data found in BAM file",
    verbose = verbose,
    scan_msg = "Scanning A/G BAM file: "
  )

  result
}
