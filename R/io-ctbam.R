#' Parse C/T substitution methylation from a scanBam chunk
#'
#' @param chunk A list from Rsamtools::scanBam()
#' @param meth_thresh Modified base probability threshold (default: 0.8)
#' @param can_thresh Canonical base probability threshold (default: 0.8)
#' @param min_qual Minimum base quality score (default: 0, no filter)
#' @return A data.frame with columns: id, pos, call, mod_name, probability,
#' @keywords internal
parse_ct_bam_chunk <- function(chunk, meth_thresh = 0.8, can_thresh = 0.8,
                               min_qual = 0) {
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

  # Convert quality scores from raw/S4 to plain integer vectors
  quals <- lapply(chunk$qual, function(q) {
    if (is.raw(q)) as.integer(q) else if (isS4(q)) as.integer(q) else q
  })

  result <- parse_ct_read_chunk_cpp(
    qnames      = as.character(chunk$qname),
    seqs        = as.character(chunk$seq),
    quals       = quals,
    cigars      = as.character(chunk$cigar),
    ref_starts  = chunk$pos,
    flags       = chunk$flag,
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

  # Add constant columns for CT BAM data
  result$mod_code <- "m"
  result$mod_name <- "5mC"

  result[, c("id", "pos", "call", "mod_name", "probability",
             "mod_code", "strand", "read_pos")]
}


#' Extract C/T substitution methylation data from a WGBS/EM-seq BAM file
#'
#' Reads a BAM file generated from bisulfite-converted sequencing (WGBS,
#' EM-seq, etc.) and infers 5mC methylation status from C-to-T conversion
#' patterns. No MM/ML tags are required - methylation is determined by
#' comparing read bases to the reference at CpG dinucleotides.
#'
#' @param bam_path Path to the indexed BAM file (.bam + .bai required).
#' @param chroms Chromosomes to include (NULL = all).
#' @param max_reads Maximum number of reads to process (NULL = all).
#' @param meth_thresh Modified base probability threshold (default: 0.8).
#' @param can_thresh Canonical base probability threshold (default: 0.8).
#' @param min_qual Minimum base quality score (default: 0, no filter).
#' @param keep_ambiguous If TRUE, also keep ambiguous calls (default: FALSE).
#' @param verbose Print progress information.
#' @return A data.frame with columns: read_id, chr, pos, strand, mod_code,
#'   mod_name, probability, read_pos, call.
#' @export
read_ct_bam <- function(bam_path, chroms = NULL, max_reads = NULL,
                         meth_thresh = 0.8, can_thresh = 0.8,
                         min_qual = 0, keep_ambiguous = FALSE,
                         verbose = TRUE) {
  if (!file.exists(bam_path)) {
    stop("BAM file not found: ", bam_path)
  }

  assert_bam_index(bam_path)

  what_fields <- c("qname", "flag", "rname", "pos", "cigar", "seq", "qual")
  sbp <- Rsamtools::ScanBamParam(what = what_fields)

  if (!is.null(chroms)) {
    which_gr <- GenomicRanges::GRanges(
      seqnames = chroms,
      ranges   = IRanges::IRanges(start = 1, end = 3e8)
    )
    Rsamtools::bamWhich(sbp) <- which_gr
  }

  result <- read_bam_chunked(
    bam_path, sbp, max_reads,
    process_chunk = function(chunk) {
      ct_data <- parse_ct_bam_chunk(chunk,
        meth_thresh = meth_thresh,
        can_thresh  = can_thresh,
        min_qual    = min_qual
      )
      if (is.null(ct_data) || nrow(ct_data) == 0) return(NULL)

      if (!keep_ambiguous) {
        ct_data <- ct_data[ct_data$call != "ambiguous", , drop = FALSE]
        if (nrow(ct_data) == 0) return(NULL)
      }

      # Add chromosome column
      if (!is.null(chunk$rname) && length(chunk$rname) > 0) {
        chr_map <- setNames(
          as.character(chunk$rname), as.character(chunk$qname)
        )
        ct_data$chr <- as.character(chr_map[ct_data$id])
      } else {
        ct_data$chr <- "unknown"
      }

      data.frame(
        read_id     = ct_data$id,
        chr         = ct_data$chr,
        pos         = ct_data$pos,
        strand      = ct_data$strand,
        mod_code    = ct_data$mod_code,
        mod_name    = ct_data$mod_name,
        probability = ct_data$probability,
        read_pos    = ct_data$read_pos,
        call        = ct_data$call,
        stringsAsFactors = FALSE
      )
    },
    empty_result = data.frame(
      read_id = character(0), chr = character(0),
      pos = integer(0), strand = character(0),
      mod_code = character(0), mod_name = character(0),
      probability = numeric(0), read_pos = integer(0),
      call = character(0),
      stringsAsFactors = FALSE
    ),
    empty_warn_msg = "No C/T substitution data found in BAM file",
    verbose = verbose,
    scan_msg = "Scanning CT BAM file: "
  )

  result
}
