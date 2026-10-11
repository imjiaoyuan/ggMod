#' Parse C/T substitution methylation from a scanBam chunk
#'
#' The cytosines are located from the **reference** — the aligned reference base
#' must be `C` with a reference `G` immediately 3' of it (an MD tag is decoded
#' against the CIGAR for this) — and the methylation
#' state is read off the query base of the cytosine the molecule actually
#' carries. Conversion hits the cytosines on the read's own strand, so the two
#' molecule classes are read differently: a top-strand molecule carries its
#' cytosine at the reference `C` (`C` = modified, `T` = canonical), a
#' bottom-strand molecule at the complementary cytosine paired with the
#' reference `G` (`G` = modified, `A` = canonical). Which class a read belongs
#' to is decided once per read from the direction its conversions run
#' (reference `C`->`T` vs reference `G`->`A`) — reading the reference `C` for
#' every read would call every bottom-strand molecule "modified", pushing
#' unmethylated CpG islands to ~0.5. Calls land on the cytosine they describe,
#' so a CpG contributes calls at its `C` (`strand = "+"`) and at its `G`
#' (`strand = "-"`). Reads without an MD tag yield no calls; query bases other
#' than the two expected ones (SNP or sequencing error) are skipped.
#'
#' @param chunk A list from Rsamtools::scanBam()
#' @param meth_thresh Modified base probability threshold (default: 0.8)
#' @param can_thresh Canonical base probability threshold (default: 0.8)
#' @param min_qual Minimum base quality score (default: 0, no filter)
#' @param mds Optional character vector of MD tags, one per read. `NULL` (the
#'   default) takes `chunk$tag$MD`.
#' @return A data.frame with columns: id, pos, call, mod_name, probability,
#'   mod_code, strand (the called cytosine's strand), read_pos (1-based query
#'   position of that cytosine).
#' @keywords internal
parse_ct_bam_chunk <- function(chunk, meth_thresh = 0.8, can_thresh = 0.8,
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

  # Convert quality scores from raw/S4 to plain integer vectors
  quals <- lapply(chunk$qual, function(q) {
    if (is.raw(q)) as.integer(q) else if (isS4(q)) as.integer(q) else q
  })

  if (is.null(mds)) mds <- chunk$tag$MD
  if (is.null(mds)) {
    warning("CT BAM: no MD tag available; reads cannot be placed on the ",
            "reference and yield no C/T calls", call. = FALSE)
    mds <- rep(NA_character_, n)
  }

  result <- parse_ct_read_chunk_cpp(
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
#' patterns. No MM/ML tags are required — the cytosines are located at
#' **reference** CpG dinucleotides (MD tag against the CIGAR) and each
#' molecule is scored on the cytosine it actually carries:
#' top-strand molecules at the reference `C` (`C` = methylated, `T` =
#' converted), bottom-strand molecules at the complementary cytosine paired
#' with the reference `G` (`G` = methylated, `A` = converted). The molecule
#' class is decided per read from its conversion direction, so both strands
#' contribute calls and neither is misread as permanently methylated.
#' Reads without an MD tag are skipped: without it a reference CpG cannot be
#' identified, and treating any read C-followed-by-G as a CpG would count the
#' (common) unmethylated TpG context as data.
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
#'   cytosine's strand), mod_code, mod_name, probability, read_pos, call.
#' @export
read_ct_bam <- function(bam_path, chroms = NULL, region = NULL, max_reads = NULL,
                         meth_thresh = 0.8, can_thresh = 0.8,
                         min_qual = 0, keep_ambiguous = FALSE,
                         min_mapq = 0L,
                         sample_labels = NULL,
                         verbose = TRUE) {
  # Vector dispatch — see read_mod_bam(); the stacked frame carries the same
  # `sample` column the QC family splits on
  if (length(bam_path) > 1L) {
    return(read_bams_stacked(bam_path, read_ct_bam,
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

  # MD carries the reference bases a C/T read needs to find its CpGs.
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
