# RNA BAM I/O — reads nanopore RNA modification BAM files.
#
# RNA modifications use the same MM/ML tag format as DNA but differ in
# semantics: e.g. A+a maps to m6A (not 6mA), C+m to m5C (not 5mC).
#
# RNA reads are typically cDNA aligned to a reference genome, so they span
# introns.  When a GTF file is provided, modification calls are filtered to
# exon regions.
#
# See read_mod_bam() for DNA modification BAM files.
NULL

#' RNA modification name mapping
#'
#' Maps single-letter SAM mod codes to RNA modification names.
#' Naming follows RNA community conventions (e.g. m6A, m5C, pseU).
#'
#' @param code Modification code token (single-letter "a"/"m" or numeric "17596")
#' @return RNA modification name (e.g., "m6A", "m5C", "Inosine", "pseU")
#' @keywords internal
rna_mod_name <- function(code) {
  # Registry-backed: a->m6A, m->m5C; numeric codes (17596->Inosine, 17802->pseU,
  # 19228->2OmeC, …) resolve to the same canonical name as DNA mode.
  mod_code_to_name(code, rna_mode = TRUE)
}

#' Extract modification data from an RNA BAM file
#'
#' Reads nanopore RNA BAM MM/ML tags and returns per-call modification data
#' with RNA-specific naming.  When a GTF file is provided, modification calls
#' are filtered to exon regions.
#'
#' @inheritParams read_mod_bam
#' @param bam_path Path to the BAM file; a character vector of several paths
#'   stacks them into one data.frame with a \code{sample} factor column, as
#'   in read_mod_bam().
#' @param region One or more genomic regions \code{"chr:start-end"}; see
#'   \code{\link[=read_mod_bam]{read_mod_bam()}}.
#' @param sample_labels Sample display names, one per path, used when several
#'   paths are stacked (NULL = path names or file basenames)
#' @param gtf_file Optional GTF/GFF file for exon filtering.
#' @param Exon_filter If TRUE and \code{gtf_file} is provided, keep only
#'   modifications that fall within annotated exons.
#' @return A data.frame with columns: read_id, chr, pos, strand, read_pos,
#'   mod_name, call, probability, mod_code
#' @seealso [read_mod_bam()], [plot_locus()]
#' @export
#' @param ... Deprecated RNA-family spellings (`rna_mode` etc.) still arrive
#'   here and redirect to the capitalised name with a warning; anything else
#'   is reported as an unknown argument.
read_rna_bam <- function(bam_path, chroms = NULL, region = NULL, max_reads = NULL,
                         meth_thresh = 0.8, can_thresh = 0.8,
                         mods = NULL, keep_ambiguous = FALSE,
                         min_mapq = 0L,
                         duplex = c("all", "duplex", "simplex"),
                         sample_labels = NULL,
                         gtf_file = NULL, Exon_filter = TRUE,
                         ...,
                         verbose = TRUE) {
  # Vector dispatch — see read_mod_bam(); the stacked frame carries the same
  # `sample` column the QC family splits on.
  # The filter below compares against the RNA display names the chunk
  # processor writes, so accept DNA aliases and raw codes too ("6mA", "a").
  mods <- canonical_mod_names(mods, rna_mode = TRUE)
  if (length(bam_path) > 1L) {
    return(read_bams_stacked(bam_path, read_rna_bam,
      chroms = chroms, region = region, max_reads = max_reads,
      meth_thresh = meth_thresh, can_thresh = can_thresh,
      mods = mods, keep_ambiguous = keep_ambiguous,
      min_mapq = min_mapq, duplex = duplex,
      sample_labels = sample_labels,
      gtf_file = gtf_file, Exon_filter = Exon_filter,
      verbose = verbose))
  }
  bam_path <- as.character(bam_path)
  if (is.na(bam_path) || !file.exists(bam_path)) {
    stop("BAM file not found: ", bam_path)
  }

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
    warning("Ignoring unknown read_rna_bam argument(s): ",
            paste(names(dots_rna), collapse = ", "), call. = FALSE)

  assert_bam_index(bam_path)
  duplex <- match.arg(duplex)

  # Scan setup (same as DNA, but we always need MM/ML tags; lowercase Mm/Ml
  # are coalesced by read_bam_chunked)
  tag_fields <- mod_tag_fields()
  if (duplex != "all") tag_fields <- c(tag_fields, "dx")
  sbp <- Rsamtools::ScanBamParam(
    what = c("qname", "flag", "rname", "pos", "cigar", "seq",
              if (min_mapq > 0L) "mapq" else NULL),
    tag  = tag_fields
  )

  region_parsed <- parse_region_bounds(region)
  which_gr <- build_which_granges(chroms, region_parsed)
  if (!is.null(which_gr)) Rsamtools::bamWhich(sbp) <- which_gr

  # Load exon regions if GTF is provided; build the overlap GRanges once
  # (not per scanBam chunk) and scope the scan to the queried chroms
  exon_regions <- NULL
  exon_gr <- NULL
  if (!is.null(gtf_file) && Exon_filter) {
    if (verbose) message("Loading exon annotations from: ", gtf_file)
    exon_regions <- load_exon_regions(gtf_file, chroms = chroms)
    exon_gr <- if (!is.null(exon_regions)) {
      GenomicRanges::GRanges(exon_regions$chrom,
        IRanges::IRanges(exon_regions$start, exon_regions$end))
    }
  }

  result <- read_bam_chunked(
    bam_path, sbp, max_reads,
    process_chunk = function(chunk) {
      if (min_mapq > 0L && !is.null(chunk$mapq))
        chunk <- subset_scanbam_chunk(
          chunk, !is.na(chunk$mapq) & chunk$mapq >= min_mapq)
      md <- process_bam_chunk(chunk, meth_thresh, can_thresh,
        ct_bam = FALSE, mods = NULL, keep_ambiguous = keep_ambiguous,
        duplex = duplex, bam_path = bam_path)
      if (is.null(md) || nrow(md) == 0) return(NULL)

      # Remap mod names to RNA conventions (e.g., "6mA" → "m6A")
      md$rna_name <- rna_mod_name(md$mod_code)
      has_rna_name <- !is.na(md$rna_name)
      if (any(has_rna_name)) {
        md$mod_name[has_rna_name] <- md$rna_name[has_rna_name]
      }
      md$rna_name <- NULL

      # Filter to requested mods
      if (!is.null(mods)) {
        md <- md[md$mod_name %in% mods, , drop = FALSE]
      }
      if (nrow(md) == 0) return(NULL)

      # Filter to exon regions
      if (!is.null(exon_gr)) {
        md <- filter_to_exons(md, exon_gr)
      }
      if (is.null(md) || nrow(md) == 0) return(NULL)
      md
    },
    empty_result  = empty_mod_data(),
    empty_warn_msg = "No RNA modification data found in BAM file",
    verbose = verbose,
    scan_msg = "Scanning RNA BAM file: "
  )

  if (verbose && nrow(result) > 0) {
    message(
      "  Modification types found: ",
      paste(unique(result$mod_name), collapse = ", ")
    )
  }

  result
}


#' Load exon regions from a GTF file using the package's C-based GTF parser
#'
#' @param gtf_file Path to GTF file (can be gzipped).
#' @return data.frame with columns: chrom, start, end, or NULL if GTF not found
#' @keywords internal
load_exon_regions <- function(gtf_file, chroms = NULL) {
  if (!file.exists(gtf_file)) {
    stop("GTF file not found: ", gtf_file)
  }
  gz_path <- gtf_auto_index(gtf_file)
  tbx <- Rsamtools::TabixFile(gz_path)
  open(tbx)
  on.exit(close(tbx), add = TRUE)
  chroms_avail <- Rsamtools::seqnamesTabix(tbx)
  # Scope the scan: a single-locus query must not stream the whole genome
  chroms <- if (is.null(chroms)) chroms_avail else intersect(chroms, chroms_avail)
  if (length(chroms) == 0) return(NULL)
  out <- vector("list", length(chroms))
  for (i in seq_along(chroms)) {
    chr <- chroms[i]
    gr <- GenomicRanges::GRanges(chr, IRanges::IRanges(1L, 3e8L))
    lines <- Rsamtools::scanTabix(tbx, param = gr)[[1]]
    if (length(lines) == 0) next
    raw <- parse_gtf_lines_cpp(lines, chr, 1L, 3e8L, NULL)
    if (is.null(raw) || nrow(raw) == 0) next
    merged <- merge_gtf_exons_cpp(raw)
    if (is.null(merged) || nrow(merged) == 0) next
    # merged is per-gene with flat exon_starts/exon_ends vectors indexed by
    # exon_offset + local_pos; expand all genes at once into one row per exon.
    n_exons <- merged$n_exons
    gene_idx <- rep(seq_len(nrow(merged)), n_exons)
    idx <- merged$exon_offset[gene_idx] + sequence(n_exons)
    out[[i]] <- data.frame(
      chrom = chr,
      start = merged$exon_starts[idx],
      end   = merged$exon_ends[idx],
      stringsAsFactors = FALSE
    )
  }
  exons <- do.call(rbind, out[!vapply(out, is.null, logical(1))])
  if (is.null(exons) || nrow(exons) == 0) return(NULL)
  exons
}


#' Filter modification calls to exon regions using GenomicRanges overlap
#'
#' @param mod_data data.frame with chr, pos columns
#' @param exon_regions data.frame with chrom, start, end columns
#' @return Filtered data.frame with only calls inside exons
#' @keywords internal
filter_to_exons <- function(mod_data, exon_regions) {
  # exon_regions may be a pre-built GRanges (chunk loop passes one built once
  # per read_rna_bam call) or the raw data.frame
  if (is.null(exon_regions)) return(mod_data)
  ex_gr <- if (inherits(exon_regions, "GRanges")) exon_regions else {
    if (nrow(exon_regions) == 0) return(mod_data)
    GenomicRanges::GRanges(exon_regions$chrom,
      IRanges::IRanges(exon_regions$start, exon_regions$end))
  }
  mod_gr <- GenomicRanges::GRanges(mod_data$chr,
    IRanges::IRanges(mod_data$pos, mod_data$pos))
  hits <- IRanges::findOverlaps(mod_gr, ex_gr)
  mod_data[S4Vectors::queryHits(hits), , drop = FALSE]
}
