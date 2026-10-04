
#' Recycle VCF paths against the sample count
#'
#' A single VCF applies to every sample; otherwise one VCF per sample is
#' required.
#'
#' @param vcf_file Character vector of VCF paths (length 1 or n_samples)
#' @param n_samples Number of input BAM samples
#' @return Character vector of length n_samples
#' @keywords internal
recycle_vcf_paths <- function(vcf_file, n_samples) {
  if (length(vcf_file) == 0L)
    stop("vcf_file is empty")
  if (length(vcf_file) == 1L) return(rep(vcf_file, n_samples))
  if (length(vcf_file) != n_samples)
    stop("vcf_file must have length 1 or n_samples (", n_samples, ")")
  vcf_file
}

#' Parse a VCF file for variants in a genomic region
#'
#' @param vcf_file Path to a .vcf or .vcf.gz file
#' @param chrom Chromosome name
#' @param start Region start (1-based)
#' @param end Region end (1-based)
#' @param variant_type Optional character vector of variant types to keep
#'   (e.g. `c("SNV", "DEL", "INS", "DUP", "INV", "BND")`; case-insensitive).
#'   `NULL` keeps everything. Unknown values warn and fall back to all types.
#' @param sv_pad Upstream padding (bp) applied to the tabix query so SVs whose
#'   POS sits left of the window but whose POS..END span crosses it are still
#'   fetched (tabix indexes POS only). The C parser keeps a record when its
#'   span intersects the query window.
#' @return data.frame with columns: pos, vid, ref, alt, type, svlen, end, gt,
#'   ps (gt/ps `"."` when absent), or NULL if no variants
#' @keywords internal
read_vcf_region <- function(vcf_file, chrom, start, end,
                            variant_type = NULL, sv_pad = 250000) {
  if (!file.exists(vcf_file)) stop("VCF file not found: ", vcf_file)

  # Auto-index if needed (bgzip + tabix)
  gz_path <- NULL
  if (grepl("\\.gz$", vcf_file)) {
    tbi_path <- paste0(vcf_file, ".tbi")
    if (file.exists(tbi_path)) {
      gz_path <- vcf_file
    } else {
      message("Indexing VCF: ", vcf_file)
      Rsamtools::indexTabix(vcf_file, format = "vcf")
      if (file.exists(tbi_path)) gz_path <- vcf_file
    }
  } else {
    # Plain VCF: bgzip + tabix
    gz_path <- paste0(vcf_file, ".gz")
    if (!file.exists(gz_path)) {
      message("Compressing VCF: ", vcf_file)
      Rsamtools::bgzip(vcf_file, gz_path, overwrite = TRUE)
    }
    if (file.exists(gz_path)) {
      tbi_path <- paste0(gz_path, ".tbi")
      if (!file.exists(tbi_path)) {
        message("Indexing VCF: ", gz_path)
        Rsamtools::indexTabix(gz_path, format = "vcf")
      }
    }
    if (file.exists(gz_path) && file.exists(tbi_path)) {
      vcf_file <- gz_path
    } else {
      gz_path <- NULL
    }
  }

  if (is.null(gz_path) || !file.exists(gz_path)) {
    stop("VCF file must be .vcf.gz with .tbi index for region queries")
  }

  tbx <- Rsamtools::TabixFile(gz_path)

  # SV records are point-indexed at POS but SPAN POS..END, so a DEL starting
  # 100 kb upstream of the window still crosses it. Widen the tabix query
  # leftward (clamped at 1) and let the C parser's overlap filter keep only
  # records that actually intersect [start, end]; SNV/INDEL records keep the
  # exact point filter. Records whose span is unknown (no END/SVLEN) also
  # pass through when POS is inside the widened query — their span cannot be
  # tested, and dropping them would hide long-sequence ALT calls.
  q_start <- if (is.finite(sv_pad) && sv_pad > 0) max(1L, start - sv_pad) else start
  gr <- GenomicRanges::GRanges(chrom, IRanges::IRanges(q_start, end))
  lines <- Rsamtools::scanTabix(tbx, param = gr)[[1]]
  if (length(lines) == 0) {
    return(NULL)
  }

  variants <- parse_vcf_lines_cpp(lines, chrom, start, end)
  if (is.null(variants) || nrow(variants) == 0) {
    return(NULL)
  }

  # Type filter (case-insensitive): an unknown value would silently empty
  # the plot, so say which types the file actually offers.
  if (!is.null(variant_type) && length(variant_type) > 0L) {
    keep_types <- toupper(unique(as.character(variant_type)))
    have <- unique(as.character(variants$type))
    unknown <- setdiff(keep_types, toupper(have))
    if (length(unknown) > 0 && length(setdiff(keep_types, unknown)) == 0L) {
      warning("variant_type ", paste(unknown, collapse = ", "),
              " not found in VCF (available: ",
              paste(have, collapse = ", "), "); keeping all types",
              call. = FALSE)
    } else {
      variants <- variants[toupper(variants$type) %in% keep_types, , drop = FALSE]
      if (nrow(variants) == 0) return(NULL)
    }
  }

  # Remove duplicate positions (keep first)
  variants <- variants[!duplicated(variants$pos), , drop = FALSE]
  rownames(variants) <- NULL
  variants
}


#' Check which allele a read supports at a variant position
#'
#' Thin wrapper around \code{check_variant_reads_cpp()} for single-read queries.
#' Prefer \code{check_variant_reads_cpp()} for batch classification.
#'
#' @param read_seq Character string: the read's nucleotide sequence
#' @param cigar Character string: CIGAR
#' @param ref_start Integer: reference alignment start
#' @param var_pos Integer: variant genomic position (1-based)
#' @param ref_base Character: reference allele (e.g., "C")
#' @param alt_base Character: alternate allele (e.g., "T")
#' @return "ref", "alt", or NULL (if read doesn't cover this position)
#' @keywords internal
check_variant <- function(read_seq, cigar, ref_start, var_pos, ref_base, alt_base) {
  result <- check_variant_reads_cpp(
    "read", read_seq, cigar, ref_start,
    var_pos, ref_base, alt_base
  )
  if (is.null(result)) return(NULL)
  unname(result)
}


#' Classify reads by variant allele
#'
#' @param bam_path Path to indexed BAM file
#' @param chrom Chromosome name
#' @param start Region start
#' @param end Region end
#' @param variants data.frame from read_vcf_region() with columns pos, ref, alt
#' @return Named character vector: read_id -> "ref" | "alt" (only reads
#' @keywords internal
get_variant_reads <- function(bam_path, chrom, start, end, variants) {
  sbp <- Rsamtools::ScanBamParam(
    what = c("qname", "pos", "cigar", "seq"),
    which = GenomicRanges::GRanges(chrom, IRanges::IRanges(start, end))
  )

  if (!file.exists(bam_path)) {
    warning("Failed to scan BAM for variant reads: file not found: ", bam_path)
    return(NULL)
  }
  chunk <- Rsamtools::scanBam(bam_path, param = sbp)[[1]]
  if (is.null(chunk) || length(chunk$qname) == 0) {
    return(NULL)
  }

  check_variant_reads_cpp(
    as.character(chunk$qname),
    as.character(chunk$seq),
    as.character(chunk$cigar),
    chunk$pos,
    variants$pos, variants$ref, variants$alt
  )
}
