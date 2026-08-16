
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
#' @return data.frame with columns: pos, vid, ref, alt, or NULL if no variants
#' @keywords internal
read_vcf_region <- function(vcf_file, chrom, start, end) {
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

  gr <- GenomicRanges::GRanges(chrom, IRanges::IRanges(start, end))
  lines <- Rsamtools::scanTabix(tbx, param = gr)[[1]]
  if (length(lines) == 0) {
    return(NULL)
  }

  variants <- parse_vcf_lines_cpp(lines, chrom, start, end)
  if (is.null(variants) || nrow(variants) == 0) {
    return(NULL)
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
