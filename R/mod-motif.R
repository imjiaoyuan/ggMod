
#' Verify modification sites against reference motif
#'
#' @param ref_fa Path to indexed reference FASTA (Rsamtools::FaFile compatible)
#' @param chrom Chromosome name
#' @param positions Integer vector of genomic positions (1-based)
#' @param motif Expected motif string (e.g., "CG" for CpG)
#' @param motif_size Size of the motif (default: nchar(motif))
#' @param is_reverse Logical vector: TRUE if the read is on reverse strand
#' @return Logical vector, same length as positions: TRUE = match
#' @keywords internal
check_motif <- function(ref_fa, chrom, positions, motif, motif_size = NULL,
                        is_reverse = NULL) {
  if (is.null(motif_size)) motif_size <- nchar(motif)
  if (is.null(is_reverse)) is_reverse <- rep(FALSE, length(positions))
  if (length(positions) == 0) {
    return(logical(0))
  }

  # Adjust positions for reverse strand:
  # convention: pos -= (motif_size - 1) for reverse reads
  adj_positions <- positions
  rev_idx <- which(is_reverse)
  adj_positions[rev_idx] <- adj_positions[rev_idx] - (motif_size - 1L)

  # Filter invalid positions
  valid <- !is.na(adj_positions) & adj_positions >= 1
  keep <- rep(FALSE, length(positions))
  if (!any(valid)) {
    return(keep)
  }

  # Check if ref_fa is a valid open FaFile; warn and return all-FALSE if not
  if (!inherits(ref_fa, "FaFile") || !Rsamtools::isOpen(ref_fa)) {
    warning("FaFile is not valid or not open — skipping motif verification ",
            "(all positions will be treated as non-matching)")
    return(rep(FALSE, length(positions)))
  }

  # Single bulk FASTA query - one GRanges with all intervals
  gr <- GenomicRanges::GRanges(
    chrom,
    IRanges::IRanges(adj_positions[valid], width = motif_size)
  )
  seqs <- as.character(Rsamtools::scanFa(ref_fa, param = gr))

  if (length(seqs) == 0) {
    return(keep)
  }

  motif_upper <- toupper(motif)
  keep[valid] <- toupper(seqs) == motif_upper & nchar(seqs) >= motif_size
  keep
}

#' Find all motif positions in a DNA sequence
#'
#' @param seq Character string of DNA sequence
#' @param motifs Character vector of motif strings (e.g., c("CG"))
#' @return Sorted integer vector of motif start positions (0-based)
#' @keywords internal
find_motif_sites <- function(seq, motifs) {
  find_motif_sites_cpp(seq, motifs)
}

#' Create motif-normalized windows
#'
#' @param region_seq Reference sequence for the region
#' @param motifs Character vector of motifs to find
#' @param region_start Genomic start of the region (1-based)
#' @param max_windows Target number of windows (default: 500)
#' @param min_motifs_per_window Minimum motifs per window (default: 1)
#' @return List with w_starts and w_ends (genomic coordinates)
#' @keywords internal
find_motif_windows <- function(
  region_seq, motifs, region_start,
  max_windows = 500, min_motifs_per_window = 1
) {
  sites <- find_motif_sites(region_seq, motifs)
  find_motif_windows_cpp(sites, region_start, nchar(region_seq),
                          max_windows, min_motifs_per_window)
}
