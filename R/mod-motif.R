
#' IUPAC degenerate-letter table for motif expansion
#' @keywords internal
MOTIF_IUPAC <- c(
  A = "A", C = "C", G = "G", T = "T",
  R = "AG", Y = "CT", S = "GC", W = "AT", K = "GT", M = "AC",
  B = "CGT", D = "AGT", H = "ACT", V = "ACG", N = "ACGT"
)

#' Named motif presets resolved before expansion (lowercase keys)
#' @keywords internal
MOTIF_PRESETS <- c(m6a = "DRACH")

#' Expand an IUPAC motif into literal k-mers
#'
#' Degenerate letters (R, Y, ... N) expand into every matching ACGT k-mer,
#' e.g. "DRACH" (m6A) yields 18 literal 5-mers. Pure-ACGT motifs pass
#' through unchanged.
#'
#' @param motif Motif string (case-insensitive, IUPAC letters)
#' @param max_expansion Guard against exponential blowup (default 4096)
#' @return Sorted character vector of literal ACGT k-mers
#' @export
expand_motif <- function(motif, max_expansion = 4096L) {
  letters_ <- strsplit(toupper(motif), "")[[1]]
  bad <- setdiff(letters_, names(MOTIF_IUPAC))
  if (length(bad) > 0)
    stop("motif contains non-IUPAC letter(s): ", paste(unique(bad), collapse = ", "))
  sets <- lapply(letters_, function(ch) strsplit(MOTIF_IUPAC[[ch]], "")[[1]])
  n <- prod(lengths(sets))
  if (n > max_expansion)
    stop("motif expansion too large (", n, " > ", max_expansion, "): ", motif)
  sort(do.call(paste0, expand.grid(sets, stringsAsFactors = FALSE)))
}

#' Resolve a named motif preset to its IUPAC motif
#'
#' @param motif Motif string or preset name (e.g. "m6A" -> "DRACH");
#'   NULL passes through.
#' @return The resolved motif string
#' @export
resolve_motif <- function(motif) {
  if (is.null(motif)) return(NULL)
  key <- tolower(motif)
  if (key %in% names(MOTIF_PRESETS)) MOTIF_PRESETS[[key]] else motif
}

#' Verify modification sites against reference motif
#'
#' @param ref_fa Path to indexed reference FASTA (Rsamtools::FaFile compatible)
#' @param chrom Chromosome name
#' @param positions Integer vector of genomic positions (1-based)
#' @param motif Expected motif string, IUPAC letters allowed (e.g. "CG" for
#'   CpG, "DRACH" for m6A, or a preset name like "m6A")
#' @param motif_size Size of the motif (default: nchar of the resolved motif)
#' @param is_reverse Logical vector: TRUE if the read is on reverse strand
#' @return Logical vector, same length as positions: TRUE = match
#' @keywords internal
check_motif <- function(ref_fa, chrom, positions, motif, motif_size = NULL,
                        is_reverse = NULL) {
  motif <- resolve_motif(motif)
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

  literals <- expand_motif(motif)
  keep[valid] <- toupper(seqs) %in% literals & nchar(seqs) >= motif_size
  keep
}

#' Find all motif positions in a DNA sequence
#'
#' @param seq Character string of DNA sequence
#' @param motifs Character vector of motif strings (IUPAC letters allowed)
#' @return Sorted integer vector of motif start positions (0-based)
#' @keywords internal
find_motif_sites <- function(seq, motifs) {
  motifs <- unique(unlist(lapply(motifs, function(m)
    expand_motif(resolve_motif(m))), use.names = FALSE))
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
