
#' Summarize modification data by genomic position
#'
#' @param mod_data data.frame from read_mod_bam()
#' @param bin_width Bin size in base pairs for aggregation (NULL = per-base)
#' @return A data.frame grouped by chromosome, position/bin and modification,
#'   with \code{n_calls}, \code{n_mod}, \code{n_reads}, \code{mean_prob},
#'   \code{total_calls} and \code{mod_fraction}. \code{total_calls} sums calls
#'   across modification types at a position; \code{mod_fraction} is
#'   \code{n_calls / total_calls}, not the methylated fraction. For calls
#'   excluding ambiguous states, compute methylation as \code{n_mod / n_calls}.
#'   Empty input returns an empty summary without the optional \code{n_mod} column.
#' @export
summarize_mod_positions <- function(mod_data, bin_width = NULL) {
  if (nrow(mod_data) == 0) {
    return(data.frame(
      chr = character(0), pos = integer(0), mod_name = character(0),
      n_calls = integer(0), n_reads = integer(0),
      mean_prob = numeric(0), total_calls = integer(0),
      mod_fraction = numeric(0),
      stringsAsFactors = FALSE
    ))
  }

  mod_data <- as.data.frame(mod_data)
  bw <- if (is.null(bin_width)) 1L else as.integer(bin_width)

  result <- aggregate_mod_counts_cpp(
    chr         = mod_data$chr,
    pos         = mod_data$pos,
    mod_name    = mod_data$mod_name,
    probability = mod_data$probability,
    read_id     = mod_data$read_id,
    call        = if ("call" %in% names(mod_data)) mod_data$call else NULL,
    bin_width   = bw
  )

  if (is.null(result) || nrow(result) == 0) {
    return(data.frame(
      chr = character(0), pos = integer(0), mod_name = character(0),
      n_calls = integer(0), n_reads = integer(0),
      mean_prob = numeric(0), total_calls = integer(0),
      mod_fraction = numeric(0),
      stringsAsFactors = FALSE
    ))
  }

  # total_calls and mod_fraction are now computed by C_aggregate_mod_counts
  # (they were previously computed in R via paste + stats::ave + ifelse)
  rownames(result) <- NULL
  result
}

#' Write per-position summary data to .modpos directory
#'
#' @param x A per-position data.frame with chr, pos, mod_name and explicit
#'   n_modified/n_canonical counts, or a summarize_mod_positions() result.
#' @param path Output directory path (e.g., "Control.modpos")
#' @details When passing a \code{summarize_mod_positions()} result, supply a
#'   \code{meth_frac} column explicitly (\code{n_mod / n_calls} for calls with
#'   ambiguous states excluded). The legacy fallback copies
#'   \code{mod_fraction}, which represents the share of calls assigned to a
#'   modification type, not its methylated fraction. Explicit
#'   \code{n_modified}/\code{n_canonical} inputs should likewise include
#'   \code{meth_frac = n_modified / (n_modified + n_canonical)}.
#' @return Invisibly returns the path
#' @export
write_modpos <- function(x, path) {
  if (!dir.exists(path)) dir.create(path, recursive = TRUE)

  # Split by chromosome
  chroms <- unique(x$chr)
  for (chr in chroms) {
    chr_data <- x[x$chr == chr, , drop = FALSE]
    chr_data <- chr_data[order(chr_data$pos), ]

    # Select standard columns (chr first for tabix). Accept three input shapes:
    # (1) explicit n_modified/n_canonical (manual or .modpos round-trip),
    # (2) C_aggregate_mod_counts output (n_mod + n_calls + mod_fraction), or
    # (3) a bare n_calls fallback.
    has_explicit <- "n_modified" %in% names(chr_data)
    has_mod <- "n_mod" %in% names(chr_data)
    out <- data.frame(
      chr = chr,
      pos = chr_data$pos,
      mod_name = chr_data$mod_name,
      n_modified = if (has_explicit) chr_data$n_modified
                   else if (has_mod) chr_data$n_mod
                   else chr_data$n_calls,
      n_canonical = if (has_explicit) chr_data$n_canonical
                    else if (has_mod) chr_data$n_calls - chr_data$n_mod
                    else 0L,
      n_total = if ("n_total" %in% names(chr_data)) chr_data$n_total
                else if (has_mod) chr_data$n_calls
                else if (has_explicit) chr_data$n_modified + chr_data$n_canonical
                else chr_data$n_calls,
      meth_frac = if ("meth_frac" %in% names(chr_data)) chr_data$meth_frac
                  else chr_data$mod_fraction,
      stringsAsFactors = FALSE
    )

    # Write TSV -> bgzip
    tsv_path <- file.path(path, paste0(chr, ".tsv"))
    gz_path <- paste0(tsv_path, ".gz")
    write.table(out, tsv_path,
      sep = "\t", quote = FALSE,
      row.names = FALSE, col.names = FALSE
    )
    Rsamtools::bgzip(tsv_path, gz_path, overwrite = TRUE)
    unlink(tsv_path)

    # Tabix index: seq=chr (col 1), start/end=pos (col 2)
    Rsamtools::indexTabix(gz_path, seq = 1L, start = 2L, end = 2L)
  }

  # Write metadata (simple JSON without external dependency)
  meta_lines <- c(
    "{",
    sprintf('  "sample": "%s",', basename(path)),
    '  "format": "modpos",',
    sprintf('  "created": "%s",', Sys.time()),
    sprintf('  "chroms": [%s]', paste(sprintf('"%s"', chroms), collapse = ", ")),
    "}"
  )
  writeLines(meta_lines, file.path(path, "META.json"))

  invisible(path)
}

#' Read per-position summary data from .modpos directory
#'
#' @param path Path to .modpos directory
#' @param chrom Chromosome name (NULL = all)
#' @param start Genomic start position (1-based, NULL = all)
#' @param end Genomic end position (1-based, NULL = all)
#' @return A data.frame with chr, pos, mod_name, n_modified, n_canonical,
#'   n_total and meth_frac. Stored fractions are returned without recomputation.
#' @export
read_modpos <- function(path, chrom = NULL, start = NULL, end = NULL) {
  if (!is.null(chrom) && !is.null(start) && !is.null(end)) {
    # Random access via tabix
    gz_path <- file.path(path, paste0(chrom, ".tsv.gz"))
    if (!file.exists(gz_path)) {
      stop("Chromosome ", chrom, " not found in ", path)
    }
    tbx <- Rsamtools::TabixFile(gz_path)
    gr <- GenomicRanges::GRanges(chrom, IRanges::IRanges(start, end))
    lines <- Rsamtools::scanTabix(tbx, param = gr)[[1]]
    if (length(lines) == 0) {
      return(data.frame(
        pos = integer(0), mod_name = character(0),
        n_modified = integer(0), n_canonical = integer(0),
        n_total = integer(0), meth_frac = numeric(0),
        stringsAsFactors = FALSE
      ))
    }
    # Parse TSV lines — single C call
    return(parse_modpos_tsv(lines))
  }

  # Read all chromosomes — vectorized
  tsv_files <- list.files(path, pattern = "\\.tsv\\.gz$", full.names = TRUE)
  if (length(tsv_files) == 0) stop("No .tsv.gz files found in ", path)

  parse_modpos_tsv_file <- function(gz_path) {
    lines <- readLines(gz_path)
    if (length(lines) == 0) return(NULL)
    chr_name <- sub("\\.tsv\\.gz$", "", basename(gz_path))
    df <- parse_modpos_tsv(lines)
    df$chr <- chr_name
    df
  }
  result <- do.call(rbind, lapply(tsv_files, parse_modpos_tsv_file))
  rownames(result) <- NULL
  result
}
