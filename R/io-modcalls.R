
#' Write per-call modification data to .modcalls directory
#'
#' @param x A data.frame with chr, read_id, pos, mod_name, call, probability,
#'   read_pos and strand. Coordinates are 1-based.
#' @param path Output directory path (e.g., "Control.modcalls")
#' @return Invisibly returns the path
#' @export
write_modcalls <- function(x, path) {
  if (!dir.exists(path)) dir.create(path, recursive = TRUE)

  # Split by chromosome
  if (!"chr" %in% names(x)) stop("write_modcalls: 'chr' column is required")
  chroms <- unique(x$chr)
  for (chr in chroms) {
    chr_data <- x[x$chr == chr, , drop = FALSE]
    chr_data <- chr_data[order(chr_data$pos), ]

    # Select standard columns (chr first for tabix)
    out <- data.frame(
      chr = chr,
      read_id = chr_data$read_id,
      pos = chr_data$pos,
      mod_name = chr_data$mod_name,
      call = chr_data$call,
      probability = chr_data$probability,
      read_pos = chr_data$read_pos,
      strand = chr_data$strand,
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

    # Tabix index on the position column (col 3: chr, read_id, pos, ...)
    pos_col <- which(names(out) == "pos")
    Rsamtools::indexTabix(gz_path, seq = 1L, start = pos_col, end = pos_col)
  }

  # Write metadata (simple JSON without external dependency)
  meta_lines <- c(
    "{",
    sprintf('  "sample": "%s",', basename(path)),
    '  "format": "modcalls",',
    sprintf('  "mod_types": [%s],', paste(sprintf('"%s"', unique(x$mod_name)), collapse = ", ")),
    sprintf('  "created": "%s",', Sys.time()),
    sprintf('  "chroms": [%s]', paste(sprintf('"%s"', chroms), collapse = ", ")),
    "}"
  )
  writeLines(meta_lines, file.path(path, "META.json"))

  invisible(path)
}

#' Read per-call modification data from .modcalls directory
#'
#' @param path Path to .modcalls directory
#' @param chrom Chromosome name (NULL = all)
#' @param start Genomic start position (1-based, NULL = all)
#' @param end Genomic end position (1-based, NULL = all)
#' @return A data.frame with chr, read_id, pos, mod_name, call, probability,
#'   read_pos and strand. Region access requires chrom/start/end together.
#' @export
read_modcalls <- function(path, chrom = NULL, start = NULL, end = NULL) {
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
        read_id = character(0), pos = integer(0), mod_name = character(0),
        call = character(0), probability = numeric(0),
        read_pos = integer(0), strand = character(0),
        stringsAsFactors = FALSE
      ))
    }
    # Parse TSV lines — single C call
    return(parse_modcalls_tsv(lines))
  }

  # Read all chromosomes — vectorized TSV parsing
  tsv_files <- list.files(path, pattern = "\\.tsv\\.gz$", full.names = TRUE)
  if (length(tsv_files) == 0) stop("No .tsv.gz files found in ", path)

  parse_tsv_file <- function(gz_path) {
    lines <- readLines(gz_path)
    if (length(lines) == 0) return(NULL)
    chr_name <- sub("\\.tsv\\.gz$", "", basename(gz_path))
    df <- parse_modcalls_tsv(lines)
    df$chr <- chr_name
    df
  }
  result <- do.call(rbind, lapply(tsv_files, parse_tsv_file))
  rownames(result) <- NULL
  result
}

#' Read .modcalls for a genomic region and build per-read layout
#'
#' Bridge from .modcalls (tabix-indexed mod calls) to the
#' reads+meth data structure that plot_locus() expects.
#' Read extents are derived from each read's call span.
#'
#' @param path Path to .modcalls directory
#' @param chrom Chromosome name
#' @param start Genomic start (1-based)
#' @param end Genomic end (1-based)
#' @param mods Optional character vector of mod types to keep
#' @return List with reads (data.frame), meth (data.frame), n_reads (int)
#' @keywords internal
read_modcalls_region <- function(path, chrom, start, end, mods = NULL) {
  md <- read_modcalls(path, chrom, start, end)
  if (is.null(md) || nrow(md) == 0) {
    return(list(
      reads = data.frame(
        id = character(0), start = integer(0), end = integer(0),
        n_mods = integer(0), stringsAsFactors = FALSE
      ),
      meth = data.frame(
        id = character(0), pos = integer(0), call = character(0),
        mod_name = character(0), probability = numeric(0),
        stringsAsFactors = FALSE
      ),
      n_reads = 0L
    ))
  }

  if (!is.null(mods)) {
    md <- md[md$mod_name %in% mods, , drop = FALSE]
    if (nrow(md) == 0) {
      return(list(
        reads = data.frame(
          id = character(0), start = integer(0), end = integer(0),
          n_mods = integer(0), stringsAsFactors = FALSE
        ),
        meth = data.frame(
          id = character(0), pos = integer(0), call = character(0),
          mod_name = character(0), probability = numeric(0),
          stringsAsFactors = FALSE
        ),
        n_reads = 0L
      ))
    }
  }

  # Derive mod_code from mod_name (NAME_TO_CODE covers DNA and RNA names;
  # a DNA-only reverse map left RNA modcalls with NA codes)
  md$mod_code <- unname(MOD_CONSTANTS$NAME_TO_CODE[md$mod_name])

  # Build per-read layout: start/end = first/last mod call position
  by_read <- split(md$pos, md$read_id)
  reads <- data.frame(
    id     = names(by_read),
    start  = vapply(by_read, min,   0L),
    end    = vapply(by_read, max,   0L),
    n_mods = vapply(by_read, length, 0L),
    stringsAsFactors = FALSE
  )
  reads <- reads[order(reads$start), ]
  rownames(reads) <- NULL

  # Build meth data.frame matching plot_locus expectations. `strand` is kept
  # so the reference-context (motif) filter works on .modcalls input too; the
  # readers that do not need it drop it again.
  meth <- data.frame(
    id          = md$read_id,
    pos         = md$pos,
    call        = md$call,
    mod_name    = md$mod_name,
    probability = md$probability,
    mod_code    = md$mod_code,
    strand      = md$strand,
    stringsAsFactors = FALSE
  )

  list(
    reads   = reads,
    meth    = meth,
    n_reads = nrow(reads)
  )
}
