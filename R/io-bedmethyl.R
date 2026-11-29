
#' Validate/normalise modification names or codes to canonical code tokens.
#'
#' Accepts any alias — DNA names ("5mC","6mA","4mC"), RNA names ("m6A","m5C",
#' "Inosine","pseU","2OmeC"), or raw codes ("m","a","17802") — and returns the
#' canonical code token used in bedMethyl column 4. Used to drive the mod filter.
#' @param mods Character vector of mod names/codes, or NULL for all.
#' @return Character vector of code tokens, or NULL.
#' @keywords internal
bedmethyl_mod_codes <- function(mods) {
  if (is.null(mods)) return(NULL)
  codes <- mod_name_to_code(mods)
  bad <- is.na(codes)
  if (any(bad)) {
    known <- sort(unique(c(names(MOD_CONSTANTS$MOD_NAMES),
                          unname(MOD_CONSTANTS$MOD_NAMES),
                          unname(MOD_CONSTANTS$RNA_NAMES))))
    stop("Unknown modification type: ", paste(mods[bad], collapse = ", "),
         ". Known: ", paste(known, collapse = ", "))
  }
  # A modification can appear in bedMethyl column 4 either as its letter code
  # (`m`) or as its ChEBI ID (`27551`). Accept both spellings for the same mod
  # so `mods = "5mC"` also keeps CHEBI-coded rows (gxh 26-9-10).
  syn <- lapply(unname(codes), function(cd) {
    chebi <- unname(MOD_CONSTANTS$MOD_CHEBI[cd])
    letter <- names(MOD_CONSTANTS$MOD_CHEBI)[MOD_CONSTANTS$MOD_CHEBI == cd]
    unique(stats::na.omit(c(cd, chebi, letter)))
  })
  unname(unlist(syn))
}

# Has the chunk's last line moved past the target region?
# Only early-stop when still inside the target chrom AND past `end` — a
# chrom mismatch does NOT stop (the target chrom may appear later in a
# multi-chrom file). Safe for both single- and multi-chrom sorted input.
# @keywords internal
bedmethyl_past_region <- function(line, chrom, end) {
  if (!nzchar(line) || substr(line, 1L, 1L) == "#") return(FALSE)
  p <- strsplit(line, "\t", fixed = TRUE)[[1]]
  if (length(p) < 2L) return(FALSE)
  # Mirror the C parser's dual chr naming ("1" and "chr1" both match): with
  # exact equality a style mismatch disabled early termination entirely and
  # the whole multi-GB file was streamed
  norm <- function(s) if (startsWith(s, "chr")) substr(s, 4L, nchar(s)) else s
  if (norm(p[1L]) != norm(chrom)) return(FALSE)
  pos <- suppressWarnings(as.integer(p[2L])) + 1L  # 0-based -> 1-based
  if (is.na(pos)) return(FALSE)
  pos > end
}

#' Read a modkit pileup bedMethyl file for a genomic region
#'
#' Streams a (plain-gzip) modkit pileup bedMethyl file and returns per-position
#' modification counts filtered to a chromosome/region and modification type(s).
#' Parsing happens in C (`C_parse_bedmethyl_lines`); R streams the `.gz` in
#' chunks and stops early once past the region, so memory stays bounded even on
#' multi-GB whole-chromosome files.
#'
#' To avoid re-streaming the same multi-GB `.gz` on repeated calls (e.g. plotting
#' several mods over the same region), the broadest parsed read (all mods,
#' `min_coverage = 1`) is memoised per `(path, chrom, start, end)` in
#' \code{\link{clear_bedmethyl_cache}}; each call then re-filters by `mods` /
#' `min_coverage` from the cached frame. Set `cache = FALSE` to bypass.
#'
#' bedMethyl is per-position aggregate data: it carries no per-read
#' information, so it cannot drive read-alignment panels (use a BAM /
#' `.modcalls` source for those).
#'
#' Column 4 (`name`) holds a mod code: a single-letter code (`m`=5mC, `h`=5hmC,
#' `a`=6mA/m6A) or a numeric ChEBI ID (`17596`=Inosine, `17802`=pseU,
#' `19228`=2OmeC, …) for RNA mods; older modkit wrote `code,motif,offset`, also
#' handled. `meth_frac` is derived from `percent_modified / 100`.
#'
#' @param path Path to a modkit pileup `bedMethyl.gz` file.
#' @param chrom Chromosome name (e.g. "chr1"). "1" and "chr1" are both matched.
#' @param start Region start (1-based).
#' @param end Region end (1-based).
#' @param mods Optional character vector of mod types to keep, by name or code:
#'   DNA (`"5mC"`,`"5hmC"`,`"4mC"`,`"6mA"`), RNA (`"m6A"`,`"m5C"`,`"Inosine"`,
#'   `"pseU"`,`"2OmeC"`), or raw code (`"m"`,`"a"`,`"17802"`). NULL = all.
#' @param min_coverage Minimum `valid_coverage` to keep a position (default 1).
#' @param RNA_mode If TRUE, the DNA/RNA-ambiguous codes `a`/`m` display as their
#'   RNA names (`m6A`/`m5C`); numeric codes are unchanged. Forwarded from
#'   [plot_locus()] when `--rna`/`RNA_mode = TRUE`.
#' @param chunk_size Lines read per stream chunk (default 100000).
#' @param cache If `TRUE` (default), memoise the broad read per file+region so
#'   repeated calls skip re-streaming. See \code{\link{clear_bedmethyl_cache}}.
#' @return A data.frame (class `c("modpos","data.frame")`) with columns:
#'   `chr, pos, mod_name, n_modified, n_canonical, n_total, meth_frac, coverage`.
#'   Empty (0-row) data.frame if nothing matches.
#' @export
#' @examples
#' \dontrun{
#' df <- read_bedmethyl("sample.bedMethyl.gz", "chr1", 3000000, 3050000,
#'                      mods = "5mC")
#' }
#' @param ... Deprecated RNA-family spellings (`rna_mode` etc.) still arrive
#'   here and redirect to the capitalised name with a warning; anything else
#'   is reported as an unknown argument.
read_bedmethyl <- function(path, chrom, start, end, mods = NULL,
                           min_coverage = 1L, chunk_size = 100000L,
                           cache = TRUE, RNA_mode = FALSE, ...) {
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
    warning("Ignoring unknown read_bedmethyl argument(s): ",
            paste(names(dots_rna), collapse = ", "), call. = FALSE)

  if (!file.exists(path)) stop("bedMethyl file not found: ", path)
  start <- as.integer(start)
  end <- as.integer(end)
  if (is.na(start) || is.na(end) || end < start) {
    stop("Invalid region: start=", start, " end=", end)
  }

  # Memoised broad read (all mods, min_coverage = 1) per file + region. The cache
  # holds raw mod_code (RNA_mode-agnostic); RNA_mode only affects display name
  # resolution below, so the key needs no RNA_mode.
  key <- paste(path, chrom, start, end, sep = "\t")
  if (isTRUE(cache) && exists(key, envir = bedmethyl_cache, inherits = FALSE)) {
    out <- bedmethyl_cache[[key]]
  } else {
    out <- bedmethyl_read_raw(path, chrom, start, end, chunk_size = chunk_size)
    if (isTRUE(cache)) bedmethyl_cache[[key]] <- out
  }

  # Filter by mod (on the raw code — RNA_mode-independent) then coverage.
  if (!is.null(mods))
    out <- out[out$mod_code %in% bedmethyl_mod_codes(mods), , drop = FALSE]
  if (!is.null(out) && min_coverage > 1L)
    out <- out[out$coverage >= min_coverage, , drop = FALSE]

  # Resolve the display name from the code (DNA- or RNA-aware) and drop the code.
  out$mod_name <- mod_code_to_name(out$mod_code, RNA_mode)
  unk <- is.na(out$mod_name)
  out$mod_name[unk] <- out$mod_code[unk]
  out <- out[, c("chr", "pos", "mod_name", "n_modified", "n_canonical",
                 "n_total", "meth_frac", "coverage")]
  rownames(out) <- NULL
  out
}

# Session-level cache for parsed bedMethyl reads, keyed by
# paste(path, chrom, start, end, sep = "\t"). Holds the small parsed
# per-region frames (all mods, min_coverage = 1); callers re-filter. Bounded by
# the number of distinct (file, region) queries in a session.
bedmethyl_cache <- new.env(parent = emptyenv())

#' Clear the in-session bedMethyl read cache
#'
#' Discards all cached bedMethyl reads populated by \code{\link{read_bedmethyl}}
#' (when `cache = TRUE`). Call this if the underlying `.bedMethyl.gz` files
#' change during a session.
#' @return Invisible `NULL`.
#' @export
clear_bedmethyl_cache <- function() {
  rm(list = ls(bedmethyl_cache), envir = bedmethyl_cache)
  invisible(NULL)
}

# Internal: stream one bedMethyl file for a region at the broadest filter
# (all mods, min_coverage = 1) and return the parsed data.frame. This is the
# cacheable unit; read_bedmethyl() re-filters by mods / min_coverage from it.
# @keywords internal
bedmethyl_read_raw <- function(path, chrom, start, end, chunk_size = 100000L) {
  con <- gzfile(path, "rb")
  on.exit(close(con), add = TRUE)

  chunks <- list()
  repeat {
    chunk <- readLines(con, n = chunk_size)
    if (length(chunk) == 0L) break

    df <- parse_bedmethyl_lines(chunk, chrom, start, end, NULL, min_cov = 1L)
    if (!is.null(df)) chunks[[length(chunks) + 1L]] <- df

    # Early termination: stop once the stream has passed the region.
    if (bedmethyl_past_region(chunk[length(chunk)], chrom, end)) break
  }

  empty <- data.frame(
    chr = character(0), pos = integer(0), mod_code = character(0),
    n_modified = integer(0), n_canonical = integer(0), n_total = integer(0),
    meth_frac = numeric(0), coverage = integer(0),
    stringsAsFactors = FALSE
  )
  if (length(chunks) == 0L) {
    class(empty) <- c("modpos", "data.frame")
    return(empty)
  }

  # Keep the raw mod_code; read_bedmethyl() resolves the display name (RNA_mode-
  # aware) after filtering. Cache therefore stays RNA_mode-agnostic.
  out <- do.call(rbind, chunks)
  out <- out[, c("chr", "pos", "mod_code", "n_modified", "n_canonical",
                 "n_total", "meth_frac", "coverage")]
  rownames(out) <- NULL
  class(out) <- c("modpos", "data.frame")
  out
}
