
# Field slots the C parser reads (0-based); must match the XI_* enum in
# src/extract.c. Order is fixed; actual file column positions come from the
# header and are passed to C as col_idx.
EXTRACT_FIELDS <- c("read_id", "ref_position", "chrom", "alignment_start",
                    "alignment_end", "call_code", "call_prob", "ref_strand",
                    "canonical_base", "inferred", "fail")
# `inferred` and `fail` (trailing) are OPTIONAL: `extract calls` always writes
# them, but older files may not. When absent the C parser emits empty strings
# (treated as not-inferred / not-failed) - the implicit-canonical and
# below-threshold filters are simply no-ops.

# Resolve the header line into 0-based column indices by name. modkit renamed
# columns between versions (e.g. "name" in bedMethyl), so never trust order.
# @keywords internal
extract_col_idx <- function(header_line) {
  fields <- strsplit(sub("^#", "", header_line), "\t", fixed = TRUE)[[1]]
  idx <- match(EXTRACT_FIELDS, fields)
  # Only the leading core columns (up to canonical_base) are mandatory; the
  # trailing inferred/fail filters may be absent (-1 disables them in C).
  req <- seq_along(EXTRACT_FIELDS) <= (match("canonical_base", EXTRACT_FIELDS))
  if (any(is.na(idx[req]))) {
    stop("modkit extract header is missing column(s): ",
         paste(EXTRACT_FIELDS[req][is.na(idx[req])], collapse = ", "),
         ". Header found: ", paste(fields, collapse = ", "))
  }
  out <- as.integer(idx - 1L)
  out[is.na(out)] <- -1L
  names(out) <- EXTRACT_FIELDS
  out
}

#' Read per-read modification calls from a modkit extract TSV for a region
#'
#' Streams a (plain-gzip) `modkit extract calls` file and returns per-read
#' modification calls filtered to a chromosome/region and modification
#' type(s). Parsing happens in C (`C_parse_extract_calls_lines`) with column
#' positions resolved from the header by name, so column-order changes across
#' modkit versions are tolerated. C streams the entire file and retains only
#' rows in the requested region; extract rows need not be coordinate-sorted.
#'
#' Each output row of the extract file is the TOP call for a (read, position):
#' `call_code` is the winning mod code (`m`/`h`/`a`, numeric ChEBI, ...) or
#' `"-"` for canonical, and `call_prob` is the probability of that call —
#' P(mod) for code rows, P(canonical) for `"-"` rows. Classification follows
#' the BAM path: code rows with `call_prob >= meth_thresh` become `"modified"`,
#' `<= 1 - can_thresh` become `"canonical"`; canonical rows become
#' `"canonical"` when `call_prob >= can_thresh` and are expanded to the first
#' in-file mod matching their `canonical_base` (e.g. a C position yields a
#' 5mC canonical mark), else the call is dropped. Ambiguous calls (probability
#' between `1 - can_thresh` and `meth_thresh`) are dropped by default to mirror
#' BAM's `keep_ambiguous = FALSE` path, and each `"-"` row yields at
#' most ONE canonical mark per (read, position).
#'
#' Read backbones come from the file's own `alignment_start`/`alignment_end`
#' (0-based, half-open end), so unlike a `.modcalls` directory the spans are
#' true alignments, not first/last-call approximations.
#'
#' The broadest parsed read (all rows in region, unclassified) is memoised per
#' `(path, chrom, start, end)` in \code{\link{clear_extract_cache}}; each call
#' re-filters by `mods` / thresholds from the cached frame. Set `cache = FALSE`
#' to bypass.
#'
#' @param path Path to a `modkit extract calls` `.txt.gz` file.
#' @param chrom Chromosome name (e.g. "chr1"). "1" and "chr1" are both matched.
#' @param start Region start (1-based).
#' @param end Region end (1-based).
#' @param mods Optional character vector of mod types to keep, by name or code
#'   (`"5mC"`, `"5hmC"`, `"6mA"`, ... or `"m"`, `"h"`, `"a"`). NULL = all mods
#'   present in the file.
#' @param meth_thresh Probability at or above which a mod-code call counts as
#'   modified. Forwarded from [plot_locus()].
#' @param can_thresh Probability at or above which the complementary call
#'   counts as canonical (code rows: `call_prob <= 1 - can_thresh`; canonical
#'   rows: `call_prob >= can_thresh`). Forwarded from [plot_locus()].
#' @param cache If `TRUE` (default), memoise the broad read per file+region.
#' @param rna_mode If TRUE, the DNA/RNA-ambiguous codes `a`/`m` display as
#'   their RNA names (`m6A`/`m5C`). Forwarded from [plot_locus()].
#' @param keep_ambiguous If TRUE, keep between-threshold calls as
#'   `call == "ambiguous"` instead of dropping them. Forwarded from
#'   [plot_locus()] when `show_ambiguous = TRUE`.
#' @return A list with `reads` (data.frame: `id, start, end, n_mods, flag`,
#'   spans in 1-based genomic coordinates), `meth` (data.frame:
#'   `id, pos, call, mod_name, probability, mod_code`, the same shape
#'   [read_modcalls_region()] returns) and `n_reads` (integer). `probability`
#'   is on the modification scale (0-1): code rows retain `call_prob`, while
#'   canonical `"-"` rows use `1 - call_prob`. For canonical rows this is the
#'   total noncanonical probability, not a recovered per-mod probability.
#' @export
#' @examples
#' \dontrun{
#' x <- read_modkit_extract("sample_extract_calls.txt.gz", "chr1",
#'                          3000000, 3050000, mods = "5mC")
#' }
read_modkit_extract <- function(path, chrom, start, end, mods = NULL,
                                meth_thresh = 0.8, can_thresh = 0.8,
                                cache = TRUE, rna_mode = FALSE,
                                keep_ambiguous = FALSE) {
  if (!file.exists(path)) stop("modkit extract file not found: ", path)
  start <- as.integer(start)
  end <- as.integer(end)
  if (is.na(start) || is.na(end) || end < start) {
    stop("Invalid region: start=", start, " end=", end)
  }

  key <- paste(path, chrom, start, end, sep = "\t")
  if (isTRUE(cache) && exists(key, envir = extract_cache, inherits = FALSE)) {
    raw <- extract_cache[[key]]
  } else {
    raw <- extract_read_raw(path, chrom, start, end)
    if (isTRUE(cache)) extract_cache[[key]] <- raw
  }

  empty_reads <- data.frame(id = character(0), start = integer(0),
                            end = integer(0), n_mods = integer(0),
                            flag = integer(0), stringsAsFactors = FALSE)
  empty_meth <- data.frame(id = character(0), pos = integer(0),
                           call = character(0), mod_name = character(0),
                           probability = numeric(0), mod_code = character(0),
                           stringsAsFactors = FALSE)
  if (is.null(raw) || nrow(raw) == 0L) {
    return(list(reads = empty_reads, meth = empty_meth, n_reads = 0L))
  }

  # Implicit-canonical rows (MM tag "." -> every other base of this type is
  # canonical) are PLACEHOLDERS, not real calls - they make up the dense
  # background of hollow marks. modkit pileup excludes them, and excluding
  # them here collapses the extract track to the BAM-like density. Read
  # BACKBONES still come from ALL rows so an unmethylated read still appears,
  # but marks are built from real calls only. (`fail` rows are kept: they are
  # real calls that merely fell below a threshold, and dropping them distorts
  # the modified/(modified+canonical) ratio against pileup.)
  real <- rep(TRUE, nrow(raw))
  if ("inferred" %in% names(raw)) real <- real & raw$inferred != "true"
  rm <- raw[real, , drop = FALSE]

  codes <- bedmethyl_mod_codes(mods)
  dash <- rm$call_code == "-"
  # Mods actually measured in this file, optionally restricted by `mods`.
  present <- setdiff(unique(rm$call_code), "-")
  if (!is.null(codes)) present <- intersect(present, codes)
  if (length(present) == 0L) {
    return(list(reads = empty_reads, meth = empty_meth, n_reads = 0L))
  }

  # Per-mod classification of code rows. The ambiguous band is dropped by
  # default to mirror the BAM path (keep_ambiguous = FALSE); callers that
  # draw ambiguous marks opt in.
  code_rows <- !dash & rm$call_code %in% present
  cc <- ifelse(rm$call_prob >= meth_thresh, "modified",
               ifelse(rm$call_prob <= 1 - can_thresh, "canonical",
                      "ambiguous"))
  ci <- which(code_rows & (cc != "ambiguous" | keep_ambiguous))
  parts <- list(data.frame(
    id = rm$read_id[ci], pos = rm$pos[ci],
    call = cc[ci], mod_code = rm$call_code[ci],
    probability = rm$call_prob[ci], stringsAsFactors = FALSE))

  # Canonical "-" rows carry no mod identity. Each is a single, unmodified
  # top call at (read, position), so it becomes ONE canonical mark, assigned
  # to the first present mod whose base matches (C -> 5mC, not 5mC AND 5hmC).
  # Emitting one mark per matching mod double-counted a single position and
  # flooded the track ~2x; BAM's MM/ML only ever records one state per site.
  base_of <- MOD_CONSTANTS$MOD_BASE[present]
  for (cd in present[!is.na(base_of[present])]) {
    mi <- which(dash & rm$canonical_base == base_of[[cd]])
    if (!length(mi)) next
    keep <- rm$call_prob[mi] >= can_thresh
    mi <- mi[keep]
    if (!length(mi)) next
    parts[[length(parts) + 1L]] <- data.frame(
      id = rm$read_id[mi], pos = rm$pos[mi],
      call = rep("canonical", length(mi)), mod_code = cd,
      # Downstream thresholds and probability panels expect the mod scale.
      probability = 1 - rm$call_prob[mi], stringsAsFactors = FALSE)
  }
  meth <- do.call(rbind, parts)
  if (nrow(meth) > 0L) {
    # A single "-" row must not become a canonical mark for every present mod
    # sharing its base (e.g. one unmodified C -> 5mC AND 5hmC). Collapse to
    # the first: one state per (read, position), as in BAM.
    meth <- meth[!duplicated(meth[, c("id", "pos")]), , drop = FALSE]
  }

  meth$mod_name <- mod_code_to_name(meth$mod_code, rna_mode)
  unk <- is.na(meth$mod_name)
  meth$mod_name[unk] <- meth$mod_code[unk]
  meth <- meth[, c("id", "pos", "call", "mod_name", "probability", "mod_code")]

  # Backbones: one row per read; span columns are constant within a read.
  first <- !duplicated(raw$read_id)
  n_calls <- table(meth$id)[raw$read_id[first]]
  reads <- data.frame(
    id = raw$read_id[first],
    start = raw$aln_start[first],
    end = raw$aln_end[first],
    n_mods = as.integer(ifelse(is.na(n_calls), 0L, n_calls)),
    flag = ifelse(raw$ref_strand[first] == "-", 16L, 0L),
    stringsAsFactors = FALSE)
  reads <- reads[order(reads$start), , drop = FALSE]
  rownames(reads) <- NULL
  rownames(meth) <- NULL

  list(reads = reads, meth = meth, n_reads = nrow(reads))
}

# Session-level cache for parsed extract reads, keyed by
# paste(path, chrom, start, end, sep = "\t"). Holds the broad unclassified
# per-region frames; callers re-filter by mods / thresholds.
extract_cache <- new.env(parent = emptyenv())

# Coverage from extract read spans (no BAM to scan). Bins the region and
# counts overlapping reads, mirroring calculate_bam_coverage()'s output shape.
# @keywords internal
extract_coverage <- function(reads_df, start, end, n_bins = 500L, log = FALSE,
                            positions = NULL) {
  if (is.null(reads_df) || nrow(reads_df) == 0L) return(NULL)
  # Depth AT GIVEN POSITIONS, mirroring calculate_bam_coverage(): the coverage
  # track is sampled on the mod-space sites the smooth curve is drawn on, so
  # the two panels share their features.
  if (!is.null(positions)) {
    pos <- as.numeric(positions)
    if (length(pos) == 0) return(NULL)
    s <- sort(pmax(reads_df$start, start))
    e <- sort(pmin(reads_df$end, end))
    out <- data.frame(
      pos = pos,
      count = as.numeric(findInterval(pos, s) - findInterval(pos - 1, e)),
      stringsAsFactors = FALSE)
    if (log) out$count <- log2(out$count + 1)
    return(out)
  }
  breaks <- seq(start, end + 1L, length.out = n_bins + 1L)
  nb <- length(breaks)
  bin_start <- as.integer(breaks[seq_len(nb - 1L)])
  bin_end <- pmax(as.integer(ceiling(breaks[2:nb]) - 1L), bin_start)
  cnt <- IRanges::countOverlaps(
    IRanges::IRanges(bin_start, bin_end),
    IRanges::IRanges(pmax(reads_df$start, start), pmin(reads_df$end, end)))
  out <- data.frame(
    pos = bin_start + (bin_end - bin_start) %/% 2L,
    count = as.numeric(cnt),
    stringsAsFactors = FALSE)
  if (log) out$count <- log2(out$count + 1)
  out
}

#' Clear the in-session modkit extract read cache
#'
#' Discards all cached reads populated by \code{\link{read_modkit_extract}()}
#' (when `cache = TRUE`). Call this if the underlying extract `.txt.gz` files
#' change during a session.
#' @return Invisible `NULL`.
#' @export
clear_extract_cache <- function() {
  rm(list = ls(extract_cache), envir = extract_cache)
  invisible(NULL)
}

# Internal: stream one extract file for a region at the broadest filter (all
# rows, unclassified) and return the parsed data.frame. This is the cacheable
# unit; read_modkit_extract() re-filters and classifies from it. The whole
# scan (decompression, header resolution, filtering) runs in C via zlib —
# reading through an R gzfile connection is ~10x slower on ~300 MB files.
# @keywords internal
extract_read_raw <- function(path, chrom, start, end) {
  scan_extract_file(path, EXTRACT_FIELDS, chrom, start, end, NULL, NULL)
}
