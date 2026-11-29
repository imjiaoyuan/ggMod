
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
#' `<= 1 - can_thresh` become `"canonical"`. A confident canonical row is
#' expanded to every requested modification of its `canonical_base`. A
#' confident competing modification of that base is also a negative call for
#' the target modification. Thus 5mC and 5hmC each have their own denominator;
#' requesting another modification does not change an existing mod's counts.
#' Ambiguous calls (probability
#' between `1 - can_thresh` and `meth_thresh`) are dropped by default to mirror
#' BAM's `keep_ambiguous = FALSE` path. Each (read, position, modification)
#' occurs at most once. Implicit canonical rows (`inferred = true`) are
#' excluded, matching the explicit MM/ML calls used by the BAM reader.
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
#'   modified. A scalar or a named vector keyed by modification name.
#' @param can_thresh Probability at or above which the complementary call
#'   counts as canonical (code rows: `call_prob <= 1 - can_thresh`; canonical
#'   rows and competing modifications: `call_prob >= can_thresh`). A scalar
#'   or a named vector keyed by modification name.
#' @param cache If `TRUE` (default), memoise the broad read per file+region.
#' @param RNA_mode If TRUE, the DNA/RNA-ambiguous codes `a`/`m` display as
#'   their RNA names (`m6A`/`m5C`). Forwarded from [plot_locus()].
#' @param keep_ambiguous If TRUE, keep between-threshold calls as
#'   `call == "ambiguous"` instead of dropping them. Forwarded from
#'   [plot_locus()] when `show_ambiguous = TRUE`.
#' @return A list with `reads` (data.frame: `id, start, end, n_mods, flag`,
#'   spans in 1-based genomic coordinates), `meth` (data.frame:
#'   `id, pos, call, mod_name, probability, mod_code`, the same shape
#'   [read_modcalls_region()] returns) and `n_reads` (integer). `probability`
#'   is on the modification scale (0-1): code rows retain `call_prob`, while
#'   canonical and competing-code rows use `1 - call_prob`, an upper bound
#'   on the target modification probability, not a recovered probability.
#' @export
#' @examples
#' \dontrun{
#' x <- read_modkit_extract("sample_extract_calls.txt.gz", "chr1",
#'                          3000000, 3050000, mods = "5mC")
#' }
#' @param ... Deprecated RNA-family spellings (`rna_mode` etc.) still arrive
#'   here and redirect to the capitalised name with a warning; anything else
#'   is reported as an unknown argument.
read_modkit_extract <- function(path, chrom, start, end, mods = NULL,
                                meth_thresh = 0.8, can_thresh = 0.8,
                                cache = TRUE, RNA_mode = FALSE,
                                ...,
                                keep_ambiguous = FALSE) {
  if (!file.exists(path)) stop("modkit extract file not found: ", path)
  start <- as.integer(start)
  end <- as.integer(end)
  if (is.na(start) || is.na(end) || end < start) {
    stop("Invalid region: start=", start, " end=", end)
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
    warning("Ignoring unknown read_modkit_extract argument(s): ",
            paste(names(dots_rna), collapse = ", "), call. = FALSE)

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

  # Match BAM's explicitly encoded MM/ML positions. Pileup also counts
  # implicit canonical bases; those cannot be removed from aggregated input.
  # Backbones still come from all rows, including reads without explicit calls.
  real <- rep(TRUE, nrow(raw))
  if ("inferred" %in% names(raw)) real <- real & raw$inferred != "true"
  rm <- raw[real, , drop = FALSE]

  bedmethyl_mod_codes(mods) # Validate names/codes, including ChEBI aliases.
  normal_codes <- unname(mod_name_to_code(rm$call_code))
  known <- !is.na(normal_codes)
  rm$call_code[known] <- normal_codes[known]
  file_names <- mod_code_to_name(rm$call_code, RNA_mode)
  dash <- rm$call_code == "-"
  present <- if (is.null(mods)) setdiff(unique(rm$call_code), "-") else
    unique(unname(mod_name_to_code(mods)))

  # Per-mod classification of code rows. The ambiguous band is dropped by
  # default to mirror the BAM path (keep_ambiguous = FALSE); callers that
  # draw ambiguous marks opt in.
  code_rows <- !dash & rm$call_code %in% present
  mt <- thresh_for(meth_thresh, file_names)
  ct <- thresh_for(can_thresh, file_names)
  cc <- ifelse(rm$call_prob >= mt, "modified",
               ifelse(rm$call_prob <= 1 - ct, "canonical",
                      "ambiguous"))
  ci <- which(code_rows & (cc != "ambiguous" | keep_ambiguous))
  parts <- list(data.frame(
    id = rm$read_id[ci], pos = rm$pos[ci],
    call = cc[ci], mod_code = rm$call_code[ci],
    probability = rm$call_prob[ci], stringsAsFactors = FALSE))

  # A negative call is specific to a modification, not just its base. Include
  # confident competing winners so a 5mC call contributes to 5hmC's denominator.
  # Their complement bounds P(target); it must never be reclassified as an
  # exact target probability under a later, lower modification threshold.
  base_of <- MOD_CONSTANTS$MOD_BASE[present]
  for (cd in present[!is.na(base_of[present])]) {
    mi <- which(rm$canonical_base == base_of[[cd]] & rm$call_code != cd)
    if (!length(mi)) next
    keep <- rm$call_prob[mi] >= thresh_for(can_thresh, mod_code_to_name(cd, RNA_mode))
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
    meth <- meth[!duplicated(meth[, c("id", "pos", "mod_code")]), , drop = FALSE]
  }

  meth$mod_name <- mod_code_to_name(meth$mod_code, RNA_mode)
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
