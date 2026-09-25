# modkit dmr result ingestion --------------------------------------------------
#
# modkit dmr pair/multi score two or more bedMethyl samples over BED regions
# (or single sites) and write a headered BED-like table whose sample columns
# embed the sample NAMES (e.g. `tumor_a_counts`, `normal_b_pct_modified`).
# This reader flattens that into a tidy long data.frame (one row per region x
# mod) so modkit output feeds the same downstream chain as dmr_test() output:
# annotate_regions() -> enrich_features() -> interpret_enrichment() (via
# coerce_regions(), which takes this frame's chrom/start/end directly) and
# plot_dmr_volcano().
#
# Pure R by design: a dmr table is at most a few thousand rows (one per
# region), so there is nothing for the C layer to accelerate.

#' Parse modkit dmr header column names
#'
#' modkit dmr names its sample columns \code{{sample}_a_counts},
#' \code{{sample}_a_total}, \code{{sample}_a_pct_modified}, … The sample name
#' itself may contain underscores, so the metric stem is matched from the
#' RIGHT (longest stem first, so \code{a_pct_modified} is not eaten by a
#' shorter stem). Per-sample sides are \code{a}/\code{b}; shared columns
#' (\code{cohen_h} family, replicate columns) yield NA side.
#'
#' @param col_names Header names from a modkit dmr output file.
#' @return data.frame(col, sample, side ("a"/"b"/NA), metric) for recognised
#'   sample-metric columns; unrecognised columns are omitted.
#' @keywords internal
parse_modkit_dmr_cols <- function(col_names) {
  stems <- c(
    "a_counts", "a_total", "a_mod_percentages", "a_pct_modified",
    "b_counts", "b_total", "b_mod_percentages", "b_pct_modified",
    "cohen_h_low", "cohen_h_high", "cohen_h",
    "map_pvalue", "effect_size", "bal_map_pvalue", "bal_effect_size",
    "pct_a_samples", "pct_b_samples", "rep_pvalues", "rep_effect_sizes"
  )
  # Longest stems first so `cohen_h_low` wins over a `cohen_h` suffix match
  ord <- order(nchar(stems), decreasing = TRUE)
  stems <- stems[ord]

  keep <- lapply(col_names, function(cn) {
    hit <- NULL
    for (st in stems) {
      # suffix match requires a non-empty sample prefix; bare shared columns
      # (e.g. plain "cohen_h") match exactly and get an empty sample
      if ((endsWith(cn, st) && nchar(cn) > nchar(st) + 1) || cn == st) {
        hit <- st
        break
      }
    }
    if (is.null(hit)) return(NULL)
    sample <- if (nchar(cn) > nchar(hit)) {
      substr(cn, 1L, nchar(cn) - nchar(hit) - 1L)
    } else ""
    side <- NA_character_
    if (grepl("^[ab]_", hit)) {
      side <- substr(hit, 1L, 1L)
      hit <- substr(hit, 3L, nchar(hit))
    }
    data.frame(col = cn, sample = sample, side = side, metric = hit,
               stringsAsFactors = FALSE)
  })
  keep <- keep[!vapply(keep, is.null, logical(1))]
  if (length(keep) == 0L) {
    return(data.frame(col = character(0), sample = character(0),
                      side = character(0), metric = character(0),
                      stringsAsFactors = FALSE))
  }
  out <- do.call(rbind, keep)
  rownames(out) <- NULL
  out
}

#' Read a modkit dmr output file
#'
#' Parses the output of \command{modkit dmr pair} / \command{modkit dmr multi}
#' (regions mode or single-site mode — both share the first 14 columns) into a
#' tidy long data.frame: one row per region x modification, with per-sample
#' counts, modified fractions and modkit's statistics carried through.
#' Coordinates are converted to 1-based inclusive, matching the rest of the
#' package.
#'
#' Per-region count strings (\code{"h:12,m:45"}) are expanded into one row per
#' modification code, so 5mC and 5hmC can be filtered, tested and coloured
#' independently — the same per-mod long format \code{dmr_test()} emits.
#' \code{mods} accepts display names ("5mC") or raw code tokens ("m",
#' "27551"); unmatched codes \code{stop()} with the valid list.
#'
#' The result carries \code{chrom}/\code{start}/\code{end} in the layout
#' \code{\link{coerce_regions}()} consumes, so a modkit dmr table drops
#' straight into \code{\link{annotate_regions}()},
#' \code{\link{enrich_features}()} and \code{\link{interpret_enrichment}()} —
#' the same pipeline a \code{dmr_test()} result follows.
#'
#' Significance: single-site files carry a MAP-based p-value — BH-adjusted
#' over unique sites and flagged at \code{alpha}. Regions mode carries NO
#' p-value (the \code{score} column is an uncalibrated likelihood ratio), so
#' \code{significant} flags \code{score >= qnorm(1 - alpha)} AND
#' \code{abs(diff_frac) >= min_effect}; treat it as a ranking cut, not a
#' p-value. modkit effect sizes are fraction-modified differences, hence the
#' 0.1 default (not the log2OR-scale 1 of \code{dmr_test()}).
#'
#' @param path Path to a modkit dmr output file (plain or gzipped; the
#'   \command{--header} variant and the headerless default are both accepted).
#' @param mods Optional character vector of modification names/codes to keep
#'   (e.g. \code{"5mC"}); NULL = all modification codes found.
#' @param min_effect Minimum absolute effect size (fraction-modified
#'   difference) for the \code{significant} flag.
#' @param alpha Threshold for the \code{significant} flag: MAP p-value cut on
#'   single-site files, score-ranking cut (see above) on regions files.
#' @return A data.frame with columns \code{region_id, chrom, start, end, name,
#'   strand, mod, counts1, total1, frac1, counts2, total2, frac2, diff_frac,
#'   score, cohen_h, cohen_h_low, cohen_h_high, significant} (plus
#'   \code{map_pvalue}/\code{padj} on single-site files); attributes
#'   \code{sample1}/\code{sample2} carry the two sample names.
#' @seealso [read_modkit_segments()] for \command{modkit dmr --segment}
#'   output, [dmr_test()] for the native per-mod two-sample test,
#'   [annotate_regions()] for the downstream region-annotation annotation,
#'   [plot_dmr_volcano()] for visualisation.
#' @export
read_modkit_dmr <- function(path, mods = NULL, min_effect = 0.1,
                            alpha = 0.05) {
  if (!file.exists(path)) stop("modkit dmr file not found: ", path)

  con <- gzfile(path, "rt")
  on.exit(close(con), add = TRUE)
  lines <- readLines(con, warn = FALSE)
  lines <- lines[nzchar(trimws(lines))]
  if (length(lines) == 0L) stop("no records in modkit dmr file: ", path)

  header <- NULL
  if (startsWith(lines[1L], "#") || startsWith(lines[1L], "chrom")) {
    header <- lines[1L]
    lines <- lines[-1L]
  }
  if (length(lines) == 0L) stop("no records in modkit dmr file: ", path)

  if (is.null(header)) {
    # Headerless default output: modkit's documented 18-column regions schema
    # (the bare `a_counts` header, effect_size + cohen triplet at the tail).
    # --header runs append the site-only tail (map_pvalue/effect_size, cohen
    # right-shifted); the header line itself always names every column.
    header <- paste(c("chrom", "start", "end", "name", "score", "strand",
                      "a_counts", "a_total", "b_counts", "b_total",
                      "a_mod_percentages", "b_mod_percentages",
                      "a_pct_modified", "b_pct_modified",
                      "effect_size", "cohen_h", "cohen_h_low", "cohen_h_high"),
                    collapse = "\t")
  }
  cols <- trimws(strsplit(sub("^#\\s*", "", header), "\t", fixed = TRUE)[[1]])

  fields <- strsplit(lines, "\t", fixed = TRUE)
  nf <- vapply(fields, length, integer(1))
  if (length(unique(nf)) != 1L) {
    stop("inconsistent field count in modkit dmr file: ", path,
         " (found ", paste(sort(unique(nf)), collapse = "/"),
         "); was --header used on a file written without it?")
  }
  n <- length(fields)
  mat <- do.call(rbind, fields)
  if (length(cols) != ncol(mat)) {
    stop("header/field mismatch in modkit dmr file: ", path, " (header has ",
         length(cols), " columns, records have ", ncol(mat), ")")
  }
  colnames(mat) <- cols
  getc <- function(nm) if (nm %in% cols) trimws(mat[, nm]) else rep(NA_character_, n)

  as_num <- function(x) suppressWarnings(as.numeric(x))
  chrom  <- getc("chrom")
  # BED is 0-based half-open -> 1-based inclusive (dmr echoes the regions BED)
  start  <- as.integer(getc("start")) + 1L
  end    <- as.integer(getc("end"))
  name   <- getc("name")
  strand <- getc("strand")
  score  <- as_num(getc("score"))
  # Legacy single-site spelling `cohens_h` normalises to cohen_h
  cohen_col <- if ("cohen_h" %in% cols) "cohen_h" else "cohens_h"
  cohen_h <- if (cohen_col %in% cols) as_num(getc(cohen_col)) else rep(NA_real_, n)

  cc <- parse_modkit_dmr_cols(cols)
  side_col <- function(side, metric) {
    sel <- !is.na(cc$side) & cc$side == side & cc$metric == metric
    if (!any(sel)) return(rep(NA_character_, n))
    getc(cc$col[sel][1])
  }
  # Sample names from the symmetric a/b pair (pair AND multi pairwise rows).
  # The documented default header uses bare `a_counts`-style names, which
  # parse with an empty sample — both spellings resolve the same way.
  sa <- unique(cc$sample[!is.na(cc$side) & cc$side == "a" &
                           cc$metric == "pct_modified"])
  sb <- unique(cc$sample[!is.na(cc$side) & cc$side == "b" &
                           cc$metric == "pct_modified"])
  have_pair <- length(sa) == 1L && length(sb) == 1L

  split_counts <- function(col_val) {
    # "h:12,m:45" or legacy single-code "123": raw string for the per-mod
    # expansion, derived code list + summed number for legacy rows
    if (all(is.na(col_val))) {
      return(list(raw = rep(NA_character_, n),
                  codes = rep(NA_character_, n), nums = rep(NA_real_, n)))
    }
    parts <- strsplit(col_val, ",", fixed = TRUE)
    codes <- vapply(parts, function(p) paste(sub(":.*$", "", p), collapse = ","),
                    character(1))
    nums <- vapply(parts, function(p) {
      v <- suppressWarnings(as.numeric(sub("^[^:]*:?", "", p)))
      sum(v[!is.na(v)])
    }, numeric(1))
    list(raw = col_val, codes = codes, nums = nums)
  }

  split_percent <- function(col_val) {
    # "21.1,57.7" -> per-code percents (0-100) in counts order
    if (all(is.na(col_val))) {
      return(list(raw = rep(NA_character_, n),
                  vals = rep(list(NA_real_), n)))
    }
    vals <- lapply(strsplit(col_val, ",", fixed = TRUE),
                   function(p) suppressWarnings(as.numeric(p)))
    list(raw = col_val, vals = vals)
  }

  if (have_pair) {
    ca <- split_counts(side_col("a", "counts"))
    cb <- split_counts(side_col("b", "counts"))
    # total/pct_modified are SCALARS ("of any kind", all mods pooled) in the
    # real output — only counts and mod_percentages carry per-code commas
    total1 <- as_num(side_col("a", "total"))
    total2 <- as_num(side_col("b", "total"))
    frac1  <- as_num(side_col("a", "pct_modified"))
    frac2  <- as_num(side_col("b", "pct_modified"))
    counts1 <- ca$raw;    counts2 <- cb$raw
    n1 <- ca$nums;        n2 <- cb$nums
  } else {
    # multi output without resolvable per-side columns: keep rows, no counts
    counts1 <- counts2 <- rep(NA_character_, n)
    n1 <- n2 <- total1 <- total2 <- frac1 <- frac2 <- rep(NA_real_, n)
  }

  # Per-mod totals/fractions for the expansion loop: mod_percentages are the
  # per-code percents (0-100) matching the counts order; per-mod totals do not
  # exist (modkit pools "any kind"), so each expanded row keeps the scalar.
  # Per-mod fractions for the expansion loop: mod_percentages are the
  # per-code percents (0-100) in the same order as counts; totals do not
  # exist per-mod (modkit pools "any kind"), so rows keep the scalar.
  mp1 <- split_percent(side_col("a", "mod_percentages"))
  mp2 <- split_percent(side_col("b", "mod_percentages"))

  mk_id <- function(nm, ch, st, en) {
    ifelse(is.na(nm) | !nzchar(nm), paste0(ch, ":", st, "-", en), nm)
  }

  # Expand comma-separated code strings into one row per modification. Rows
  # remember their source line (`line_i`) so line-level columns can be lifted.
  mod_strs <- if (have_pair) counts1 else rep(NA_character_, n)
  has_mods <- !is.na(mod_strs) & grepl(":", mod_strs, fixed = TRUE)
  if (any(has_mods)) {
    idx <- which(has_mods)
    rows <- vector("list", length(idx))
    for (k in seq_along(idx)) {
      i <- idx[k]
      pa <- strsplit(mod_strs[i], ",", fixed = TRUE)[[1]]
      code <- sub(":.*$", "", pa)
      va <- suppressWarnings(as.numeric(sub("^[^:]*:", "", pa)))
      # B-side counts must align to A's code order (modkit writes the same
      # code sequence in both); mismatched shape falls back to NA
      pb <- if (!is.na(counts2[i])) strsplit(counts2[i], ",", fixed = TRUE)[[1]] else NULL
      vb <- if (length(pb) == length(code)) {
        suppressWarnings(as.numeric(sub("^[^:]*:", "", pb)))
      } else rep(NA_real_, length(code))
      # per-code fractions from mod_percentages (0-100, counts order);
      # diff_frac needs per-code values on BOTH sides to be meaningful
      fr1 <- if (!is.na(mp1$raw[i])) mp1$vals[[i]] else NULL
      fr2 <- if (!is.na(mp2$raw[i])) mp2$vals[[i]] else NULL
      rows[[k]] <- data.frame(
        region_id = mk_id(name[i], chrom[i], start[i], end[i]),
        chrom = chrom[i], start = start[i], end = end[i],
        name = name[i], strand = strand[i],
        mod = code,
        counts1 = va, total1 = total1[i],
        frac1 = if (length(fr1) == length(code)) fr1 / 100 else frac1[i],
        counts2 = vb, total2 = total2[i],
        frac2 = if (length(fr2) == length(code)) fr2 / 100 else frac2[i],
        diff_frac = NA_real_,
        score = score[i], cohen_h = cohen_h[i],
        stringsAsFactors = FALSE
      )
    }
    res <- do.call(rbind, rows)
    res$diff_frac <- res$frac1 - res$frac2
    line_i <- rep(idx, vapply(rows, nrow, integer(1)))
  } else {
    res <- data.frame(
      region_id = mk_id(name, chrom, start, end),
      chrom = chrom, start = start, end = end,
      name = name, strand = strand,
      # colon-less counts carry no code info (modkit's --base C single-code
      # output) -> the pooled "any" label, matching dmr_test's per-mod rows
      mod = "any",
      counts1 = ifelse(is.na(mod_strs), n1, NA_real_),
      total1 = total1, frac1 = frac1,
      counts2 = ifelse(is.na(mod_strs), n2, NA_real_),
      total2 = total2, frac2 = frac2,
      diff_frac = frac1 - frac2,
      score = score, cohen_h = cohen_h,
      stringsAsFactors = FALSE
    )
    line_i <- seq_len(n)
  }
  lift <- function(v) v[line_i]

  # Optional per-mod filter: modkit writes raw code tokens ("m","h","27551");
  # display names resolve through the unified registry.
  if (!is.null(mods)) {
    codes <- mod_name_to_code(mods)
    known_tokens <- c(names(MOD_CONSTANTS$MOD_NAMES),
                      names(MOD_CONSTANTS$RNA_NAMES))
    bad <- is.na(codes) & !mods %in% known_tokens
    if (any(bad)) {
      stop("unknown modification type(s): ",
           paste(mods[bad], collapse = ", "), ". Known: ",
           paste(sort(unique(c(known_tokens,
                               unname(MOD_CONSTANTS$MOD_NAMES)))),
                 collapse = ", "))
    }
    keep <- unique(c(codes, mods[!is.na(codes)]))
    hit <- res$mod %in% keep
    if (!any(hit)) {
      present <- unique(res$mod)
      stop("no rows match mods = '", paste(mods, collapse = ", "),
           "' in ", path, "; codes present: ",
           paste(sort(present), collapse = ", "))
    }
    res <- res[hit, , drop = FALSE]
    line_i <- line_i[hit]
  }

  # Single-site columns ride past the core block — lift them onto the
  # expanded rows.
  if ("map_pvalue" %in% cols) {
    pv <- as_num(getc("map_pvalue"))
    # BH over unique sites, then lifted (expansion must not double-count sites)
    pv_adj <- rep(NA_real_, length(pv))
    ok <- !is.na(pv)
    pv_adj[ok] <- stats::p.adjust(pv[ok], method = "BH")
    res$map_pvalue <- lift(pv)
    res$padj <- lift(pv_adj)
    res$significant <- !is.na(res$padj) & res$padj < alpha &
      !is.na(res$diff_frac) & abs(res$diff_frac) >= min_effect
  } else {
    # Regions mode: no p-value exists. Score has no calibrated scale, so the
    # alpha-quantile of a standard normal is an arbitrary-but-stable ranking
    # cut (~1.96 at the default), paired with the effect-size floor.
    sc <- lift(score)
    res$significant <- !is.na(sc) & sc >= stats::qnorm(1 - alpha) &
      !is.na(res$diff_frac) & abs(res$diff_frac) >= min_effect
  }
  if ("effect_size" %in% cols) {
    res$effect_size <- lift(as_num(getc("effect_size")))
  } else {
    # dmr_test-shaped tables have no effect_size; diff_frac doubles as the
    # volcano x axis so the plot column contract stays uniform
    res$effect_size <- res$diff_frac
  }
  if ("cohen_h_low" %in% cols)  res$cohen_h_low  <- lift(as_num(getc("cohen_h_low")))
  if ("cohen_h_high" %in% cols) res$cohen_h_high <- lift(as_num(getc("cohen_h_high")))

  attr(res, "sample1") <- if (have_pair) sa else NA_character_
  attr(res, "sample2") <- if (have_pair) sb else NA_character_
  attr(res, "source")  <- "modkit_dmr"
  rownames(res) <- NULL
  res
}


#' Read modkit dmr --segment output
#'
#' Parses the HMM segmentation BED (chrom/start/end/state/score/n_sites +
#' per-sample counts/percent/effect/cohen columns) written by
#' \command{modkit dmr pair --segment} into a tidy data.frame. Coordinates
#' convert to 1-based inclusive. Rows in state "different" are the DMRs
#' (\code{is_dmr}).
#'
#' @param path Path to the segments BED.
#' @return data.frame with \code{region_id, chrom, start, end, state, score,
#'   n_sites, frac1, frac2, diff_frac, effect_size, cohen_h, cohen_h_low,
#'   cohen_h_high, is_dmr}.
#' @seealso [read_modkit_dmr()] for the per-region scored table.
#' @export
read_modkit_segments <- function(path) {
  if (!file.exists(path)) stop("modkit segments file not found: ", path)
  con <- gzfile(path, "rt")
  on.exit(close(con), add = TRUE)
  lines <- readLines(con, warn = FALSE)
  lines <- lines[nzchar(trimws(lines)) & !startsWith(lines, "#")]
  if (length(lines) == 0L) stop("no records in modkit segments file: ", path)

  f <- strsplit(lines, "\t", fixed = TRUE)
  nf <- unique(vapply(f, length, integer(1)))
  if (length(nf) != 1L) {
    stop("inconsistent field count in modkit segments file: ", path,
         " (found ", paste(sort(nf), collapse = "/"), ")")
  }
  n <- length(f)
  getf <- function(j) {
    vapply(f, function(x) if (length(x) >= j) x[j] else NA_character_,
           character(1))
  }
  # Fixed schema: chrom start end state score n_sites [a_counts a_percentages
  # b_counts b_percentages a_frac b_frac effect cohen_h cohen_low cohen_high]
  as_num <- function(x) suppressWarnings(as.numeric(x))
  ncol <- nf   # fields per record, not records
  chrom  <- getf(1L)
  start  <- as.integer(getf(2L)) + 1L
  end    <- as.integer(getf(3L))
  state  <- getf(4L)
  score  <- as_num(getf(5L))
  n_sites <- as_num(getf(6L))
  frac1 <- if (ncol >= 11L) as_num(getf(11L)) else rep(NA_real_, n)
  frac2 <- if (ncol >= 12L) as_num(getf(12L)) else rep(NA_real_, n)
  eff   <- if (ncol >= 13L) as_num(getf(13L)) else rep(NA_real_, n)
  coh   <- if (ncol >= 14L) as_num(getf(14L)) else rep(NA_real_, n)
  cl    <- if (ncol >= 15L) as_num(getf(15L)) else rep(NA_real_, n)
  ch    <- if (ncol >= 16L) as_num(getf(16L)) else rep(NA_real_, n)

  res <- data.frame(
    region_id = paste0(chrom, ":", start, "-", end),
    chrom = chrom, start = start, end = end,
    state = state, score = score, n_sites = n_sites,
    frac1 = frac1, frac2 = frac2, diff_frac = frac1 - frac2,
    effect_size = eff, cohen_h = coh, cohen_h_low = cl, cohen_h_high = ch,
    is_dmr = !is.na(state) & state == "different",
    stringsAsFactors = FALSE
  )
  attr(res, "source") <- "modkit_segments"
  rownames(res) <- NULL
  res
}
