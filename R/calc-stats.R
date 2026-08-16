#' Kolmogorov-Smirnov test between two methylation distributions
#'
#' Compares two distributions of methylation fractions (e.g. per-position or
#' per-interval values from two samples) with the two-sample
#' Kolmogorov-Smirnov test, computed in C. The statistic matches
#' [stats::ks.test] exactly; the p-value uses the asymptotic Kolmogorov
#' distribution (equivalent to `ks.test(..., exact = FALSE)`).
#'
#' @param x,y Numeric vectors of methylation fractions in [0,1]; NA values
#'   are dropped.
#' @return List with \code{statistic} (sup|F1-F2|), \code{pvalue}, \code{n1},
#'   \code{n2}. NA statistics when either input is empty after NA removal.
#' @export
ks_test_meth <- function(x, y) {
  x <- x[!is.na(x)]
  y <- y[!is.na(y)]
  if (length(x) == 0 || length(y) == 0) {
    return(list(statistic = NA_real_, pvalue = NA_real_,
                n1 = length(x), n2 = length(y)))
  }
  out <- ks_test_cpp(x, y)
  list(statistic = out$statistic[1], pvalue = out$pvalue[1],
       n1 = out$n1[1], n2 = out$n2[1])
}


#' Kolmogorov-Smirnov test between two samples of a segmeth result
#'
#' Runs [ks_test_meth()] per modification type on the \code{_methfrac}
#' columns of a [run_segmeth()] result, comparing two samples.
#'
#' @param segmeth_data data.frame from [run_segmeth()]
#' @param sample1,sample2 Sample labels to compare
#' @param mods Modification types to test (NULL = all found)
#' @return data.frame with mod, statistic, pvalue, n1, n2 (one row per mod)
#' @export
ks_test_segmeth <- function(segmeth_data, sample1, sample2, mods = NULL) {
  parsed <- parse_segmeth_cols(names(segmeth_data))
  for (s in c(sample1, sample2)) {
    if (!s %in% parsed$samples)
      stop("sample '", s, "' not found in segmeth columns; available: ",
           paste(parsed$samples, collapse = ", "))
  }
  mods <- mods %||% parsed$mods

  rows <- list()
  for (mod in mods) {
    col1 <- paste0(sample1, "_", mod, "_methfrac")
    col2 <- paste0(sample2, "_", mod, "_methfrac")
    if (!all(c(col1, col2) %in% names(segmeth_data))) next
    res <- ks_test_meth(segmeth_data[[col1]], segmeth_data[[col2]])
    rows[[length(rows) + 1]] <- data.frame(
      mod = mod, statistic = res$statistic, pvalue = res$pvalue,
      n1 = res$n1, n2 = res$n2, stringsAsFactors = FALSE
    )
  }
  if (length(rows) == 0)
    stop("no comparable methfrac columns found for samples ",
         sample1, " / ", sample2)
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}


#' Per-read modification summary
#'
#' Counts modification calls per read and modification type (computed in C),
#' and aggregates per modification: number of covered reads, reads with at
#' least one modified call, the fraction of modified reads, and mean calls
#' per read.
#'
#' Reads with zero calls for a mod never appear in per-call data, so all
#' fractions are relative to covered reads (reads with at least one call).
#' Ambiguous calls are counted but excluded from \code{meth_frac}.
#'
#' @param mod_data data.frame as returned by [read_mod_bam()] /
#'   [read_rna_bam()] (needs read_id, call, mod_name). An optional
#'   \code{sample} column splits the summary by sample.
#' @param file Optional TSV path for the per-read table
#' @return List with \code{reads} (read_id, mod, n_modified, n_canonical,
#'   n_ambiguous, meth_frac) and \code{summary} (mod, n_reads,
#'   reads_with_mod, frac_reads_with_mod, mean_calls_per_read); both carry
#'   \code{sample} when the input does.
#' @export
summarize_read_mods <- function(mod_data, file = NULL) {
  need <- c("read_id", "call", "mod_name")
  missing_cols <- setdiff(need, names(mod_data))
  if (length(missing_cols) > 0)
    stop("mod_data is missing column(s): ", paste(missing_cols, collapse = ", "))
  by_sample <- "sample" %in% names(mod_data)

  # Per (read, mod) counters, one C call per sample block
  blocks <- if (by_sample) split(mod_data, mod_data$sample) else list(mod_data)
  reads <- do.call(rbind, lapply(seq_along(blocks), function(i) {
    md <- blocks[[i]]
    rd <- read_mod_summary_cpp(md$read_id, md$call, md$mod_name)
    if (nrow(rd) == 0) return(NULL)
    informative <- rd$n_modified + rd$n_canonical
    rd$meth_frac <- ifelse(informative > 0, rd$n_modified / informative,
                           NA_real_)
    if (by_sample) rd$sample <- names(blocks)[i]
    rd
  }))
  if (is.null(reads)) {
    reads <- data.frame(read_id = character(), mod = character(),
      n_modified = integer(), n_canonical = integer(),
      n_ambiguous = integer(), meth_frac = numeric(),
      stringsAsFactors = FALSE)
    if (by_sample) reads$sample <- character()
  }

  agg_one <- function(rd) {
    if (nrow(rd) == 0) {
      return(data.frame(mod = character(), n_reads = integer(),
        reads_with_mod = integer(), frac_reads_with_mod = numeric(),
        mean_calls_per_read = numeric(), stringsAsFactors = FALSE))
    }
    tab <- table(rd$mod)
    mods <- names(tab)
    n_reads <- as.integer(tab)
    reads_with_mod <- vapply(mods, function(m)
      sum(rd$n_modified[rd$mod == m] > 0L), integer(1))
    n_calls <- vapply(mods, function(m)
      sum(rd$n_modified[rd$mod == m] + rd$n_canonical[rd$mod == m] +
          rd$n_ambiguous[rd$mod == m]), integer(1))
    out <- data.frame(mod = mods, n_reads = n_reads,
      reads_with_mod = unname(reads_with_mod),
      frac_reads_with_mod = unname(reads_with_mod) / n_reads,
      mean_calls_per_read = unname(n_calls) / n_reads,
      stringsAsFactors = FALSE)
    rownames(out) <- NULL
    out
  }

  if (by_sample) {
    summary <- do.call(rbind, lapply(split(reads, reads$sample), function(rd) {
      a <- agg_one(rd)
      a$sample <- rd$sample[1]
      a
    }))
    if (is.null(summary)) summary <- agg_one(reads)
  } else {
    summary <- agg_one(reads)
  }

  if (!is.null(file)) {
    con <- file(file, "wb")
    on.exit(close(con), add = TRUE)
    write.table(reads, file = con, sep = "\t",
                row.names = FALSE, quote = FALSE)
    message("read summary written to: ", file)
  }
  list(reads = reads, summary = summary)
}


#' Methylation entropy over sliding windows
#'
#' Computes methylation entropy (epiallele diversity) per sliding window of
#' \code{k} consecutive called sites: reads covering all \code{k} sites vote
#' a k-bit methylation pattern, and the Shannon entropy (bits) of the
#' pattern distribution is reported. Reads with ambiguous calls in a window
#' are skipped. The normalized value divides by \code{k - 1}.
#'
#' @details Use \code{by_strand = TRUE} for strand-specific data: on the
#'   same strand a read only calls its own strand's cytosines, so mixed-
#'   strand site runs (a CpG's two positions land on adjacent sites) have
#'   no fully-covering read and yield NA unless strands are split.
#'
#' @param mod_data data.frame as returned by [read_mod_bam()] /
#'   [read_rna_bam()] (needs read_id, pos, call; strand when
#'   \code{by_strand = TRUE}).
#' @param k Window size in sites, 1-16 (default 4).
#' @param mod Modification type to restrict to (NULL = use all rows).
#' @param by_strand Compute entropy separately per strand (default FALSE).
#' @return data.frame with pos (window start), n_reads, entropy,
#'   entropy_norm; a \code{strand} column is present when
#'   \code{by_strand = TRUE}. Windows with no fully-covering read carry NA.
#' @export
methylation_entropy <- function(mod_data, k = 4L, mod = NULL,
                                by_strand = FALSE) {
  need <- c("read_id", "pos", "call")
  if (by_strand) need <- c(need, "strand")
  missing_cols <- setdiff(need, names(mod_data))
  if (length(missing_cols) > 0)
    stop("mod_data is missing column(s): ", paste(missing_cols, collapse = ", "))
  if (!is.null(mod)) {
    if (!"mod_name" %in% names(mod_data))
      stop("mod filter requested but mod_data has no mod_name column")
    mod_data <- mod_data[mod_data$mod_name %in% mod, , drop = FALSE]
  }
  if (nrow(mod_data) == 0)
    return(data.frame(pos = integer(), n_reads = integer(),
      entropy = numeric(), entropy_norm = numeric(),
      strand = if (by_strand) character() else NULL))

  run_block <- function(d) meth_entropy_cpp(d$pos, d$read_id, d$call, k)

  if (by_strand) {
    out <- do.call(rbind, lapply(split(mod_data, mod_data$strand), function(d) {
      if (nrow(d) == 0) return(NULL)
      res <- run_block(d)
      res$strand <- d$strand[1]
      res
    }))
    if (is.null(out)) out <- run_block(mod_data[0, ])
    rownames(out) <- NULL
    out
  } else {
    run_block(mod_data)
  }
}
