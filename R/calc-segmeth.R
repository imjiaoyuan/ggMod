#' Fit 1D Gaussian Mixture Model via EM algorithm
#'
#' @param fracs Numeric vector of per-read meth fractions in [0,1]
#' @param reg_covar Regularization added to covariance (default: 1e-4)
#' @param max_iter Maximum EM iterations (default: 500)
#' @param tol Convergence threshold (default: 1e-4)
#' @return List with means (sorted), sigmetrics (group_sizes, group_ratio,
#'   raw_difference, cohens_d, separation_ratio, overlap_fraction),
#'   and components count. NULL sigmetrics if n < 4 or single component.
#' @keywords internal
mixmodel_gmm <- function(fracs, reg_covar = 1e-4, max_iter = 500L, tol = 1e-4) {
  mixmodel_gmm_cpp(fracs, reg_covar, max_iter, tol)
}


#' Merge adjacent BED intervals into super-regions for faster scanBam
#'
#' Reduces N individual BAM index lookups to M << N merged region lookups.
#' Reads are later split back to original intervals by start position.
#'
#' @param df data.frame with seg_chrom, seg_start, seg_end columns (sorted)
#' @param gap Maximum gap between adjacent intervals to merge (default: 1000)
#' @return List with \code{regions} (data.frame of merged bounds) and
#'   \code{mapping} (list of integer vectors: original indices per merged region)
#' @keywords internal
merge_interval_ranges <- function(df, gap = 1000) {
  n <- nrow(df)
  if (n == 0) return(list(regions = df, mapping = list()))

  ord <- order(df$seg_chrom, df$seg_start)
  sorted <- df[ord, ]

  # Groups are contiguous runs in sorted order. Mark where a new group starts
  # (different chrom, or gap > threshold) and split into runs in one O(n) pass,
  # rather than O(n x n_groups) via which(groups == g) per group.
  new_group <- if (n >= 2L) {
    sorted$seg_chrom[-1L] != sorted$seg_chrom[-n] |
      (sorted$seg_start[-1L] - sorted$seg_end[-n] > gap)
  } else logical(0)
  starts <- which(c(TRUE, new_group))            # first sorted index of each group
  n_groups <- length(starts)
  ends <- c(starts[-1L] - 1L, n)                 # last sorted index of each group

  regions <- data.frame(
    chrom = sorted$seg_chrom[starts],
    start = integer(n_groups),
    end   = integer(n_groups),
    stringsAsFactors = FALSE
  )
  mapping <- vector("list", n_groups)

  # min(start)/max(end) per group: total work is O(n) since each sorted row is
  # visited exactly once across all groups.
  for (g in seq_len(n_groups)) {
    rng <- starts[g]:ends[g]
    mapping[[g]] <- ord[rng]                      # map back to original df rows
    regions$start[g] <- min(sorted$seg_start[rng])
    regions$end[g]   <- max(sorted$seg_end[rng])
  }

  list(regions = regions, mapping = mapping)
}


#' Segment methylation aggregation
#'

#' Run segmeth: aggregate methylation over BED intervals
#'
#' Processes BAM files across BED intervals, computing per-interval methylation
#' fractions for each sample x modification combination. Uses batch C processing
#' (\code{C_process_segmeth_batch}) for performance.
#'
#' @param bam_paths Character vector of BAM file paths
#' @param intervals_bed Path to a BED3+ file (chrom, start, end, name, strand)
#' @param labels Optional sample labels
#' @param mods Modification types to include (NULL = all)
#' @param max_reads Max reads per segment (NULL = all)
#' @param verbose Print progress (default: TRUE)
#'
#' @param meth_thresh Modified threshold (default: 0.8)
#' @param can_thresh Canonical threshold (default: 0.8)
#'
#' @param predict_dmr If TRUE, predict DMR status per interval using GMM
#' @param dmr_minreads Minimum reads per group for DMR (default: 8)
#' @param dmr_minratio Minimum group size ratio for DMR (default: 0.05)
#' @param dmr_maxoverlap Maximum overlap fraction for DMR (default: 0.15)
#' @param dmr_mindiff Minimum raw difference for DMR (default: 0.3)
#' @param pairwise_test If TRUE, run a two-sample DMR test (Fisher exact +
#'   effect size via [dmr_test()]) between the first two samples and append
#'   \code{dmr_{mod}_log2or|_pvalue|_padj|_sig} columns per modification type.
#'   Requires exactly 2 samples.
#' @param RNA_mode If \code{TRUE}, read BAMs as RNA modifications via
#'   \code{\link{read_rna_bam}} (renames mod codes to \code{m6A}/\code{m5C}/...,
#'   aggregates per-interval in R via \code{findOverlaps} instead of the DNA C
#'   batch path).
#' @param gtf_file Optional bgzip+tabix GTF; when \code{RNA_mode = TRUE} and
#'   supplied, calls are filtered to exon regions before aggregation.
#'
#' @return data.frame with segmeth columns. When \code{predict_dmr = TRUE},
#'   additional \code{_dmr}, \code{_dmr_means}, \code{_dmr_groups},
#'   \code{_dmr_diff} columns per sample.
#'
#' @seealso [write_segmeth()], [plot_segplot()], [write_wgmeth()]
#' @export
#' @param ... Deprecated RNA-family spellings (`rna_mode` etc.) still arrive
#'   here and redirect to the capitalised name with a warning; anything else
#'   is reported as an unknown argument.
run_segmeth <- function(
  bam_paths, intervals_bed,
  labels = NULL, mods = NULL,
  meth_thresh = 0.8, can_thresh = 0.8,
  max_reads = NULL,
  predict_dmr = FALSE,
  dmr_minreads = 8, dmr_minratio = 0.05,
  dmr_maxoverlap = 0.15, dmr_mindiff = 0.3,
  pairwise_test = FALSE,
  verbose = TRUE,
  RNA_mode = FALSE,
  ...,
  gtf_file = NULL
) {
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
    warning("Ignoring unknown run_segmeth argument(s): ",
            paste(names(dots_rna), collapse = ", "), call. = FALSE)

  if (!file.exists(intervals_bed)) stop("BED file not found: ", intervals_bed)

  labels <- labels %||% default_labels(bam_paths)
  n_samples <- length(bam_paths)

  bed_lines <- readLines(intervals_bed, warn = FALSE)
  bed_lines <- bed_lines[!grepl("^#", bed_lines)]
  bed_lines <- bed_lines[nchar(trimws(bed_lines)) > 0]

  bed_df <- parse_bed_lines_cpp(bed_lines, NULL, NULL, NULL)
  if (is.null(bed_df) || nrow(bed_df) == 0) {
    stop(
      "No valid BED intervals found in: ", intervals_bed,
      "\n  Expected BED3+ format: chrom start end [name]"
    )
  }
  intervals <- lapply(seq_len(nrow(bed_df)), function(i) {
    name <- bed_df$label[i]
    if (is.null(name) || nchar(name) == 0) {
      name <- paste0(bed_df$chrom[i], ":", bed_df$start[i] - 1L, "-", bed_df$end[i])
    }
    list(
      chrom  = bed_df$chrom[i],
      start  = as.integer(bed_df$start[i]),
      end    = as.integer(bed_df$end[i]),
      name   = name,
      strand = bed_df$strand[i]
    )
  })

  # Determine mod names from data
  mod_names <- mods
  if (is.null(mod_names)) {
    if (RNA_mode) {
      # RNA: read_rna_bam renames mod codes to m6A/m5C/..., so detection yields
      # RNA names directly.
      md0 <- read_rna_bam(bam_paths[1],
        chroms = intervals[[1]]$chrom, max_reads = 200L,
        meth_thresh = meth_thresh, can_thresh = can_thresh, verbose = FALSE)
      mod_names <- if (!is.null(md0) && nrow(md0) > 0) unique(md0$mod_name) else character(0)
    } else {
      # Scan first few reads from first BAM to detect mods (DNA names)
      sbp <- Rsamtools::ScanBamParam(
        what = c("qname"), tag = mod_tag_fields(),
        which = GenomicRanges::GRanges(
          intervals[[1]]$chrom,
          IRanges::IRanges(intervals[[1]]$start, intervals[[1]]$end)
        )
      )
      chunk <- Rsamtools::scanBam(bam_paths[1], param = sbp)[[1]]
      chunk$tag <- coalesce_mod_tags(chunk$tag)
      mod_names <- detect_mod_names(chunk$tag$MM)
    }
    if (verbose) message("Detected mods: ", paste(mod_names, collapse = ", "))
  }

  # Build result metadata from intervals - vectorised: per-interval 1-row
  # data.frames + rbind is quadratic-ish at genome-scale BED sizes
  iv_chrom  <- vapply(intervals, function(x) as.character(x$chrom),  character(1))
  iv_start  <- as.integer(vapply(intervals, function(x) x$start,  numeric(1)))
  iv_end    <- as.integer(vapply(intervals, function(x) x$end,    numeric(1)))
  iv_name   <- vapply(intervals, function(x) as.character(x$name),   character(1))
  iv_strand <- vapply(intervals, function(x) as.character(x$strand), character(1))
  result <- data.frame(
    seg_id = paste0(iv_chrom, ":", iv_start, "-", iv_end),
    seg_chrom = iv_chrom,
    seg_start = iv_start,
    seg_end = iv_end,
    seg_name = iv_name,
    seg_strand = iv_strand,
    stringsAsFactors = FALSE
  )

  # Merge adjacent intervals (>100) into super-regions to reduce BAM index lookups
  merged_info <- NULL
  if (nrow(result) > 100) {
    merged_info <- merge_interval_ranges(result, gap = 1000)
    if (verbose && length(merged_info$mapping) < nrow(result)) {
      message(sprintf(
        "Merged %d intervals -> %d super-regions for faster BAM reading",
        nrow(result), length(merged_info$mapping)
      ))
    }
  }

  # DMR output storage (if enabled): per-sample x per-mod, each with nrow(result) entries
  dmr_store <- list()
  if (predict_dmr) {
    for (s in seq_len(n_samples)) {
      sample <- labels[s]
      dmr_store[[sample]] <- list()
      for (mn in mod_names) {
        dmr_store[[sample]][[mn]] <- list(
          is_dmr   = rep("N", nrow(result)),
          means    = rep(NA_character_, nrow(result)),
          groups   = rep(NA_character_, nrow(result)),
          diff     = rep(NA_character_, nrow(result)),
          cohens_d = rep(NA_character_, nrow(result)),
          overlap  = rep(NA_character_, nrow(result)),
          ratio    = rep(NA_character_, nrow(result))
        )
      }
    }
  }

  # Per-sample processing - uses batch scanBam + C_process_segmeth_batch
  for (s in seq_len(n_samples)) {
    bam <- bam_paths[s]
    sample <- labels[s]
    if (verbose) message(sprintf("[%d/%d] %s", s, n_samples, sample))

    n_intervals <- nrow(result)

    # Initialize per-mod columns - batch create all to avoid repeated COW
    mod_cols <- list()
    suffixes <- c("_meth_calls", "_unmeth_calls", "_no_calls", "_readcount", "_methfrac")
    mod_col_names <- as.vector(outer(mod_names, suffixes,
      function(m, s) paste0(sample, "_", m, s)))
    new_cols <- setNames(
      vector("list", length(mod_col_names)),
      mod_col_names
    )
    int_idx <- rep(c(TRUE, TRUE, TRUE, TRUE, FALSE), length(mod_names))
    for (i in seq_along(mod_col_names)) {
      new_cols[[i]] <- if (int_idx[i]) integer(n_intervals) else rep(NA_real_, n_intervals)
    }
    result <- cbind(result, as.data.frame(new_cols, stringsAsFactors = FALSE))
    for (i in seq_along(mod_names)) {
      mn <- mod_names[i]
      base <- seq(1, length(mod_col_names), by = 5)[i]
      mod_cols[[mn]] <- list(
        meth  = mod_col_names[base],
        unmeth = mod_col_names[base + 1],
        no    = mod_col_names[base + 2],
        read  = mod_col_names[base + 3],
        frac  = mod_col_names[base + 4]
      )
    }

    # ---- RNA mode: read_rna_bam + findOverlaps aggregation. Fills the same
    # result columns + DMR store as the DNA path, then `next`s past the DNA
    # C-batch block below. ----
    if (RNA_mode) {
      # Per-chromosome regions from the BED intervals themselves: tighter than
      # whole-chromosome chroms on multi-chromosome BEDs, same result set.
      bed_regions <- vapply(split(result, result$seg_chrom), function(d)
        paste0(d$seg_chrom[1], ":", min(d$seg_start), "-", max(d$seg_end)), character(1))
      md <- read_rna_bam(bam,
        region = bed_regions, meth_thresh = meth_thresh,
        can_thresh = can_thresh, mods = mod_names,
        gtf_file = gtf_file, exon_filter = !is.null(gtf_file),
        keep_ambiguous = FALSE, verbose = FALSE)
      if (is.null(md) || nrow(md) == 0) {
        for (mod_name in mod_names)
          result[[mod_cols[[mod_name]]$frac]] <- rep(NA_real_, n_intervals)
        next
      }
      # Assign each call to overlapping intervals (a call spanning an interval
      # boundary counts for every interval it overlaps, matching scanBam `which`).
      iv_gr <- GenomicRanges::GRanges(result$seg_chrom,
        IRanges::IRanges(result$seg_start, result$seg_end))
      call_gr <- GenomicRanges::GRanges(md$chr,
        IRanges::IRanges(md$pos, md$pos))
      hits <- GenomicRanges::findOverlaps(call_gr, iv_gr)
      qh <- S4Vectors::queryHits(hits)
      iv_h <- S4Vectors::subjectHits(hits)
      for (mod_name in mod_names) {
        mc <- mod_cols[[mod_name]]
        sel <- md$mod_name[qh] == mod_name
        if (!any(sel)) {
          result[[mc$frac]] <- rep(NA_real_, n_intervals)
          next
        }
        ivs <- iv_h[sel]
        cls <- md$call[qh][sel]
        rid <- md$read_id[qh][sel]
        is_mod <- cls == "modified"
        is_can <- cls == "canonical"
        meth <- tabulate(ivs[is_mod], nbins = n_intervals)
        unmeth <- tabulate(ivs[is_can], nbins = n_intervals)
        result[[mc$meth]]   <- result[[mc$meth]] + meth
        result[[mc$unmeth]] <- result[[mc$unmeth]] + unmeth
        result[[mc$no]]     <- result[[mc$no]] +
          tabulate(ivs[!is_mod & !is_can], nbins = n_intervals)
        uniq <- !duplicated(cbind(ivs, rid))
        result[[mc$read]] <- result[[mc$read]] + tabulate(ivs[uniq], nbins = n_intervals)
        total <- meth + unmeth
        result[[mc$frac]] <- ifelse(total > 0, meth / total, NA_real_)

        # DMR per-read methylation fractions per interval
        if (predict_dmr && mod_name %in% names(dmr_store[[sample]])) {
          ok <- is_mod | is_can
          if (any(ok)) {
            ivs2 <- ivs[ok]; rid2 <- rid[ok]; mod2 <- is_mod[ok]
            # tapply returns sorted-key order while !duplicated(key) keeps
            # first-appearance order - index by key string, never positionally
            key <- paste(ivs2, rid2, sep = "\x1f")
            key_first <- key[!duplicated(key)]
            key_iv <- ivs2[!duplicated(key)]
            key_nmod <- tapply(mod2, key, sum)
            key_ntot <- tapply(mod2, key, length)
            per_frac <- unname(key_nmod[key_first] / key_ntot[key_first])
            # One batched C call for all intervals (same primitive as the
            # DNA path) instead of a per-interval .Call loop
            fracs_by_iv <- split(per_frac, key_iv)
            res <- batch_predict_dmr_cpp(
              fracs_by_iv, as.integer(names(fracs_by_iv)),
              dmr_minreads, dmr_minratio, dmr_maxoverlap, dmr_mindiff
            )
            store <- dmr_store[[sample]][[mod_name]]
            if (nrow(res) > 0) {
              iv <- res$interval_idx
              is_dmr <- res$gs0 >= dmr_minreads & res$gs1 >= dmr_minreads &
                        res$group_ratio >= dmr_minratio &
                        res$overlap_fraction <= dmr_maxoverlap &
                        res$raw_difference >= dmr_mindiff
              store$is_dmr[iv]   <- ifelse(is_dmr, "Y", "N")
              store$means[iv]    <- paste(round(res$mean0, 3), round(res$mean1, 3), sep = ",")
              store$groups[iv]   <- paste(res$gs0, res$gs1, sep = ",")
              store$diff[iv]     <- as.character(res$raw_difference)
              store$cohens_d[iv] <- as.character(res$cohens_d)
              store$overlap[iv]  <- as.character(res$overlap_fraction)
              store$ratio[iv]    <- as.character(res$group_ratio)
            }
            dmr_store[[sample]][[mod_name]] <- store
          }
        }
      }
      next  # skip the DNA C-batch path below
    }

    # Batch scanBam with merged super-regions when beneficial
    if (!is.null(merged_info)) {
      merged_gr <- GenomicRanges::GRanges(
        merged_info$regions$chrom,
        IRanges::IRanges(merged_info$regions$start, merged_info$regions$end)
      )
      sbp <- Rsamtools::ScanBamParam(
        what = c("qname", "flag", "cigar", "seq", "pos"),
        which = merged_gr, tag = mod_tag_fields()
      )
      merged_chunks <- Rsamtools::scanBam(bam, param = sbp)
      merged_chunks <- lapply(merged_chunks, function(x) {
        x$tag <- coalesce_mod_tags(x$tag); x
      })

      # Split merged chunks back to original intervals using CIGAR-aware overlap
      seqs_list   <- vector("list", n_intervals)
      flags_list  <- vector("list", n_intervals)
      mm_list     <- vector("list", n_intervals)
      ml_list     <- vector("list", n_intervals)
      cigars_list <- vector("list", n_intervals)
      pos_list    <- vector("list", n_intervals)

      for (m in seq_along(merged_chunks)) {
        chunk <- merged_chunks[[m]]
        n_reads <- length(chunk$seq)
        if (n_reads == 0) next

        iv_idx <- merged_info$mapping[[m]]
        n_iv <- length(iv_idx)
        iv_starts <- result$seg_start[iv_idx]
        iv_ends   <- result$seg_end[iv_idx]

        # Compute reference span for each read (CIGAR -> genomic extent)
        ref_span <- cigar_ref_span_batch(chunk$cigar)

        # Assign reads to intervals via C (findInterval + CIGAR-aware overlap)
        assignments <- assign_reads_to_intervals(
          chunk$pos, ref_span, iv_starts, iv_ends
        )

        for (j in seq_along(assignments)) {
          in_j <- assignments[[j]]
          if (length(in_j) == 0L) next
          orig <- iv_idx[j]
          # Merged regions are non-overlapping: each interval gets reads from
          # exactly one region, so assign directly (no c() needed, avoids S4
          # type loss with DNAStringSet).
          seqs_list[[orig]]   <- chunk$seq[in_j]
          flags_list[[orig]]  <- chunk$flag[in_j]
          mm_list[[orig]]     <- chunk$tag$MM[in_j]
          ml_list[[orig]]     <- chunk$tag$ML[in_j]
          cigars_list[[orig]] <- chunk$cigar[in_j]
          pos_list[[orig]]    <- chunk$pos[in_j]
        }
      }
      # Fill empty intervals for C safety
      empty_seq   <- character(0)
      empty_flag  <- integer(0)
      empty_mm    <- character(0)
      empty_ml    <- list()
      empty_cigar <- character(0)
      empty_pos   <- integer(0)
      for (i in seq_len(n_intervals)) {
        if (is.null(seqs_list[[i]])) {
          seqs_list[[i]]   <- empty_seq
          flags_list[[i]]  <- empty_flag
          mm_list[[i]]     <- empty_mm
          ml_list[[i]]     <- empty_ml
          cigars_list[[i]] <- empty_cigar
          pos_list[[i]]    <- empty_pos
        }
      }
    } else {
      # Original path: scanBam directly with per-interval which ranges
      iv_gr <- GenomicRanges::GRanges(
        result$seg_chrom,
        IRanges::IRanges(result$seg_start, result$seg_end)
      )
      sbp <- Rsamtools::ScanBamParam(
        what = c("qname", "flag", "cigar", "seq", "pos"),
        which = iv_gr, tag = mod_tag_fields()
      )
      all_chunks <- Rsamtools::scanBam(bam, param = sbp)
      all_chunks <- lapply(all_chunks, function(x) {
        x$tag <- coalesce_mod_tags(x$tag); x
      })

      seqs_list   <- lapply(all_chunks, `[[`, "seq")
      flags_list  <- lapply(all_chunks, `[[`, "flag")
      mm_list     <- lapply(all_chunks, function(x) x$tag$MM)
      ml_list     <- lapply(all_chunks, function(x) x$tag$ML)
      cigars_list <- lapply(all_chunks, `[[`, "cigar")
      pos_list    <- lapply(all_chunks, `[[`, "pos")
    }

    # Normalize unscoreable intervals BEFORE the C batch: a chunk whose reads
    # carry no MM/ML tag at all arrives as NULL, and passing NULL straight
    # through crashes in C with the opaque "STRING_ELT() can only be applied
    # to a character vector, not a NULL". Low-coverage intervals where no
    # read is scorable are not an error -- drop their reads, the interval
    # reports all-zero counts, and one aggregate warning names what happened.
    skipped <- character(0)
    for (i in seq_len(n_intervals)) {
      if (is.null(mm_list[[i]]) || is.null(ml_list[[i]]) ||
          length(seqs_list[[i]]) == 0L && is.null(seqs_list[[i]])) {
        n_reads_i <- length(seqs_list[[i]] %||% character(0))
        if (n_reads_i > 0L) {
          skipped <- c(skipped, sprintf("%s:%d-%d (%d read(s) without MM/ML)",
            result$seg_chrom[i], result$seg_start[i], result$seg_end[i],
            n_reads_i))
        }
        seqs_list[[i]]   <- character(0)
        flags_list[[i]]  <- integer(0)
        mm_list[[i]]     <- character(0)
        ml_list[[i]]     <- list()
        cigars_list[[i]] <- character(0)
        pos_list[[i]]    <- integer(0)
      } else if (is.null(seqs_list[[i]])) {
        # no reads overlap the interval: already all-zero, just normalize
        seqs_list[[i]]   <- character(0)
        flags_list[[i]]  <- integer(0)
        mm_list[[i]]     <- character(0)
        ml_list[[i]]     <- list()
        cigars_list[[i]] <- character(0)
        pos_list[[i]]    <- integer(0)
      }
    }
    if (length(skipped)) {
      warning(length(skipped), " interval(s) had reads but no MM/ML tags and ",
              "were skipped (counts left at zero): ",
              paste(utils::head(skipped, 3), collapse = "; "),
              if (length(skipped) > 3) "; ...", call. = FALSE)
    }

    # Apply max_reads per interval
    if (!is.null(max_reads)) {
      for (i in seq_along(seqs_list)) {
        if (length(seqs_list[[i]]) > max_reads) {
          seqs_list[[i]]   <- seqs_list[[i]][seq_len(max_reads)]
          flags_list[[i]]  <- flags_list[[i]][seq_len(max_reads)]
          mm_list[[i]]     <- mm_list[[i]][seq_len(max_reads)]
          ml_list[[i]]     <- ml_list[[i]][seq_len(max_reads)]
          cigars_list[[i]] <- cigars_list[[i]][seq_len(max_reads)]
          pos_list[[i]]    <- pos_list[[i]][seq_len(max_reads)]
        }
      }
    }

    # Progress logging: first 20 intervals + every 50th thereafter
    if (verbose) {
      n_log <- min(n_intervals, 20L)
      for (i in c(seq_len(n_log),
                  if (n_intervals > 20L) seq(50L, n_intervals, by = 50L))) {
        message(sprintf(
          "  [%d/%d] interval %s:%d-%d (%s)",
          i, n_intervals,
          result$seg_chrom[i], result$seg_start[i], result$seg_end[i],
          result$seg_name[i]
        ))
      }
    }

    # One C call for all intervals x all mods (with optional per-read fractions).
    # cigars/pos map each call to its genomic position; seg_start/seg_end make
    # counting position-based (each call counts only in its owning interval).
    batch_res <- process_segmeth_batch(
      seqs_list, flags_list, mm_list, ml_list,
      cigars_list, pos_list, result$seg_start, result$seg_end,
      mod_names, meth_thresh, can_thresh,
      return_per_read = predict_dmr
    )

    if (nrow(batch_res) > 0) {
      for (mod_name in mod_names) {
        sub <- batch_res[batch_res$mod_name == mod_name, , drop = FALSE]
        if (nrow(sub) == 0) next
        mc <- mod_cols[[mod_name]]
        idx <- sub$interval_idx  # vectorized column assignment
        result[[mc$meth]][idx]   <- sub$n_modified
        result[[mc$unmeth]][idx] <- sub$n_canonical
        result[[mc$read]][idx]   <- sub$n_reads
      }
    }

    # Compute frac columns
    for (mod_name in mod_names) {
      mc <- mod_cols[[mod_name]]
      meth  <- result[[mc$meth]]
      unmeth <- result[[mc$unmeth]]
      total <- meth + unmeth
      result[[mc$frac]] <- ifelse(total > 0, meth / total, NA_real_)
    }

    # DMR prediction - batched in C: one GMM fit per interval in a single call.
    # C returns rounded sigmetrics for intervals with a 2-component fit; is_dmr
    # and the comma/character formatting are applied here in R.
    if (predict_dmr && "per_read_fracs" %in% names(batch_res) && nrow(batch_res) > 0) {
      for (mod_name in intersect(unique(batch_res$mod_name), names(dmr_store[[sample]]))) {
        sub <- batch_res[batch_res$mod_name == mod_name, , drop = FALSE]
        store <- dmr_store[[sample]][[mod_name]]
        res <- batch_predict_dmr_cpp(
          sub$per_read_fracs, sub$interval_idx,
          dmr_minreads, dmr_minratio, dmr_maxoverlap, dmr_mindiff
        )
        if (nrow(res) > 0) {
          iv <- res$interval_idx
          is_dmr <- res$gs0 >= dmr_minreads & res$gs1 >= dmr_minreads &
                    res$group_ratio >= dmr_minratio &
                    res$overlap_fraction <= dmr_maxoverlap &
                    res$raw_difference >= dmr_mindiff
          store$is_dmr[iv]   <- ifelse(is_dmr, "Y", "N")
          store$means[iv]    <- paste(round(res$mean0, 3), round(res$mean1, 3), sep = ",")
          store$groups[iv]   <- paste(res$gs0, res$gs1, sep = ",")
          store$diff[iv]     <- as.character(res$raw_difference)
          store$cohens_d[iv] <- as.character(res$cohens_d)
          store$overlap[iv]  <- as.character(res$overlap_fraction)
          store$ratio[iv]    <- as.character(res$group_ratio)
        }
        dmr_store[[sample]][[mod_name]] <- store
      }
    }
  }

  if (predict_dmr && length(dmr_store) > 0) {
    for (sample in names(dmr_store)) {
      for (mn in names(dmr_store[[sample]])) {
        ds <- dmr_store[[sample]][[mn]]
        prefix <- paste0(sample, "_", mn)
        result[[paste0(prefix, "_dmr")]]         <- ds$is_dmr
        result[[paste0(prefix, "_dmr_means")]]   <- ds$means
        result[[paste0(prefix, "_dmr_diff")]]    <- ds$diff
        result[[paste0(prefix, "_dmr_cohens_d")]] <- ds$cohens_d
        result[[paste0(prefix, "_dmr_overlap")]]  <- ds$overlap
        result[[paste0(prefix, "_dmr_groups")]]   <- ds$groups
        result[[paste0(prefix, "_dmr_ratio")]]    <- ds$ratio
      }
    }
  }

  # Two-sample DMR test: per-mod Fisher exact + effect size between samples 1/2
  if (pairwise_test) {
    if (n_samples != 2)
      stop("pairwise_test requires exactly 2 samples, got ", n_samples)
    pair <- dmr_test(result, labels[1], labels[2])
    for (mod in unique(pair$mod)) {
      sub <- pair[pair$mod == mod, , drop = FALSE]
      result[[paste0("dmr_", mod, "_log2or")]] <- sub$log2or
      result[[paste0("dmr_", mod, "_pvalue")]] <- sub$pvalue
      result[[paste0("dmr_", mod, "_padj")]]   <- sub$padj
      result[[paste0("dmr_", mod, "_sig")]]    <- ifelse(sub$significant, "Y", "N")
    }
    if (verbose) {
      n_sig <- sum(pair$significant, na.rm = TRUE)
      message(sprintf("Pairwise DMR (%s vs %s): %d/%d significant",
                      labels[1], labels[2], n_sig, nrow(pair)))
    }
  }

  result
}


#' Write segmeth results to TSV
#'
#' @param segmeth_data data.frame from run_segmeth()
#' @param output_path Output file path
#' @return Invisibly returns the output path
#' @export
write_segmeth <- function(segmeth_data, output_path) {
  con <- file(output_path, "wb")
  on.exit(close(con), add = TRUE)
  write.table(segmeth_data,
    file = con, sep = "\t",
    row.names = FALSE, quote = FALSE
  )
  message("segmeth output written to: ", output_path)
  invisible(output_path)
}


#' Two-sample DMR significance test on segmeth results
#'
#' Compares modification levels between two samples interval by interval with
#' Fisher's exact test (batched in C), reporting per-modification effect sizes
#' and BH-adjusted p-values. Each modification type is tested independently,
#' so 5mC and 5hmC (h vs m) get separate statistics. The first sample is the
#' experimental condition, the second the control: positive effects mean the
#' experimental sample is more modified.
#'
#' @param segmeth_data data.frame from [run_segmeth()]
#' @param exper,control Sample labels to compare (experimental first, control
#'   second; both must exist in the data)
#' @param mods Modification types to test (NULL = all found)
#' @param min_calls Minimum total calls (modified + canonical) per interval in
#'   BOTH samples for the interval to be testable (default: 1)
#' @param padj_method Multiple-testing correction, see [stats::p.adjust()]
#' @param pval_col Which p column drives the \code{group} call:
#'   \code{"padj"} (default) or \code{"pvalue"}.
#' @param pval_cutoff Significance cutoff on \code{pval_col} (default 0.05).
#' @param logfc_col Which effect column drives the \code{group} call:
#'   \code{"log2frac"} (default; log2 ratio of modified fractions,
#'   exper/control) or \code{"log2or"} (log2 odds ratio).
#' @param logfc_cutoff Minimum absolute \code{logfc_col} for up/down
#'   (default 1 = 2-fold change). \code{group} is "up" when
#'   \code{pval_col < pval_cutoff} and \code{logfc_col >= logfc_cutoff},
#'   "down" mirrored at \code{-logfc_cutoff}, "ns" for tested intervals that
#'   pass neither gate.
#' @param padj,min_effect Deprecated aliases for \code{pval_cutoff} and
#'   \code{logfc_cutoff}; they redirect with a warning and only apply when
#'   the new argument was not supplied.
#' @return Long-format data.frame: seg_* columns plus mod, meth1, total1,
#'   meth2, total2, frac1, frac2, diff_frac, log2frac, log2or, pvalue, padj,
#'   significant and group. 1/frac1 always refer to `exper`, 2/frac2 to
#'   `control`. `log2frac` is the log2 ratio of modified fractions
#'   (exper/control; zero-count sides use the Haldane-Anscombe smoothed
#'   estimate so the column stays finite). `significant` is the logical
#'   pval/logfc gate; `group` classifies each tested interval as
#'   "up"/"down"/"ns" (NA when not testable). The sample order is attached as
#'   attributes `sample1` (exper) and `sample2` (control) for the plotting
#'   functions. Non-testable intervals carry NA statistics.
#' @seealso [run_segmeth()] for the \code{pairwise_test} shortcut
#' @export
dmr_test <- function(segmeth_data, exper, control, mods = NULL,
                     min_calls = 1L, padj_method = "BH",
                     pval_col = "padj", pval_cutoff = 0.05,
                     logfc_col = "log2frac", logfc_cutoff = 1,
                     padj = NULL, min_effect = NULL) {
  # Deprecated argument names redirect with a warning. padj must be an
  # explicit formal (not caught via ...): it is a unique prefix of
  # padj_method, so partial matching would bind it there and corrupt the
  # correction method.
  if (!is.null(padj)) {
    warning("dmr_test(padj = ) is deprecated; use pval_cutoff = ",
            call. = FALSE)
    if (missing(pval_cutoff)) pval_cutoff <- padj
  }
  if (!is.null(min_effect)) {
    warning("dmr_test(min_effect = ) is deprecated; use logfc_cutoff = ",
            call. = FALSE)
    if (missing(logfc_cutoff)) logfc_cutoff <- min_effect
  }
  pval_col <- match.arg(pval_col, c("padj", "pvalue"))
  logfc_col <- match.arg(logfc_col, c("log2frac", "log2or"))
  parsed <- parse_segmeth_cols(names(segmeth_data))
  for (s in c(exper, control)) {
    if (!s %in% parsed$samples)
      stop("sample '", s, "' not found in segmeth columns; available: ",
           paste(parsed$samples, collapse = ", "))
  }
  mods <- mods %||% parsed$mods

  seg_cols <- intersect(
    c("seg_id", "seg_chrom", "seg_start", "seg_end", "seg_name", "seg_strand"),
    names(segmeth_data)
  )

  out <- NULL
  for (mod in mods) {
    cols <- c(paste0(exper, "_", mod, c("_meth_calls", "_unmeth_calls")),
              paste0(control, "_", mod, c("_meth_calls", "_unmeth_calls")))
    if (!all(cols %in% names(segmeth_data))) next
    meth1  <- as.numeric(segmeth_data[[cols[1]]])
    unmeth1 <- as.numeric(segmeth_data[[cols[2]]])
    meth2  <- as.numeric(segmeth_data[[cols[3]]])
    unmeth2 <- as.numeric(segmeth_data[[cols[4]]])
    total1 <- meth1 + unmeth1
    total2 <- meth2 + unmeth2

    res <- fisher_test_batch_cpp(meth1, unmeth1, meth2, unmeth2)
    testable <- !is.na(total1) & !is.na(total2) &
      total1 >= min_calls & total2 >= min_calls
    log2or <- res$log2or
    pvalue <- res$pvalue
    log2or[!testable] <- NA_real_
    pvalue[!testable] <- NA_real_

    padjv <- rep(NA_real_, length(pvalue))
    ok <- !is.na(pvalue)
    padjv[ok] <- stats::p.adjust(pvalue[ok], method = padj_method)

    df <- cbind(segmeth_data[seg_cols],
      data.frame(
        mod    = mod,
        meth1  = meth1, total1 = total1,
        meth2  = meth2, total2 = total2,
        frac1  = ifelse(total1 > 0, meth1 / total1, NA_real_),
        frac2  = ifelse(total2 > 0, meth2 / total2, NA_real_),
        stringsAsFactors = FALSE
      ))
    df$diff_frac  <- df$frac1 - df$frac2
    # log2 ratio of modified fractions (exper/control). Exact where both
    # fractions are interior; a zero-count side falls back to the
    # Haldane-Anscombe smoothed estimate so the column stays finite.
    sm1 <- ifelse(df$frac1 > 0, df$frac1, (meth1 + 0.5) / (total1 + 1))
    sm2 <- ifelse(df$frac2 > 0, df$frac2, (meth2 + 0.5) / (total2 + 1))
    df$log2frac  <- log2(sm1 / sm2)
    df$log2frac[is.na(df$frac1) | is.na(df$frac2)] <- NA_real_
    df$log2or    <- log2or
    df$pvalue    <- pvalue
    df$padj      <- padjv
    # Group gate on the reviewer-chosen columns (pval_col x logfc_col),
    # applied on the same columns the table carries so callers can reproduce
    # it with a filter. `significant` mirrors the same gate.
    pv <- if (pval_col == "padj") padjv else pvalue
    eff <- if (logfc_col == "log2frac") df$log2frac else log2or
    df$significant <- !is.na(pv) & pv < pval_cutoff &
      !is.na(eff) & abs(eff) >= logfc_cutoff
    # Tested-but-not-significant intervals read "ns"; intervals below
    # min_calls in either sample stay NA so they never join a up/down count.
    df$group <- NA_character_
    df$group[df$significant] <- ifelse(eff[df$significant] > 0, "up", "down")
    df$group[!df$significant & !is.na(pv)] <- "ns"
    out <- rbind(out, df)
  }
  if (is.null(out))
    stop("no comparable modification columns found for samples ",
         exper, " / ", control)
  rownames(out) <- NULL
  attr(out, "sample1") <- exper
  attr(out, "sample2") <- control
  out
}


#' Parse segmeth column names to detect samples and mods
#'
#' Column format is \code{{sample}_{mod}_methfrac}. The sample is everything before
#' the last two underscore-separated tokens; the mod is the second-to-last token.
#'
#' @param col_names Character vector of column names from segmeth data.
#' @return List with `samples` (character), `mods` (character), and
#'   `frac_cols` (character).
#' @keywords internal
parse_segmeth_cols <- function(col_names) {
  frac_cols <- grep("_methfrac$", col_names, value = TRUE)
  all_samples <- unique(vapply(strsplit(frac_cols, "_"), function(x) {
    n <- length(x)
    if (n >= 3) paste(x[1:(n - 2)], collapse = "_") else x[1]
  }, character(1)))
  all_mods <- unique(vapply(strsplit(frac_cols, "_"), function(x) {
    n <- length(x)
    x[n - 1]
  }, character(1)))
  list(samples = all_samples, mods = all_mods, frac_cols = frac_cols)
}


