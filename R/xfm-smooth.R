#' Sliding window and smoothing utilities
#'
#' @references


#' Generate a window function vector
#'
#' @param window_len Integer window length (must be positive)
#' @param window Character: one of "flat", "hanning", "hamming",
#' @return Numeric vector of length window_len, normalized to sum to 1
#' @export
generate_window <- function(window_len, window = c(
                              "hanning", "hamming",
                              "bartlett", "blackman", "flat"
                            )) {
  window <- match.arg(window)
  generate_window_cpp(as.integer(window_len), window)
}


#' Apply numpy-style convolution smoothing
#'
#' @param x Numeric vector of values to smooth
#' @param window_len Window length (must be even; will be adjusted if odd)
#' @param window Character: window function type (default: "hanning")
#' @return Smoothed numeric vector, same length as x
#' @export
smooth_np <- function(x, window_len, window = c(
                        "hanning", "hamming",
                        "bartlett", "blackman", "flat"
                      )) {
  window <- match.arg(window)

  n <- length(x)
  if (n == 0 || n < 3) return(x)

  # Force even window length.
  # Odd window lengths are rounded UP to the next even integer.
  if (window_len %% 2 != 0) window_len <- window_len + 1

  if (window_len >= n) {
    if (n >= 3) message("Window larger than data (", window_len, " >= ", n,
                         "), returning unsmoothed")
    return(x)
  }

  smooth_np_cpp(x, window_len, window)
}

# Smooth aggregated counts with the same site-rank windows as slide_window().
# Pool counts before division: averaging percentages loses coverage weights,
# and a second strand at the same coordinate must not become another site.
smooth_position_counts <- function(counts, window_size = NULL, step = 1L,
                                   window = "hanning", bin_size = 1L) {
  if (nrow(counts) == 0L) return(NULL)
  if (bin_size > 1L)
    counts$genomic_pos <- ((counts$genomic_pos - 1) %/% bin_size) * bin_size +
      (bin_size - 1) %/% 2L + 1L
  sites <- sort(unique(counts$genomic_pos))
  counts$rank <- match(counts$genomic_pos, sites)
  w <- if (is.null(window_size)) auto_smooth_window_size(length(sites)) else window_size
  if (w %% 2L != 0L) w <- w + 1L
  groups <- split(counts, counts[, c("sample", "mod_name")], drop = TRUE)
  result <- lapply(groups, function(d) {
    d <- d[order(d$rank), , drop = FALSE]
    centers <- seq.int(min(d$rank), max(d$rank))
    left <- findInterval(centers - 2L, d$rank)
    right <- findInterval(centers + 1L, d$rank)
    mod_cum <- c(0, cumsum(d$n_modified))
    total_cum <- c(0, cumsum(d$n_total))
    n <- total_cum[right + 1L] - total_cum[left + 1L]
    freq <- (mod_cum[right + 1L] - mod_cum[left + 1L]) / n
    if (w >= 3L && w < length(sites) && w < length(freq))
      freq <- smooth_np(freq, w, window)
    keep <- seq.int(1L, length(centers), by = step)
    data.frame(genomic_pos = sites[centers[keep]], meth_frac = freq[keep],
      sample = d$sample[1L], mod_name = d$mod_name[1L], stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, unname(result))
  rownames(out) <- NULL
  out
}


#' Compute sliding window methylation fraction
#'
#' @param meth_table data.frame with columns: orig_loc (genomic position),
#' @param sample_id Sample name
#' @param width Window width in `loc_col` units
#' @param step Step size in `loc_col` units
#' @param call_col Name of column containing call codes (default: "call_code")
#' @param loc_col Column holding the window coordinate (default "orig_loc").
#'   Pass `"mod_space"` to count the window in called sites — the unit the
#'   window size comes from — instead of genomic bases.
#' @return Named numeric vector: window centre -> meth fraction
#' @export
slide_window <- function(meth_table, sample_id, width = 20, step = 2,
                         call_col = "call_code", loc_col = "orig_loc") {
  if (nrow(meth_table) == 0) {
    return(numeric(0))
  }

  sample_data <- meth_table[meth_table$sample == sample_id, , drop = FALSE]
  if (nrow(sample_data) == 0) {
    return(numeric(0))
  }

  if (nrow(sample_data) == 0 || all(is.na(sample_data[[loc_col]]))) {
    return(numeric(0))
  }

  # Determine call values
  if (call_col %in% names(sample_data)) {
    calls <- sample_data[[call_col]]
  } else if ("call" %in% names(sample_data)) {
    # Single-pass lookup table — avoids 3 vector scans of nested ifelse
    call_map <- c("modified" = 1L, "canonical" = -1L, "ambiguous" = 0L)
    calls <- call_map[as.character(sample_data$call)]
    calls[is.na(calls)] <- 0L
  } else {
    return(numeric(0))
  }

  # Sort by position for efficient window queries
  ord <- order(sample_data[[loc_col]])
  locs <- sample_data[[loc_col]][ord]
  calls <- calls[ord]

  # Pre-compute cumulative sums for O(1) window queries
  is_mod <- as.integer(calls == 1L)
  is_can <- as.integer(calls == -1L)
  mod_cum <- cumsum(is_mod)
  can_cum <- cumsum(is_can)

  min_loc <- locs[1]
  max_loc <- locs[length(locs)]
  centers <- seq(min_loc, max_loc, by = step)

  result <- slide_window_cpp(locs, mod_cum, can_cum, centers,
                             as.integer(width), as.integer(step))

  names(result) <- as.character(centers)
  result
}


#' Mask methylation fraction data at low-coverage positions
#'
#' @param data Numeric vector of values to filter
#' @param cutoff Minimum value to retain (values below this are set to NA)
#' @return Numeric vector with values below cutoff replaced by NA
#' @export
mask_meth_frac <- function(data, cutoff = 20) {
  ifelse(data >= cutoff, data, NA_real_)
}


#' Auto-calculate smooth window size from mod-space size
#'
#' The window is counted in mod-space SITES and auto-scales as
#' `round(0.0167 * sites + 18)`, forced even - so the curve is smoothed a
#' fixed fraction of the way across the sites. The
#' rule is scale-free: it is a fixed fraction of the called sites, so a dense
#' CpG track and a sparse 6mA track both get a sensible window without any
#' correction for how far apart the sites sit in bp.
#'
#' @param modspace_n Number of unique mod-space positions
#' @return Integer window size (always even)
#' @export
auto_smooth_window_size <- function(modspace_n) {
  w <- round(0.0167 * modspace_n + 18)
  if (w %% 2 != 0) w <- w + 1
  as.integer(w)
}


# auto_sliding_window_size removed — was a stub returning hardcoded 2L.
# Use auto_smooth_window_size() for window-size auto-selection.
