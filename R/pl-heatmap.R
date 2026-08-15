#' Methylation heatmap across intervals and samples
#'
#' Renders a heatmap of per-interval methylation fractions. Rows are intervals
#' ordered by genomic position (or clustered), columns are samples, and fill
#' intensity represents methylation level. Reveals block-level methylation
#' patterns across conditions.
#'
#' @section Data & filtering:
#' @param segmeth_data data.frame from `run_segmeth()`.
#' @param samples Sample filter. `NULL` for all.
#' @param mods Mod filter. `NULL` uses the first detected.
#' @param min_calls Minimum total calls per interval-sample pair.
#'
#' @section Clustering & display:
#' @param cluster_samples Cluster columns hierarchically.
#' @param cluster_intervals Cluster rows hierarchically (instead of genomic order).
#' @param palette Color palette name (default: `"Blues"`).
#' @param na_color Color for missing values.
#' @param show_interval_labels Show interval name labels on y-axis. Auto if `NULL`.
#' @param width Plot width in inches.
#' @param height Plot height in inches. Auto if `NULL`.
#'
#' @return A ggplot object with attributes `width` and `height`.
#' @seealso [run_segmeth()], [plot_segplot()], [plot_scatter()]
#' @export
plot_meth_heatmap <- function(
  segmeth_data, samples = NULL, mods = NULL,
  min_calls = 10, cluster_samples = FALSE, cluster_intervals = FALSE,
  palette = "Blues", na_color = "#F3F4F6",
  show_interval_labels = NULL, width = 10, height = NULL
) {
  df <- as.data.frame(segmeth_data)
  if (nrow(df) == 0) stop("Empty segmeth data")

  col_info <- parse_segmeth_cols(names(df))
  all_samples <- col_info$samples
  all_mods <- col_info$mods

  if (is.null(samples)) samples <- all_samples
  samples <- intersect(samples, all_samples)
  if (length(samples) == 0) stop("No matching samples in data")

  m <- if (!is.null(mods)) mods[1] else all_mods[1]
  if (!m %in% all_mods) stop("Mod '", m, "' not found")

  # Build long-format data
  rows <- list()
  for (s in samples) {
    meth_col  <- paste0(s, "_", m, "_meth_calls")
    unmeth_col <- paste0(s, "_", m, "_unmeth_calls")
    frac_col   <- paste0(s, "_", m, "_methfrac")
    if (!all(c(meth_col, unmeth_col, frac_col) %in% names(df))) next
    total <- df[[meth_col]] + df[[unmeth_col]]
    keep  <- !is.na(total) & total >= min_calls & !is.na(df[[frac_col]])
    if (!any(keep)) next
    rows[[length(rows) + 1]] <- data.frame(
      interval = if ("seg_id" %in% names(df)) {
        df$seg_id[keep]
      } else if ("seg_name" %in% names(df)) {
        paste0(df$seg_name[keep], "@", df$seg_chrom[keep], ":", df$seg_start[keep], "-", df$seg_end[keep])
      } else {
        paste0(df$seg_chrom[keep], ":", df$seg_start[keep], "-", df$seg_end[keep])
      },
      seg_chrom = df$seg_chrom[keep],
      seg_start = df$seg_start[keep],
      sample = s, meth_frac = df[[frac_col]][keep],
      stringsAsFactors = FALSE
    )
  }
  if (length(rows) == 0) stop("No data passes filters")
  plot_data <- do.call(rbind, rows)

  # Order rows
  intervals <- unique(plot_data[, c("interval", "seg_chrom", "seg_start")])
  if (cluster_intervals && length(unique(intervals$interval)) > 2) {
    wide <- reshape(plot_data[, c("interval", "sample", "meth_frac")],
      idvar = "interval", timevar = "sample", direction = "wide"
    )
    rownames(wide) <- wide$interval
    wide$interval <- NULL
    wide_mat <- as.matrix(wide)
    # Drop rows with any NA before clustering (dist() returns NA otherwise)
    wide_clean <- wide_mat[rowSums(is.na(wide_mat)) == 0, , drop = FALSE]
    if (nrow(wide_clean) > 2) {
      ord <- stats::hclust(stats::dist(wide_clean))$order
      # hclust indexes wide_clean's (sorted, NA-filtered) rows — map through
      # names, then append NA rows so every interval survives the reordering
      ord_names <- rownames(wide_clean)[ord]
      intervals <- intervals[match(ord_names, intervals$interval), ]
      intervals <- rbind(intervals,
        intervals[!intervals$interval %in% ord_names, , drop = FALSE])
    }
  } else {
    intervals <- intervals[order(intervals$seg_chrom, intervals$seg_start), ]
  }

  # Order columns
  if (cluster_samples && length(samples) > 2) {
    wide_s <- reshape(plot_data[, c("interval", "sample", "meth_frac")],
      idvar = "interval", timevar = "sample", direction = "wide"
    )
    rownames(wide_s) <- wide_s$interval
    wide_s$interval <- NULL
    wide_s_mat <- as.matrix(wide_s)
    # Drop rows with any NA before clustering
    wide_s_clean <- wide_s_mat[rowSums(is.na(wide_s_mat)) == 0, , drop = FALSE]
    if (nrow(wide_s_clean) > 2) {
      ord_s <- stats::hclust(stats::dist(t(wide_s_clean)))$order
      # wide columns are ordered by sorted sample levels, not by `samples`
      samples <- samples[match(colnames(wide_s_clean)[ord_s], samples)]
    }
  }

  interval_levels <- intervals$interval
  plot_data$interval <- factor(plot_data$interval, levels = interval_levels)
  plot_data$sample   <- factor(plot_data$sample, levels = samples)

  n_int <- length(interval_levels)
  show_labs <- if (!is.null(show_interval_labels)) show_interval_labels else n_int <= 50

  pal_colors <- palette_colors(palette, 9)
  p <- ggplot2::ggplot(
    plot_data,
    ggplot2::aes(x = .data$sample, y = .data$interval, fill = .data$meth_frac)
  ) +
    ggplot2::geom_tile(color = NA) +
    ggplot2::scale_fill_gradientn(
      colors = pal_colors, limits = c(0, 1),
      na.value = na_color, name = "Meth%"
    ) +
    ggplot2::labs(x = NULL, y = NULL, title = paste(m, "methylation heatmap")) +
    theme_nanopre(base_size = 10) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, size = 8),
      panel.grid = ggplot2::element_blank(),
      legend.key.height = ggplot2::unit(0.8, "lines")
    )

  if (!show_labs) {
    p <- p + ggplot2::theme(
      axis.text.y = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank()
    )
  } else {
    p <- p + ggplot2::theme(axis.text.y = ggplot2::element_text(size = 6))
  }

  attr(p, "width")  <- width
  attr(p, "height") <- if (!is.null(height)) height else max(5, min(40, 0.18 * n_int))
  p
}


