
#' Smoothing tracks - smoothed methylation fraction, mod-space link, raw probability
#'
#' @importFrom ggplot2 aes geom_line geom_segment geom_tile geom_blank scale_fill_gradient


#' Add mod-space link panel layer
#'
#' @param link_data data.frame from build_mod_space_link_data() with x, xend, y, yend
#' @param color Tick color (default: "#E41A1C")
#' @param alpha Tick transparency
#' @param linewidth Tick line width
#' @return A ggplot2 layer object
#' @export
layer_mod_link <- function(link_data, color = "#E41A1C", alpha = 0.5, linewidth = 0.3) {
  if (nrow(link_data) == 0) {
    return(ggplot2::geom_blank())
  }
  ggplot2::geom_segment(
    data = link_data,
    mapping = ggplot2::aes(
      x = .data$x, xend = .data$xend,
      y = .data$y, yend = .data$yend
    ),
    color = color, alpha = alpha, linewidth = linewidth
  )
}


#' Add smoothed methylation fraction layer
#'
#' @param smooth_data data.frame with columns: genomic_pos, meth_frac, sample, yplot
#' @param color Line color
#' @param linewidth Line width
#' @param alpha Transparency
#' @return A ggplot2 layer object
#' @export
layer_smoothed_frequency <- function(smooth_data, color = NULL,
                                     linewidth = 1.0, alpha = 1.0) {
  if (nrow(smooth_data) == 0) {
    return(ggplot2::geom_blank())
  }

  if (is.null(color) && "color" %in% names(smooth_data)) {
    color <- unique(smooth_data$color)[1]
  }
  if (is.null(color)) color <- "#E41A1C"

  ggplot2::geom_line(
    data = smooth_data,
    mapping = ggplot2::aes(x = .data$genomic_pos, y = .data$meth_frac),
    color = color, linewidth = linewidth, alpha = alpha
  )
}


#' Add raw modification probability heatmap layer
#'
#' @param data data.frame with pos, probability, yrawstat columns
#' @param low_color Color for low probability
#' @param high_color Color for high probability
#' @param alpha Transparency
#' @return A list of ggplot2 layer objects
#' @export
layer_raw_probability <- function(data, low_color = "#FFFFFF",
                                  high_color = "#E41A1C", alpha = 0.7) {
  if (nrow(data) == 0) {
    return(list(ggplot2::geom_blank()))
  }
  # y_rawstat is a layout offset normally set by plot_locus; when absent (e.g.
  # feeding raw mod_data), stack one row per read so the layer is usable
  # standalone.
  if (!"y_rawstat" %in% names(data)) {
    rid <- if (!is.null(data$read_id)) data$read_id else seq_len(nrow(data))
    data$y_rawstat <- match(rid, unique(rid))
  }
  list(
    ggplot2::geom_tile(
      data = data,
      mapping = ggplot2::aes(
        x = .data$pos, y = .data$y_rawstat,
        fill = .data$probability
      ),
      height = 0.8, alpha = alpha
    ),
    ggplot2::scale_fill_gradient(
      low = low_color, high = high_color, name = "Prob"
    )
  )
}


#' Add smoothed methylation heatmap layer
#'
#' Renders smoothed methylation fraction as a heatmap with samples on the
#' y-axis and genomic positions on the x-axis.  Each sample occupies a
#' horizontal strip; fill colour encodes meth_frac.
#'
#' @param smooth_data data.frame with columns: genomic_pos, meth_frac, sample
#' @param y_base Bottom y-position of the heatmap panel
#' @param y_top Top y-position of the heatmap panel
#' @param sample_order Integer vector of sample indices in display order
#' @param na_color Colour for NA/masked positions
#' @param low_color Colour for meth_frac = 0
#' @param high_color Colour for meth_frac = 1
#' @param ht_color Two or more colours overriding the default
#'   `low/mid/high` gradient of the heatmap fill.
#' @param ht_range Authoritative `c(min, max)` fill limits; the default pins
#'   `c(0, 1)`.
#' @param x_col Column holding the tile x positions. [plot_locus()] passes
#'   `"x_mod"` when the heatmap sits below the mod-link fan, i.e. in mod space.
#' @return A list of ggplot2 layer objects
#' @export
layer_smoothed_heatmap <- function(smooth_data, y_base, y_top,
                                    sample_order = NULL,
                                    na_color = "#E8E8E8",
                                    low_color = "#FFF7EC",
                                    high_color = "#1A1A6B",
                                    ht_color = NULL,
                                    ht_range = NULL,
                                    x_col = "genomic_pos") {
  if (nrow(smooth_data) == 0) {
    return(list(ggplot2::geom_blank()))
  }

  samples <- unique(smooth_data$sample)
  if (!is.null(sample_order)) {
    ord <- sample_order[sample_order %in% samples]
    samples <- c(ord, setdiff(samples, ord))
  }
  n_samples <- length(samples)
  strip_h <- (y_top - y_base) / n_samples

  td <- smooth_data[smooth_data$sample %in% samples, , drop = FALSE]
  td$sample <- factor(td$sample, levels = samples)
  td$y_center <- y_base + (as.integer(td$sample) - 0.5) * strip_h

  pos_diffs <- diff(sort(unique(td[[x_col]])))
  tile_w <- if (length(pos_diffs) > 0) min(pos_diffs, na.rm = TRUE) else 1

  list(
    ggplot2::geom_tile(
      data = td,
      mapping = ggplot2::aes(
        x = .data[[x_col]],
        y = .data$y_center,
        fill = .data$meth_frac
      ),
      height = strip_h * 0.9,
      width = tile_w
    ),
    # A pinned c(0, 1) range is right for a CpG track but hides the
    # difference between treatments on a low-methylation or single-mod track
    # (the user's 0.00-1.00 heatmap rendered near-uniform). `ht_color` and
    # `ht_range` let the caller set both, and an unnamed `ht_range` is
    # authoritative like `ylim`.
    {
      rng <- if (!is.null(ht_range) && length(ht_range) == 2 &&
                 all(is.finite(ht_range)) && ht_range[1] < ht_range[2])
        ht_range else c(0, 1)
      cols <- if (!is.null(ht_color) && length(ht_color) >= 2) ht_color
        else c(low_color, "#E8E8FF", high_color)
      ggplot2::scale_fill_gradientn(
        colors = cols,
        limits = rng,
        oob = scales::squish,
        na.value = na_color,
        name = "Meth%"
      )
    },
    ggplot2::annotate("text",
      x = min(td$genomic_pos) - 0.005 * diff(range(td$genomic_pos)),
      y = y_base + (seq_len(n_samples) - 0.5) * strip_h,
      label = levels(td$sample),
      size = 2.8, color = "#555555", hjust = 1, vjust = 0.5
    )
  )
}
