#' Segment methylation plot (strip / violin / ridge)
#'
#' Visualizes methylation fraction distributions across BED intervals from
#' \code{\link{run_segmeth}()} output.
#'
#' @section Data & filtering:
#' @param segmeth_data data.frame from run_segmeth()
#' @param samples Sample filter (NULL = all)
#' @param mods Mod filter (NULL = all)
#' @param categories Category (seg_name) filter (NULL = all)
#' @param min_calls Min calls per site (default: 10)
#' @param min_reads Min reads per site (default: 1)
#'
#' @section Display:
#' @param type Plot type: "strip", "violin", or "ridge"
#' @param group_by_annotation Group by seg_name instead of sample
#' @param palette Color palette name (default: "tab10")
#' @param labels Sample display labels (character vector). Replaces sample names
#'   in the plot when provided. Must be same length as samples.
#' @param y_label Y-axis label
#'
#' @section Layout:
#' @param width Plot width in inches (auto if NULL)
#' @param height Plot height in inches (default: 6)
#'
#' @return A ggplot object
#' @seealso [run_segmeth()], [plot_scatter()], [plot_meth_heatmap()]
#' @export
plot_segplot <- function(
  segmeth_data, type = c("strip", "violin", "ridge", "combined"),
  samples = NULL, mods = NULL, categories = NULL,
  labels = NULL,
  group_by_annotation = FALSE, palette = "tab10",
  min_calls = 10, min_reads = 1, y_label = "Methylation",
  width = NULL, height = 6
) {
  type <- match.arg(type)

  if (type == "combined") {
    p1 <- plot_segplot(segmeth_data, type = "strip",
      samples = samples, mods = mods, categories = categories,
      labels = labels, group_by_annotation = group_by_annotation,
      palette = palette, min_calls = min_calls, min_reads = min_reads,
      y_label = y_label)
    p2 <- plot_segplot(segmeth_data, type = "violin",
      samples = samples, mods = mods, categories = categories,
      labels = labels, group_by_annotation = group_by_annotation,
      palette = palette, min_calls = min_calls, min_reads = min_reads,
      y_label = y_label)
    p3 <- plot_segplot(segmeth_data, type = "ridge",
      samples = samples, mods = mods, categories = categories,
      labels = labels, group_by_annotation = group_by_annotation,
      palette = palette, min_calls = min_calls, min_reads = min_reads,
      y_label = y_label)

    # Build combined layout via patchwork (already in Imports).
    # Uses a 2×2 design with the ridge plot spanning the bottom row.
    design <- "AB\nCC"
    p <- patchwork::wrap_plots(
      A = p1 + ggplot2::labs(title = "Strip"),
      B = p2 + ggplot2::labs(title = "Violin"),
      C = p3 + ggplot2::labs(title = "Ridge"),
      design = design,
      heights = c(1, 1.8)
    )
    attr(p, "width")  <- max(10, attr(p1, "width") %||% 8)
    attr(p, "height") <- max(12, attr(p1, "height") %||% 6)
    return(p)
  }

  df <- as.data.frame(segmeth_data)
  if (nrow(df) == 0) stop("Empty segmeth data")

  # Auto-detect samples and mods from column names
  col_info <- parse_segmeth_cols(names(df))
  frac_cols <- col_info$frac_cols
  all_samples <- col_info$samples
  all_mods <- col_info$mods

  if (is.null(samples)) samples <- all_samples

  # Build display label map: original sample name -> display name
  sample_display <- setNames(samples, samples)
  if (!is.null(labels) && length(labels) >= length(samples)) {
    sample_display[seq_along(labels)] <- labels
  }
  # Auto-beautify: strip .bam/.cram and keep first dot-segment
  for (nm in names(sample_display)) {
    if (identical(sample_display[[nm]], nm)) {
      pretty <- sub("\\.(bam|cram|sam)$", "", basename(nm))
      sample_display[[nm]] <- pretty
    }
  }

  if (is.null(mods)) {
    mods <- all_mods
  }
  if (is.null(categories)) categories <- unique(df$seg_name)

  # Build plot data — vectorized over rows, with pre-filtering
  plot_rows <- vector("list", length(samples) * length(mods))
  ri <- 0L
  for (s in samples) {
    for (m in mods) {
      meth_col <- paste0(s, "_", m, "_meth_calls")
      unmeth_col <- paste0(s, "_", m, "_unmeth_calls")
      read_col <- paste0(s, "_", m, "_readcount")

      if (!all(c(meth_col, unmeth_col) %in% names(df))) next

      sample_label <- sample_display[[s]] %||% s
      meth_c <- df[[meth_col]]
      unmeth_c <- df[[unmeth_col]]
      total <- meth_c + unmeth_c

      # Vectorized filtering (guard NA totals: NA & TRUE propagates and
      # crashes any(); sibling plot_scatter uses the same guard)
      keep <- !is.na(total) & total >= min_calls & df$seg_name %in% categories
      if (read_col %in% names(df)) {
        read_c <- df[[read_col]]
        keep <- keep & (is.na(read_c) | read_c >= min_reads)
      }

      if (!any(keep)) next
      frac <- meth_c[keep] / total[keep]

      ri <- ri + 1L
      plot_rows[[ri]] <- data.frame(
        sample = sample_label,
        mod = m,
        group = df$seg_name[keep],
        meth_frac = frac,
        stringsAsFactors = FALSE
      )
    }
  }
  plot_rows <- plot_rows[seq_len(ri)]

  if (length(plot_rows) == 0) stop("No data passes filters")
  plot_data <- do.call(rbind, plot_rows)

  # Build palette — use centralized palette_colors, with recycling for n_fill > palette length
  pal <- palette_colors(palette, 10L)

  # Build plot
  if (group_by_annotation) {
    n_fill <- length(unique(plot_data$sample))
  } else {
    n_fill <- length(unique(plot_data$group))
  }

  fill_colors <- if (n_fill <= length(pal)) pal[1:n_fill] else rep(pal, length.out = n_fill)

  x_var <- if (group_by_annotation) "group" else "sample"
  fill_var <- if (group_by_annotation) "sample" else "group"

  if (type == "ridge") {
    # Ridge-style: stacked density plots via facet_wrap
    p <- ggplot2::ggplot(
      plot_data,
      ggplot2::aes(x = .data$meth_frac, fill = .data[[fill_var]])
    ) +
      ggplot2::geom_density(alpha = 0.7, linewidth = 0.5) +
      ggplot2::facet_wrap(as.formula(paste("~", x_var)),
        ncol = 1, scales = "free_y"
      ) +
      ggplot2::scale_fill_manual(values = fill_colors) +
      ggplot2::xlim(-0.05, 1.05)
  } else if (type == "violin") {
    p <- ggplot2::ggplot(
      plot_data,
      ggplot2::aes(
        x = .data[[x_var]], y = .data$meth_frac,
        fill = .data[[fill_var]]
      )
    ) +
      ggplot2::geom_violin(alpha = 0.7, draw_quantiles = 0.5) +
      ggplot2::scale_fill_manual(values = fill_colors) +
      ggplot2::ylim(-0.15, 1.15)
  } else {
    # Strip (default)
    p <- ggplot2::ggplot(
      plot_data,
      ggplot2::aes(
        x = .data[[x_var]], y = .data$meth_frac,
        color = .data[[fill_var]]
      )
    ) +
      ggplot2::geom_jitter(width = 0.2, alpha = 0.6, size = 1) +
      ggplot2::scale_color_manual(values = fill_colors) +
      ggplot2::ylim(-0.15, 1.15)
  }

  p <- p +
    ggplot2::labs(x = NULL, y = y_label) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(
        angle = 45, hjust = 1, size = 8
      ),
      legend.position = "bottom",
      legend.title = ggplot2::element_blank()
    )

  attr(p, "width") <- if (is.null(width)) {
    max(6, 1 + length(unique(plot_data[[x_var]])) * length(unique(plot_data[[fill_var]])))
  } else {
    width
  }
  attr(p, "height") <- height

  p
}



