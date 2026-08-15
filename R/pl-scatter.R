#' Pairwise sample methylation comparison scatter
#'
#' Plots methylation fractions of two samples against each other across
#' genomic intervals. Each point is one interval; the diagonal marks no
#' difference. DMR intervals can be highlighted when `predict_dmr=TRUE`
#' was used in `run_segmeth()`.
#'
#' @section Data input:
#' @param segmeth_data data.frame from `run_segmeth()`.
#' @param sampleA First sample name.
#' @param sampleB Second sample name.
#' @param mod Mod type to compare. `NULL` uses the first detected.
#' @param min_calls Minimum total calls per interval in both samples.
#'
#' @section DMR highlighting:
#' @param highlight_dmr Colour points by DMR status (requires `_dmr` columns).
#'
#' @section Display:
#' @param palette Color palette name.
#' @param alpha Point transparency.
#' @param size Point size.
#' @param show_density Add marginal density rugs.
#' @param show_smooth Add loess smooth line.
#' @param width Plot width in inches.
#' @param height Plot height in inches.
#'
#' @return A ggplot object with attributes `width` and `height`.
#' @seealso [run_segmeth()], [plot_segplot()], [plot_meth_heatmap()]
#' @export
plot_scatter <- function(
  segmeth_data, sampleA, sampleB,
  mod = NULL, highlight_dmr = TRUE,
  min_calls = 10, palette = "Set1",
  alpha = 0.5, size = 1.5,
  show_density = FALSE, show_smooth = TRUE,
  width = 8, height = 7
) {
  df <- as.data.frame(segmeth_data)
  if (nrow(df) == 0) stop("Empty segmeth data")

  col_info <- parse_segmeth_cols(names(df))
  all_samples <- col_info$samples
  all_mods <- col_info$mods

  if (!sampleA %in% all_samples) stop("Sample '", sampleA, "' not found. Available: ", paste(all_samples, collapse = ", "))
  if (!sampleB %in% all_samples) stop("Sample '", sampleB, "' not found. Available: ", paste(all_samples, collapse = ", "))
  if (sampleA == sampleB) stop("sampleA and sampleB must be different")

  m <- if (!is.null(mod)) mod else all_mods[1]
  if (!m %in% all_mods) stop("Mod '", m, "' not found. Available: ", paste(all_mods, collapse = ", "))

  # Extract call counts and methfrac
  methA_col <- paste0(sampleA, "_", m, "_meth_calls")
  unmethA_col <- paste0(sampleA, "_", m, "_unmeth_calls")
  fracA_col  <- paste0(sampleA, "_", m, "_methfrac")
  methB_col <- paste0(sampleB, "_", m, "_meth_calls")
  unmethB_col <- paste0(sampleB, "_", m, "_unmeth_calls")
  fracB_col  <- paste0(sampleB, "_", m, "_methfrac")
  dmr_col    <- paste0(sampleA, "_", m, "_dmr")

  req <- c(methA_col, unmethA_col, fracA_col, methB_col, unmethB_col, fracB_col)
  missing_cols <- setdiff(req, names(df))
  if (length(missing_cols) > 0) {
    stop("Missing columns: ", paste(missing_cols, collapse = ", "))
  }

  totalA <- df[[methA_col]] + df[[unmethA_col]]
  totalB <- df[[methB_col]] + df[[unmethB_col]]
  keep <- !is.na(totalA) & totalA >= min_calls & !is.na(df[[fracA_col]]) &
          !is.na(totalB) & totalB >= min_calls & !is.na(df[[fracB_col]])

  if (!any(keep)) stop("No intervals pass min_calls filter")

  plot_data <- data.frame(
    seg_id    = df$seg_id[keep],
    seg_name  = df$seg_name[keep],
    meth_A    = df[[fracA_col]][keep],
    meth_B    = df[[fracB_col]][keep],
    stringsAsFactors = FALSE
  )

  has_dmr <- highlight_dmr && dmr_col %in% names(df)
  if (has_dmr) {
    plot_data$dmr <- df[[dmr_col]][keep]
    plot_data$dmr[is.na(plot_data$dmr)] <- "N"
  }

  # Build plot
  title_label <- paste(m, ":", sampleA, "vs", sampleB)
  pal_colors <- palette_colors(palette, 2)

  p <- ggplot2::ggplot(plot_data, ggplot2::aes(x = .data$meth_A, y = .data$meth_B)) +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed",
      color = "#9CA3AF", linewidth = 0.4) +
    ggplot2::xlim(0, 1) + ggplot2::ylim(0, 1) +
    ggplot2::coord_fixed() +
    ggplot2::labs(
      x = paste("Methylation -", sampleA),
      y = paste("Methylation -", sampleB),
      title = title_label
    ) +
    theme_nanopre(base_size = 10) +
    ggplot2::theme(
      panel.grid.major = ggplot2::element_line(color = "#F3F4F6", linewidth = 0.2),
      legend.position = "inside",
      legend.position.inside = c(0.88, 0.12),
      legend.background = ggplot2::element_rect(fill = adjustcolor("white", alpha.f = 0.7), color = NA)
    )

  if (has_dmr) {
    p <- p +
      ggplot2::geom_point(ggplot2::aes(color = .data$dmr),
        alpha = alpha, size = size) +
      ggplot2::scale_color_manual(
        values = c(Y = pal_colors[1], N = "#B0BEC5"),
        name = "DMR", labels = c(Y = "Yes", N = "No")
      )
  } else {
    p <- p + ggplot2::geom_point(alpha = alpha, size = size, color = pal_colors[1])
  }

  if (show_density) {
    p <- p + ggplot2::geom_rug(alpha = 0.3, color = "#6B7280")
  }

  if (show_smooth && nrow(plot_data) >= 10) {
    p <- p + ggplot2::geom_smooth(method = "loess", se = TRUE,
      color = "#374151", fill = "#9CA3AF", alpha = 0.2,
      linewidth = 0.5, formula = y ~ x)
  }

  attr(p, "width")  <- width
  attr(p, "height") <- height
  p
}


