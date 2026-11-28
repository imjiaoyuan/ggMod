# Pairwise sample methylation comparison scatter (exper vs control). The
# marginal-density option composes the scatter with top/right density panels
# through patchwork, matching the densitiy+smooth figure the DMR review
# asked for; DMR intervals read through colour AND size so they survive a
# dense null cloud.

#' Pairwise sample methylation comparison scatter
#'
#' Plots methylation fractions of two samples against each other across
#' genomic intervals. Each point is one interval; the diagonal marks no
#' difference. DMR intervals (when `predict_dmr=TRUE` was used in
#' `run_segmeth()`) draw larger and in the DMR colour, dimming the null
#' intervals behind them.
#'
#' @param segmeth_data data.frame from `run_segmeth()`.
#' @param exper,control Sample names; experimental first, control second
#'   (axis orientation follows: control on x, exper on y).
#' @param mod Mod type to compare. `NULL` uses the first detected.
#' @param min_calls Minimum total calls per interval in both samples.
#' @param highlight_dmr Colour/size points by DMR status (requires `_dmr`
#'   columns).
#' @param colors Palette name or explicit colour for the (non-DMR) points;
#'   hex vectors are accepted directly.
#' @param dmr_color Colour for DMR points; NULL derives from `colors`.
#' @param dmr_label Character vector of `seg_id`/`seg_name` values to label
#'   with arrowed text (ggrepel when available); NULL draws none.
#' @param alpha Point transparency.
#' @param size Point size.
#' @param show_density Add top/right marginal density panels.
#' @param show_smooth Add a loess smooth line to the scatter.
#' @param density_color,density_alpha Marginal density fill.
#' @param smooth_line_color,smooth_line_alpha Smooth line / ribbon styling.
#' @param theme Theme name resolved by [resolve_theme_choice()] (default
#'   `"bw"` = framed panels).
#' @param width Plot width in inches.
#' @param height Plot height in inches.
#' @param ... Unused; unknown arguments warn so stale calls surface.
#' @return A ggplot object (a patchwork when `show_density=TRUE`) with
#'   attributes `width` and `height`.
#' @seealso [run_segmeth()], [plot_segplot()], [plot_meth_heatmap()],
#'   [dmr_test()] for the two-sample test on the same table.
#' @export
plot_meth_scatter <- function(
  segmeth_data, exper, control,
  mod = NULL, highlight_dmr = TRUE,
  min_calls = 10,
  colors = NULL,
  dmr_color = NULL,
  dmr_label = NULL,
  alpha = 0.5, size = 1.5,
  show_density = FALSE, show_smooth = TRUE,
  density_color = "#94A3B8", density_alpha = 0.6,
  smooth_line_color = "#374151", smooth_line_alpha = 0.15,
  theme = "bw",
  width = 8, height = 7,
  ...
) {
  dots <- list(...)
  if (length(dots)) {
    warning("unknown plot_meth_scatter argument(s) ignored: ",
            paste(names(dots), collapse = ", "), call. = FALSE)
  }
  df <- as.data.frame(segmeth_data)
  if (nrow(df) == 0) stop("Empty segmeth data")

  col_info <- parse_segmeth_cols(names(df))
  all_samples <- col_info$samples
  all_mods <- col_info$mods

  if (!exper %in% all_samples) {
    stop("Sample '", exper, "' not found. Available: ",
         paste(all_samples, collapse = ", "))
  }
  if (!control %in% all_samples) {
    stop("Sample '", control, "' not found. Available: ",
         paste(all_samples, collapse = ", "))
  }
  if (exper == control) stop("exper and control must be different")

  m <- if (!is.null(mod)) mod else all_mods[1]
  if (!m %in% all_mods) {
    stop("Mod '", m, "' not found. Available: ",
         paste(all_mods, collapse = ", "))
  }

  # Extract call counts and methfrac
  methA_col <- paste0(exper, "_", m, "_meth_calls")
  unmethA_col <- paste0(exper, "_", m, "_unmeth_calls")
  fracA_col  <- paste0(exper, "_", m, "_methfrac")
  methB_col <- paste0(control, "_", m, "_meth_calls")
  unmethB_col <- paste0(control, "_", m, "_unmeth_calls")
  fracB_col  <- paste0(control, "_", m, "_methfrac")
  dmr_col    <- paste0(exper, "_", m, "_dmr")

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
    plot_data$dmr <- ifelse(
      !is.na(df[[dmr_col]][keep]) & df[[dmr_col]][keep] == "Y", "Y", "N")
  }

  # Colour resolution: explicit hex vectors land here verbatim; a palette
  # name resolves through palette_colors. DMR points take the first slot,
  # dimmed grey carries the null cloud. resolve_colors marks unset entries
  # NA and NA fails the %||% fallback, so defaults are applied on NA too.
  point_col <- resolve_colors(colors, "point")[["point"]]
  if (is.na(point_col)) point_col <- "#E64B35FF"
  up_col <- resolve_colors(colors, "Up")[["Up"]]
  dmr_col_value <- dmr_color %||%
    (if (!is.na(up_col)) up_col else point_col)

  base_theme <- resolve_theme_choice(theme, base_size = 10) +
    ggplot2::theme(
      axis.line = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(color = "#F3F4F6",
                                               linewidth = 0.2),
      legend.position = "inside",
      legend.position.inside = c(0.88, 0.12),
      legend.background = ggplot2::element_rect(
        fill = adjustcolor("white", alpha.f = 0.7), color = NA)
    )

  title_label <- paste(m, ":", exper, "vs", control)
  # Control on x, exper on y (the DMR review asked for this orientation):
  # down-regulated methylation reads left/up, up reads right/down.
  p <- ggplot2::ggplot(plot_data,
                       ggplot2::aes(x = .data$meth_B, y = .data$meth_A)) +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed",
      color = "#9CA3AF", linewidth = 0.4) +
    ggplot2::xlim(0, 1) + ggplot2::ylim(0, 1) +
    ggplot2::coord_fixed() +
    ggplot2::labs(
      x = paste("Methylation -", control),
      y = paste("Methylation -", exper),
      title = title_label
    ) +
    base_theme

  if (has_dmr) {
    # Draw the null cloud small and dim first, DMR points on top at full
    # weight - a same-size red/grey pair is what made DMRs hard to spot.
    p <- p +
      ggplot2::geom_point(data = subset(plot_data, dmr == "N"),
        ggplot2::aes(color = .data$dmr),
        alpha = alpha * 0.55, size = size * 0.8) +
      ggplot2::geom_point(data = subset(plot_data, dmr == "Y"),
        ggplot2::aes(color = .data$dmr),
        alpha = alpha, size = size * 1.3) +
      ggplot2::scale_color_manual(
        values = c(Y = dmr_col_value, N = "#B0BEC5"),
        name = "DMR", labels = c(Y = "Yes", N = "No"))
  } else {
    p <- p + ggplot2::geom_point(alpha = alpha, size = size,
                                 color = point_col)
  }

  if (!is.null(dmr_label) && length(dmr_label) > 0) {
    hit <- plot_data$seg_id %in% dmr_label | plot_data$seg_name %in% dmr_label
    if (!any(hit)) {
      warning("dmr_label matched no seg_id/seg_name in the plotted data")
    } else {
      cand <- plot_data[hit, , drop = FALSE]
      cand$lbl <- ifelse(!is.na(cand$seg_name) & nzchar(cand$seg_name),
                         cand$seg_name, cand$seg_id)
      has_ggrepel <- requireNamespace("ggrepel", quietly = TRUE)
      if (has_ggrepel) {
        p <- p + ggrepel::geom_text_repel(
          data = cand, ggplot2::aes(label = .data$lbl),
          size = 2.6, max.overlaps = 20, segment.color = "#6B7280",
          min.segment.length = 0, seed = 1, na.rm = TRUE)
      } else {
        p <- p + ggplot2::geom_text(
          data = cand, ggplot2::aes(label = .data$lbl),
          size = 2.4, hjust = 0, vjust = 0.5, nudge_x = 0.02, na.rm = TRUE)
      }
    }
  }

  if (show_smooth && nrow(plot_data) >= 10) {
    p <- p + ggplot2::geom_smooth(method = "loess", se = TRUE,
      color = smooth_line_color,
      fill = adjustcolor(smooth_line_color, alpha.f = 0.35),
      alpha = smooth_line_alpha, linewidth = 0.5, formula = y ~ x)
  }

  if (show_density) {
    # Marginal densities follow the axes: control along the top, exper
    # along the right, composed so the scatter keeps the bulk of the figure.
    density_theme <- ggplot2::theme_void() +
      ggplot2::theme(panel.background = ggplot2::element_blank())
    p_top <- ggplot2::ggplot(plot_data,
                             ggplot2::aes(x = .data$meth_B)) +
      ggplot2::geom_density(fill = density_color, color = NA,
                            alpha = density_alpha) +
      ggplot2::xlim(0, 1) +
      ggplot2::labs(x = NULL, y = NULL) +
      density_theme
    p_right <- ggplot2::ggplot(plot_data,
                               ggplot2::aes(x = .data$meth_A)) +
      ggplot2::geom_density(fill = density_color, color = NA,
                            alpha = density_alpha) +
      ggplot2::xlim(0, 1) +
      ggplot2::coord_flip() +
      ggplot2::labs(x = NULL, y = NULL) +
      density_theme
    p <- p_top + ggplot2::theme_void() + patchwork::plot_spacer() +
      p + p_right +
      patchwork::plot_layout(ncol = 2, nrow = 2,
                             heights = c(1, 4), widths = c(4, 1),
                             guides = "collect") &
      ggplot2::theme(legend.position = "inside",
                     legend.position.inside = c(0.92, 0.15))
  }

  attr(p, "width")  <- width
  attr(p, "height") <- height
  p
}


#' Deprecated alias for [plot_meth_scatter()]
#'
#' Renamed for clarity: the function draws a methylation-vs-methylation
#' scatter of two samples. Old argument names (`sampleA`, `sampleB`,
#' `palette`) redirect with a warning.
#'
#' @param ... Arguments passed to [plot_meth_scatter()].
#' @return Same contract as [plot_meth_scatter()].
#' @export
plot_scatter <- function(...) {
  warning("plot_scatter() is deprecated; use plot_meth_scatter()",
          call. = FALSE)
  dots <- list(...)
  ren <- c(sampleA = "exper", sampleB = "control", palette = "colors")
  for (old in names(ren)) {
    if (!is.null(dots[[old]])) {
      if (is.null(dots[[ren[[old]]]])) dots[[ren[[old]]]] <- dots[[old]]
      dots[[old]] <- NULL
    }
  }
  do.call(plot_meth_scatter, dots)
}
