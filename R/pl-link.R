# Build normalized arc points for genomic links.
#
# geom_curve's apex height scales with x-span, so a fixed panel ylim clips
# wide loops (the loop-rendering bug). We instead emit half-ellipse points
# with a FIXED apex (`apex`) so every loop fits regardless of span.
# `extra` rows are carried per-link (e.g. group/color columns) so callers can
# facet/colour the resulting paths. Returns a data.frame with columns
# x, y, .id plus any `extra` columns.
make_link_arcs <- function(start, end, apex = 0.5, n = 60L, extra = NULL) {
  if (length(start) == 0L || length(end) == 0L) {
    empty <- data.frame(x = numeric(0), y = numeric(0),
                        .id = integer(0), check.names = FALSE)
    if (!is.null(extra)) empty <- cbind(empty, extra[0, , drop = FALSE])
    return(empty)
  }
  stopifnot(length(start) == length(end))
  apex <- rep_len(apex, length(start))
  t <- seq(0, pi, length.out = n)
  n_l <- length(start)
  # Fully vectorised: one frame instead of one data.frame per link + rbind
  mid  <- (start + end) / 2
  half <- (end - start) / 2
  rep_t <- rep(t, n_l)
  out <- data.frame(
    x   = rep(mid, each = n) + rep(half, each = n) * rep_t,
    y   = rep(apex, each = n) * sin(rep_t),
    .id = rep(seq_len(n_l), each = n),
    check.names = FALSE
  )
  if (!is.null(extra)) out <- cbind(out, extra[rep(seq_len(n_l), each = n), , drop = FALSE])
  out
}


#' Visualize genomic coordinate links as curved arcs
#'
#' Draws curved links (e.g. chromatin interactions, peak-to-gene connections)
#' between pairs of genomic coordinates. Inspired by  linkVis.
#'
#' Arcs are rendered as normalized half-ellipses with a fixed apex height
#' (\code{curvature}) so loops of any span draw completely within the panel —
#' unlike \code{geom_curve}, whose arc height grows with x-span and gets clipped.
#'
#' @param link_data Data frame with at minimum \code{start} and \code{end}
#'   columns. Optional: a group column for faceting, and a color column for
#'   link colour mapping.
#' @param start_col Column name for link start positions (default: \code{"start"}).
#' @param end_col Column name for link end positions (default: \code{"end"}).
#' @param group_col Column name for faceting groups (default: NULL).
#' @param color_col Column name for link colour mapping (default: NULL).
#' @param link_color Static link colour (used when \code{color_col} is NULL).
#' @param link_palette Colours for colour scale when \code{color_col} is
#'   numeric (2-element vector: low, high) or character (named vector).
#' @param line_size Link line width (default: 0.5).
#' @param curvature Arc apex height in panel units (default: 0.5). Larger =
#'   taller arcs. Unlike \code{geom_curve}'s curvature this is the fixed apex,
#'   independent of link span.
#' @param yshift Bottom margin as a fraction of \code{curvature} (default: 0.1).
#' @param legend_title Legend title (default: \code{""}).
#' @param facet If TRUE, facet by \code{group_col}.
#' @param facet.fill Facet strip fill colour (default: \code{"grey90"}).
#' @param facet.color Facet strip border colour (default: \code{"black"}).
#' @param facet.text.angle Facet strip text angle in degrees (default: 90).
#' @param base_size Base font size (default: 14).
#' @param xaxis_info If FALSE, hide x-axis text and ticks.
#'
#' @return A ggplot2 object.
#' @export
plot_link <- function(link_data = NULL,
                    start_col = "start",
                    end_col = "end",
                    group_col = NULL,
                    color_col = NULL,
                    link_color = "#333333",
                    link_palette = NULL,
                    line_size = 0.5,
                    curvature = 0.5,
                    yshift = 0.1,
                    legend_title = "",
                    facet = TRUE,
                    facet.fill = "grey90",
                    facet.color = "black",
                    facet.text.angle = 90,
                    base_size = 14,
                    xaxis_info = TRUE) {
  if (is.null(link_data) || nrow(link_data) == 0) {
    stop("No link data provided.")
  }

  start <- link_data[[start_col]]
  end   <- link_data[[end_col]]
  # apex = fixed arc top height; floor at 0.1 so tiny curvature stays visible
  apex  <- max(0.1, curvature)

  has_group <- !is.null(group_col) && group_col %in% names(link_data)
  has_color <- !is.null(color_col) && color_col %in% names(link_data)

  # Carry group/color columns per-link into the arc point frame
  extra_cols <- character(0)
  if (has_group) extra_cols <- c(extra_cols, group_col)
  if (has_color) extra_cols <- c(extra_cols, color_col)
  extra <- if (length(extra_cols)) link_data[, extra_cols, drop = FALSE] else NULL

  arcs <- make_link_arcs(start, end, apex = apex, extra = extra)

  # Synthesize a group column when none supplied so faceting still works
  # (matches the original single-panel strip behaviour)
  if (!has_group) {
    arcs$.group <- "links"
    facet_var   <- ".group"
  } else {
    facet_var <- group_col
  }

  if (has_color) {
    p <- ggplot2::ggplot(arcs) +
      ggplot2::geom_path(
        ggplot2::aes(x = .data$x, y = .data$y,
                     group = .data$.id, color = .data[[color_col]]),
        linewidth = line_size
      )
  } else {
    p <- ggplot2::ggplot(arcs) +
      ggplot2::geom_path(
        ggplot2::aes(x = .data$x, y = .data$y, group = .data$.id),
        color = link_color, linewidth = line_size
      )
  }

  if (facet) {
    p <- p + ggplot2::facet_wrap(
      ggplot2::vars(.data[[facet_var]]), ncol = 1,
      scales = "free_y", strip.position = "left"
    )
  }

  # Arcs span y in [0, apex]; add a small bottom margin via yshift
  y_min <- -apex * yshift
  y_max <- apex * (1 + yshift)
  p <- p + ggplot2::ylim(c(y_min, y_max))

  # Colour scale
  if (has_color) {
    col_vals <- link_data[[color_col]]
    if (is.null(link_palette)) {
      if (is.numeric(col_vals)) {
        link_palette <- c("#339933", "#FF9900")
      }
    }
    if (is.numeric(col_vals)) {
      p <- p + ggplot2::scale_color_gradient(
        low = link_palette[1], high = link_palette[2], name = legend_title
      )
    } else {
      if (!is.null(link_palette)) {
        p <- p + ggplot2::scale_color_manual(
          values = link_palette, name = legend_title
        )
      } else {
        p <- p + ggplot2::scale_color_discrete(name = legend_title)
      }
    }
  }

  # Theme
  p <- p +
    ggplot2::theme_bw(base_size = base_size) +
    ggplot2::xlab("") + ggplot2::ylab("") +
    ggplot2::theme(
      axis.ticks.y      = ggplot2::element_blank(),
      axis.text.y       = ggplot2::element_blank(),
      panel.grid        = ggplot2::element_blank(),
      strip.placement   = "outside",
      strip.background  = ggplot2::element_rect(
        fill = facet.fill, color = facet.color
      ),
      strip.text.y.left = ggplot2::element_text(
        angle = facet.text.angle, size = base_size
      )
    )

  if (!xaxis_info) {
    p <- p + ggplot2::theme(
      axis.text.x  = ggplot2::element_blank(),
      axis.ticks.x = ggplot2::element_blank()
    )
  }

  p
}
