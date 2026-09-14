#' Directional motif track
#'
#' Plots bound motif sites from BED-like files (\code{chrom}, \code{start},
#' \code{end}, \code{strand}) as directional markers on a linear axis:
#' \code{+} points right, \code{-} points left. Strands split into rows
#' (top = \code{+}, bottom = \code{-}) when \code{motif_strand = "both"}.
#'
#' @param motif_files Motif site file(s), a data.frame with
#'   \code{start}/\code{end} (and a strand column), or a list of such
#'   data.frames. 4-column BED files (\code{chr start end strand}) are read
#'   directly.
#' @param motif_labels Track labels for the motif inputs (default: file
#'   basenames without extension, like \code{plot_bigwig}; inputs carrying no
#'   filename, or dropped by the region filter, fall back to \code{"motif1"},
#'   \code{"motif2"}, ...).
#' @param motif_colors Marker colours: a named vector like
#'   \code{c("+"="red","-"="blue")} colours by strand, otherwise one colour per
#'   file (default: Set1 palette).
#' @param motif_style Marker style: \code{"arrow"} (default, \code{>/<} glyphs)
#'   or \code{"rect"} (filled rectangles).
#' @param motif_strand Which strands to draw: \code{"both"} (default, \code{+}
#'   and \code{-} on separate rows), \code{"+"}, or \code{"-"}.
#' @param motif_arrow_size Marker size (triangle glyphs in \code{"arrow"} mode,
#'   square blocks in \code{"rect"} mode).
#' @param motif_space Vertical gap between track rows (default 0.2).
#' @param region Optional \code{"chr:start-end"} window; overlapping sites are
#'   kept, everything else is dropped.
#' @param base_size Base font size for all text.
#' @param theme ggplot2 theme name (\code{"bw"}, \code{"void"},
#'   \code{"minimal"}).
#'
#' @return A ggplot2 object with \code{width} / \code{height} attributes.
#' @export
plot_motif <- function(motif_files,
                       motif_labels = NULL,
                       motif_colors = NULL,
                       motif_style = c("arrow", "rect"),
                       motif_strand = c("both", "+", "-"),
                       motif_arrow_size = 3,
                       motif_space = 0.2,
                       region = NULL,
                       base_size = 10,
                       theme = c("bw", "void", "minimal")) {
  motif_style <- match.arg(motif_style)
  motif_strand <- match.arg(motif_strand)
  theme <- match.arg(theme)

  chrom <- r_start <- r_end <- NULL
  if (!is.null(region)) {
    parsed <- parse_interval(region)
    if (is.null(parsed)) stop("Invalid region format. Use: chr:start-end")
    chrom <- parsed$chrom; r_start <- parsed$start; r_end <- parsed$end
  }
  items <- normalize_motif_input(motif_files, chrom = chrom,
                                 region_start = r_start, region_end = r_end,
                                 strand_col = "strand")
  n_files <- length(items)
  if (is.null(motif_labels)) {
    motif_labels <- default_track_labels(
      motif_files, n_files, "motif", "\\.(bed|txt|tsv|csv|motif)$")
  }
  if (length(motif_labels) != n_files) {
    stop("Length of motif_labels must match the number of motif tracks.")
  }
  all_st <- unlist(lapply(items, function(d) d$start), use.names = FALSE)
  all_en <- unlist(lapply(items, function(d) d$end), use.names = FALSE)
  span <- if (!is.null(r_start) && !is.null(r_end)) r_end - r_start
          else max(all_en, na.rm = TRUE) - min(all_st, na.rm = TRUE)
  span <- max(span, 1)
  # Named "+"/"-" colours colour by strand; otherwise one colour per file.
  strand_colors <- if (!is.null(names(motif_colors)) &&
                       any(names(motif_colors) %in% c("+", "-"))) {
    unlist(motif_colors[c("+", "-")])
  } else NULL
  if (is.null(motif_colors)) motif_colors <- palette_colors("Set1", n_files)
  motif_colors <- rep(motif_colors, length.out = n_files)
  per_strand <- motif_strand == "both"
  strands <- if (per_strand) c("+", "-") else motif_strand

  rows <- list(); labels <- list(); li <- 1L; next_id <- 1L
  for (f in seq_len(n_files)) {
    df <- items[[f]]
    if (is.null(df) || nrow(df) == 0) next
    for (st in strands) {
      sub <- df[df$strand == st, , drop = FALSE]
      if (nrow(sub) == 0) next
      cy <- (li - 1) * (1 + motif_space) + 0.5
      lab <- if (per_strand) paste0(motif_labels[f], " ", st) else motif_labels[f]
      col <- if (!is.null(strand_colors))
               (strand_colors[[st]] %||% "#4D4D4D") else motif_colors[f]
      if (motif_style == "rect") {
        rows[[length(rows) + 1L]] <- data.frame(
          x = (sub$start + sub$end) / 2, y = cy, color = col,
          stringsAsFactors = FALSE
        )
      } else {
        x0 <- (sub$start + sub$end) / 2
        fwd <- st == "+"
        k <- motif_arrow_size / 3
        w <- 0.009 * span * k
        h <- 0.22 * k
        # Solid triangle: "+" points right (tip at x0+w), "-" points left.
        if (st == "+") { xs <- x0 - w; xs2 <- x0 + w }
        else           { xs <- x0 + w; xs2 <- x0 - w }
        gid <- next_id + seq_along(x0) - 1L
        next_id <- next_id + length(x0)
        xx <- c(rbind(xs, xs, xs2)); yy <- rep(c(cy - h, cy + h, cy), length(x0))
        rows[[length(rows) + 1L]] <- data.frame(
          x = xx, y = yy,
          id = rep(gid, each = 3), color = col,
          stringsAsFactors = FALSE
        )
      }
      labels[[length(labels) + 1L]] <- data.frame(
        label = lab, y = cy, color = col, stringsAsFactors = FALSE
      )
      li <- li + 1L
    }
  }
  if (length(rows) == 0) stop("No motif sites in the data.")
  dd <- do.call(rbind, rows)
  lbl <- do.call(rbind, labels)
  n_rows <- li - 1L
  if (motif_style == "arrow") {
    dd <- dd[order(dd$id), , drop = FALSE]
    lab_x <- min(dd$x) - 0.02 * max(diff(range(dd$x)), 1)
  } else {
    lab_x <- min(dd$x) - 0.02 * max(diff(range(dd$x)), 1)
  }
  lbl$x <- lab_x
  lbl$color <- "#333333"

  p <- ggplot2::ggplot(dd)
  if (motif_style == "rect") {
    p <- p + ggplot2::geom_point(
      ggplot2::aes(x = .data$x, y = .data$y),
      shape = 15, size = motif_arrow_size * 0.9, color = dd$color, na.rm = TRUE)
  } else {
    p <- p + ggplot2::geom_polygon(
      ggplot2::aes(x = .data$x, y = .data$y, group = .data$id,
                   fill = .data$color),
      color = NA) +
      ggplot2::scale_fill_identity()
  }
  p <- p +
    ggplot2::geom_text(
      data = lbl,
      ggplot2::aes(x = .data$x, y = .data$y, label = .data$label,
                   color = .data$color),
      hjust = 1, vjust = 0.5, size = 0.28 * base_size) +
    ggplot2::scale_color_identity() +
    ggplot2::coord_cartesian(expand = TRUE, clip = "off") +
    ggplot2::scale_y_continuous(limits = c(0, n_rows * (1 + motif_space)),
                                expand = c(0, 0)) +
    (switch(theme,
      void    = ggplot2::theme_void(base_size = base_size),
      minimal = ggplot2::theme_minimal(base_size = base_size),
      bw      = ggplot2::theme_bw(base_size = base_size))) +
    ggplot2::theme(
      axis.text.y = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank(),
      axis.title.y = ggplot2::element_blank(),
      panel.grid = ggplot2::element_blank())

  attr(p, "width")  <- 10
  attr(p, "height") <- max(1.6, n_rows * 0.6 + 0.8)
  p
}
