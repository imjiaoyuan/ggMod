#' Build stacked BED track data
#'
#' Reads one or more BED files and assigns each interval a rectangle position
#' on a per-file track row. Track \code{i} (top to bottom) is centred at
#' \code{(i - 1) * (1 + bed_space) + 0.5}; \code{bed_height} is the rectangle
#' height as a fraction of that row, so multiple files render as separate,
#' evenly spaced tracks.
#'
#' @param bed_files Character vector of paths to BED files.
#' @param bed_labels Character vector of track labels (same length as
#'   \code{bed_files}).
#' @param bed_height Rectangle height as a fraction of a track row.
#' @param bed_space Vertical gap between track rows.
#' @param chrom Optional chromosome filter.
#' @param region_start Optional region start (1-based) filter.
#' @param region_end Optional region end (1-based) filter.
#' @return A list with \code{data} (rect data.frame: \code{start}, \code{end},
#'   \code{ymin}, \code{ymax}, \code{track}) and \code{labels} (label
#'   data.frame: \code{x}, \code{y}, \code{label}).
#' @keywords internal
build_bed_track_data <- function(bed_files, bed_labels, bed_height,
                                 bed_space, chrom = NULL,
                                 region_start = NULL, region_end = NULL) {
  n <- length(bed_files)
  rects <- list()
  for (i in seq_len(n)) {
    x <- read_bed_annotations(bed_files[i], chrom, region_start, region_end)
    if (is.null(x) || nrow(x) == 0) next
    x <- as.data.frame(x)
    # Overlap semantics (not strict containment): intervals that poke into the
    # region stay visible instead of being silently dropped.
    if (!is.null(region_start) && !is.null(region_end)) {
      x <- x[x$end >= region_start & x$start <= region_end, , drop = FALSE]
    }
    if (nrow(x) == 0) next
    center <- (i - 1) * (1 + bed_space) + 0.5
    x$ymin  <- center - bed_height / 2
    x$ymax  <- center + bed_height / 2
    x$track <- factor(bed_labels[i], levels = bed_labels)
    rects[[length(rects) + 1L]] <- x
  }
  if (length(rects) == 0) return(NULL)
  data <- do.call(rbind, rects)
  labels <- data.frame(
    x = min(data$start) - 0.02 * max(diff(range(data$start)), 1),
    y = (seq_len(n) - 1) * (1 + bed_space) + 0.5,
    label = bed_labels,
    stringsAsFactors = FALSE
  )
  list(data = data, labels = labels)
}


#' Visualize BED intervals as stacked tracks
#'
#' Reads one or more BED files and renders each file as a horizontal track row.
#' Each BED file becomes a separate track with its own label; inspired by
#'  bedVis and parameterised like the \code{bed_*} arguments of
#' \code{\link{plot_bigwig}} (the two share the same layout rules).
#'
#' @param bed_files Character vector of paths to BED files.
#' @param bed_height Rectangle height as a fraction of a track row
#'   (default: 0.1). Larger values draw taller rectangles.
#' @param bed_labels Character vector of track labels (default: file basenames
#'   without extension, like \code{bw_labels}).
#' @param bed_space Vertical gap between track rows (default: 0.2), analogous
#'   to \code{track_space} in \code{\link{plot_bigwig}}.
#'
#' @return A ggplot2 object.
#' @export
plot_bed <- function(bed_files = NULL, bed_height = 0.1,
                     bed_labels = NULL, bed_space = 0.2) {
  if (is.null(bed_files) || length(bed_files) == 0) {
    stop("No BED files provided.")
  }
  if (is.null(bed_labels)) {
    bed_labels <- sub("\\.bed$", "", sub("\\.BED$", "", basename(bed_files)))
  }
  if (length(bed_labels) != length(bed_files)) {
    stop("Length of bed_labels must match length of bed_files.")
  }

  tracks <- build_bed_track_data(bed_files, bed_labels, bed_height, bed_space)
  if (is.null(tracks) || nrow(tracks$data) == 0) {
    stop("No intervals found in the BED files.")
  }
  d <- tracks$data

  p <- ggplot2::ggplot(d) +
    ggplot2::geom_rect(
      ggplot2::aes(xmin = .data$start, xmax = .data$end,
                   ymin = .data$ymin, ymax = .data$ymax),
      fill = "#E41A1C", color = NA
    ) +
    ggplot2::geom_text(
      data = tracks$labels,
      ggplot2::aes(x = .data$x, y = .data$y, label = .data$label),
      hjust = 1, vjust = 0.5, size = 3
    ) +
    ggplot2::coord_cartesian(
      xlim = range(d$start, d$end), expand = TRUE, clip = "off"
    ) +
    ggplot2::scale_y_continuous(
      limits = c(0, length(bed_files) * (1 + bed_space)), expand = c(0, 0)
    ) +
    ggplot2::theme_bw(base_size = 10) +
    ggplot2::theme(
      panel.grid   = ggplot2::element_blank(),
      axis.text    = ggplot2::element_blank(),
      axis.ticks   = ggplot2::element_blank(),
      axis.title   = ggplot2::element_blank()
    )
  p
}
