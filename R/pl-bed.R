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


# Palette names accepted as a single-value `bed_colors`. `palette_colors()`
# silently falls back to tab10 for an unknown name, so membership has to be
# tested explicitly to keep a typo from masquerading as a valid palette.
bed_palette_names <- function() {
  c("viridis", "magma", "mako", "Blues", "tab10", "Set1", "browser")
}


# Resolve `bed_colors` into one fill per track, shared by plot_bed() and the
# plot_bigwig() BED panel so a palette name behaves identically in both. A
# single palette name expands through palette_colors(); any other vector is
# recycled. Colours are validated here because ggplot only checks them at draw
# time, where a misspelt colour or palette name surfaces as the opaque
# "Problem while converting geom to grob" instead of a usable message.
resolve_bed_colors <- function(bed_colors, n, default = "black") {
  if (is.null(bed_colors)) return(rep(default, length.out = n))
  cols <- if (length(bed_colors) == 1 && bed_colors %in% bed_palette_names()) {
    palette_colors(bed_colors, n)
  } else {
    rep(bed_colors, length.out = n)
  }
  bad <- is.na(cols) | !vapply(cols, function(cc) {
    tryCatch({ grDevices::col2rgb(cc); TRUE }, error = function(e) FALSE)
  }, logical(1))
  if (any(bad)) {
    stop("Invalid bed_colors value(s): ", paste(unique(cols[bad]), collapse = ", "),
         ". Use colour names/hex, or a palette name (",
         paste(bed_palette_names(), collapse = ", "), ").")
  }
  cols
}


# Default labels for tracks that take one input each (the motif tracks, which
# accept file paths, data.frames or lists). File paths label their basenames
# with the extension stripped; a data.frame/list input carries no filename, and
# a set of files partially dropped by the chrom/region filter no longer lines
# up with the surviving tracks - either way a generic "<prefix>N" series keeps
# the label count in step with the tracks the builders actually draw, instead
# of tripping their length check.
default_track_labels <- function(inputs, n, prefix, pattern = NULL) {
  labs <- NULL
  if (is.character(inputs)) {
    labs <- basename(inputs)
    if (!is.null(pattern)) labs <- sub(pattern, "", labs)
  }
  if (is.null(labs) || length(labs) != n) labs <- paste0(prefix, seq_len(n))
  labs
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
#'   to \code{bw_space} in \code{\link{plot_bigwig}}.
#' @param bed_colors Fill colours, one per BED file (recycled), or a single
#'   palette name resolved through \code{palette_colors()} (\code{"Set1"},
#'   \code{"tab10"}, \code{"viridis"}, \code{"browser"}, ...). Default: Set1.
#' @param region Optional \code{"chr:start-end"} window; intervals overlapping
#'   it are kept, everything else is dropped. \code{NULL} (default) draws the
#'   full span of every file.
#'
#' @return A ggplot2 object with \code{width} / \code{height} attributes (one
#'   slim row per track).
#' @export
plot_bed <- function(bed_files = NULL, bed_height = 0.1,
                     bed_labels = NULL, bed_space = 0.2,
                     bed_colors = NULL, region = NULL) {
  if (is.null(bed_files) || length(bed_files) == 0) {
    stop("No BED files provided.")
  }
  if (is.null(bed_labels)) {
    bed_labels <- sub("\\.bed$", "", sub("\\.BED$", "", basename(bed_files)))
  }
  if (length(bed_labels) != length(bed_files)) {
    stop("Length of bed_labels must match length of bed_files.")
  }

  # Optional chr:start-end window filter (overlap semantics)
  chrom <- r_start <- r_end <- NULL
  if (!is.null(region)) {
    parsed <- parse_interval(region)
    if (is.null(parsed)) stop("Invalid region format. Use: chr:start-end")
    chrom <- parsed$chrom; r_start <- parsed$start; r_end <- parsed$end
  }

  tracks <- build_bed_track_data(bed_files, bed_labels, bed_height, bed_space,
                                 chrom = chrom,
                                 region_start = r_start, region_end = r_end)
  if (is.null(tracks) || nrow(tracks$data) == 0) {
    stop("No intervals found in the BED files.")
  }
  d <- tracks$data

  # bed_colors: palette name or per-file colour vector (default: Set1)
  bed_fill <- resolve_bed_colors(bed_colors, length(bed_files),
                                 default = palette_colors("Set1", length(bed_files)))
  d$fill <- bed_fill[as.integer(d$track)]

  # Track labels are right-aligned just left of the data and spill into the
  # plot margin (clip = "off"), so the left margin must fit the longest
  # label or it gets clipped at the canvas edge. Measure it in pt.
  lab_pt <- tryCatch({
    cex_val <- (3 * 2.845) / 12   # geom_text size 3 (mm) -> pt -> cex
    max(graphics::strwidth(bed_labels, units = "inches", cex = cex_val)) * 72
  }, error = function(e) max(nchar(bed_labels)) * 5)
  margin_l <- ceiling(lab_pt) + 12

  # browser-style integer kb / 1-decimal Mb tick labels (matches plot_locus).
  # Guard: ggplot probes the label fn with empty/NA vectors during setup.
  x_fmt <- function(x) {
    xv <- x[is.finite(x)]
    if (length(xv) == 0) return(rep("", length(x)))
    if (max(xv) - min(xv) < 5e5)
      paste0(formatC(round(x / 1e3), format = "d", big.mark = ","), " kb")
    else
      paste0(formatC(x / 1e6, format = "f", digits = 1, big.mark = ","), " Mb")
  }
  x_chrom <- unique(d$chrom)

  p <- ggplot2::ggplot(d) +
    ggplot2::geom_rect(
      ggplot2::aes(xmin = .data$start, xmax = .data$end,
                   ymin = .data$ymin, ymax = .data$ymax),
      fill = d$fill, color = NA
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
    ggplot2::scale_x_continuous(labels = x_fmt) +
    (if (length(x_chrom) == 1)
      ggplot2::xlab(paste0("Position on ", x_chrom)) else NULL) +
    ggplot2::theme_bw(base_size = 10) +
    ggplot2::theme(
      panel.grid   = ggplot2::element_blank(),
      axis.text.y  = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank(),
      axis.title.y = ggplot2::element_blank(),
      plot.margin  = ggplot2::margin(t = 6, r = 12, b = 4, l = margin_l)
    )
  # Compact canvas: one slim row per track instead of a tall empty panel
  attr(p, "width")  <- 10
  attr(p, "height") <- max(1.6, length(bed_files) * 0.6 + 0.8)
  p
}
