# Read a link/loop file into a normalized data.frame.
#
# Accepts BED-like files (chrom, start, end, [label], [score], [strand]) or
# header-delimited tables with at least start/end columns. A 5th BED column
# (score) is aliased to `value` so signal/strength colour mapping works on
# plain MACS-style files without a header.
read_link_annotations <- function(path, chrom = NULL, region_start = NULL,
                                  region_end = NULL) {
  if (!file.exists(path)) {
    warning("Link file not found, skipping track: ", path)
    return(NULL)
  }
  con <- gzfile(path, "r")
  on.exit(close(con), add = TRUE)
  first <- readLines(con, n = 1L, warn = FALSE)
  if (length(first) == 0L) return(NULL)
  fields <- strsplit(first, "[ \t]+")[[1]]
  fields <- fields[nzchar(fields)]
  # A header line names at least one recognisable column; a plain BED line
  # starts with a chromosome name, so token matching (not type sniffing)
  # distinguishes the two without misreading "chr1" as a header.
  is_header <- any(tolower(fields) %in%
    c("chrom", "chr", "start", "end", "value", "score", "name", "label"))

  df <- utils::read.table(path, header = is_header, sep = "\t",
                          quote = "", comment.char = "#",
                          stringsAsFactors = FALSE, fill = TRUE)
  if (nrow(df) == 0) return(NULL)
  if (!is_header) {
    nms <- c("chrom", "start", "end", "label", "score", "strand")
    names(df) <- nms[seq_len(ncol(df))]
  }
  # value alias: a header may name the column "value", but plain BED5 uses
  # column 5 ("score") — treat either as the strength signal.
  if (!"value" %in% names(df) && "score" %in% names(df)) {
    df$value <- df$score
  }
  need <- c("start", "end")
  missing <- setdiff(need, names(df))
  if (length(missing) > 0) {
    warning("Link file lacks required column(s): ", path,
            " (", paste(missing, collapse = ", "), ")")
    return(NULL)
  }
  df$start <- suppressWarnings(as.numeric(df$start))
  df$end   <- suppressWarnings(as.numeric(df$end))
  df <- df[is.finite(df$start) & is.finite(df$end), , drop = FALSE]
  if (nrow(df) == 0) return(NULL)

  if (!is.null(chrom)) {
    if ("chrom" %in% names(df)) {
      df <- df[as.character(df$chrom) == chrom, , drop = FALSE]
    } else if (is.null(region_start) || is.null(region_end)) {
      # No chrom column and no region: cannot validate — keep all rows.
    }
  }
  if (!is.null(region_start) && !is.null(region_end)) {
    df <- df[df$end >= region_start & df$start <= region_end, , drop = FALSE]
  }
  if (nrow(df) == 0) return(NULL)
  df
}


#' Normalize link inputs into a list of per-track data.frames
#'
#' Accepts file path(s), a data.frame, or a list of data.frames; each element
#' becomes one link track.
#'
#' @param link_files Link annotation file path(s), a data.frame, or a list of
#'   per-track data.frames.
#' @param chrom Optional chromosome name; data.frame inputs are filtered too.
#' @param region_start,region_end Optional region bounds (used with `chrom`)
#'   keeping only overlapping links.
#' @return A list of non-empty per-track data.frames.
#' @keywords internal
normalize_link_input <- function(link_files, chrom = NULL,
                                 region_start = NULL, region_end = NULL) {
  items <- if (is.character(link_files)) {
    lapply(link_files, read_link_annotations, chrom = chrom,
           region_start = region_start, region_end = region_end)
  } else if (is.data.frame(link_files)) {
    list(link_files)
  } else if (is.list(link_files)) {
    link_files
  } else {
    stop("link_files must be file path(s), a data.frame, or a list of ",
         "data.frames.")
  }
  # data.frame inputs are not filtered by the file reader — apply the same
  # region/chrom overlap semantics here.
  if (!is.null(chrom) || !is.null(region_start) || !is.null(region_end)) {
    items <- lapply(items, function(df) {
      if (is.null(df) || nrow(df) == 0) return(df)
      if (!is.null(chrom) && "chrom" %in% names(df)) {
        df <- df[as.character(df$chrom) == chrom, , drop = FALSE]
      }
      if (!is.null(region_start) && !is.null(region_end) &&
          all(c("start", "end") %in% names(df))) {
        df <- df[df$end >= region_start & df$start <= region_end, , drop = FALSE]
      }
      df
    })
  }
  items <- items[!vapply(items, function(x) is.null(x) || nrow(x) == 0,
                         logical(1))]
  if (length(items) == 0) stop("No link data provided.")
  items
}


#' Build normalized arc points for genomic links.
#'
#' geom_curve's apex height scales with x-span, so a fixed panel ylim clips
#' wide loops (the loop-rendering bug). We instead emit half-ellipse points
#' with a FIXED apex (`apex`) so every loop fits regardless of span.
#' `extra` rows are carried per-link (e.g. group/color columns) so callers can
#' facet/colour the resulting paths. Returns a data.frame with columns
#' x, y, .id plus any `extra` columns.
#' @param start,end Numeric vectors of link start/end x positions (equal
#'   length).
#' @param apex Apex height of each half-ellipse, as a fraction of the panel
#'   height; recycled to the number of links.
#' @param n Number of points approximating each arc.
#' @param extra Optional data.frame of per-link columns carried onto every arc
#'   point (e.g. group/colour).
#' @param orient Arc opening direction: \code{"down"} (default) draws the arc
#'   as an arch that opens downward (apex above the baseline, the current
#'   behaviour); \code{"up"} draws a valley that opens upward (apex below the
#'   anchor line).
make_link_arcs <- function(start, end, apex = 0.5, n = 60L, extra = NULL,
                           orient = "down") {
  if (length(start) == 0L || length(end) == 0L) {
    empty <- data.frame(x = numeric(0), y = numeric(0),
                        .id = integer(0), check.names = FALSE)
    if (!is.null(extra)) empty <- cbind(empty, extra[0, , drop = FALSE])
    return(empty)
  }
  stopifnot(length(start) == length(end))
  orient <- match.arg(orient, c("down", "up"))
  apex <- rep_len(apex, length(start))
  t <- seq(0, pi, length.out = n)
  n_l <- length(start)
  # Fully vectorised: one frame instead of one data.frame per link + rbind
  mid  <- (start + end) / 2
  half <- (end - start) / 2
  rep_t <- rep(t, n_l)
  ys <- rep(apex, each = n) * sin(rep_t)
  # "up" opens the arc upward: the ends sit on the anchor line, the apex
  # dips below it (ends at 0, middle at -apex), so the caller lifts by
  # +apex to keep the valley inside its row.
  if (orient == "up") ys <- -rep(apex, each = n) * sin(rep_t)
  out <- data.frame(
    x   = rep(mid, each = n) + rep(half, each = n) * cos(rep_t),
    y   = ys,
    .id = rep(seq_len(n_l), each = n),
    check.names = FALSE
  )
  if (!is.null(extra)) out <- cbind(out, extra[rep(seq_len(n_l), each = n), , drop = FALSE])
  out
}


#' Build stacked link-track data (arc points + labels)
#'
#' Each link file/data.frame becomes one track row, laid out exactly like BED
#' tracks: track \code{i} is centred at \code{(i - 1) * (1 + link_space) + 0.5}
#' and arcs rise within that row to \code{link_arc_height} (as a fraction of
#' the row height).
#' @param link_order Character vector of \code{link_labels} in desired
#'   top-to-bottom display order. \code{NULL} (default) keeps the input order.
#' @param link_arc_orient Arc opening direction: \code{"down"} (default,
#'   arch/bead shape) or \code{"up"} (valley). See \code{\link{make_link_arcs}}.
#' @keywords internal
build_link_track_data <- function(link_items, link_labels, link_color_col,
                                  link_arc_height, link_space,
                                  chrom = NULL, region_start = NULL,
                                  region_end = NULL,
                                  link_order = NULL, link_arc_orient = "down") {
  n <- length(link_items)
  if (is.null(link_labels)) {
    link_labels <- paste0("link", seq_len(n))
  }
  if (length(link_labels) != n) {
    stop("Length of link_labels must match the number of link tracks.")
  }
  link_arc_orient <- match.arg(link_arc_orient, c("down", "up"))

  # Top-to-bottom order override: tracks stack bottom-up (row i = 1 is the
  # lowest line), so place link_order[1] on the highest row (row n).
  if (!is.null(link_order)) {
    idx <- match(link_order, link_labels)
    if (anyNA(idx)) {
      stop("link_order names not present in link_labels: ",
           paste(link_order[is.na(idx)], collapse = ", "))
    }
    new_items <- vector("list", n)
    new_labels <- character(n)
    for (p in seq_along(link_order)) {
      r <- n - p + 1L
      new_items[[r]] <- link_items[[idx[p]]]
      new_labels[r]  <- link_labels[idx[p]]
    }
    link_items <- new_items
    link_labels <- new_labels
  }

  apex <- max(0.05, min(link_arc_height, 0.95))
  arcs <- list()
  has_value <- FALSE
  for (i in seq_len(n)) {
    df <- link_items[[i]]
    if (is.null(df) || nrow(df) == 0) next
    if (!all(c("start", "end") %in% names(df))) next
    # Clip anchor points to the visible region so a loop that only overlaps
    # the window draws its in-window portion, anchored on the region edge,
    # instead of spilling past the panel (the loop-overflow bug).
    if (!is.null(region_start) && !is.null(region_end)) {
      df$start <- pmax(df$start, region_start)
      df$end   <- pmin(df$end, region_end)
      df <- df[df$start < df$end, , drop = FALSE]
      if (nrow(df) == 0) next
    }
    # value column for signal/strength colour mapping (default "value")
    use_value <- !is.null(link_color_col) &&
      link_color_col %in% names(df) &&
      is.numeric(df[[link_color_col]])
    if (use_value) has_value <- TRUE
    extra <- if (use_value) df[, link_color_col, drop = FALSE] else NULL
    center <- (i - 1) * (1 + link_space) + 0.5
    arc_i <- make_link_arcs(df$start, df$end, apex = apex, extra = extra,
                            orient = link_arc_orient)
    # lift the normalized arc into this track's row: arc spans
    # [center - 0.5, center - 0.5 + apex] within a unit-height row. For an
    # upward valley the ends sit on the top of the band, so lift by +apex.
    arc_i$y <- arc_i$y + center - 0.5 +
      if (link_arc_orient == "up") apex else 0
    if (use_value) {
      names(arc_i)[names(arc_i) == link_color_col] <- "value"
    }
    arc_i$.track <- factor(link_labels[i], levels = link_labels)
    # .id must be globally unique across tracks: geom_path(group=.id) merges
    # same-id links from different rows into one path, which draws diagonal
    # connectors and (with a non-solid linetype) aborts because colour/width
    # then varies along the merged line. Offset each track's ids.
    arc_i$.id <- arc_i$.id + (i - 1L) * 100000L
    arcs[[length(arcs) + 1L]] <- arc_i
  }
  if (length(arcs) == 0) return(NULL)
  arc_df <- do.call(rbind, arcs)
  labels <- data.frame(
    x = min(arc_df$x) - 0.02 * max(diff(range(arc_df$x)), 1),
    y = (seq_len(n) - 1) * (1 + link_space) + 0.5,
    label = link_labels,
    stringsAsFactors = FALSE
  )
  list(arcs = arc_df, labels = labels, has_value = has_value,
       y_max = n * (1 + link_space))
}


#' Visualize genomic coordinate links as curved arcs
#'
#' Draws curved links (e.g. chromatin interactions, peak-to-gene connections)
#' between pairs of genomic coordinates. Inspired by  linkVis.
#'
#' Arcs are rendered as normalized half-ellipses with a fixed apex height
#' (\code{link_arc_height}) so loops of any span draw completely within the
#' panel — unlike \code{geom_curve}, whose arc height grows with x-span and
#' gets clipped. Each input file/data.frame becomes its own track row, so
#' multiple link sets stack with \code{link_space} gaps (mirroring
#' \code{bed_space} in \code{plot_bed()}).
#'
#' @param link_files Link data: file path(s), a data.frame with at minimum
#'   \code{start} and \code{end} columns, or a list of such data.frames. Plain
#'   BED5 files are supported — column 5 (score) becomes the \code{value}
#'   signal for colour mapping.
#' @param link_labels Character vector of track labels (default:
#'   \code{"link1"}, \code{"link2"}, ...).
#' @param link_colors Static colour per link track, recycled as needed. Only
#'   used when \code{link_color_col} has no numeric values to map.
#' @param link_color_col Column name holding a numeric signal/strength value
#'   for dynamic colour mapping (default: \code{"value"}; BED score is
#'   aliased automatically). Set to \code{NULL} to use static track colours.
#' @param link_palette Colours for the signal gradient when
#'   \code{link_color_col} is mapped: 2 values (low, high) or a vector used
#'   as gradientn stops (default: green-to-orange).
#' @param link_linewidth Link line width (default: 0.5).
#' @param link_linetype Link line type (default: \code{"solid"}).
#' @param link_arc_height Arc apex height as a fraction of a track row
#'   (default: 0.5). Larger = taller arcs. Clamped to stay visible.
#' @param link_space Vertical gap between link track rows (default: 0.2),
#'   analogous to \code{bw_space} in \code{plot_bigwig()}.
#' @param link_order Character vector of \code{link_labels} in desired
#'   top-to-bottom display order. \code{NULL} (default) keeps the input order.
#' @param link_arc_orient Arc opening direction: \code{"down"} (default,
#'   arch/bead shape) or \code{"up"} (valley). See \code{\link{make_link_arcs}}.
#' @param region Optional \code{"chr:start-end"} window; links overlapping it
#'   are kept (anchors clipped to the edges), everything else is dropped.
#'   \code{NULL} (default) draws the full span of every file — in
#'   \code{\link{plot_bigwig}} the shared \code{region} plays this role.
#'
#' @return A ggplot2 object.
#' @export
plot_link <- function(link_files = NULL,
                      link_labels = NULL,
                      link_colors = NULL,
                      link_color_col = "value",
                      link_palette = NULL,
                      link_linewidth = 0.5,
                      link_linetype = "solid",
                      link_arc_height = 0.5,
                      link_space = 0.2,
                      link_order = NULL,
                      link_arc_orient = "down",
                      region = NULL) {
  if (is.null(link_files) || length(link_files) == 0) {
    stop("No link data provided.")
  }
  chrom <- r_start <- r_end <- NULL
  if (!is.null(region)) {
    parsed <- parse_interval(region)
    if (is.null(parsed)) stop("Invalid region format. Use: chr:start-end")
    chrom <- parsed$chrom; r_start <- parsed$start; r_end <- parsed$end
  }
  items <- normalize_link_input(link_files, chrom = chrom,
                                region_start = r_start, region_end = r_end)
  n <- length(items)
  if (is.null(link_labels)) link_labels <- paste0("link", seq_len(n))
  if (length(link_labels) != n) {
    stop("Length of link_labels must match the number of link tracks.")
  }
  if (is.null(link_colors)) {
    link_colors <- palette_colors("Set1", n)
  }
  link_colors <- rep(link_colors, length.out = n)
  # Name colours by label so link_order can't scramble them (rows reorder
  # inside the builder; scale_color_manual matches by name).
  if (is.null(names(link_colors))) names(link_colors) <- link_labels

  tracks <- build_link_track_data(items, link_labels, link_color_col,
                                  link_arc_height, link_space,
                                  chrom = chrom,
                                  region_start = r_start, region_end = r_end,
                                  link_order = link_order,
                                  link_arc_orient = link_arc_orient)
  if (is.null(tracks)) stop("No link intervals in the data.")
  arcs <- tracks$arcs

  if (tracks$has_value) {
    p <- ggplot2::ggplot(arcs) +
      ggplot2::geom_path(
        ggplot2::aes(x = .data$x, y = .data$y,
                     group = .data$.id, color = .data$value),
        linewidth = link_linewidth, linetype = link_linetype
      )
  } else {
    p <- ggplot2::ggplot(arcs) +
      ggplot2::geom_path(
        ggplot2::aes(x = .data$x, y = .data$y,
                     group = .data$.id, color = .data$.track),
        linewidth = link_linewidth, linetype = link_linetype
      ) +
      ggplot2::scale_color_manual(values = link_colors, guide = "none")
  }

  # Colour scale for signal mapping
  if (tracks$has_value) {
    if (is.null(link_palette)) link_palette <- c("#339933", "#FF9900")
    if (length(link_palette) == 2) {
      p <- p + ggplot2::scale_color_gradient(
        low = link_palette[1], high = link_palette[2],
        name = link_color_col
      )
    } else {
      p <- p + ggplot2::scale_color_gradientn(
        colors = link_palette, name = link_color_col
      )
    }
  }

  p <- p +
    ggplot2::geom_text(
      data = tracks$labels,
      ggplot2::aes(x = .data$x, y = .data$y, label = .data$label),
      hjust = 1, vjust = 0.5, size = 3
    ) +
    ggplot2::coord_cartesian(expand = TRUE, clip = "off") +
    ggplot2::scale_y_continuous(limits = c(0, tracks$y_max), expand = c(0, 0)) +
    ggplot2::theme_bw(base_size = 10) +
    ggplot2::xlab("") + ggplot2::ylab("") +
    ggplot2::theme(
      axis.ticks.y      = ggplot2::element_blank(),
      axis.text.y       = ggplot2::element_blank(),
      panel.grid        = ggplot2::element_blank()
    )
  p
}
