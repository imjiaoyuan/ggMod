#' Visualize BED intervals as stacked tracks
#'
#' Reads one or more BED files and renders them as horizontal track rows.
#' Each BED file becomes a separate track. Inspired by  bedVis.
#'
#' @param bd_files Character vector of paths to BED files.
#' @param chr Chromosome name (e.g. \code{"chr10"}).
#' @param region_min Region start (1-based). NULL for all.
#' @param region_max Region end (1-based). NULL for all.
#' @param track_width Track height as fraction (default: 0.1).
#' @param collapse If TRUE, collapse all intervals onto a single row.
#' @param fill Character vector of fill colours for tracks.
#' @param show_legend Show fill colour legend.
#' @param add_label If TRUE, add peak name labels.
#' @param label_column Column name for peak labels.
#' @param label_vjust Vertical adjustment for labels.
#'
#' @return A ggplot2 object.
#' @export
plot_bed <- function(bd_files = NULL,
                   chr = NULL,
                   region_min = NULL,
                   region_max = NULL,
                   track_width = 0.1,
                   collapse = FALSE,
                   fill = NULL,
                   show_legend = TRUE,
                   add_label = FALSE,
                   label_column = NULL,
                   label_vjust = 0.1) {
  if (is.null(bd_files) || length(bd_files) == 0) {
    stop("No BED files provided.")
  }

  # Read all BED files
  bd_list <- lapply(seq_along(bd_files), function(x) {
    tmp <- read_bed_annotations(bd_files[x])
    if (is.null(tmp) || nrow(tmp) == 0) return(NULL)
    tmp <- as.data.frame(tmp)
    # Extract sample name from file path
    sname <- sub("\\.bed$", "", sub("\\.BED$", "", basename(bd_files[x])))
    tmp$fileName <- sname
    tmp$sn <- x
    tmp
  })
  bd_list <- bd_list[!vapply(bd_list, is.null, logical(1))]
  if (length(bd_list) == 0) stop("No data found in BED files.")

  bd_data <- do.call(rbind, bd_list)

  # Filter by region
  if (!is.null(region_min) && !is.null(region_max) && !is.null(chr)) {
    if ("seqnames" %in% names(bd_data)) {
      bd_data <- bd_data[bd_data$seqnames == chr, , drop = FALSE]
    }
    # Use overlap semantics (not strict containment) — partial overlaps are
    # visible in the rendered region and should not be silently dropped.
    bd_data <- bd_data[bd_data$end >= region_min & bd_data$start <= region_max, , drop = FALSE]
  } else if (!is.null(chr)) {
    if ("seqnames" %in% names(bd_data)) {
      bd_data <- bd_data[bd_data$seqnames == chr, , drop = FALSE]
    }
  }

  if (nrow(bd_data) == 0) stop("No intervals in specified region.")

  # Collapse to single track
  if (collapse) {
    bd_data$sn <- 1
  }

  # Compute y positions
  bd_data$ymin <- bd_data$sn - track_width
  bd_data$ymax <- bd_data$sn + track_width

  p <- ggplot2::ggplot(bd_data) +
    ggplot2::geom_rect(
      ggplot2::aes(xmin = .data$start, xmax = .data$end,
                   ymin = .data$ymin, ymax = .data$ymax,
                   fill = .data$fileName),
      show.legend = show_legend
    ) +
    ggplot2::theme_bw(base_size = 14) +
    ggplot2::theme(
      panel.grid   = ggplot2::element_blank(),
      axis.text    = ggplot2::element_blank(),
      axis.ticks   = ggplot2::element_blank(),
      axis.title   = ggplot2::element_blank()
    ) +
    ggplot2::guides(fill = ggplot2::guide_legend(title = ""))

  if (!is.null(fill)) {
    p <- p + ggplot2::scale_fill_manual(values = fill)
  }

  # Add peak labels
  if (add_label && !is.null(label_column) && label_column %in% names(bd_data)) {
    p <- p + ggplot2::geom_text(
      ggplot2::aes(x = (.data$start + .data$end) / 2,
                   y = .data$ymin - label_vjust,
                   label = .data[[label_column]]),
      check_overlap = TRUE
    )
  }

  p
}
