#' Plot modification score distributions
#'
#' Density plot of per-read modification probabilities across samples,
#' with vertical threshold lines for modified/canonical classification.
#'
#' @section Data input:
#' @param bam_paths Character vector of BAM file paths
#' @param mods Character vector of modification types to include (e.g., "5mC")
#' @param n_sample Approximate number of modification calls to sample per BAM
#' @param labels Sample labels (default: basename of BAM paths)
#' @param colors Sample colors (default: automatic palette)
#' @param palette Color palette name (default: "tab10")
#'
#' @section Thresholds:
#' @param meth_thresh Modified base probability threshold (default: 0.8)
#' @param can_thresh Canonical base probability threshold (default: 0.8)
#'
#' @section Display:
#' @param xmin Optional x-axis lower limit
#' @param xmax Optional x-axis upper limit
#' @param width Plot width in inches (default: 8)
#' @param height Plot height in inches (default: 5)
#'
#' @return A ggplot object with attributes \code{width} and \code{height}
#' @seealso [plot_locus()], [read_mod_bam()]
#' @export
plot_scoredist <- function(bam_paths, mods = NULL, meth_thresh = 0.8,
                           can_thresh = 0.8, n_sample = 1e5,
                           labels = NULL, colors = NULL,
                           palette = "tab10",
                           xmin = NULL, xmax = NULL,
                           width = 8, height = 5) {
  labels <- labels %||% default_labels(bam_paths)

  if (is.null(colors)) colors <- palette_colors(palette, length(bam_paths))

  # Sample modification probabilities from each BAM
  all_scores <- list()
  for (s in seq_along(bam_paths)) {
    message(sprintf("[%d/%d] %s", s, length(bam_paths), labels[s]))
    # keep_ambiguous = TRUE to capture ALL probability values
    md <- read_mod_bam(bam_paths[s],
      max_reads = n_sample,
      meth_thresh = meth_thresh, can_thresh = can_thresh,
      keep_ambiguous = TRUE, verbose = FALSE
    )
    if (nrow(md) == 0) {
      warning("No modification data found in: ", bam_paths[s])
      next
    }
    if (!is.null(mods)) md <- md[md$mod_name %in% mods, , drop = FALSE]
    if (nrow(md) == 0) next

    all_scores[[length(all_scores) + 1]] <- data.frame(
      probability = md$probability,
      sample = labels[s],
      stringsAsFactors = FALSE,
      row.names = NULL
    )
  }

  if (length(all_scores) == 0) stop("No modification data found in any BAM")

  plot_data <- do.call(rbind, all_scores)

  xlim <- c(
    if (!is.null(xmin)) xmin else 0,
    if (!is.null(xmax)) xmax else 1
  )

  p <- ggplot2::ggplot(
    plot_data,
    ggplot2::aes(x = .data$probability, color = .data$sample)
  ) +
    ggplot2::geom_density(linewidth = 1, bounds = xlim) +
    ggplot2::geom_vline(
      xintercept = meth_thresh,
      linetype = "dashed", color = "#333333", linewidth = 0.4
    ) +
    ggplot2::geom_vline(
      xintercept = 1 - can_thresh,
      linetype = "dashed", color = "#333333", linewidth = 0.4
    ) +
    ggplot2::scale_color_manual(values = setNames(colors, labels)) +
    ggplot2::coord_cartesian(xlim = xlim) +
    ggplot2::labs(
      x = "Modification probability", y = "Density",
      caption = sprintf(
        "Dashed lines: meth_thresh=%.2f, can_thresh=%.2f",
        meth_thresh, can_thresh
      )
    ) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      legend.position = "bottom",
      legend.title = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank()
    )

  attr(p, "width") <- width
  attr(p, "height") <- height
  p
}


