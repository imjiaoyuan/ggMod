
# Coverage track - binned read depth and frequency curves
#
# ggplot2 imports are maintained in NAMESPACE.


#' Add frequency track layer
#'
#' @param data Frequency data with columns: pos, freq, sample
#' @param ymin Y-axis minimum for frequency scaling
#' @param ymax Y-axis maximum for frequency scaling
#' @param y_offset Y-position offset for the track
#' @param track_height Height of the frequency track
#' @param line_color Line color
#' @param fill_color Fill color under the line
#' @return A list of ggplot2 layers, added to a plot with +.
#' @export
layer_frequency_track <- function(data, ymin = 0, ymax = 1,
                                  y_offset = 0, track_height = 1,
                                  line_color = "#E41A1C", fill_color = NA) {
  # Scale frequency to track height (guard against zero denominator)
  denom <- max(ymax - ymin, 0.001)
  data$scaled_y <- y_offset + (data$freq - ymin) / denom * track_height

  layers <- list(
    ggplot2::geom_line(
      data = data, mapping = aes(x = pos, y = scaled_y),
      color = line_color, linewidth = 0.5
    )
  )

  if (!is.na(fill_color)) {
    layers[[length(layers) + 1]] <-
      ggplot2::geom_area(
        data = data, mapping = aes(x = pos, y = scaled_y),
        fill = fill_color, alpha = 0.3
      )
  }

  layers
}


#' Add coverage track layer
#'
#' @param coverage_data data.frame with pos, count columns
#' @param y_base Base y-position
#' @param y_height Maximum y-height
#' @param fill_color Fill color
#' @param alpha Transparency
#' @return A list of ggplot2 layer objects
#' @export
layer_coverage <- function(coverage_data, y_base = 0, y_height = 1,
                           fill_color = "#440154", alpha = 0.4) {
  if (nrow(coverage_data) == 0) {
    return(list(ggplot2::geom_blank()))
  }

  cov_data <- coverage_data
  cov_data$yplot <- y_base +
    (cov_data$count / max(cov_data$count, 1)) * y_height

  list(
    ggplot2::geom_area(
      data = cov_data,
      mapping = ggplot2::aes(x = .data$pos, y = .data$yplot),
      fill = fill_color, alpha = alpha
    ),
    ggplot2::geom_line(
      data = cov_data,
      mapping = ggplot2::aes(x = .data$pos, y = .data$yplot),
      color = fill_color, linewidth = 0.3
    )
  )
}


#' Create frequency binned data
#'
#' @param mod_data Modification data from read_mod_bam()
#' @param start Region start
#' @param end Region end
#' @param bin_width Bin width in base pairs
#' @param min_reads Minimum reads per bin (default: 1)
#' @return A data.frame with pos (bin centre), freq (calls per distinct read
#'   in the bin), n_reads, genomic_pos (alias of pos), meth_frac (modified /
#'   all provided calls) and sample. Exclude ambiguous calls when a
#'   modified/(modified + canonical) denominator is required.
#' @export
create_frequency_data <- function(mod_data, start, end, bin_width = 100, min_reads = 1) {
  if (!is.data.frame(mod_data) || nrow(mod_data) == 0) {
    return(data.frame(
      pos = numeric(0), freq = numeric(0), n_reads = integer(0),
      genomic_pos = numeric(0), meth_frac = numeric(0),
      sample = character(0),
      stringsAsFactors = FALSE
    ))
  }
  cfd <- bin_frequency_cpp(mod_data$pos, mod_data$read_id, start, end, bin_width, min_reads)
  # Extra columns consumed by the smoothed-methylation layer API:
  # genomic_pos (alias of the bin centre) and meth_frac (modified-fraction per
  # bin, computed from the call column) so layer_smoothed_frequency /
  # layer_smoothed_heatmap work directly off this prepared frame.
  cfd$genomic_pos <- cfd$pos
  cfd$meth_frac <- .bin_meth_frac(mod_data, start, bin_width, cfd$pos)
  cfd$sample <- if ("sample" %in% names(mod_data)) mod_data$sample[1L] else "sample"
  cfd
}

# Per-bin modified fraction (modified calls / total calls), aligned to bin
# centres. Mirrors the binning in C_bin_frequency so values line up with cfd$pos.
.bin_meth_frac <- function(mod_data, start, bin_width, bin_centres) {
  pos <- mod_data$pos
  call <- mod_data$call
  n_out <- length(bin_centres)
  if (is.null(call) || length(pos) == 0) return(rep(NA_real_, n_out))
  bin <- (pos - start) %/% bin_width
  ok <- !is.na(pos) & !is.na(bin)
  b <- bin[ok]
  c <- call[ok]
  sums <- rowsum(as.integer(c == "modified"), b)[, 1]
  tots <- rowsum(rep(1L, length(b)), b)[, 1]
  frac <- sums / pmax(tots, 1L)
  lookup <- stats::setNames(frac, names(sums))
  unname(lookup[as.character((bin_centres - start) %/% bin_width)])
}
