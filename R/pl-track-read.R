
#' Read alignment track - read backbones and modification marks
#'
#' @importFrom ggplot2 aes geom_segment geom_point scale_color_manual


#' Pack reads to avoid overlaps (assign y-positions)
#'
#' @param read_df Data frame with read information (columns: start, end)
#' @return Data frame with added ypos column
#' @keywords internal
pack_reads <- function(read_df) {
  if (nrow(read_df) == 0) {
    read_df$ypos <- integer(0)
    return(read_df)
  }

  # Sort by start position for efficient packing
  read_df <- read_df[order(read_df$start), ]

  # Call C++ implementation
  read_df$ypos <- pack_reads_cpp(read_df$start, read_df$end)

  read_df
}


#' Resolve the read_flags keep-list into a lookup over SAM FLAG values
#'
#' `primary` means none of the duplicate/secondary/supplementary bits is set
#' (a QC-fail flag alone stays primary); the other three classes match their
#' bit independently, so a duplicate+secondary record is kept when either
#' class is listed.
#'
#' @param read_flags Character subset of "primary", "duplicate",
#'   "secondary", "supplementary"
#' @return Logical vector indexed by SAM FLAG + 1 (0x0..0xFFF); TRUE keeps
#'   the record
#' @keywords internal
read_flag_keep <- function(read_flags = "primary") {
  f <- 0:4095
  is_dup <- bitwAnd(f, 0x400L) != 0L
  is_sec <- bitwAnd(f, 0x100L) != 0L
  is_sup <- bitwAnd(f, 0x800L) != 0L
  keep <- rep(FALSE, length(f))
  if ("primary" %in% read_flags) keep <- keep | !(is_dup | is_sec | is_sup)
  if ("duplicate" %in% read_flags) keep <- keep | is_dup
  if ("secondary" %in% read_flags) keep <- keep | is_sec
  if ("supplementary" %in% read_flags) keep <- keep | is_sup
  keep
}


#' Pack read backbones into rows, merging mate alignments into fragments
#'
#' With `merge = TRUE`, alignment records sharing a query name first collapse
#' into one fragment spanning min(start)..max(end); packing assigns rows to
#' fragments and every record of a fragment inherits its fragment's row, so
#' a pair draws all its backbone lines on one row instead of two. With
#' `merge = FALSE` every alignment record packs on its own span.
#'
#' @param reads Read records with columns id, start, end
#' @param merge Merge same-name records into one fragment row
#' @return The reads frame with a 0-based ypos column, plus attributes
#'   `n_reads` (fragment count) and `n_rows` (row count)
#' @keywords internal
pack_fragments <- function(reads, merge = TRUE) {
  if (nrow(reads) == 0L) {
    reads$ypos <- integer(0)
    attr(reads, "n_reads") <- 0L
    attr(reads, "n_rows") <- 0L
    return(reads)
  }
  if (merge && anyDuplicated(reads$id)) {
    fstart <- tapply(reads$start, reads$id, min)
    fend <- tapply(reads$end, reads$id, max)
    frag <- data.frame(
      id = names(fstart), start = as.integer(fstart),
      end = as.integer(fend), stringsAsFactors = FALSE
    )
  } else {
    frag <- reads[, c("id", "start", "end"), drop = FALSE]
  }
  # pack_reads reorders by start, so map back through an index column (an id
  # match would collapse the unmerged records of one molecule onto one row)
  frag$.idx <- seq_len(nrow(frag))
  packed <- pack_reads(frag)
  if (merge && anyDuplicated(reads$id)) {
    reads$ypos <- packed$ypos[match(reads$id, packed$id)]
  } else {
    reads$ypos <- integer(nrow(reads))
    reads$ypos[packed$.idx] <- packed$ypos
  }
  attr(reads, "n_reads") <- nrow(packed)
  attr(reads, "n_rows") <- max(packed$ypos) + 1L
  reads
}


#' Add modification marks layer
#'
#' @param data Modification data (from read_mod_bam)
#' @param x Aesthetic mapping for x-axis
#' @param y Aesthetic mapping for y-axis
#' @param mod_colors Named vector of colors for modification types
#' @param color_by Colour source for the modified marks: \code{"mod"} (per
#'   modification type, using \code{mod_colors}) or \code{"sample"} (per
#'   sample, using \code{sample_colors}).
#' @param sample_colors Named vector of colors for samples, used when
#'   \code{color_by = \"sample\"}. Defaults to the sample palette.
#' @param shape Point shape for modified marks (default: circle = 16)
#' @param can_shape Point shape for canonical marks (default: circle = 16)
#' @param size Point size for modified marks
#' @param can_size Point size for canonical marks
#' @param alpha Transparency for modified marks
#' @param can_alpha Transparency for canonical marks
#' @param can_color Color for canonical marks
#' @param show_ambiguous Draw between-threshold ("ambiguous") marks as small
#'   gray dots (never used by statistics)
#' @param ambig_shape Shape for ambiguous marks (NULL = pch 19).
#' @param ambig_color Color for ambiguous marks
#' @param ambig_size Point size for ambiguous marks (NULL = can_size)
#' @param ambig_alpha Transparency for ambiguous marks
#' @return A ggplot2 layer object
#' @export
layer_mod_marks <- function(data, x = aes(x = pos), y = aes(y = yplot),
                            color_by = c("mod", "sample"),
                            mod_colors = MOD_COLORS, sample_colors = NULL,
                            shape = 19, can_shape = 1,
                            size = 1, can_size = 0.5,
                            alpha = 0.7, can_alpha = 0.3,
                            can_color = "#999999",
                            show_ambiguous = TRUE,
                            ambig_shape = NULL,
                            ambig_color = "#999999",
                            ambig_size = NULL, ambig_alpha = 0.5) {
  color_by <- match.arg(color_by)

  if (color_by == "sample" && !"sample" %in% names(data)) {
    stop("Data must contain 'sample' column when color_by = 'sample'.")
  }
  if (color_by == "mod" && !"mod_name" %in% names(data)) {
    stop("Data must contain 'mod_name' column when color_by = 'mod'.")
  }

  has_call <- "call" %in% names(data)

  if (!has_call) {
    # Legacy mode: all data treated as modified
    if (color_by == "mod") {
      data$mod_name <- factor(data$mod_name, levels = names(MOD_COLORS))
      return(list(
        ggplot2::geom_point(
          data = data,
          mapping = ggplot2::aes(x = pos, y = yplot, color = mod_name),
          shape = shape, size = size, alpha = alpha
        )
      ))
    } else {
      return(list(
        ggplot2::geom_point(
          data = data,
          mapping = ggplot2::aes(x = pos, y = yplot, color = sample),
          shape = shape, size = size, alpha = alpha
        )
      ))
    }
  }

  # Dual-threshold mode
  meth_mod <- data[data$call == "modified", ]
  meth_can <- data[data$call == "canonical", ]

  layers <- list()

  if (nrow(meth_mod) > 0) {
    if (color_by == "mod") {
      meth_mod$mod_name <- factor(meth_mod$mod_name, levels = names(MOD_COLORS))
      layers[[length(layers) + 1]] <- ggplot2::geom_point(
        data = meth_mod,
        mapping = ggplot2::aes(x = pos, y = yplot, color = mod_name),
        shape = shape, size = size, alpha = alpha
      )
    } else {
      layers[[length(layers) + 1]] <- ggplot2::geom_point(
        data = meth_mod,
        mapping = ggplot2::aes(x = pos, y = yplot, color = sample),
        shape = shape, size = size, alpha = alpha
      )
    }
  }

  if (nrow(meth_can) > 0) {
    layers[[length(layers) + 1]] <- ggplot2::geom_point(
      data = meth_can,
      mapping = ggplot2::aes(x = pos, y = yplot),
      shape = can_shape, size = can_size, alpha = can_alpha, color = can_color
    )
  }

  if (show_ambiguous) {
    meth_amb <- data[data$call == "ambiguous", ]
    if (nrow(meth_amb) > 0) {
      layers[[length(layers) + 1]] <- ggplot2::geom_point(
        data = meth_amb,
        mapping = ggplot2::aes(x = pos, y = yplot),
        shape = ambig_shape %||% 19, size = ambig_size %||% can_size,
        alpha = ambig_alpha,
        color = ambig_color
      )
    }
  }

  layers
}


#' Add read segment layer
#'
#' @param data Read data with columns: id, start, end, ypos, sample
#' @param color Color for read segments
#' @param linewidth Line width
#' @param alpha Transparency
#' @param linetype Read backbone line type (`"solid"`, `"dashed"`, `"dotted"`,
#'   `"dotdash"`, `"longdash"`, `"twodash"`).
#' @return A ggplot2 layer object
#' @export
layer_read_segments <- function(data, color = "#374151",
                                linewidth = 0.6, alpha = 0.4,
                                linetype = "solid") {
  if (!all(c("start", "end", "yplot") %in% names(data))) {
    stop("Data must contain 'start', 'end', 'yplot' columns")
  }

  ggplot2::geom_segment(
    data = data,
    mapping = aes(x = start, xend = end, y = yplot, yend = yplot),
    color = color, linewidth = linewidth, alpha = alpha,
    linetype = linetype
  )
}


#' Prepare data for per-read visualization
#'
#' @param mod_data Modification data from read_mod_bam()
#' @param chrom Chromosome name
#' @param start Region start
#' @param end Region end
#' @param max_reads Maximum reads to display (NULL = all)
#' @param sample_label Sample label for coloring
#' @return List with prepared data: reads, mods, n_reads, n_rows
#' @export
prepare_per_read_data <- function(mod_data, chrom, start, end,
                                  max_reads = NULL, sample_label = "sample") {
  if (!is.data.frame(mod_data) || nrow(mod_data) == 0) {
    return(list(
      reads = data.frame(), mods = data.frame(),
      n_reads = 0, n_rows = 0
    ))
  }

  reads <- mod_data[mod_data$chr == chrom &
    mod_data$pos >= start & mod_data$pos <= end, ]

  if (nrow(reads) == 0) {
    return(list(
      reads = data.frame(), mods = data.frame(),
      n_reads = 0, n_rows = 0
    ))
  }

  call_col <- if ("call" %in% names(reads)) reads$call else rep("modified", nrow(reads))

  prepare_per_read_data_cpp(
    reads$read_id, reads$pos, reads$strand,
    call_col, reads$mod_name, reads$probability,
    if (is.null(max_reads)) -1L else as.integer(max_reads)
  )
}
