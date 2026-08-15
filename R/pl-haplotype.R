#' Haplotype methylation comparison scatter
#'
#' Compares methylation fractions between two haplotypes (e.g. maternal vs
#' paternal) across genomic intervals. Each point is one interval; the diagonal
#' marks no allele-specific methylation (ASM). Intervals with large differences
#' are highlighted as candidate ASM sites.
#'
#' @section Data input:
#' @param segmeth_a data.frame from `run_segmeth()` for haplotype 1.
#' @param segmeth_b data.frame from `run_segmeth()` for haplotype 2.
#' @param label_a X-axis label for haplotype 1 (default: `"Haplotype 1"`).
#' @param label_b Y-axis label for haplotype 2 (default: `"Haplotype 2"`).
#' @param mod Mod type to compare. `NULL` uses first mod found in both.
#' @param min_calls Minimum total calls per interval in both haplotypes.
#'
#' @section ASM calling:
#' @param highlight_asm Highlight intervals with |diff| > asm_threshold.
#' @param asm_threshold Methylation difference threshold for ASM calling.
#'
#' @section Display:
#' @param palette Color palette name.
#' @param alpha Point transparency.
#' @param size Point size.
#' @param width Plot width in inches.
#' @param height Plot height in inches.
#'
#' @return A ggplot object with attributes `width` and `height`.
#' @seealso [run_segmeth()], [plot_scatter()]
#' @export
plot_haplotype <- function(
  segmeth_a, segmeth_b,
  label_a = "Haplotype 1", label_b = "Haplotype 2",
  mod = NULL, min_calls = 10,
  highlight_asm = TRUE, asm_threshold = 0.3,
  palette = "Set1", alpha = 0.5, size = 1.5,
  width = 8, height = 7
) {
  dfA <- as.data.frame(segmeth_a)
  dfB <- as.data.frame(segmeth_b)
  if (nrow(dfA) == 0) stop("Empty segmeth_a data")
  if (nrow(dfB) == 0) stop("Empty segmeth_b data")

  col_info_a <- parse_segmeth_cols(names(dfA))
  col_info_b <- parse_segmeth_cols(names(dfB))

  # Find common mod
  common_mods <- intersect(col_info_a$mods, col_info_b$mods)
  if (length(common_mods) == 0) stop("No common mod types between the two datasets")
  m <- if (!is.null(mod)) mod else common_mods[1]
  if (!m %in% common_mods) stop("Mod '", m, "' not found in both datasets")

  # Find common samples (use first sample from each)
  sA <- col_info_a$samples[1]
  sB <- col_info_b$samples[1]
  message("Haplotypes: ", sA, " (HP1) vs ", sB, " (HP2), mod = ", m)

  # Merge by seg_id
  cols_keep <- c("seg_id", "seg_name", "seg_chrom", "seg_start", "seg_end")
  cols_keep <- intersect(cols_keep, names(dfA))

  fracA_col <- paste0(sA, "_", m, "_methfrac")
  methA_col <- paste0(sA, "_", m, "_meth_calls")
  unmethA_col <- paste0(sA, "_", m, "_unmeth_calls")
  fracB_col <- paste0(sB, "_", m, "_methfrac")
  methB_col <- paste0(sB, "_", m, "_meth_calls")
  unmethB_col <- paste0(sB, "_", m, "_unmeth_calls")

  reqA <- c(cols_keep, fracA_col, methA_col, unmethA_col)
  reqB <- c(cols_keep, fracB_col, methB_col, unmethB_col)
  missingA <- setdiff(reqA, names(dfA))
  missingB <- setdiff(reqB, names(dfB))
  if (length(missingA) > 0) stop("Missing columns in segmeth_a: ", paste(missingA, collapse = ", "))
  if (length(missingB) > 0) stop("Missing columns in segmeth_b: ", paste(missingB, collapse = ", "))

  subA <- dfA[, reqA]; names(subA)[names(subA) == fracA_col] <- "meth_A"
  names(subA)[names(subA) == methA_col] <- "meth_calls_A"
  names(subA)[names(subA) == unmethA_col] <- "unmeth_calls_A"
  subB <- dfB[, reqB]; names(subB)[names(subB) == fracB_col] <- "meth_B"
  names(subB)[names(subB) == methB_col] <- "meth_calls_B"
  names(subB)[names(subB) == unmethB_col] <- "unmeth_calls_B"

  merged <- merge(subA, subB, by = "seg_id", suffixes = c("_A", "_B"))
  if (nrow(merged) == 0) stop("No matching seg_ids between the two datasets")

  totalA <- merged$meth_calls_A + merged$unmeth_calls_A
  totalB <- merged$meth_calls_B + merged$unmeth_calls_B
  keep <- !is.na(totalA) & totalA >= min_calls & !is.na(merged$meth_A) &
          !is.na(totalB) & totalB >= min_calls & !is.na(merged$meth_B)
  merged <- merged[keep, ]
  if (nrow(merged) == 0) stop("No intervals pass min_calls filter")

  # ASM flag
  merged$diff <- merged$meth_A - merged$meth_B
  merged$asm <- ifelse(abs(merged$diff) > asm_threshold, "ASM", "No ASM")

  title_label <- paste(m, ":", label_a, "vs", label_b)
  pal_colors <- palette_colors(palette, 2)

  p <- ggplot2::ggplot(merged, ggplot2::aes(x = .data$meth_A, y = .data$meth_B)) +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed",
      color = "#9CA3AF", linewidth = 0.4) +
    ggplot2::xlim(0, 1) + ggplot2::ylim(0, 1) +
    ggplot2::coord_fixed() +
    ggplot2::labs(
      x = paste("Methylation -", label_a),
      y = paste("Methylation -", label_b),
      title = title_label
    ) +
    theme_nanopre(base_size = 10) +
    ggplot2::theme(
      panel.grid.major = ggplot2::element_line(color = "#F3F4F6", linewidth = 0.2),
      legend.position = "inside",
      legend.position.inside = c(0.88, 0.12),
      legend.background = ggplot2::element_rect(fill = adjustcolor("white", alpha.f = 0.7), color = NA)
    )

  if (highlight_asm) {
    p <- p +
      ggplot2::geom_point(ggplot2::aes(color = .data$asm),
        alpha = alpha, size = size) +
      ggplot2::scale_color_manual(
        values = c("ASM" = pal_colors[1], "No ASM" = "#B0BEC5"),
        name = NULL
      )
  } else {
    p <- p + ggplot2::geom_point(alpha = alpha, size = size, color = pal_colors[1])
  }

  if (nrow(merged) >= 10) {
    p <- p + ggplot2::geom_smooth(method = "loess", se = TRUE,
      color = "#374151", fill = "#9CA3AF", alpha = 0.2,
      linewidth = 0.5, formula = y ~ x)
  }

  attr(p, "width")  <- width
  attr(p, "height") <- height
  p
}


