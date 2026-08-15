#' Plot modification frequency per chromosome
#'
#' @param mod_data data.frame from read_mod_bam()
#' @param top_n Number of top chromosomes to show
#' @return A ggplot object
#' @export
plot_mod_frequency <- function(mod_data, top_n = NULL) {
  df <- as.data.frame(mod_data)

  if (!is.null(top_n)) {
    chr_counts <- sort(table(df$chr), decreasing = TRUE)
    top_chrs <- names(chr_counts)[seq_len(min(top_n, length(chr_counts)))]
    df <- df[df$chr %in% top_chrs, ]
  }

  df$chr <- chrom_factor(df$chr)
  df$mod_name <- factor(df$mod_name,
    levels = intersect(names(MOD_COLORS), unique(df$mod_name))
  )

  mod_colors <- MOD_COLORS[levels(df$mod_name)]

  p <- ggplot(df, aes(x = chr, fill = mod_name)) +
    geom_bar(position = "stack", width = 0.7, alpha = 0.9, color = NA) +
    scale_fill_manual(values = mod_colors) +
    labs(x = "Chromosome", y = "Modification sites") +
    theme_chrom()

  p
}


#' Plot modification probability distributions
#'
#' @param mod_data data.frame from read_mod_bam()
#' @param separate If TRUE, use separate facets per modification type
#' @return A ggplot object
#' @export
plot_mod_density <- function(mod_data, separate = TRUE) {
  df <- as.data.frame(mod_data)
  df$mod_name <- factor(df$mod_name,
    levels = intersect(names(MOD_COLORS), unique(df$mod_name))
  )

  mod_colors <- MOD_COLORS[levels(df$mod_name)]

  p <- ggplot(df, aes(x = probability, fill = mod_name, color = mod_name))

  if (separate) {
    p <- p +
      geom_density(alpha = 0.3, linewidth = 0.7) +
      facet_wrap(~mod_name, scales = "free_y", ncol = 2) +
      scale_fill_manual(values = mod_colors, guide = "none") +
      scale_color_manual(values = mod_colors, guide = "none")
  } else {
    p <- p +
      geom_density(alpha = 0.3, linewidth = 0.7) +
      scale_fill_manual(values = mod_colors) +
      scale_color_manual(values = mod_colors)
  }

  p <- p +
    geom_vline(
      xintercept = 0.5, linetype = "dashed", color = "#9CA3AF",
      linewidth = 0.4
    ) +
    labs(x = "Modification probability", y = "Density") +
    theme_nanopre() +
    coord_cartesian(xlim = c(0, 1))

  p
}


#' Plot modification type composition
#'
#' @param mod_data data.frame from read_mod_bam()
#' @return A ggplot object
#' @export
plot_mod_composition <- function(mod_data) {
  df <- as.data.frame(mod_data)

  counts <- sort(table(df$mod_name), decreasing = TRUE)
  comp <- data.frame(
    mod_name = factor(names(counts), levels = names(counts)),
    count = as.integer(counts),
    fraction = as.numeric(counts / sum(counts)),
    stringsAsFactors = FALSE
  )

  comp$ymax <- cumsum(comp$fraction)
  comp$ymin <- c(0, comp$ymax[-length(comp$ymax)])
  comp$label_pos <- (comp$ymin + comp$ymax) / 2

  mod_colors <- MOD_COLORS[as.character(comp$mod_name)]
  mod_colors[is.na(mod_colors)] <- "#999999"

  p <- ggplot(comp, aes(
    ymin = ymin, ymax = ymax, xmin = 3, xmax = 4,
    fill = mod_name
  )) +
    geom_rect(color = "white", linewidth = 1) +
    geom_text(
      aes(
        x = 2.4, y = label_pos,
        label = paste0(mod_name, "\n", paste0(round(fraction * 100, 1), "%"))
      ),
      size = 3.5, color = "#374151"
    ) +
    coord_polar(theta = "y") +
    xlim(1.5, 4.8) +
    scale_fill_manual(values = mod_colors, guide = "none") +
    theme_void() +
    theme(
      plot.margin = margin(10, 10, 10, 10)
    )

  p
}


#' Plot modification landscape across chromosomes
#'
#' @param mod_data data.frame from read_mod_bam()
#' @param bin_width Bin width for position aggregation (default: 100kb)
#' @param chroms Chromosomes to include (NULL = all)
#' @return A ggplot object
#' @export
plot_mod_landscape <- function(mod_data, bin_width = 1e5, chroms = NULL) {
  df <- as.data.frame(mod_data)

  if (!is.null(chroms)) {
    df <- df[df$chr %in% chroms, ]
  }

  df$mod_name <- factor(df$mod_name,
    levels = intersect(names(MOD_COLORS), unique(df$mod_name))
  )

  counts <- aggregate_mod_counts_cpp(
    chr      = df$chr,
    pos      = df$pos,
    mod_name = as.character(df$mod_name),
    bin_width = as.integer(bin_width)
  )
  counts$chr <- chrom_factor(counts$chr)
  counts$pos_mb <- counts$pos / 1e6
  names(counts)[names(counts) == "n_calls"] <- "count"

  mod_colors <- MOD_COLORS[levels(df$mod_name)]

  p <- ggplot(counts, aes(x = pos_mb, y = count, color = mod_name)) +
    geom_line(linewidth = 0.3, alpha = 0.6) +
    geom_point(size = 0.3, alpha = 0.3) +
    facet_grid(mod_name ~ chr, scales = "free") +
    scale_color_manual(values = mod_colors, guide = "none") +
    scale_y_continuous(expand = c(0, 0)) +
    labs(
      x = "Genomic position (Mb)",
      y = paste0("Sites per ", format(bin_width, big.mark = ","), " bp")
    ) +
    theme_nanopre(base_size = 10) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = rel(0.7)),
      strip.text.x = element_text(size = rel(0.7)),
      strip.text.y = element_text(size = rel(0.85))
    )

  p
}


#' Plot modification track for a genomic region
#'
#' @param mod_data data.frame from read_mod_bam()
#' @param chrom Chromosome to plot
#' @param start Start position
#' @param end End position
#' @param bin_width Bin width for aggregation (default: 200bp)
#' @param smooth_method Smoothing method: "loess" or "none"
#' @param smooth_span Span for loess smoothing (default: 0.1)
#' @return A ggplot object
#' @export
plot_genome_track <- function(mod_data, chrom, start = NULL, end = NULL,
                              bin_width = 200, smooth_method = c("loess", "none"),
                              smooth_span = 0.1) {
  smooth_method <- match.arg(smooth_method)

  df <- mod_data[mod_data$chr == chrom, ]
  if (nrow(df) == 0) stop("No data for chromosome: ", chrom)

  if (is.null(start) || is.na(start)) start <- min(df$pos, na.rm = TRUE)
  if (is.null(end) || is.na(end)) end <- max(df$pos, na.rm = TRUE)

  df <- df[!is.na(df$pos) & df$pos >= start & df$pos <= end, ]
  if (nrow(df) == 0) stop("No data in specified region")

  df$mod_name <- factor(df$mod_name,
    levels = intersect(names(MOD_COLORS), unique(df$mod_name))
  )

  counts <- aggregate_mod_counts_cpp(
    pos       = df$pos,
    mod_name  = as.character(df$mod_name),
    bin_width = as.integer(bin_width)
  )
  counts$pos_mb <- counts$pos / 1e6
  names(counts)[names(counts) == "n_calls"] <- "n_mod"
  names(counts)[names(counts) == "total_calls"] <- "total"
  counts$freq <- counts$n_mod / counts$total
  counts <- counts[counts$n_mod > 0, ]

  mod_colors <- MOD_COLORS[levels(df$mod_name)]

  p <- ggplot(counts, aes(x = pos_mb, y = freq, color = mod_name))

  if (smooth_method == "loess" && nrow(counts) > 20) {
    p <- p + geom_smooth(
      method = "loess", span = smooth_span,
      se = FALSE, linewidth = 0.8, alpha = 0.85
    )
  } else {
    p <- p + geom_line(linewidth = 0.4, alpha = 0.7)
  }

  p <- p +
    geom_point(size = 0.3, alpha = 0.3) +
    scale_color_manual(values = mod_colors) +
    scale_y_continuous(
      limits = c(0, NA), expand = c(0, 0.02),
      labels = function(x) paste0(round(x * 100), "%")
    ) +
    labs(
      x = paste0(chrom, " (Mb)"),
      y = "Modification frequency",
      color = NULL
    ) +
    theme_nanopre() +
    theme(legend.position = "right")

  p
}


#' Plot global modification profile along reads
#'
#' @param mod_data data.frame from read_mod_bam()
#' @param n_bins Number of relative position bins
#' @return A ggplot object
#' @export
plot_metagene <- function(mod_data, n_bins = 50) {
  df <- as.data.frame(mod_data)
  df$mod_name <- factor(df$mod_name,
    levels = intersect(names(MOD_COLORS), unique(df$mod_name))
  )

  read_ends <- stats::aggregate(read_pos ~ read_id, data = df, max)
  names(read_ends)[2] <- "read_len"
  df <- merge(df, read_ends, by = "read_id")
  df$rel_pos <- df$read_pos / df$read_len
  df$rel_bin <- floor(df$rel_pos * n_bins) / n_bins

  # Single aggregation pass: compute mean and SE together
  meta <- stats::aggregate(probability ~ rel_bin + mod_name, data = df,
    FUN = function(x) c(mean = mean(x, na.rm = TRUE),
                        se = stats::sd(x, na.rm = TRUE) /
                          sqrt(max(1, sum(!is.na(x))))))
  meta <- do.call(data.frame, meta)
  names(meta)[names(meta) == "probability.mean"] <- "probability"
  names(meta)[names(meta) == "probability.se"] <- "se"

  mod_colors <- MOD_COLORS[levels(df$mod_name)]

  p <- ggplot(meta, aes(
    x = rel_bin, y = probability, color = mod_name,
    fill = mod_name
  )) +
    geom_ribbon(
      aes(
        ymin = pmax(0, probability - se),
        ymax = pmin(1, probability + se)
      ),
      alpha = 0.15, color = NA
    ) +
    geom_line(linewidth = 0.8) +
    scale_color_manual(values = mod_colors) +
    scale_fill_manual(values = mod_colors, guide = "none") +
    scale_x_continuous(labels = function(x) paste0(round(x * 100), "%")) +
    scale_y_continuous(limits = c(0, NA), labels = function(x) paste0(round(x * 100), "%")) +
    labs(
      x = "Relative position along read (5' to 3')",
      y = "Mean modification probability"
    ) +
    theme_nanopre()

  p
}


#' Plot modification co-occurrence per read
#'
#' @param mod_data data.frame from read_mod_bam()
#' @return A ggplot object
#' @export
plot_cooccurrence <- function(mod_data) {
  df <- as.data.frame(mod_data)

  cooccur <- cooccurrence_counts_cpp(
    as.character(df$read_id), as.character(df$mod_name)
  )

  total_reads <- length(unique(df$read_id))

  p <- ggplot(cooccur, aes(x = factor(n_types), y = n_reads)) +
    geom_col(fill = "#56B4E9", alpha = 0.85, width = 0.6) +
    geom_text(
      aes(label = paste0(
        format(n_reads, big.mark = ","), " (",
        round(fraction * 100, 1), "%)"
      )),
      vjust = -0.5, size = 3, color = "#374151"
    ) +
    scale_y_continuous(
      expand = expansion(mult = c(0, 0.2)),
      limits = c(0, max(cooccur$n_reads) * 1.15)
    ) +
    labs(
      x = "Number of modification types per read",
      y = "Number of reads"
    ) +
    theme_nanopre()

  p
}


#' Sample correlation heatmap from segmeth data
#'
#' Computes pairwise Pearson or Spearman correlations between samples using
#' per-interval methylation fractions, then renders a correlation heatmap.
#' Useful for QC: biological replicates should cluster together.
#'
#' @param segmeth_data data.frame from `run_segmeth()`.
#' @param mod Mod type to use for correlation. `NULL` uses the first detected.
#' @param method Correlation method: `"pearson"` or `"spearman"`.
#' @param min_calls Minimum total calls per interval required in ALL samples.
#' @param palette Color palette name (default: `"Blues"`).
#' @param show_values Display correlation values in tiles. Auto if `NULL`.
#' @param reorder Reorder samples by hierarchical clustering.
#' @param width Plot width in inches. Auto if `NULL`.
#' @param height Plot height in inches. Auto if `NULL`.
#' @return A ggplot object.
#' @export
plot_correlation <- function(
  segmeth_data, mod = NULL,
  method = c("pearson", "spearman"),
  min_calls = 10, palette = "Blues",
  show_values = NULL, reorder = TRUE,
  width = NULL, height = NULL
) {
  method <- match.arg(method)
  df <- as.data.frame(segmeth_data)
  if (nrow(df) == 0) stop("Empty segmeth data")

  col_info <- parse_segmeth_cols(names(df))
  samples <- col_info$samples
  mods <- col_info$mods
  if (length(samples) < 2) stop("Need at least 2 samples for correlation")

  m <- if (!is.null(mod)) mod else mods[1]
  if (!m %in% mods) stop("Mod '", m, "' not found. Available: ", paste(mods, collapse = ", "))

  meth_matrix <- extract_methfrac_cpp(df, samples, m, min_calls)

  valid_cols <- apply(meth_matrix, 2, function(x) sum(!is.na(x)) > 1)
  meth_matrix <- meth_matrix[, valid_cols, drop = FALSE]
  if (ncol(meth_matrix) < 2) stop("Fewer than 2 samples with valid data after filtering")

  cor_matrix <- stats::cor(meth_matrix, use = "pairwise.complete.obs", method = method)

  if (reorder && ncol(cor_matrix) > 2) {
    ord <- stats::hclust(stats::as.dist(1 - cor_matrix))$order
    cor_matrix <- cor_matrix[ord, ord, drop = FALSE]
  }

  sample_names <- colnames(cor_matrix)
  plot_data <- expand.grid(
    s1 = factor(sample_names, levels = sample_names),
    s2 = factor(sample_names, levels = sample_names),
    stringsAsFactors = FALSE
  )
  plot_data$r <- cor_matrix[cbind(
    as.character(plot_data$s1), as.character(plot_data$s2)
  )]

  n_s <- length(sample_names)
  show_vals <- if (!is.null(show_values)) show_values else n_s <= 12

  pal_colors <- palette_colors(palette, 9)
  p <- ggplot2::ggplot(
    plot_data,
    ggplot2::aes(x = .data$s1, y = .data$s2, fill = .data$r)
  ) +
    ggplot2::geom_tile(color = "white", linewidth = 0.5) +
    ggplot2::scale_fill_gradientn(
      colors = pal_colors, limits = c(-1, 1),
      name = paste0(method, "\nr")
    ) +
    ggplot2::coord_fixed() +
    ggplot2::labs(
      x = NULL, y = NULL,
      title = paste("Sample correlation -", m, "(", method, ")")
    ) +
    theme_nanopre(base_size = 10) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, size = 8),
      axis.text.y = ggplot2::element_text(size = 8),
      panel.grid = ggplot2::element_blank(),
      legend.key.height = ggplot2::unit(0.8, "lines")
    )

  if (show_vals) {
    p <- p + ggplot2::geom_text(
      ggplot2::aes(label = sprintf("%.2f", .data$r)),
      size = 2.6, color = "#333333"
    )
  }

  attr(p, "width")  <- if (!is.null(width))  width  else max(5, n_s * 0.7)
  attr(p, "height") <- if (!is.null(height)) height else max(5, n_s * 0.7)
  p
}


#' Arrange ggplots into a composite layout
#'
#' Uses base grid to build a composite grob - no extra package dependencies.
#' Returns a gTree that \code{grid.draw()} can render, compatible with
#' \code{ggplot2::ggsave()}.
#'
#' @param plots List of ggplot objects.
#' @param ncol Number of columns.
#' @param nrow Number of rows (auto if NULL).
#' @param design Optional layout matrix, e.g. \code{c("AB", "CD")}.
#' @param widths Relative column widths (auto if NULL).
#' @param heights Relative row heights (auto if NULL).
#' @return A grid grob.
#' @keywords internal
arrange_plots <- function(plots, ncol = 2, nrow = NULL, design = NULL,
                          widths = NULL, heights = NULL) {
  n <- length(plots)
  if (is.null(nrow)) nrow <- ceiling(n / ncol)
  if (is.null(widths)) widths <- rep(1, ncol)
  if (is.null(heights)) heights <- rep(1, nrow)

  if (!is.null(design)) {
    nrow <- length(design)
    ncol <- max(nchar(design))
    mat <- do.call(rbind, lapply(design, function(row_str) {
      chars <- strsplit(row_str, "")[[1]]
      match(chars, LETTERS[seq_len(n)])
    }))
  } else {
    mat <- matrix(seq_len(n), nrow = nrow, ncol = ncol, byrow = TRUE)
  }

  grobs <- lapply(plots, ggplot2::ggplotGrob)

  vp_top <- grid::viewport(
    layout = grid::grid.layout(nrow, ncol,
      widths  = widths,
      heights = heights
    )
  )

  children <- grid::gList()
  for (i in seq_len(n)) {
    pos <- which(mat == i, arr.ind = TRUE)
    if (nrow(pos) == 0) next
    children[[length(children) + 1]] <- grid::grobTree(
      grobs[[i]],
      vp = grid::viewport(
        layout.pos.row = range(pos[, "row"]),   # range() spans repeated letters
        layout.pos.col = range(pos[, "col"])
      )
    )
  }

  grid::grobTree(children = children, vp = vp_top)
}


#' Composite summary methylation plots (2 figures, 7 plots total)
#'
#' Produces two composite figures:
#'
#' **Figure 1 — Composition** (2×2 layout):
#' \enumerate{
#'   \item Donut chart: modification type proportions
#'   \item Density plot: modification probability distributions (per-mod facet)
#'   \item Bar chart: co-occurrence of multiple mod types per read
#'   \item Line plot: metagene profile along reads (5′→3′)
#' }
#'
#' **Figure 2 — Genomic** (1×2 + full-width landscape):
#' \enumerate{
#'   \item Genome track: modification frequency in a single region
#'   \item Landscape: per-chromosome modification density (faceted)
#'   \item Bar chart: per-chromosome modification site counts (full width bottom)
#' }
#'
#' @param mod_data data.frame from read_mod_bam().
#' @param type "composition" (Figure 1) or "genomic" (Figure 2).
#' @param chrom Chromosome for genome_track (auto-detected if NULL).
#' @param bin_width Bin width for landscape (default: 1e5).
#' @param output_dir Output directory for PDFs. If NULL, returns grob without saving.
#' @return A combined grob; also saves PDFs to \code{output_dir} if provided.
#' @export
plot_summary_composite <- function(
  mod_data,
  type = c("composition", "genomic"),
  chrom = NULL, bin_width = 1e5,
  output_dir = NULL
) {
  type <- match.arg(type)

  if (!is.null(output_dir)) {
    dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  }

  if (type == "composition") {
    p1 <- plot_mod_composition(mod_data)
    p2 <- plot_mod_density(mod_data)
    p3 <- plot_cooccurrence(mod_data)
    p4 <- plot_metagene(mod_data)
    grob <- arrange_plots(list(p1, p2, p3, p4),
      design = c("AB", "CD")
    )
    if (!is.null(output_dir)) {
      pdf(file.path(output_dir, "QC_composition.pdf"), width = 12, height = 10)
      grid::grid.draw(grob)
      dev.off()
      message("Saved: ", file.path(output_dir, "QC_composition.pdf"))
    }
  } else {
    df <- as.data.frame(mod_data)
    if (is.null(chrom)) {
      chr_counts <- sort(table(df$chr), decreasing = TRUE)
      chrom <- names(chr_counts)[1]
    }
    pos <- df$pos[df$chr == chrom]
    pos <- pos[!is.na(pos)]
    if (length(pos) > 0) {
      reg_start <- max(1, min(pos) - 5000)
      reg_end <- max(pos) + 5000
    } else {
      reg_start <- 1
      reg_end <- 100000
    }

    p1 <- plot_genome_track(mod_data,
      chrom = chrom,
      start = reg_start, end = reg_end
    )
    p2 <- plot_mod_landscape(mod_data, bin_width = bin_width)
    p3 <- plot_mod_frequency(mod_data)

    grob <- arrange_plots(list(p1, p2, p3),
      design = c("AC", "BB")
    )
    if (!is.null(output_dir)) {
      pdf(file.path(output_dir, "QC_genomic.pdf"), width = 14, height = 10)
      grid::grid.draw(grob)
      dev.off()
      message("Saved: ", file.path(output_dir, "QC_genomic.pdf"))
    }
  }

  invisible(grob)
}
