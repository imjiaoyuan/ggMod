
#' Circular genome methylation plot
#'
#' Plots per-read methylation data on circular chromosomes (e.g., chrM,
#' plasmids) using \code{coord_polar}.  Reads are arranged as concentric
#' arcs; modification marks are drawn as points on those arcs.  An optional
#' outer gene annotation ring uses \code{load_gtf_genes()}.
#'
#' @section Data input:
#' @param bam_files Character vector of BAM file paths with MM/ML tags.
#' @param region Genomic region in \code{"chr:start-end"} format.
#' @param labels Sample display labels (default: file basenames).
#' @param colors Sample colour vector (default: Set1 palette).
#' @param mods Modification types to display (e.g. \code{"5mC"}).
#' @param meth_thresh Modified base probability threshold (0-1).
#' @param can_thresh Canonical base probability threshold (0-1).
#'
#' @section Read track styling:
#' @param read_marker_size Size of modification markers.
#' @param marker_alpha Marker transparency (0-1).
#' @param read_alpha Read backbone transparency (0-1).
#' @param read_linewidth Read backbone line width.
#' @param show_read_lines Draw read backbone arcs.
#'
#' @section Gene annotation ring:
#' @param show_genes Show gene annotation ring.
#' @param gtf_file Path to GTF/GFF annotation file.
#' @param genes Character vector of gene names to filter the gene ring.
#'
#' @section Layout:
#' @param theme ggplot2 theme name (\code{"bw"}, \code{"minimal"},
#'   \code{"void"}).
#' @param plot_width Plot width in inches.
#' @param plot_height Plot height in inches.
#' @param ... Additional parameters (reserved).
#'
#' @return A ggplot object with attributes \code{width} and \code{height}.
#' @seealso [plot_locus()], [plot_bigwig()]
#' @export
plot_circos <- function(
    bam_files, region = NULL,
    labels = NULL, colors = NULL,
    mods = NULL,
    meth_thresh = 0.8, can_thresh = 0.8,
    show_genes = TRUE,
    gtf_file = NULL,
    genes = NULL,
    read_marker_size = 1.5,
    marker_alpha = 1.0,
    read_alpha = 0.4,
    read_linewidth = 0.6,
    show_read_lines = TRUE,
    theme = c("bw", "minimal", "void"),
    plot_width = 8, plot_height = 8,
    ...
) {
  # === 1. PARSE REGION ===
  if (is.null(region)) stop("Region is required (chr:start-end).")
  parsed <- parse_interval(region)
  if (is.null(parsed))
    stop("Invalid region format: '", region, "'. Expected chr:start-end.")
  chrom   <- parsed$chrom
  r_start <- parsed$start
  r_end   <- parsed$end

  # === 2. LOAD BAM DATA ===
  n_samples <- length(bam_files)
  if (is.null(labels)) labels <- sub("\\.[Bb][Aa][Mm]$", "", basename(bam_files))
  if (length(labels) != n_samples) {
    labels <- rep(labels, length.out = n_samples)
  }
  if (is.null(colors)) {
    colors <- palette_colors("Set1", n_samples)
  }
  if (length(colors) != n_samples) {
    colors <- rep(colors, length.out = n_samples)
  }

  what_fields <- c("qname", "flag", "pos", "cigar", "seq")
  sbp <- Rsamtools::ScanBamParam(
    what  = what_fields,
    tag   = mod_tag_fields(),
    which = GenomicRanges::GRanges(chrom, IRanges::IRanges(r_start, r_end))
  )

  all_data <- list()
  pack_base <- 0L

  for (s in seq_len(n_samples)) {
    chunk <- Rsamtools::scanBam(bam_files[s], param = sbp)[[1]]
    chunk$tag <- coalesce_mod_tags(chunk$tag)

    meth_df <- process_locus_chunk_full(
      chunk$qname, chunk$seq, chunk$flag,
      chunk$tag$MM, chunk$tag$ML,
      chunk$cigar, chunk$pos,
      mods, meth_thresh, can_thresh, FALSE
    )

    reads <- data.frame(
      id    = as.character(chunk$qname),
      start = chunk$pos,
      end   = chunk$pos + cigar_ref_span_batch(chunk$cigar) - 1L,
      stringsAsFactors = FALSE
    )
    reads <- reads[reads$end >= r_start & reads$start <= r_end, , drop = FALSE]
    # Clip read extents to the viewed region: keeps arc segments inside the
    # polar x-range (otherwise fully-spanning reads have both endpoints outside
    # [r_start, r_end] and ggplot drops their arc silently).
    reads$start <- pmax(reads$start, r_start)
    reads$end   <- pmin(reads$end,   r_end)

    packed <- pack_reads(reads)
    packed$ypos <- packed$ypos + pack_base
    n_rows <- if (nrow(packed) > 0) max(packed$ypos) - pack_base + 1L else 0L
    pack_base <- pack_base + n_rows + 1L

    if (!is.null(meth_df) && nrow(meth_df) > 0) {
      meth_df <- meth_df[meth_df$id %in% reads$id &
                         meth_df$pos >= r_start & meth_df$pos <= r_end, , drop = FALSE]
    } else {
      meth_df <- data.frame(
        id = character(0L), pos = integer(0L), call = character(0L),
        mod_name = character(0L), probability = numeric(0L),
        stringsAsFactors = FALSE
      )
    }

    all_data[[s]] <- list(
      label   = labels[s],
      color   = colors[s],
      reads   = packed,
      meth    = meth_df,
      n_reads = nrow(reads),
      n_rows  = n_rows
    )
  }

  # === 3. LOAD GENE MODEL ===
  gene_model <- NULL
  if (show_genes && !is.null(gtf_file) && file.exists(gtf_file)) {
    # Outer gene ring only needs the merged model — collapse to skip transcript
    # grouping (avoids wasted work; ring rendering reads gm$exons unchanged).
    gene_model <- load_gtf_genes(gtf_file, chrom, r_start, r_end, genes,
                                 transcript_style = "collapse")
  }

  total_rows <- pack_base

  # === 4. RADIAL LAYOUT CONSTANTS ===
  CENTER_GAP  <- 0.8
  READ_RADIUS <- min(0.35, 2.0 / max(total_rows, 1L))
  GENE_INNER  <- CENTER_GAP + total_rows * READ_RADIUS + 0.5
  GENE_HEIGHT <- 1.2
  MAX_RADIUS  <- GENE_INNER + GENE_HEIGHT + 0.8

  # Map each read to a radius. Assign directly into all_data[[s]] (NOT a local
  # copy of rd) — otherwise copy-on-write drops the column before the build loop.
  for (s in seq_len(n_samples)) {
    rd <- all_data[[s]]$reads
    if (nrow(rd) > 0) {
      all_data[[s]]$reads$radius <- CENTER_GAP + rd$ypos * READ_RADIUS
    }
    if (nrow(all_data[[s]]$meth) > 0 && nrow(rd) > 0) {
      all_data[[s]]$meth$radius <- all_data[[s]]$reads$radius[
        match(all_data[[s]]$meth$id, rd$id)
      ]
    }
  }

  # === 5. BUILD LAYERS ===
  L <- list()

  # --- Read arcs ---
  for (s in seq_len(n_samples)) {
    sd <- all_data[[s]]
    rd <- sd$reads
    if (nrow(rd) == 0) next

    if (show_read_lines) {
      L[[length(L) + 1]] <- ggplot2::geom_segment(
        data    = rd,
        mapping = ggplot2::aes(
          x    = .data$start,
          xend = .data$end,
          y    = .data$radius,
          yend = .data$radius
        ),
        color     = sd$color,
        linewidth = read_linewidth * 0.4,
        alpha     = read_alpha
      )
    }

    meth <- sd$meth
    if (!is.null(meth) && nrow(meth) > 0) {
      # Modified positions
      meth_mod <- meth[meth$call == "modified", , drop = FALSE]
      if (nrow(meth_mod) > 0) {
        L[[length(L) + 1]] <- ggplot2::geom_point(
          data    = meth_mod,
          mapping = ggplot2::aes(x = .data$pos, y = .data$radius),
          color   = sd$color,
          size    = read_marker_size * 0.6,
          alpha   = marker_alpha,
          shape   = 16L
        )
      }

      # Canonical positions — small hollow circles
      meth_can <- meth[meth$call == "canonical", , drop = FALSE]
      if (nrow(meth_can) > 0) {
        L[[length(L) + 1]] <- ggplot2::geom_point(
          data    = meth_can,
          mapping = ggplot2::aes(x = .data$pos, y = .data$radius),
          color   = "#999999",
          size    = read_marker_size * 0.3,
          alpha   = 0.4,
          shape   = 1L
        )
      }
    }
  }

  # --- Gene annotation ring ---
  if (!is.null(gene_model)) {
    gy_bottom <- GENE_INNER
    gy_top    <- GENE_INNER + GENE_HEIGHT
    gy_mid    <- (gy_bottom + gy_top) / 2

    for (gm in gene_model) {
      exons <- gm$exons
      if (is.null(exons) || nrow(exons) == 0) next

      L[[length(L) + 1]] <- ggplot2::geom_rect(
        data    = exons,
        mapping = ggplot2::aes(
          xmin = .data$start, xmax = .data$end,
          ymin = gy_bottom,  ymax = gy_top
        ),
        fill  = "#443983",
        alpha = 0.9,
        color = NA
      )

      # Intron connectors
      ex_sorted <- exons[order(exons$start), , drop = FALSE]
      if (nrow(ex_sorted) >= 2) {
        for (ei in seq_len(nrow(ex_sorted) - 1)) {
          L[[length(L) + 1]] <- ggplot2::annotate("segment",
            x    = ex_sorted$end[ei],
            xend = ex_sorted$start[ei + 1],
            y    = gy_mid,
            yend = gy_mid,
            color     = "#999999",
            linewidth = 0.3
          )
        }
      }
    }

    # Gene labels: placed on a radius just outside the gene ring. Justification
    # is vertical in SCREEN space, but the outward direction at a given gene is
    # radial — a label at the bottom of the circle with vjust = 0 grows upward,
    # back over the ring and inner tracks. Choose vjust per gene from its
    # angle: 0 at the top (grow up/out), 1 at the bottom (grow down/out),
    # 0.5 at the sides.
    gene_label_y <- gy_top + 0.2
    for (gm in gene_model) {
      gene_mid <- (gm$start + gm$end) / 2
      theta <- 2 * pi * (gene_mid - r_start) / (r_end - r_start)
      vj <- (1 - cos(theta)) / 2
      L[[length(L) + 1]] <- ggplot2::annotate("text",
        x     = gene_mid,
        y     = gene_label_y,
        label = gm$gene_name %||% gm$id,
        size  = 2.8,
        color = "#333333",
        hjust = 0.5,
        vjust = vj
      )
    }

    # Gene track border
    L[[length(L) + 1]] <- ggplot2::annotate("rect",
      xmin = r_start, xmax = r_end,
      ymin = gy_bottom, ymax = gy_top,
      fill  = NA,
      color = "#CCCCCC"
    )
  }

  # --- Sample labels on the left ---
  for (s in seq_len(n_samples)) {
    sd <- all_data[[s]]
    if (sd$n_reads == 0) next
    mean_radius <- if (length(sd$reads$radius) > 0) {
      mean(sd$reads$radius, na.rm = TRUE)
    } else {
      0.5
    }
    L[[length(L) + 1]] <- ggplot2::annotate("text",
      x     = r_start,
      y     = mean_radius,
      label = sd$label,
      size  = 2.5,
      color = sd$color,
      hjust = 1.2,
      vjust = 0.5
    )
  }

  # === 6. BUILD PLOT ===
  theme <- match.arg(theme)
  base_theme <- switch(theme,
    bw       = ggplot2::theme_bw(base_size = 10),
    minimal  = ggplot2::theme_minimal(base_size = 10),
    void     = ggplot2::theme_void(base_size = 10)
  )

  p <- ggplot2::ggplot() +
    L +
    ggplot2::scale_x_continuous(
      expand = c(0, 0),
      limits = c(r_start, r_end)
    ) +
    ggplot2::scale_y_continuous(
      expand = c(0, 0),
      limits = c(0, MAX_RADIUS)
    ) +
    ggplot2::coord_polar(theta = "x", start = 0, clip = "off") +
    base_theme +
    ggplot2::theme(
      axis.text         = ggplot2::element_blank(),
      axis.ticks        = ggplot2::element_blank(),
      axis.title        = ggplot2::element_blank(),
      panel.grid.major  = ggplot2::element_line(
        linewidth = 0.15, color = "#E5E7EB"
      ),
      panel.grid.minor  = ggplot2::element_blank(),
      panel.border      = ggplot2::element_blank(),
      plot.margin       = ggplot2::margin(15, 15, 15, 15),
      legend.position   = "none"
    )

  attr(p, "width")  <- plot_width
  attr(p, "height") <- plot_height
  p
}


