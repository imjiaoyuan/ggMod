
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
#' @param bw_labels Sample display labels (default: file basenames). Formerly
#'   \code{labels}.
#' @param bw_colors Sample colour vector (default: Set1 palette). Formerly
#'   \code{colors}.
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
#' @param gene_ring_show Show gene annotation ring.
#' @param gtf_file Path to GTF/GFF annotation file.
#' @param gene_name Character vector of gene names to filter the gene ring.
#'
#' @section Layout:
#' @param back_color Background shading colour (\code{NULL} = no background,
#'   white), drawn behind every read arc. \code{back_alpha} is its
#'   transparency.
#' @param back_alpha Background shading transparency.
#' @param theme ggplot2 theme name (\code{"bw"}, \code{"minimal"},
#'   \code{"void"}).
#' @param width Plot width in inches. Formerly \code{plot_width}.
#' @param height Plot height in inches. Formerly \code{plot_height}.
#' @param ... Additional parameters (reserved).
#'
#' @return A ggplot object with attributes \code{width} and \code{height}.
#' @seealso [plot_locus()], [plot_bigwig()]
#' @export
plot_circos <- function(
    bam_files, region = NULL,
    bw_labels = NULL, bw_colors = NULL,
    mods = NULL,
    meth_thresh = 0.8, can_thresh = 0.8,
    gene_ring_show = TRUE,
    gtf_file = NULL,
    gene_name = NULL,
    read_marker_size = 1.5,
    marker_alpha = 1.0,
    read_alpha = 0.4,
    read_linewidth = 0.6,
    show_read_lines = TRUE,
    back_color = NULL, back_alpha = 0.15,
    theme = c("bw", "minimal", "void"),
    width = 8, height = 8,
    ...
) {
  dots <- list(...)
  if (length(dots) > 0L) {
    if (!is.null(dots$labels) && is.null(bw_labels)) {
      warning("`labels` is deprecated; use `bw_labels`."); bw_labels <- dots$labels
    }
    if (!is.null(dots$colors) && is.null(bw_colors)) {
      warning("`colors` is deprecated; use `bw_colors`."); bw_colors <- dots$colors
    }
    if (!is.null(dots$show_genes) && missing(gene_ring_show)) {
      warning("`show_genes` is deprecated; use `gene_ring_show`.")
      gene_ring_show <- dots$show_genes
    }
    if (!is.null(dots$genes) && is.null(gene_name)) {
      warning("`genes` is deprecated; use `gene_name`."); gene_name <- dots$genes
    }
    if (!is.null(dots$plot_width) && missing(width)) {
      warning("`plot_width` is deprecated; use `width`."); width <- dots$plot_width
    }
    if (!is.null(dots$plot_height) && missing(height)) {
      warning("`plot_height` is deprecated; use `height`."); height <- dots$plot_height
    }
  }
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
  if (is.null(bw_labels)) bw_labels <- sub("\\.[Bb][Aa][Mm]$", "", basename(bam_files))
  if (length(bw_labels) != n_samples) {
    bw_labels <- rep(bw_labels, length.out = n_samples)
  }
  if (is.null(bw_colors)) {
    bw_colors <- palette_colors("Set1", n_samples)
  }
  if (length(bw_colors) != n_samples) {
    bw_colors <- rep(bw_colors, length.out = n_samples)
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
      label   = bw_labels[s],
      color   = bw_colors[s],
      reads   = packed,
      meth    = meth_df,
      n_reads = nrow(reads),
      n_rows  = n_rows
    )
  }

  # === 3. LOAD GENE MODEL ===
  gene_model <- NULL
  if (gene_ring_show && !is.null(gtf_file) && file.exists(gtf_file)) {
    gene_model <- circos_gtf_chrom(gtf_file, chrom, r_start, r_end, gene_name)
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
    gr <- circos_gene_ring_layers(gene_model, r_start, r_end,
      GENE_INNER, GENE_INNER + GENE_HEIGHT,
      scale_max = MAX_RADIUS, panel_width_in = width)
    L <- c(L, gr$layers)
    MAX_RADIUS <- max(MAX_RADIUS, gr$label_max + 0.1)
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

  # Background shading, prepended so it draws beneath every arc; NULL
  # (default) leaves a plain white figure like plot_bigwig().
  if (!is.null(back_color)) {
    L <- c(list(ggplot2::annotate("rect",
      xmin = r_start, xmax = r_end,
      ymin = CENTER_GAP, ymax = MAX_RADIUS,
      fill = back_color, alpha = back_alpha, color = NA)), L)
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

  attr(p, "width")  <- width
  attr(p, "height") <- height
  p
}


#' Load a gene model for circos rings, bridging the mito naming gap
#'
#' UCSC-style tracks say "chrM" while Ensembl GTFs say "MT", and
#' \code{\link{load_gtf_genes}} only toggles the chr prefix, so a chrM query
#' would silently miss every MT record. Retry with the alternate name before
#' giving up. Collapsed transcripts: the ring only reads merged exons.
#' @keywords internal
circos_gtf_chrom <- function(gtf_file, chrom, r_start, r_end, genes = NULL) {
  # scanTabix ERRORS (not NULL) when the chrom is absent from a bgz index,
  # so both attempts need the guard for the retry to ever run.
  load1 <- function(ch)
    tryCatch(load_gtf_genes(gtf_file, ch, r_start, r_end, genes,
                            transcript_style = "collapse"),
             error = function(e) NULL)
  gm <- load1(chrom)
  if (!is.null(gm)) return(gm)
  alt <- switch(chrom, chrM = "MT", chrmt = "MT", MT = "chrM", NULL)
  if (is.null(alt)) return(NULL)
  load1(alt)
}

#' Gene annotation ring layers shared by the circos plots
#'
#' Draws exon rects between \code{gy_bottom} and \code{gy_top} (one fill per
#' gene via \code{gene_colors}, falling back to the historical single purple),
#' thin gray intron connectors, the ring border, and gene-name labels outside
#' the ring. Labels stay horizontal and DOCK dynamically: in polar space a
#' horizontal text box extends along the tangent, so near the 3/9 o'clock
#' directions its inner end dips into the ring by half the text width; each
#' label is pushed outward by exactly that amount (plus a staggered level)
#' so its whole box clears the figure. Returns a list with \code{layers} and
#' \code{label_max} (outermost radius reached, for the caller's y-limit).
#' Genes narrower than \code{min_label_span} bases skip their label.
#' @keywords internal
circos_gene_ring_layers <- function(gene_model, r_start, r_end,
                                    gy_bottom, gy_top,
                                    gene_colors = NULL,
                                    gene_label = TRUE,
                                    gene_label_size = 2.8,
                                    base_size = 10,
                                    min_label_span = 0,
                                    scale_max = gy_top + 2,
                                    panel_width_in = 8) {
  L <- list()
  gy_mid <- (gy_bottom + gy_top) / 2

  for (gi in seq_along(gene_model)) {
    gm <- gene_model[[gi]]
    exons <- gm$exons
    if (is.null(exons) || nrow(exons) == 0) next

    fill <- if (!is.null(gene_colors)) gene_colors[gi] else "#443983"
    L[[length(L) + 1]] <- ggplot2::geom_rect(
      data    = exons,
      mapping = ggplot2::aes(
        xmin = .data$start, xmax = .data$end,
        ymin = gy_bottom,  ymax = gy_top
      ),
      fill  = fill,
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

  label_max <- gy_top
  if (gene_label && isTRUE(length(gene_model) > 0)) {
    labeled <- Filter(function(gm) (gm$end - gm$start) >= min_label_span,
                      gene_model)
    labeled <- labeled[order(vapply(labeled, function(gm) gm$start, 0))]
    # Data units per mm of device, for converting text extents to radii:
    # the y scale spans [0, scale_max] over ~half the panel width.
    panel_mm <- panel_width_in * 25.4 - 12
    units_per_mm <- 2 * scale_max / panel_mm
    for (k in seq_along(labeled)) {
      gm <- labeled[[k]]
      gene_mid <- (gm$start + gm$end) / 2
      frac <- (gene_mid - r_start) / (r_end - r_start)
      txt <- gm$gene_name %||% gm$id
      # Horizontal text extends along the tangent; near the 3/9 o'clock
      # directions its inner end sits at radius (r - half width). Push the
      # anchor out by half-width * |sin(frac)| (1 at the horizontal spoke,
      # 0 at top/bottom) so the whole box clears gy_top. Chirality-free.
      hw <- 0.55 * nchar(txt) * gene_label_size * units_per_mm  # full width
      push <- (hw / 2) * abs(sin(2 * pi * frac))
      lvl <- (k - 1L) %% 3L
      label_r <- gy_top + 0.3 + lvl * 0.8 + push
      label_max <- max(label_max, label_r + 0.35 * gene_label_size *
                         units_per_mm)
      L[[length(L) + 1]] <- ggplot2::annotate("segment",
        x = gene_mid, xend = gene_mid,
        y = gy_top, yend = label_r - 0.12,
        color = "#7A7A7A", linewidth = max(0.5, 0.06 * base_size))
      L[[length(L) + 1]] <- ggplot2::annotate("text",
        x     = gene_mid,
        y     = label_r,
        label = txt,
        size  = 0.28 * base_size,
        color = "#333333",
        hjust = 0.5,
        vjust = 0.5)
    }
  }

  # Ring border
  L[[length(L) + 1]] <- ggplot2::annotate("rect",
    xmin = r_start, xmax = r_end,
    ymin = gy_bottom, ymax = gy_top,
    fill  = NA,
    color = "#CCCCCC"
  )

  list(layers = L, label_max = label_max)
}


#' Circular bigWig signal browser
#'
#' Draws aggregate bigWig tracks as concentric rings on a circular genome
#' (e.g., chrM, plasmids): the first file forms the outermost signal ring,
#' each subsequent file stacks inward, and bars grow toward the center from
#' each ring's outer edge. An optional per-gene-coloured annotation ring sits
#' outside the signal stack. The per-read counterpart is
#' \code{\link{plot_circos}}.
#'
#' @section Data input:
#' @param bw_files Character vector of bigWig paths.
#' @param gtf_file Path to GTF/GFF for the gene ring. UCSC/Ensembl mito naming
#'   is bridged automatically (\code{chrM} matches \code{MT} records).
#' @param region Region in \code{"chr:start-end"} format. Use the true
#'   chromosome span — bigWig headers may over-declare mito lengths, and a
#'   query running past the data silently falls back to coarser zoom bins.
#'
#' @section Signal rings:
#' @param ylim Y-axis window. A length-1 value caps scores; a length-2
#'   \code{c(lower, upper)} window is authoritative and the rings scale to it.
#' @param y_scale \code{"free"} (default) normalises each ring to its own
#'   maximum; \code{"fixed"} scales all rings by the global maximum so heights
#'   compare across tracks. Formerly \code{shared_scale} (logical).
#' @param bw_labels Track labels (default: file basenames without extension).
#'   Formerly \code{labels}.
#' @param bw_colors Track colours (default: Set1 palette, recycled). Formerly
#'   \code{colors}.
#' @param bw_order Character vector of \code{bw_labels} in desired ring display
#'   order (first = outermost ring). Colours follow their label.
#' @param back_color Background shading colour (\code{NULL} = no background,
#'   white). One band per signal ring, as in \code{\link{plot_bigwig}}.
#'   \code{back_alpha} is its transparency.
#' @param back_alpha Background shading transparency.
#' @param bw_label_pos \code{"center"} (stacked down the circle's centre,
#'   default), \code{"radial"} (at the ring start angle), or \code{"none"}.
#'   Formerly \code{label_position}.
#' @param bw_label_colors Label colours (default: the track colours). Formerly
#'   \code{label_colors}.
#' @param binSize Aggregate to bins of this many bases before drawing
#'   (default: reader's 100 bp binning).
#' @param show_ylim Show each ring's visible y-range at the ring start angle
#'   (default TRUE), mirroring \code{\link{plot_bigwig}}.
#' @param ring_type \code{"histogram"} (filled bars) or \code{"line"}.
#'   Formerly \code{circos_type} / \code{track_type}.
#' @param ring_width Radial extent each signal ring may fill.
#' @param ring_gap Radial gap between consecutive signal rings.
#' @param inner_radius Radius of the innermost ring's inner edge.
#' @param ring_alpha Bar/line transparency (default 0.9). Formerly
#'   \code{circos_alpha} / \code{track_alpha}.
#' @param ring_linewidth Line width in \code{"line"} mode. Formerly
#'   \code{circos_linewidth} / \code{track_linewidth}.
#'
#' @section Gene annotation ring:
#' @param gene_name Gene names to keep (default: all in region).
#' @param gene_label Label gene names outside the ring; genes narrower than
#'   1.5 percent of the region skip their label.
#' @param gene_ring_color Single fill override for every gene.
#' @param gene_ring_palette Qualitative palette for per-gene fills.
#' @param gene_ring_gap Radial gap between the gene ring and the signal stack.
#' @param gene_ring_width Ring height. Formerly \code{gene_height}.
#' @param gene_ring_show Draw the gene annotation ring (default TRUE).
#'
#' @section BED / motif ring:
#' @param bed_files BED file(s) drawn as an innermost annotation ring, the
#'   usual way to mark motif sites (e.g. GATC) inside the signal stack.
#' @param bed_labels Track labels (default: file basenames without extension).
#' @param bed_colors Tick colours, one per BED file (default: amber).
#' @param bed_order Character vector of \code{bed_labels} in desired display
#'   order (first = outermost tick lane). Colours follow their label.
#' @param bed_linewidth Outline width of the tick rectangles (default 0.3).
#' @param show_bed Draw the BED ring when \code{bed_files} is supplied.
#' @param bed_ring_width Radial extent of the BED ring.
#' @param bed_ring_gap Gap between the BED ring and the innermost signal ring.
#' @param bed_ring_bg Band fill behind the ticks (\code{NULL} = no band).
#'   Intervals narrower than 0.4 percent of the region are widened to a
#'   minimum visible tick.
#'
#' @section Layout:
#' @param theme ggplot2 theme name (\code{"void"}, \code{"bw"},
#'   \code{"minimal"}).
#' @param base_size Base font size for all text.
#' @param width Plot width in inches. Formerly \code{plot_width}.
#' @param height Plot height in inches. Formerly \code{plot_height}.
#'
#' @return A ggplot object with attributes \code{width} and \code{height}.
#' @seealso [plot_circos()], [plot_bigwig()], [read_bed_annotations()]
#' @export
plot_circos_bigwig <- function(
    bw_files, gtf_file = NULL, region,
    ylim = NULL, y_scale = c("free", "fixed"),
    bw_labels = NULL, bw_colors = NULL, bw_order = NULL,
    back_color = NULL, back_alpha = 0.15,
    bw_label_pos = c("center", "radial", "none"),
    bw_label_colors = NULL,
    binSize = NULL,
    show_ylim = TRUE,
    ring_type = c("histogram", "line"),
    ring_gap = 0.4, ring_width = 1.2, inner_radius = 2.0,
    ring_alpha = 0.9, ring_linewidth = 0.5,
    gene_name = NULL, gene_label = TRUE,
    gene_ring_color = NULL, gene_ring_palette = "tab10",
    gene_ring_gap = 0.5, gene_ring_width = 1.2,
    gene_ring_show = TRUE,
    bed_files = NULL, bed_labels = NULL, bed_colors = NULL,
    bed_order = NULL, bed_linewidth = 0.3,
    show_bed = TRUE, bed_ring_width = 0.45, bed_ring_gap = 0.35,
    bed_ring_bg = "#F2F2F2",
    theme = c("void", "bw", "minimal"),
    base_size = 10,
    width = 8, height = 8,
    ...
) {
  dots <- list(...)
  if (length(dots) > 0L) {
    if (!is.null(dots$labels) && is.null(bw_labels)) {
      warning("`labels` is deprecated; use `bw_labels`."); bw_labels <- dots$labels
    }
    if (!is.null(dots$colors) && is.null(bw_colors)) {
      warning("`colors` is deprecated; use `bw_colors`."); bw_colors <- dots$colors
    }
    if (!is.null(dots$bin_size) && is.null(binSize)) {
      warning("`bin_size` is deprecated; use `binSize`."); binSize <- dots$bin_size
    }
    if (!is.null(dots$shared_scale) && missing(y_scale)) {
      warning("`shared_scale` is deprecated; use `y_scale`.")
      y_scale <- if (isTRUE(dots$shared_scale)) "fixed" else "free"
    }
    if (!is.null(dots$track_type) && missing(ring_type)) {
      warning("`track_type` is deprecated; use `ring_type`."); ring_type <- dots$track_type
    }
    if (!is.null(dots$track_alpha) && missing(ring_alpha)) {
      warning("`track_alpha` is deprecated; use `ring_alpha`."); ring_alpha <- dots$track_alpha
    }
    if (!is.null(dots$track_linewidth) && missing(ring_linewidth)) {
      warning("`track_linewidth` is deprecated; use `ring_linewidth`."); ring_linewidth <- dots$track_linewidth
    }
    if (!is.null(dots$gene_height) && missing(gene_ring_width)) {
      warning("`gene_height` is deprecated; use `gene_ring_width`."); gene_ring_width <- dots$gene_height
    }
    if (!is.null(dots$gene_gap) && missing(gene_ring_gap)) {
      warning("`gene_gap` is deprecated; use `gene_ring_gap`."); gene_ring_gap <- dots$gene_gap
    }
    if (!is.null(dots$circos_type) && missing(ring_type)) {
      warning("`circos_type` is deprecated; use `ring_type`."); ring_type <- dots$circos_type
    }
    if (!is.null(dots$circos_alpha) && missing(ring_alpha)) {
      warning("`circos_alpha` is deprecated; use `ring_alpha`."); ring_alpha <- dots$circos_alpha
    }
    if (!is.null(dots$circos_linewidth) && missing(ring_linewidth)) {
      warning("`circos_linewidth` is deprecated; use `ring_linewidth`.")
      ring_linewidth <- dots$circos_linewidth
    }
    if (!is.null(dots$show_genes) && missing(gene_ring_show)) {
      warning("`show_genes` is deprecated; use `gene_ring_show`.")
      gene_ring_show <- dots$show_genes
    }
    if (!is.null(dots$genes) && is.null(gene_name)) {
      warning("`genes` is deprecated; use `gene_name`."); gene_name <- dots$genes
    }
    if (!is.null(dots$gene_palette) && missing(gene_ring_palette)) {
      warning("`gene_palette` is deprecated; use `gene_ring_palette`.")
      gene_ring_palette <- dots$gene_palette
    }
    if (!is.null(dots$gene_color) && is.null(gene_ring_color) && missing(gene_ring_color)) {
      warning("`gene_color` is deprecated; use `gene_ring_color`.")
      gene_ring_color <- dots$gene_color
    }
    if (!is.null(dots$label_position) && missing(bw_label_pos)) {
      warning("`label_position` is deprecated; use `bw_label_pos`.")
      bw_label_pos <- dots$label_position
    }
    if (!is.null(dots$label_colors) && is.null(bw_label_colors)) {
      warning("`label_colors` is deprecated; use `bw_label_colors`.")
      bw_label_colors <- dots$label_colors
    }
    if (!is.null(dots$plot_width) && missing(width)) {
      warning("`plot_width` is deprecated; use `width`."); width <- dots$plot_width
    }
    if (!is.null(dots$plot_height) && missing(height)) {
      warning("`plot_height` is deprecated; use `height`."); height <- dots$plot_height
    }
  }
  ring_type <- match.arg(ring_type)
  bw_label_pos <- match.arg(bw_label_pos)
  y_scale <- match.arg(y_scale)
  theme <- match.arg(theme)

  # === 1. REGION AND TRACKS ===
  # `region` is the third formal (after `gtf_file`), so the very common
  # positional call `plot_circos_bigwig(files, "chrM:1-16299")` lands the
  # region string in `gtf_file`. Catch that here and say so, instead of
  # letting it surface as a bare "argument region is missing".
  if (missing(region) && is.character(gtf_file) && length(gtf_file) == 1L &&
      !is.na(gtf_file) && grepl("^[^:]+:[0-9,]+-[0-9,]+$", gtf_file)) {
    stop("`region` must be given by name (or in its third position): \n",
         "  the second argument is `gtf_file`, so '", gtf_file, "' was taken " ,
         "as a GTF path.\n  Use plot_circos_bigwig(bw_files, region = \"",
         gtf_file, "\", gtf_file = \"...\").", call. = FALSE)
  }
  if (is.null(region)) stop("Region is required (chr:start-end).")
  parsed <- parse_interval(region)
  if (is.null(parsed))
    stop("Invalid region format: '", region, "'. Expected chr:start-end.")
  chrom   <- parsed$chrom
  r_start <- parsed$start
  r_end   <- parsed$end
  region_span <- r_end - r_start + 1L

  n <- length(bw_files)
  if (n == 0L) stop("bw_files is empty.")
  if (is.null(bw_labels))
    bw_labels <- sub("\\.(bw|bigwig)$", "", basename(bw_files), ignore.case = TRUE)
  bw_labels <- rep(bw_labels, length.out = n)
  if (is.null(bw_colors)) bw_colors <- palette_colors("Set1", n)
  bw_colors <- rep(bw_colors, length.out = n)
  if (is.null(bw_label_colors)) bw_label_colors <- bw_colors
  bw_label_colors <- rep(bw_label_colors, length.out = n)

  # bw_order lists ring labels (first = outermost). Reorder files/labels so
  # ring index i holds bw_order[i] on the outer→inner radius. Colours travel
  # with their label, otherwise a reordered stack keeps the old fill order
  # while the names move and the two no longer match.
  if (!is.null(bw_order)) {
    idx <- match(bw_order, bw_labels)
    if (anyNA(idx)) {
      stop("bw_order names not present in bw_labels: ",
           paste(bw_order[is.na(idx)], collapse = ", "))
    }
    bw_files      <- bw_files[idx]
    bw_labels     <- bw_labels[idx]
    bw_colors     <- bw_colors[idx]
    bw_label_colors  <- bw_label_colors[idx]
  }

  bins_n <- if (is.null(binSize) || binSize <= 0) NULL
    else min(max(ceiling(region_span / binSize), 1L), 10000L)

  # ylim is a length-1 cap or a length-2 c(lower, upper) window. A bare
  # `pmin(score, ylim)` recycles the LOWER bound into every other bin, which
  # silently zeroed half the ring, and `min(ylim, max)` then printed the lower
  # bound as the ring's maximum.
  ylim_lo <- if (!is.null(ylim)) min(ylim) else NULL
  ylim_hi <- if (!is.null(ylim)) max(ylim) else NULL

  tracks <- vector("list", n)
  for (i in seq_len(n)) {
    bw_chrom <- reconcile_chrom(chrom, bw_files[i])
    d <- read_bigwig(bw_files[i], bw_chrom, r_start, r_end, bins = bins_n)
    if (is.null(d) || nrow(d) == 0) {
      # Empty track: one zero row keeps the ring's baseline visible
      d <- data.frame(start = r_start, end = r_start + 1L, score = 0)
    }
    d$score <- pmax(0, d$score)
    if (!is.null(ylim_hi)) d$score <- pmin(d$score, ylim_hi)
    if (!is.null(ylim_lo) && ylim_lo > 0) d$score <- pmax(d$score, ylim_lo)
    d <- d[d$end > r_start & d$start <= r_end, , drop = FALSE]
    d$start <- pmax(d$start, r_start)
    d$end   <- pmin(d$end, r_end)
    d$mid   <- (d$start + d$end) / 2
    tracks[[i]] <- d
  }

  # === 2. SCALES ===
  max_per_track <- vapply(tracks, function(d) max(d$score, na.rm = TRUE), 0)
  # A user window is authoritative: the ring fills its width up to ylim[2],
  # matching plot_bigwig()'s "clamp the view" semantics.
  scale_max <- rep(if (isTRUE(y_scale == "fixed")) max(max_per_track)
                   else max_per_track, length.out = n)
  if (!is.null(ylim_hi) && ylim_hi > 0) scale_max <- rep(ylim_hi, n)

  # === 2b. BED / MOTIF RING ===
  # An innermost annotation ring, the usual home for motif sites (GATC …).
  # Intervals are widened to a minimum angular span so a 3 bp motif site in a
  # 16 kb mito genome still renders as a visible tick.
  bed_tracks <- NULL
  has_bed <- show_bed && !is.null(bed_files) && length(bed_files) > 0L
  if (has_bed) {
    nb <- length(bed_files)
    if (is.null(bed_labels))
      bed_labels <- sub("\\.bed$", "", basename(bed_files), ignore.case = TRUE)
    bed_labels <- rep(bed_labels, length.out = nb)
    if (is.null(bed_colors)) bed_colors <- "#E6A700"
    bed_colors <- rep(bed_colors, length.out = nb)
    # bed_order lists labels in display order; files and colours travel with
    # their label so a reordered lane keeps its fill (as bw_order now does).
    if (!is.null(bed_order)) {
      b_idx <- match(bed_order, bed_labels)
      if (anyNA(b_idx)) {
        stop("bed_order names not present in bed_labels: ",
             paste(bed_order[is.na(b_idx)], collapse = ", "))
      }
      bed_files  <- bed_files[b_idx]
      bed_labels <- bed_labels[b_idx]
      bed_colors <- bed_colors[b_idx]
    }
    bed_tracks <- vector("list", nb)
    min_tick <- 0.004 * region_span
    for (i in seq_len(nb)) {
      x <- tryCatch(read_bed_annotations(bed_files[i], chrom, r_start, r_end),
                    error = function(e) NULL)
      if (is.null(x) || nrow(x) == 0L) next
      x <- x[x$end >= r_start & x$start <= r_end, , drop = FALSE]
      if (nrow(x) == 0L) next
      x$start <- pmax(x$start, r_start)
      x$end   <- pmin(x$end, r_end)
      mid  <- (x$start + x$end) / 2
      half <- pmax((x$end - x$start) / 2, min_tick / 2)
      x$start <- pmax(mid - half, r_start)
      x$end   <- pmin(mid + half, r_end)
      bed_tracks[[i]] <- x
    }
    if (!any(!vapply(bed_tracks, is.null, logical(1)))) has_bed <- FALSE
  }

  # === 3. RADIAL LAYOUT ===
  # Ring i (first file = i = 1) is the OUTERMOST signal ring; bars are
  # anchored at each ring's inner edge and grow OUTWARD (away from the
  # center), matching the reference "opening outward" convention.
  ring_outer <- vapply(seq_len(n), function(i)
    inner_radius + (n - i) * (ring_width + ring_gap) + ring_width, 0)
  gene_inner <- inner_radius + n * ring_width + (n - 1) * ring_gap + gene_ring_gap
  gene_outer <- gene_inner + gene_ring_width

  # BED ring: innermost, i.e. inside every signal ring's inner edge.
  bed_outer <- inner_radius - bed_ring_gap
  bed_ring_w <- if (has_bed) max(min(bed_ring_width, bed_outer - 0.25), 0.05)
                 else bed_ring_width
  bed_inner <- bed_outer - bed_ring_w
  inner_disc <- if (has_bed) bed_inner else inner_radius
  max_radius <- if (gene_ring_show && !is.null(gtf_file)) gene_outer else
    inner_radius + n * ring_width + (n - 1) * ring_gap
  max_radius <- max_radius + 1.5  # outward room for staggered gene labels

  # === 4. GENE MODEL ===
  gene_model <- NULL
  if (gene_ring_show && !is.null(gtf_file) && file.exists(gtf_file))
    gene_model <- circos_gtf_chrom(gtf_file, chrom, r_start, r_end, gene_name)

  # === 5. LAYERS ===
  L <- list()

  # BED ring band + one tick per interval (drawn first: it sits innermost).
  if (has_bed) {
    if (!is.null(bed_ring_bg)) {
      L[[length(L) + 1]] <- ggplot2::annotate("rect",
        xmin = r_start, xmax = r_end, ymin = bed_inner, ymax = bed_outer,
        fill = bed_ring_bg, color = "#DDDDDD", linewidth = 0.2)
    }
    for (i in seq_along(bed_tracks)) {
      d <- bed_tracks[[i]]
      if (is.null(d)) next
      L[[length(L) + 1]] <- ggplot2::geom_rect(
        data    = d,
        mapping = ggplot2::aes(
          xmin = .data$start, xmax = .data$end,
          ymin = bed_inner,  ymax = bed_outer
        ),
        fill      = bed_colors[i],
        color     = bed_colors[i],
        linewidth = bed_linewidth
      )
    }
  }

  for (i in seq_len(n)) {
    d <- tracks[[i]]
    R_i <- ring_outer[i]
    frac <- if (scale_max[i] > 0) d$score / scale_max[i] else rep(0, nrow(d))

    if (ring_type == "histogram") {
      # Anchor the bar at the ring's inner edge; grow outward with score.
      d$ymin <- R_i - ring_width
      d$ymax <- R_i - ring_width + frac * ring_width
      L[[length(L) + 1]] <- ggplot2::geom_rect(
        data    = d,
        mapping = ggplot2::aes(
          xmin = .data$start, xmax = .data$end,
          ymin = .data$ymin,  ymax = .data$ymax
        ),
        fill  = bw_colors[i],
        alpha = ring_alpha,
        color = NA
      )
    } else {
      d$yline <- R_i - ring_width + frac * ring_width
      L[[length(L) + 1]] <- ggplot2::geom_path(
        data    = d[order(d$mid), , drop = FALSE],
        mapping = ggplot2::aes(x = .data$mid, y = .data$yline),
        color     = bw_colors[i],
        linewidth = ring_linewidth,
        alpha     = ring_alpha
      )
    }

    # Baseline circle at each ring's inner edge (where bars are anchored).
    inner_ri <- R_i - ring_width
    L[[length(L) + 1]] <- ggplot2::annotate("segment",
      x = r_start, xend = r_end, y = inner_ri, yend = inner_ri,
      color = "#CCCCCC", linewidth = 0.3)

    # Show each ring's y-range at the ring start angle (show_ylim). Labels
    # quote the VISIBLE window - the ylim clamp when the user set one -
    # instead of only the data maximum, so `ylim = c(0, 1)` reads [0-1]
    # rather than a bare "0" (the former `min(ylim, max)` picked the lower
    # bound of a length-2 window).
    if (isTRUE(show_ylim)) {
      hi <- if (!is.null(ylim_hi)) min(ylim_hi, max_per_track[i])
            else max_per_track[i]
      lo <- if (!is.null(ylim_lo)) ylim_lo else 0
      lab <- if (lo > 0) paste0("[", formatC(lo, format = "g", digits = 3),
                                "-", formatC(hi, format = "g", digits = 3), "]")
             else formatC(hi, format = "g", digits = 3)
      L[[length(L) + 1]] <- ggplot2::annotate("text",
        x = r_start, y = R_i,
        label = lab,
        size = 0.22 * base_size,
        color = bw_colors[i],
        hjust = 1.15, vjust = 0.5)
    }
  }

  if (!is.null(gene_model)) {
    gcols <- if (!is.null(gene_ring_color)) rep(gene_ring_color, length(gene_model))
      else palette_colors(gene_ring_palette, length(gene_model))
    gr <- circos_gene_ring_layers(gene_model, r_start, r_end,
      gene_inner, gene_outer,
      gene_colors = gcols,
      gene_label = gene_label,
      base_size = base_size,
      min_label_span = 0.015 * region_span,
      scale_max = max_radius, panel_width_in = width)
    L <- c(L, gr$layers)
    max_radius <- max(max_radius, gr$label_max + 0.1)
  }

  # Background shading, prepended so it draws beneath every ring. One band per
  # signal ring (bars grow outward from the ring's inner edge) rather than a
  # single annulus over the whole figure, so `back_color` tints the tracks the
  # way plot_bigwig() tints its panels and leaves the gaps and the centre disc
  # white. NULL (default) leaves a plain white figure.
  if (!is.null(back_color)) {
    bg <- list()
    for (i in seq_len(n)) {
      bg[[length(bg) + 1]] <- ggplot2::annotate("rect",
        xmin = r_start, xmax = r_end,
        ymin = ring_outer[i] - ring_width, ymax = ring_outer[i],
        fill = back_color, alpha = back_alpha, color = NA)
    }
    L <- c(bg, L)
  }

  # === 6. TRACK LABELS ===
  if (bw_label_pos != "none") {
    if (bw_label_pos == "radial") {
      # Anchored on the ring's own outer edge at the region start angle. The
      # text is drawn unrotated after the polar transform, so hjust = 0.5
      # straddles the spoke (it used to hang entirely to the left) and vjust
      # lifts it one line clear of the ring edge, above the ylim value that
      # sits just left of the spoke.
      for (i in seq_len(n)) {
        L[[length(L) + 1]] <- ggplot2::annotate("text",
          x     = r_start,
          y     = ring_outer[i],
          label = bw_labels[i],
          size  = 0.28 * base_size,
          color = bw_label_colors[i],
          hjust = 0.5,
          vjust = -1.15)
      }
    } else {
      # Center stack along the top spoke (theta = 0): increasing radius
      # descends from the pole, giving a centered vertical list. Spacing and
      # font scale with base_size so the whole list stays inside the inner
      # disc (below the innermost ring) without overlapping the rings.
      spacing <- min(0.6, (inner_disc - 0.7) / max(n - 1L, 1L))
      for (i in seq_len(n)) {
        L[[length(L) + 1]] <- ggplot2::annotate("text",
          x     = r_start,
          y     = 0.15 + (i - 1) * spacing,
          label = bw_labels[i],
          size  = 0.20 * base_size,
          color = bw_label_colors[i],
          hjust = 0.5,
          vjust = 0.5)
      }
    }
    # BED track labels share the radial slot of their own ring.
    if (has_bed && bw_label_pos == "radial") {
      for (i in seq_along(bed_tracks)) {
        if (is.null(bed_tracks[[i]])) next
        L[[length(L) + 1]] <- ggplot2::annotate("text",
          x     = r_start,
          y     = bed_outer,
          label = bed_labels[i],
          size  = 0.28 * base_size,
          color = bed_colors[i],
          hjust = 0.5,
          vjust = -0.25)
      }
    }
  }

  # === 7. PLOT ===
  base_theme <- switch(theme,
    void     = ggplot2::theme_void(base_size = 10),
    bw       = ggplot2::theme_bw(base_size = 10),
    minimal  = ggplot2::theme_minimal(base_size = 10)
  )

  p <- ggplot2::ggplot() +
    L +
    ggplot2::scale_x_continuous(
      expand = c(0, 0),
      limits = c(r_start, r_end)
    ) +
    ggplot2::scale_y_continuous(
      expand = c(0, 0),
      limits = c(0, max_radius)
    ) +
    ggplot2::coord_polar(theta = "x", start = 0, clip = "off") +
    base_theme +
    ggplot2::theme(
      axis.text         = ggplot2::element_blank(),
      axis.ticks        = ggplot2::element_blank(),
      axis.title        = ggplot2::element_blank(),
      panel.grid.major  = ggplot2::element_blank(),
      panel.grid.minor  = ggplot2::element_blank(),
      panel.border      = ggplot2::element_blank(),
      plot.margin       = ggplot2::margin(15, 15, 15, 15),
      legend.position   = "none"
    )

  attr(p, "width")  <- width
  attr(p, "height") <- height
  p
}
