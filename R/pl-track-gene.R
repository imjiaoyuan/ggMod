
#' Gene model track — exons, CDS, UTR, strand arrows, and labels
#'
#' Renders gene structure browser-style: exons as filled rectangles — CDS as tall
#' rectangles, UTR (5'/3', derived as exon \ CDS) as shorter rectangles
#' (\code{cds_height_ratio} of CDS height). Exons are connected by a thin
#' intron backbone with directional strand arrows. Non-coding transcripts
#' render all exons at CDS height.
#'
#' @importFrom ggplot2 aes annotate geom_segment geom_rect


#' Add gene model layer
#'
#' @param gene_data Gene model list (single gene or list of genes). Each gene
#'   is a list with \code{id}, \code{start}, \code{end}, \code{strand},
#'   \code{exons} (data.frame with \code{start}/\code{end}), and optionally
#'   \code{cds} (data.frame with \code{start}/\code{end} for CDS regions).
#' @param y_position Y-position for the gene track bottom.
#' @param gene_height Height of the gene track.
#' @param exon_fill Fill colour for exon/CDS/UTR rectangles.
#' @param exon_color Outline colour for rectangles (\code{NA} = no outline).
#' @param exon_width (Legacy, ignored in the genome browser rectangle mode.)
#' @param exon_height (Legacy, ignored — rectangles are sized per-row.)
#' @param cds_height_ratio UTR height relative to CDS height (default 0.5,
#'   i.e. UTR is half the CDS height — clearly visible, matching ).
#' @param intron_color Backbone line colour (\code{NULL} = inherit exon fill).
#' @param intron_width Backbone line width.
#' @param intron_style Backbone line type (\code{"solid"}, \code{"dashed"}, etc.).
#' @param arrow_color Arrow colour (\code{NULL} = inherit exon fill).
#' @param arrow_size Arrow marker size.
#' @param arrow_type Arrowhead style: \code{"open"} (hollow, the genome browser default) or
#'   \code{"closed"}.
#' @param arrow_break Arrow spacing density (default 0.1, matching 
#'   \code{mid_place=seq(0,1,0.1)}). Smaller values = more arrows. Set to
#'   0 to disable arrows.
#' @param arrow_height_ratio Chevron height as a fraction of the CDS block
#'   height (default 1.0 = chevron spans the full block). Chevrons scale with
#'   each block and their angle is normalised across genes, so they render a
#'   consistent shape on every gene; lower this (e.g. 0.5) for smaller marks.
#' @param gene_label Column used for gene labels: \code{"gene_name"},
#'   \code{"gene_id"}, \code{"transcript_name"}, or \code{"none"}.
#' @param label_size Text size for gene name labels.
#' @param label_color Text colour for gene name labels.
#' @param label_face Font face for gene labels.
#' @param show_gene_len If \code{TRUE} (default), append gene length and strand
#'   to the label (e.g. \code{"BRCA1 126.0kb <-"}); if \code{FALSE}, show the
#'   gene name only (useful in narrow multi-region columns).
#' @param text_pos Label horizontal position: \code{"middle"} (default),
#'   \code{"left"}, or \code{"right"}.
#' @param rel_text_dist Vertical offset of labels above transcript line,
#'   as a fraction of gene_height (default 0.3).
#' @param view_start,view_end Optional panel x-bounds (genomic coordinates).
#'   When supplied, \code{text_pos = "middle"} labels are auto-shifted inward
#'   if the gene sits near a view edge, so the label stays inside the panel
#'   instead of being clipped. \code{NULL} (default) keeps the original
#'   centred placement.
#' @param exon_color_by Column to colour exons by (e.g. \code{"gene_name"}).
#' @param transcript_style \code{"collapse"} (one merged row per gene) or
#'   \code{"expand"} (one row per transcript/isoform, stacked). Default
#'   \code{"expand"}.
#' @param transcript_label In expand mode, also draw per-transcript names
#'   (\code{"expand"}) or only the gene-level label (\code{"collapse"}).
#' @param max_transcripts Cap on transcripts drawn per gene in expand mode
#'   (\code{Inf} = no limit; longest first).
#' @param gene_color Named vector of gene-to-color mappings.
#' @param label_headroom Vertical space (in \code{gene_height} units) reserved
#'   above the transcript rows for the gene-name labels. Gene labels have a
#'   fixed physical size (mm) while rows scale with the panel, so without
#'   headroom a multi-transcript panel draws its top row hard against the
#'   panel border with the label overlapping both. Callers that know the
#'   panel's inch-per-unit scale should pass the label height in data units
#'   (default 0 = no headroom, legacy behaviour).
#' @return A list of ggplot2 layer objects.
#' @export
layer_gene_model <- function(gene_data, y_position = 1, gene_height = 0.5,
                             exon_fill = "#443983", exon_color = NA,
                             exon_width = NULL, exon_height = NULL,
                             cds_height_ratio = 0.5,
                             intron_color = NULL, intron_width = 0.3,
                             intron_style = "solid",
                             arrow_color = NULL, arrow_size = 0.3,
                             arrow_type = c("open", "closed"),
                             arrow_break = 0.1,
                             arrow_height_ratio = 1.0,
                             gene_label = c("gene_name", "gene_id",
                                            "transcript_name", "none"),
                             label_size = 2.5, label_color = "#333333",
                             label_face = "plain",
                             show_gene_len = TRUE,
                             text_pos = c("middle", "left", "right"),
                             rel_text_dist = 0.4,
                             view_start = NULL,
                             view_end = NULL,
                             exon_color_by = NULL,
                             transcript_style = c("expand", "collapse"),
                             transcript_label = c("collapse", "expand"),
                             max_transcripts = Inf,
                             gene_color = NULL,
                             label_headroom = 0) {
  if (is.null(gene_data)) {
    return(NULL)
  }

  arrow_type  <- match.arg(arrow_type)
  gene_label  <- match.arg(gene_label)
  transcript_style  <- match.arg(transcript_style)
  transcript_label  <- match.arg(transcript_label)
  text_pos    <- match.arg(text_pos)

  layers <- list()

  # Normalize to multi-gene list
  if (!is.null(gene_data$id) && !is.null(gene_data$start)) {
    gene_data <- list(gene_data)
  }

  n_genes <- length(gene_data)

  # the genome browser rectangle style: exons as rectangles — CDS = tall rect, UTR = short
  # rect (~cds_height_ratio of CDS). Rectangles are sized relative to each
  # row's height (passed in as row_h). The intron backbone + strand arrows
  # remain line segments. exon_height/exon_width (legacy line widths from the
  # old  line style) are ignored.
  bb_lw  <- intron_width
  # View width (genomic) — used to size chevrons relative to the panel scale.
  vw <- if (!is.null(view_start) && !is.null(view_end)) view_end - view_start else NA_real_
  # geom_rect outline colour (NA -> transparent, avoiding ggplot's
  # "Ignoring empty aesthetic: colour" warning)
  rect_outline <- exon_color
  if (is.null(rect_outline) || (length(rect_outline) == 1 && is.na(rect_outline)))
    rect_outline <- "transparent"

  # Draw one row (backbone + strand arrows + exon/CDS/UTR rectangles) at y = gy.
  # Shared by the collapse (one row per gene) and expand (one row per
  # transcript) branches, so both render identically per row.
  draw_row <- function(ex, cd, gy, row_h, strand_dir, gstart, gend, fill_color) {
    L <- list()
    gwidth <- gend - gstart
    cds_half <- row_h * 0.30           # CDS rect = 0.6 * row_h tall
    utr_half <- cds_half * cds_height_ratio
    # Unified colour: intron backbone + strand arrows inherit the exon fill
    # unless explicitly set (the genome browser /  style — one colour per gene).
    bb_col  <- intron_color %||% fill_color
    arr_col <- arrow_color  %||% fill_color
    has_cds <- !is.null(cd) && nrow(cd) > 0

    # Intron backbone (thin line connecting exons); drawn first so the exon
    # rectangles cover it within exons.
    L[[length(L) + 1]] <- ggplot2::annotate("segment",
      x = gstart, xend = gend, y = gy, yend = gy,
      color = bb_col, linewidth = bb_lw, linetype = intron_style)

    # Exon rectangles: CDS tall, UTR short (exon \ CDS). Non-coding exons
    # render at CDS height.
    if (has_cds) {
      ex_ir <- IRanges::IRanges(ex$start, ex$end)
      cd_ir <- IRanges::IRanges(cd$start, cd$end)
      utr_ir <- IRanges::setdiff(ex_ir, cd_ir)
      if (length(utr_ir) > 0) {
        L[[length(L) + 1]] <- ggplot2::geom_rect(
          data = as.data.frame(utr_ir),
          mapping = ggplot2::aes(xmin = .data$start, xmax = .data$end),
          ymin = gy - utr_half, ymax = gy + utr_half,
          fill = fill_color, color = rect_outline)
      }
      L[[length(L) + 1]] <- ggplot2::geom_rect(
        data = cd,
        mapping = ggplot2::aes(xmin = .data$start, xmax = .data$end),
        ymin = gy - cds_half, ymax = gy + cds_half,
        fill = fill_color, color = rect_outline)
    } else {
      L[[length(L) + 1]] <- ggplot2::geom_rect(
        data = ex,
        mapping = ggplot2::aes(xmin = .data$start, xmax = .data$end),
        ymin = gy - cds_half, ymax = gy + cds_half,
        fill = fill_color, color = rect_outline)
    }

    # Strand-direction chevrons, browser-style (the genome browserFeatureRenderer.drawStrandArrows):
    # a regular grid of open chevrons along the gene body. A chevron is WHITE
    # where it falls on a coding block (so it reads on the coloured exon, like
    # the genome browser's white exon arrows) and gene-coloured where it falls on an intron;
    # UTR portions of coding exons are skipped, matching the genome browser which clips its
    # white arrows to the CDS. Chevrons are drawn in DATA units with vertical
    # extent == CDS block height, so they scale with the block (not fixed in
    # inches) and stay proportionate at any panel size.
    if (arrow_break > 0) {
      step <- gwidth * arrow_break
      if (step < 1) step <- 1
      xs <- seq(gstart + step / 2, gend - step / 2, by = step)
      if (length(xs) == 0) xs <- (gstart + gend) / 2
      # Chevron geometry in DATA units, normalised across genes. Height tracks
      # the CDS block (arrow_height_ratio * cds_half per side) so the
      # chevron:Block ratio is identical for every gene. Depth (dx, genomic)
      # is derived from that height via the panel's genomic-per-y-unit scale.
      # The 0.15 factor targets ~45-degree strokes on typical gene panels
      # (track height ~1/6 of its width in inches); smaller values draw tall
      # skinny strokes that read as vertical lines. Bounded by half the arrow
      # spacing and 2% of the view so wide panels never stretch chevrons
      # into slanted lines.
      ah <- arrow_height_ratio * cds_half                                  # chevron half-height (y units)
      gpy <- (if (is.na(vw)) gwidth else vw) * 0.15 / gene_height          # genomic bp per y-unit (~6:1 panel aspect)
      dx <- ah * gpy
      if (dx < 1) dx <- 1
      if (dx > step * 0.45) dx <- step * 0.45
      if (!is.na(vw)) dx <- min(dx, vw * 0.02)
      ch_lw <- arrow_size * 0.5
      # Vectorised chevrons: one geom over a built frame instead of 2 layers
      # per arrow (~20 layers per transcript row at the default arrow_break)
      in_exon   <- vapply(xs, function(x) any(ex$start <= x & ex$end >= x), logical(1))
      in_coding <- if (has_cds)
        vapply(xs, function(x) any(cd$start <= x & cd$end >= x), logical(1)) else in_exon
      keep <- in_coding | !in_exon          # drop UTR-portion chevrons
      if (any(keep)) {
        xsv  <- xs[keep]
        cols <- ifelse(in_coding[keep], "white", arr_col)
        xb   <- if (strand_dir == "+") xsv - dx else xsv + dx
        if (arrow_type == "closed") {
          ch_df <- data.frame(
            x = rep(xsv, 3), y = rep(c(gy, gy + ah, gy - ah), each = length(xsv)),
            .g = rep(seq_along(xsv), 3),
            col = rep(cols, 3))
          L[[length(L) + 1]] <- ggplot2::geom_polygon(
            data = ch_df,
            ggplot2::aes(x = .data$x, y = .data$y, group = .data$.g),
            fill = ch_df$col, color = ch_df$col)
        } else {
          ch_df <- data.frame(
            x    = rep(xsv, 2),
            xend = rep(xb, 2),
            y    = rep(gy, 2),
            yend = rep(c(gy + ah, gy - ah), each = length(xsv)),
            col  = rep(cols, 2))
          L[[length(L) + 1]] <- ggplot2::geom_segment(
            data = ch_df,
            ggplot2::aes(x = .data$x, xend = .data$xend,
                         y = .data$y, yend = .data$yend),
            color = ch_df$col, linewidth = ch_lw, lineend = "round")
        }
      }
    }
    L
  }

  # Per-gene fill colour (applied to all of that gene's transcripts).
  fill_for <- function(gi, gm) {
    fc <- if (is.null(exon_fill) || length(exon_fill) == 0) {
      "#443983"
    } else if (length(exon_fill) >= gi && !is.na(exon_fill[gi])) {
      exon_fill[gi]
    } else {
      exon_fill[1]
    }
    if (!is.null(exon_color_by) && exon_color_by %in% names(gm)) {
      fc <- gm[[exon_color_by]]
    }
    fc
  }

  # One gene-level label at y = gy (edge-aware text_pos logic).
  draw_label <- function(gm, gy, row_h) {
    if (gene_label == "none") return(NULL)
    gene_width <- as.numeric(gm$end - gm$start)
    gene_len_kb <- round(gene_width / 1000, 1)
    strand_symbol <- if (!is.null(gm$strand)) {
      if (gm$strand == "+") "->" else if (gm$strand == "-") "<-" else ""
    } else ""
    label_name <- switch(gene_label,
      gene_name = gm$id,
      gene_id   = gm$gene_id %||% gm$id,
      transcript_name = gm$transcript_name %||% gm$id)
    label_text <- if (isTRUE(show_gene_len))
      sprintf("%s  %.1fkb %s", label_name, gene_len_kb, strand_symbol)
    else
      label_name
    label_x <- switch(text_pos,
      left   = gm$start,
      right  = gm$end,
      middle = (gm$start + gm$end) / 2)
    label_hjust <- switch(text_pos, left = 1, right = 0, middle = 0.5)
    # Clamp the anchor into the view: edge-clipped genes have true spans
    # (and midpoints) beyond the panel, which would push labels off-screen
    if (!is.null(view_start) && !is.null(view_end)) {
      label_x <- min(max(label_x, view_start), view_end)
    }
    # Edge-aware placement: keep the anchor at the gene midpoint but extend the
    # label inward when the gene sits near a view edge. Only for "middle".
    if (text_pos == "middle" &&
        !is.null(view_start) && !is.null(view_end)) {
      view_range <- view_end - view_start
      gene_mid <- (gm$start + gm$end) / 2
      if (view_range > 0) {
        if (gene_mid - view_start < 0.15 * view_range) {
          label_hjust <- 0
        } else if (view_end - gene_mid < 0.15 * view_range) {
          label_hjust <- 1
        }
      }
    }
    label_y <- gy + row_h * rel_text_dist
    # vjust = 0: the text sits fully above its anchor, so a fixed-mm label
    # never dips into the transcript row it names (with short rows — many
    # transcripts, small panel — a centred label overlaps the structure).
    ggplot2::annotate("text", x = label_x, y = label_y,
      label = label_text, size = label_size, color = label_color,
      fontface = label_face, hjust = label_hjust, vjust = 0)
  }

  # Space reserved above the transcript rows for the labels (see param doc).
  headroom <- min(max(label_headroom, 0), gene_height * 0.4)

  if (transcript_style == "expand") {
    # One row per transcript, stacked. Row height = row area / total
    # transcripts (capped); the row area is gene_height minus the label
    # headroom, so the top row and its label stay clear of the panel border.
    n_tx_per_gene <- vapply(gene_data, function(gm) {
      nt <- if (!is.null(gm$transcripts)) length(gm$transcripts) else 1L
      if (is.finite(max_transcripts)) as.integer(min(nt, max_transcripts)) else nt
    }, integer(1))
    total_rows <- max(sum(n_tx_per_gene), 1L)
    row_h <- (gene_height - headroom) / total_rows

    rr <- 1  # 1-based row index from the bottom
    for (gi in seq_len(n_genes)) {
      gm <- gene_data[[gi]]
      fc <- fill_for(gi, gm)
      txs <- if (!is.null(gm$transcripts) && length(gm$transcripts) > 0) {
        gm$transcripts
      } else {
        # No transcript breakdown: render the merged gene as a single row.
        list(list(exons = gm$exons, cds = gm$cds, strand = gm$strand,
                  transcript_name = gm$transcript_name))
      }
      if (is.finite(max_transcripts) && length(txs) > max_transcripts) {
        txs <- txs[seq_len(max_transcripts)]
      }
      for (tx in txs) {
        ex <- tx$exons
        if (is.null(ex) || nrow(ex) == 0) { rr <- rr + 1; next }
        cd <- tx$cds
        strand_dir <- if (!is.null(tx$strand)) tx$strand else "+"
        gy <- y_position + row_h * (rr - 0.5)
        # Row backbone from the transcript span (true, view-intersected),
        # not just exon extents, so edge-clipped genes run to the view edge
        gstart <- min(c(tx$start, ex$start)); gend <- max(c(tx$end, ex$end))
        for (l in draw_row(ex, cd, gy, row_h, strand_dir, gstart, gend, fc))
          layers[[length(layers) + 1]] <- l
        if (transcript_label == "expand" &&
            !is.null(tx$transcript_name) && nzchar(tx$transcript_name)) {
          layers[[length(layers) + 1]] <- ggplot2::annotate("text",
            x = gstart, y = gy - row_h * 0.1,
            label = tx$transcript_name, size = label_size * 0.8,
            color = label_color, hjust = 0, vjust = 1)
        }
        rr <- rr + 1
      }
      # One gene-level label at the top row of this gene's block.
      gy_top <- y_position + row_h * (rr - 1.5)
      lab <- draw_label(gm, gy_top, row_h)
      if (!is.null(lab)) layers[[length(layers) + 1]] <- lab
    }
  } else {
    # collapse: one row per gene (unchanged behaviour, via shared draw_row),
    # with the same label headroom so single-row panels keep the label inside.
    gene_y_h <- (gene_height - headroom) / max(n_genes, 1)
    for (gi in seq_len(n_genes)) {
      gm <- gene_data[[gi]]
      gy <- y_position + gene_y_h * (gi - 0.5)
      ex <- if (!is.null(gm$exons)) gm$exons else NULL
      if (is.null(ex) || nrow(ex) == 0) next
      fc <- fill_for(gi, gm)
      cd <- if (!is.null(gm$cds)) gm$cds else NULL
      strand_dir <- if (!is.null(gm$strand)) gm$strand else "+"
      # Same span rule as expand mode: gene span over exon extents
      gstart <- min(c(gm$start, ex$start)); gend <- max(c(gm$end, ex$end))
      for (l in draw_row(ex, cd, gy, gene_y_h, strand_dir, gstart, gend, fc))
        layers[[length(layers) + 1]] <- l
      lab <- draw_label(gm, gy, gene_y_h)
      if (!is.null(lab)) layers[[length(layers) + 1]] <- lab
    }
  }

  layers
}


#' Clip / filter gene models to a genomic view window
#'
#' Drops genes that lie (mostly) outside \code{[view_start, view_end]} and trims
#' the exons / CDS of the remainder to the window, so gene structures don't
#' stick out past the panel edges (relevant when the panel coord uses
#' \code{clip = "off"}). Genes overlapping the window by less than
#' \code{min_overlap_frac} of their own length (neighbours poking in at the
#' edge) are dropped entirely.
#'
#' @param gene_model List of gene entries (as from \code{\link{load_gtf_genes}}).
#' @param view_start,view_end Window bounds (genomic, 1-based).
#' @param min_overlap_frac Minimum overlap fraction of the gene length required
#'   to keep a partially-overlapping gene (default 0.05).
#' @return Filtered + clipped gene_model list.
#' @keywords internal
clip_genes_to_view <- function(gene_model, view_start, view_end,
                                min_overlap_frac = 0.05) {
  if (is.null(gene_model) || length(gene_model) == 0) return(gene_model)
  out <- list()
  for (gm in gene_model) {
    gs <- gm$start; ge <- gm$end
    glen <- as.numeric(ge - gs + 1L)
    if (glen <= 0) next
    ov <- max(0L, min(ge, view_end) - max(gs, view_start) + 1L)
    if (ov <= 0L) next                           # entirely outside the window
    if (ov / glen < min_overlap_frac) next       # neighbour poking in at the edge
    # clip exons to the view
    if (!is.null(gm$exons) && nrow(gm$exons) > 0) {
      ex <- gm$exons
      ex$start <- pmax(ex$start, view_start)
      ex$end   <- pmin(ex$end,   view_end)
      ex <- ex[ex$end >= ex$start, , drop = FALSE]
      if (nrow(ex) == 0) next
      gm$exons <- ex
    }
    # clip CDS to the view (may become empty for edge UTR-only overlaps)
    if (!is.null(gm$cds) && nrow(gm$cds) > 0) {
      cd <- gm$cds
      cd$start <- pmax(cd$start, view_start)
      cd$end   <- pmin(cd$end,   view_end)
      gm$cds <- cd[cd$end >= cd$start, , drop = FALSE]
    }
    # clip per-transcript exons/cds (expand mode) to the view
    if (!is.null(gm$transcripts) && length(gm$transcripts) > 0) {
      gm$transcripts <- lapply(gm$transcripts, function(tx) {
        if (!is.null(tx$exons) && nrow(tx$exons) > 0) {
          ex <- tx$exons
          ex$start <- pmax(ex$start, view_start)
          ex$end   <- pmin(ex$end,   view_end)
          tx$exons <- ex[ex$end >= ex$start, , drop = FALSE]
        }
        if (!is.null(tx$cds) && nrow(tx$cds) > 0) {
          cd <- tx$cds
          cd$start <- pmax(cd$start, view_start)
          cd$end   <- pmin(cd$end,   view_end)
          tx$cds <- cd[cd$end >= cd$start, , drop = FALSE]
        }
        if (!is.null(tx$exons) && nrow(tx$exons) > 0) {
          # Visible backbone: view-intersected true transcript span (the
          # pre-extended span), never wider than the clipped exons imply
          tx$start <- min(max(view_start, tx$start), min(tx$exons$start))
          tx$end   <- max(min(view_end, tx$end), max(tx$exons$end))
        }
        tx
      })
      # drop transcripts whose exons were entirely clipped away
      gm$transcripts <- Filter(
        function(tx) !is.null(tx$exons) && nrow(tx$exons) > 0,
        gm$transcripts)
    }
    # Visible backbone: view-intersected true gene span. The model carries
    # the full span from the GTF gene record, so edge-clipped genes keep
    # their backbone running to the view edge (browser-style) instead of
    # ending early at the last visible exon
    gm$start <- min(max(view_start, gm$start), min(gm$exons$start))
    gm$end   <- max(min(view_end, gm$end), max(gm$exons$end))
    out[[length(out) + 1L]] <- gm
  }
  out
}
