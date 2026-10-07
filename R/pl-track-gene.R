
#' Gene model track — exons, CDS, UTR, strand arrows, and labels
#'
#' Renders gene structure browser-style: exons as filled rectangles — CDS as tall
#' rectangles, UTR (5'/3', derived as exon \ CDS) as shorter rectangles
#' (\code{utr_height_ratio} of CDS height). Exons are connected by a thin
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
#' @param exon_color Fill colour for exon/CDS/UTR rectangles (no outline is
#'   drawn). Scalar or per-gene vector.
#' @param exon_width (Legacy, ignored in the genome browser rectangle mode.)
#' @param exon_height Exon/CDS rectangle height as a fraction of the row
#'   height (default 0.3, the genome browser-like thin exons). UTR rectangles render at
#'   \code{utr_height_ratio} × this height.
#' @param utr_height_ratio UTR height relative to CDS height (default 0.5,
#'   i.e. UTR is half the CDS height — clearly visible).
#' @param intron_color Backbone line colour (\code{NULL} = inherit exon fill).
#' @param intron_width Backbone line width.
#' @param intron_linetype Backbone line type (\code{"solid"},
#'   \code{"dashed"}, etc.).
#' @param arrow_color Arrow colour. \code{NULL} (default) uses the gene fill
#'   colour. Chevrons are drawn on introns only (never inside exons).
#' @param arrow_size Overall chevron scale (default 1) — scales height and
#'   depth for both \code{"open"} and \code{"closed"} chevrons (open stroke
#'   width scales along).
#' @param arrow_type Arrowhead style: \code{"open"} (hollow, the genome browser default) or
#'   \code{"closed"}.
#' @param arrow_height_ratio Chevron height as a fraction of the CDS block
#'   height (default 0.1 — small the genome browser-like marks). Chevrons scale with each
#'   block and their angle is normalised across genes, so they render a
#'   consistent shape on every gene; raise it for larger marks.
#' @param gene_label Column used for gene labels: \code{"gene_name"},
#'   \code{"gene_id"}, \code{"transcript_name"}, or \code{"none"}.
#' @param label_size Text size for gene name labels. Callers that know the
#'   panel's inch-per-row scale should pre-shrink this for dense panels: the
#'   label has a fixed physical size (mm) while rows scale with the panel, so
#'   a label taller than its row stacks onto the label above it.
#' @param label_color Text colour for gene name labels.
#' @param label_face Font face for gene labels.
#' @param show_gene_len If \code{TRUE} (default), append gene length and strand
#'   to the label (e.g. \code{"BRCA1 126.0kb <-"}); if \code{FALSE}, show the
#'   gene name only (useful in narrow multi-region columns).
#' @param text_pos Label horizontal position: \code{"middle"} (default),
#'   \code{"left"}, or \code{"right"}.
#' @param rel_text_dist Vertical offset of labels above transcript line,
#'   as a fraction of gene_height (default 0.3).
#' @param fill_override Optional per-gene fill colours (aligned with
#'   `gene_data` by position). A non-NA entry beats both `exon_color` and
#'   the `exon_color_by` palette for that gene — used to honour a matching
#'   `gene_color` key. `NULL` (default) disables the override.
#' @param view_start,view_end Optional panel x-bounds (genomic coordinates).
#'   When supplied, \code{text_pos = "middle"} labels are auto-shifted inward
#'   if the gene sits near a view edge, so the label stays inside the panel
#'   instead of being clipped. \code{NULL} (default) keeps the original
#'   centred placement.
#' @param exon_color_by Column whose values are mapped to per-gene or
#'   per-transcript colours: \code{"gene_name"}, \code{"gene_id"}, or
#'   \code{"transcript_name"} (transcript-level mapping only in expand mode).
#' @param exon_color_palette Palette name used for the \code{exon_color_by}
#'   value→colour mapping (default \code{"Set2"}).
#' @param transcript_style \code{"collapse"} (one merged row per gene) or
#'   \code{"expand"} (one row per transcript/isoform, stacked, each labelled
#'   with its transcript name). Default \code{"collapse"}.
#' @param transcript_show Optional character vector of transcript names to
#'   display in expand mode (\code{NULL} = all, longest first). If a requested
#'   name is not found, the remaining transcripts are shown with a warning.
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
                             exon_color = "#443983",
                             exon_width = NULL, exon_height = 0.3,
                             utr_height_ratio = 0.5,
                             intron_color = NULL, intron_width = 0.5,
                             intron_linetype = "solid",
                             arrow_color = NULL, arrow_size = 1,
                             arrow_type = c("open", "closed"),
                             arrow_height_ratio = 0.1,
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
                             exon_color_palette = "Set2",
                             transcript_style = c("collapse", "expand"),
                             transcript_show = NULL,
                             gene_color = NULL,
                             fill_override = NULL,
                             label_headroom = 0) {
  if (is.null(gene_data)) {
    return(NULL)
  }

  arrow_type  <- match.arg(arrow_type)
  gene_label  <- match.arg(gene_label)
  transcript_style  <- match.arg(transcript_style)
  text_pos    <- match.arg(text_pos)

  layers <- list()

  # Normalize to multi-gene list
  if (!is.null(gene_data$id) && !is.null(gene_data$start)) {
    gene_data <- list(gene_data)
  }

  n_genes <- length(gene_data)

  # the genome browser rectangle style: exons as rectangles — CDS = tall rect, UTR = short
  # rect (~utr_height_ratio of CDS). Rectangles are sized relative to each
  # row's height (passed in as row_h); exon_height sets the CDS height as a
  # fraction of the row. The intron backbone + strand arrows remain line
  # segments. exon_width (legacy line width from the old line
  # style) is ignored.
  bb_lw  <- intron_width
  # View width (genomic) — used to size chevrons relative to the panel scale.
  vw <- if (!is.null(view_start) && !is.null(view_end)) view_end - view_start else NA_real_

  # exon_color_by: map the chosen column's values (gene_name / gene_id /
  # transcript_name) onto distinct palette colours instead of using the raw
  # value as a colour name.
  exon_color_map <- NULL
  if (!is.null(exon_color_by)) {
    key_vals <- character(0)
    for (gm in gene_data) {
      if (identical(exon_color_by, "transcript_name") &&
          transcript_style == "expand" && !is.null(gm$transcripts)) {
        key_vals <- c(key_vals, vapply(gm$transcripts,
          function(tx) as.character(tx$transcript_name %||% ""), character(1)))
      } else {
        key_vals <- c(key_vals, as.character(gm[[exon_color_by]] %||% ""))
      }
    }
    key_vals <- unique(key_vals[nzchar(key_vals)])
    if (length(key_vals) > 0) {
      cols <- palette_colors(exon_color_palette, length(key_vals))
      names(cols) <- key_vals
      exon_color_map <- cols
    }
  }

  # Draw one row (backbone + strand arrows + exon/CDS/UTR rectangles) at y = gy.
  # Shared by the collapse (one row per gene) and expand (one row per
  # transcript) branches, so both render identically per row.
  draw_row <- function(ex, cd, gy, row_h, strand_dir, gstart, gend, fill_color) {
    L <- list()
    gwidth <- gend - gstart
    cds_half <- row_h * exon_height / 2   # CDS rect = exon_height * row_h tall
    utr_half <- cds_half * utr_height_ratio
    # Unified colour: intron backbone + strand arrows inherit the exon fill
    # unless explicitly set (the genome browser style — one colour per gene).
    bb_col  <- intron_color %||% fill_color
    arr_col <- arrow_color  %||% fill_color
    has_cds <- !is.null(cd) && nrow(cd) > 0

    # Intron backbone (thin line connecting exons); drawn first so the exon
    # rectangles cover it within exons.
    L[[length(L) + 1]] <- ggplot2::annotate("segment",
      x = gstart, xend = gend, y = gy, yend = gy,
      color = bb_col, linewidth = bb_lw, linetype = intron_linetype)

    # Exon rectangles: CDS tall, UTR short (exon \ CDS). Non-coding exons
    # render at CDS height. No outline (the genome browser fills). Sub-view-sized blocks
    # (tiny internal exons, hairline UTR slivers) are widened to a minimum
    # visible width so they don't collapse into hairlines nobody can read;
    # clamped to the view so growth never bleeds past the panel edges.
    widen_min <- function(df) {
      if (is.null(df) || nrow(df) == 0 || is.na(vw)) return(df)
      min_w <- 0.0025 * vw
      w <- df$end - df$start
      grow <- pmax(min_w - w, 0) / 2
      df$start <- pmax(df$start - grow, view_start %||% -Inf)
      df$end   <- pmin(df$end + grow, view_end %||% Inf)
      df[df$end > df$start, , drop = FALSE]
    }
    if (has_cds) {
      ex_ir <- IRanges::IRanges(ex$start, ex$end)
      cd_ir <- IRanges::IRanges(cd$start, cd$end)
      utr_ir <- IRanges::setdiff(ex_ir, cd_ir)
      if (length(utr_ir) > 0) {
        L[[length(L) + 1]] <- ggplot2::geom_rect(
          data = widen_min(as.data.frame(utr_ir)),
          mapping = ggplot2::aes(xmin = .data$start, xmax = .data$end),
          ymin = gy - utr_half, ymax = gy + utr_half,
          fill = fill_color)
      }
      L[[length(L) + 1]] <- ggplot2::geom_rect(
        data = widen_min(cd),
        mapping = ggplot2::aes(xmin = .data$start, xmax = .data$end),
        ymin = gy - cds_half, ymax = gy + cds_half,
        fill = fill_color)
    } else {
      L[[length(L) + 1]] <- ggplot2::geom_rect(
        data = widen_min(ex),
        mapping = ggplot2::aes(xmin = .data$start, xmax = .data$end),
        ymin = gy - cds_half, ymax = gy + cds_half,
        fill = fill_color)
    }

    # Strand-direction chevrons along the gene body (the genome browserFeatureRenderer.
    # drawStrandArrows style): a regular grid of marks in the gene colour
    # (or an explicit arrow_color). Chevrons that fall INSIDE an exon are
    # dropped entirely — the white-on-CDS arrows read inconsistently against
    # varied exon widths, and direction stays legible from the intron marks
    # alone. Chevrons are drawn in DATA units with vertical extent scaled to
    # the CDS block height, so they stay proportionate at any panel size.
    {
      # Fixed chevron density: 10 per gene span (evenly spaced from
      # 0 to 1 in steps of 0.1). Guard the degenerate case — a gene shorter
      # than one step makes seq() error on the 'by' sign — with a single
      # mid-gene mark.
      step <- gwidth * 0.1
      if (step < 1) step <- 1
      xs <- if (gwidth > step)
        seq(gstart + step / 2, gend - step / 2, by = step)
      else
        (gstart + gend) / 2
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
      # arrow_size scales the whole mark (height + depth) for both open and
      # closed chevrons (0.3 = the original baseline); open strokes also widen.
      ch_scale <- arrow_size / 0.3
      ah <- ah * ch_scale
      dx <- dx * ch_scale
      if (dx < 1) dx <- 1
      if (dx > step * 0.45) dx <- step * 0.45
      if (!is.na(vw)) dx <- min(dx, vw * 0.02)
      ch_lw <- arrow_size * 0.5
      # Vectorised chevrons: one geom over a built frame instead of 2 layers
      # per arrow (~20 layers per transcript row at the default density)
      in_exon <- vapply(xs, function(x) any(ex$start <= x & ex$end >= x), logical(1))
      keep <- !in_exon                     # intron chevrons only
      if (any(keep)) {
        xsv  <- xs[keep]
        cols <- rep(arr_col, length(xsv))
        xb   <- if (strand_dir == "+") xsv - dx else xsv + dx
        if (arrow_type == "closed") {
          # Filled chevron triangle: apex on the backbone at xsv, wings at
          # xb = xsv ± dx (towards the 5' end), so it points along the strand.
          ch_df <- data.frame(
            x = c(xsv, xb, xb),
            y = c(rep(gy, length(xsv)),
                  rep(gy + ah, length(xsv)),
                  rep(gy - ah, length(xsv))),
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
  fill_for <- function(gi, gm, tx = NULL) {
    # Per-gene override (from a matching `gene_color` key) beats both the
    # blanket `exon_color` and the `exon_color_by` palette: it is the more
    # specific request, and letting the category colour win made
    # gene_color = c("Pomc" = "red") look like a no-op.
    if (!is.null(fill_override) && length(fill_override) >= gi &&
        !is.na(fill_override[gi])) {
      return(unname(fill_override[gi]))
    }
    if (!is.null(exon_color_map)) {
      key <- if (identical(exon_color_by, "transcript_name") && !is.null(tx)) {
        tx$transcript_name %||% ""
      } else {
        as.character(gm[[exon_color_by]] %||% "")
      }
      if (nzchar(key) && key %in% names(exon_color_map)) {
        return(unname(exon_color_map[[key]]))
      }
    }
    fc <- if (is.null(exon_color) || length(exon_color) == 0) {
      "#443983"
    } else if (length(exon_color) >= gi && !is.na(exon_color[gi])) {
      exon_color[gi]
    } else {
      exon_color[1]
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
    # transcripts; the row area is gene_height minus the label headroom, so
    # the top row and its label stay clear of the panel border. All isoforms
    # render (transcript_show selects specific ones).
    n_tx_per_gene <- vapply(gene_data, function(gm) {
      if (!is.null(gm$transcripts)) length(gm$transcripts) else 1L
    }, integer(1))
    total_rows <- max(sum(n_tx_per_gene), 1L)
    row_h <- (gene_height - headroom) / total_rows

    rr <- 1  # 1-based row index from the bottom
    for (gi in seq_len(n_genes)) {
      gm <- gene_data[[gi]]
      txs <- if (!is.null(gm$transcripts) && length(gm$transcripts) > 0) {
        gm$transcripts
      } else {
        # No transcript breakdown: render the merged gene as a single row.
        list(list(exons = gm$exons, cds = gm$cds, strand = gm$strand,
                  transcript_name = gm$transcript_name))
      }
      if (!is.null(transcript_show)) {
        wanted <- unique(as.character(transcript_show))
        kept <- Filter(function(tx) {
          nm <- tx$transcript_name %||% ""
          !is.null(nm) && !is.na(nm) && as.character(nm) %in% wanted
        }, txs)
        if (length(kept) == 0) {
          warning("transcript_show matched no transcripts for gene ", gm$id,
                  "; showing all isoforms", call. = FALSE)
        } else {
          # Keep the caller's requested order when given
          order_idx <- match(vapply(kept, function(tx) as.character(tx$transcript_name %||% ""), character(1)),
                             wanted)
          txs <- kept[order(order_idx)]
        }
      }
      for (tx in txs) {
        fc <- fill_for(gi, gm, tx)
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
        # Expand mode labels each isoform row with its transcript name
        # (the genome browser "RefSeq All" style), so the isoforms are identifiable. The
        # label sits LEFT of the transcript start (right-aligned) so it never
        # overlaps the first exon; near the left view edge there is no room,
        # so it falls back to the right of the start. gene_label = "none"
        # turns these off along with the gene labels.
        tx_nm <- tx$transcript_name %||% ""
        if (gene_label != "none" && nzchar(tx_nm)) {
          vw_range <- if (!is.null(view_start) && !is.null(view_end))
            view_end - view_start else NA_real_
          left_room <- is.na(vw_range) ||
            (gstart - view_start) > 0.2 * vw_range
          layers[[length(layers) + 1]] <- ggplot2::annotate("text",
            x = if (left_room) gstart - 0.005 * vw_range else gstart,
            y = gy,
            label = tx_nm, size = label_size * 0.8,
            color = label_color,
            hjust = if (left_room) 1 else 0, vjust = 0.5)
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
