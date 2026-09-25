#' Map cytoband gieStain values to UCSC ideogram colours
#'
#' \code{gneg} is white, \code{gposNN} greys interpolate the NN percent
#' (gpos25 light ... gpos100 near-black; mouse assemblies use gpos33/66,
#' human gpos25/50/75), \code{acen} is the centromere red, \code{stalk} and
#' \code{gvar} are light structural greys. Unknown stains fall back to a
#' neutral grey.
#' @param stains Character vector of gieStain values.
#' @return Character vector of hex colours.
#' @keywords internal
cytoband_colors <- function(stains) {
  vapply(unname(stains), function(s) {
    if (s == "gneg") {
      "#FFFFFF"
    } else if (s == "acen") {
      "#B4014A"
    } else if (s == "stalk") {
      "#A0A0A0"
    } else if (s == "gvar") {
      "#AFAFAF"
    } else if (grepl("^gpos[0-9]+$", s)) {
      v <- as.integer(sub("gpos", "", s))
      lvl <- round(255 * (1 - 0.0075 * min(max(v, 0L), 100L)))
      grDevices::rgb(lvl, lvl, lvl, maxColorValue = 255)
    } else {
      "#D9D9D9"
    }
  }, character(1), USE.NAMES = FALSE)
}


#' Build the chromosome axis panel (ideogram strip)
#'
#' Draws a chromosome-level axis strip for the top of the track stack,
#' independent of the signal panels' x-range. Shades the cytobands from
#' \code{\link{read_cytoband}} and, when the assembly carries centromere
#' (\code{acen}) bands, renders the p and q arms as two flat-ended blocks
#' whose inner edges taper into inward-pointing centromere-red tips meeting
#' at the centromere, with italic p/q letters on the side opposite the ticks
#' so the viewed window's arm is readable at a glance. Assemblies whose
#' cytoBand table carries no \code{acen} rows (mm10, zebrafish) have no
#' centromere to place and render as one flat block. The axis spans the WHOLE chromosome and the viewed
#' window is marked with a red frame (kept at a minimum visible width so
#' narrow windows stay a box, not a hairline). Mb ticks with labels render
#' below or above the bar per \code{chr_ticklabels_pos}; \code{"none"} draws
#' neither ticks nor letters.
#'
#' @param start,end Viewed window (1-based inclusive).
#' @param window Optional drawn-frame window (`frame_xlim`); when given it
#'   replaces the red frame's nominal region, so the frame marks the window
#'   the composer's frames actually enclose.
#' @param cytoband data.frame from \code{read_cytoband()} (NULL renders
#'   nothing).
#' @param chr_ticklabels_pos \code{"below"} (default), \code{"above"}, or
#'   \code{"none"}.
#' @param base_size Base font size.
#' @param frame_frac Frame inset from each panel edge, as a share of the panel
#'   width: `c(left, right)`. The strip's panel is patchwork-aligned with the
#'   track panels, but the track FRAMES are inset from them (the left gutter is
#'   drawn as data layers left of the frame), and the chromosome is mapped onto
#'   the frame sub-interval so bar and frames share edges. `c(0, 0)` fills the
#'   panel.
#' @return A ggplot (theme_void strip) or NULL when nothing can be drawn.
#' @keywords internal
build_chr_axis_panel <- function(start, end,
                                 window = NULL,
                                 cytoband = NULL,
                                 chr_ticklabels_pos = c("below", "above", "none"),
                                 base_size = 10,
                                 frame_frac = c(0, 0)) {
  chr_ticklabels_pos <- match.arg(chr_ticklabels_pos)
  if (is.null(cytoband)) return(NULL)

  # Axis x-range: the whole chromosome when the cytoband extent is known.
  axis_start <- 1L
  axis_end <- max(cytoband$end)
  if (!is.finite(axis_end) || axis_end <= axis_start) return(NULL)
  axis_span <- axis_end - axis_start

  # Panel y-units: slim bar in the middle, ticks + labels on one side
  bar_b <- 0.38
  bar_t <- 0.62
  bar_mid <- (bar_b + bar_t) / 2
  p <- ggplot2::ggplot()

  # Centromere (acen bands) marks the p/q boundary
  cen <- cytoband[cytoband$gieStain == "acen" &
                  cytoband$end > axis_start & cytoband$start <= axis_end, ,
                  drop = FALSE]
  has_cen <- nrow(cen) > 0L
  bands <- cytoband[cytoband$gieStain != "acen" &
                    cytoband$end > axis_start & cytoband$start <= axis_end, ,
                    drop = FALSE]
  if (nrow(bands) == 0L && !has_cen) return(NULL)
  if (has_cen) {
    cs <- min(cen$start); ce <- max(cen$end)
    cen_x <- (cs + ce) / 2
    # Two-block chromosome: flat telomere ends, inner edges tapering into
    # inward-pointing tips that meet at the centromere (the acen extent
    # caps the tip so a wide centromere can't swallow an arm).
    tip_l <- min(cen_x - cs, 0.25 * (cen_x - axis_start))
    tip_r <- min(ce - cen_x, 0.25 * (axis_end - ce))
    body_l_end <- cen_x - tip_l
    body_r_start <- cen_x + tip_r
    # Band rects stay in the flat body of each arm, clear of the tips.
    if (nrow(bands) > 0L) {
      p_side <- bands$start < cen_x
      bands$xmin <- ifelse(p_side, pmax(bands$start, axis_start),
                           pmax(bands$start, body_r_start))
      bands$xmax <- ifelse(p_side, pmin(bands$end, body_l_end),
                           pmin(bands$end, axis_end))
      bands <- bands[bands$xmax > bands$xmin, , drop = FALSE]
    }
    p_hex <- data.frame(
      x = c(axis_start, axis_start, body_l_end, cen_x, body_l_end),
      y = c(bar_b, bar_t, bar_t, bar_mid, bar_b))
    q_hex <- data.frame(
      x = c(body_r_start, axis_end, axis_end, body_r_start, cen_x),
      y = c(bar_t, bar_t, bar_b, bar_b, bar_mid))
    # Centromere tips in the acen colour
    p_tip <- data.frame(
      x = c(body_l_end, cen_x, body_l_end),
      y = c(bar_b, bar_mid, bar_t))
    q_tip <- data.frame(
      x = c(body_r_start, cen_x, body_r_start),
      y = c(bar_b, bar_mid, bar_t))
    if (nrow(bands) > 0L) {
      bands$fill <- cytoband_colors(bands$gieStain)
      p <- p +
        ggplot2::geom_rect(
          data = bands,
          ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax,
                       ymin = bar_b, ymax = bar_t),
          fill = bands$fill, color = NA)
    }
    acen_col <- cytoband_colors("acen")
    p <- p +
      ggplot2::geom_polygon(data = p_tip,
        ggplot2::aes(x = .data$x, y = .data$y),
        fill = acen_col, color = NA) +
      ggplot2::geom_polygon(data = q_tip,
        ggplot2::aes(x = .data$x, y = .data$y),
        fill = acen_col, color = NA) +
      ggplot2::geom_polygon(data = p_hex,
        ggplot2::aes(x = .data$x, y = .data$y),
        fill = NA, color = "#555555", linewidth = 0.4) +
      ggplot2::geom_polygon(data = q_hex,
        ggplot2::aes(x = .data$x, y = .data$y),
        fill = NA, color = "#555555", linewidth = 0.4)
    # Arm letters opposite the tick labels (dropped together with the ticks
    # when chr_ticklabels_pos = "none")
    if (chr_ticklabels_pos != "none") {
      lab_y <- if (chr_ticklabels_pos == "below") bar_t + 0.16 else bar_b - 0.16
      lab_sz <- base_size / ggplot2::.pt * 0.9
      if (cs - axis_start > 0.06 * axis_span)
        p <- p + ggplot2::annotate("text", x = (axis_start + cs) / 2,
          y = lab_y, label = "p", size = lab_sz, color = "#666666",
          fontface = "italic")
      if (axis_end - ce > 0.06 * axis_span)
        p <- p + ggplot2::annotate("text", x = (ce + axis_end) / 2,
          y = lab_y, label = "q", size = lab_sz, color = "#666666",
          fontface = "italic")
    }
  } else {
    # No acen rows in the table at all (mm10 and zebrafish cytoBand tables are
    # q-only, UCSC simply omits the centromere): one flat block, no centromere.
    # Nothing is synthesised - an invented band would put a structure on the
    # axis that the assembly data does not actually have.
    if (nrow(bands) > 0L) {
      bands$xmin <- pmax(bands$start, axis_start)
      bands$xmax <- pmin(bands$end, axis_end)
      bands <- bands[bands$xmax > bands$xmin, , drop = FALSE]
      bands$fill <- cytoband_colors(bands$gieStain)
      p <- p +
        ggplot2::geom_rect(
          data = bands,
          ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax,
                       ymin = bar_b, ymax = bar_t),
          fill = bands$fill, color = NA)
    }
    p <- p +
      ggplot2::annotate("rect",
        xmin = axis_start, xmax = axis_end,
        ymin = bar_b, ymax = bar_t,
        fill = NA, color = "#555555", linewidth = 0.4)
  }

  # Viewed window: red frame on the chromosome, only when the window is
  # narrower than the axis span (a full-chromosome view is already the whole
  # bar). A minimum box width keeps narrow windows visible. `window` (the
  # caller's frame_xlim) overrides the nominal region so the frame matches
  # the track frames when a composer draws the data wider than the frames.
  if (!is.null(window)) {
    win_s <- suppressWarnings(min(as.numeric(window), na.rm = TRUE))
    win_e <- suppressWarnings(max(as.numeric(window), na.rm = TRUE))
    if (is.finite(win_s) && is.finite(win_e) && win_e > win_s) {
      start <- win_s; end <- win_e
    }
  }
  if (start - axis_start + (axis_end - end) > 0.005 * axis_span) {
    win_c <- (start + end) / 2
    win_w <- max(end - start, 0.008 * axis_span)
    p <- p +
      ggplot2::annotate("rect",
        xmin = max(win_c - win_w / 2, axis_start),
        xmax = min(win_c + win_w / 2, axis_end),
        ymin = 0.06, ymax = 0.94,
        fill = "#E11F26", alpha = 0.12, color = "#E11F26", linewidth = 0.7)
  }

  # Mb ticks + labels below or above the bar. Aim for 4-6 readable marks:
  # pretty() with n = 6 keeps whole-Mb steps in the 20-40 Mb range for
  # mammalian chromosome spans and never leaves a bare two-tick axis.
  ticks <- pretty(c(axis_start, axis_end), n = 6)
  ticks <- ticks[ticks >= axis_start & ticks <= axis_end]
  tick_lab <- if (axis_span >= 1e6) {
    scales::label_number(scale = 1e-6, accuracy = 0.1, suffix = " Mb")(ticks)
  } else {
    scales::label_number(scale = 1e-3, accuracy = 1, suffix = " kb")(ticks)
  }
  # Tick marks start AT the bar edge: the old 0.03 gap left them hovering in the
  # white space below the chromosome instead of reading as its axis (the
  # reviewer's "floating ticks" note). They are drawn heavy enough to read as
  # ink - a 0.3 pt hairline antialiases to the dull grey the reviewer saw - and
  # their labels are anchored by the near edge (`vjust`), not centred, so a
  # short strip cannot push the text back onto the ticks.
  if (chr_ticklabels_pos == "below") {
    y_in <- bar_b
    y_out <- bar_b - 0.11
    y_lab <- y_out - 0.05
    lab_vjust <- 1
  } else {
    y_in <- bar_t
    y_out <- bar_t + 0.11
    y_lab <- y_out + 0.05
    lab_vjust <- 0
  }
  if (chr_ticklabels_pos != "none") {
    for (i in seq_along(ticks)) {
      p <- p +
        ggplot2::annotate("segment",
          x = ticks[i], xend = ticks[i], y = y_in, yend = y_out,
          linewidth = 0.5, color = "#000000") +
        ggplot2::annotate("text",
          x = ticks[i], y = y_lab, label = tick_lab[i],
          size = base_size / ggplot2::.pt * 0.85, color = "#000000",
          vjust = lab_vjust)
    }
  }

  # Widen the panel by the frame inset so the chromosome lands on the frame
  # sub-interval: a bar filling the whole panel overhangs the track frames by
  # the gutter share (3.8 percent on a 10-in figure - the reviewer's
  # screenshot: the karyotype lined up with the gutter ticks, not the track
  # borders). Nudging the plot margin cannot do this, because patchwork
  # re-pads the panels to align them and swallows the offset.
  frame_frac <- c(frame_frac, 0, 0)[1:2]
  ff_l <- min(max(frame_frac[1], 0), 0.8)
  ff_r <- min(max(frame_frac[2], 0), 0.8)
  pad_l <- (ff_l / (1 - ff_l - ff_r)) * axis_span
  pad_r <- (ff_r / (1 - ff_l - ff_r)) * axis_span

  p +
    ggplot2::coord_cartesian(
      xlim = c(axis_start - pad_l, axis_end + pad_r), ylim = c(0, 1),
      expand = FALSE, clip = "off") +
    ggplot2::scale_x_continuous(expand = c(0, 0)) +
    ggplot2::theme_void() +
    ggplot2::theme(plot.margin = ggplot2::margin(t = 2, r = 8, b = 2, l = 4))
}


#' Normalise \code{ylim} into one window per track
#'
#' Accepts the three user forms - a global numeric \code{c(min, max)} applied
#' to every track, an unnamed list mapping positionally onto the tracks in
#' display order, or a named list keyed by \code{bw_labels} (tracks left
#' unnamed keep their free data-driven scale) - and returns a named list of
#' \code{length(bw_labels)} whose elements are either a length-2 numeric
#' window or NULL.
#'
#' @param ylim Global pair, positional list, or named list (NULL -> all free).
#' @param bw_labels Track labels in display order.
#' @param what Argument name for error messages.
#' @return Named list (names = bw_labels) of NULL / c(min, max) windows.
#' @keywords internal
normalize_ylim_windows <- function(ylim, bw_labels, what = "ylim") {
  n <- length(bw_labels)
  if (is.null(ylim)) {
    return(setNames(vector("list", n), bw_labels))
  }
  check_window <- function(w, idx) {
    w <- suppressWarnings(as.numeric(w))
    if (length(w) != 2L || any(!is.finite(w)) || w[1] >= w[2]) {
      stop(what, " window ", idx, " must be c(min, max) with min < max",
           call. = FALSE)
    }
    w
  }
  if (is.numeric(ylim)) {
    if (length(ylim) != 2L) {
      stop(what, ": numeric form must be length 2, c(min, max) - ",
           "use a list for per-track windows", call. = FALSE)
    }
    w <- check_window(ylim, 1L)
    return(setNames(rep(list(w), n), bw_labels))
  }
  if (!is.list(ylim)) {
    stop(what, " must be c(min, max) or a list of per-track c(min, max)",
         call. = FALSE)
  }
  if (any(vapply(ylim, function(x) !is.numeric(x) || length(x) != 2L,
                 logical(1)))) {
    stop(what, ": every list element must be a numeric c(min, max)",
         call. = FALSE)
  }
  # check_window() runs over indices (for error messages) - setNames keeps
  # the named-list form intact through the lapply
  ylim <- setNames(lapply(seq_along(ylim), function(i) check_window(ylim[[i]], i)),
                   names(ylim))
  nm <- names(ylim)
  named <- !is.null(nm) && any(nzchar(nm))
  if (!named) {
    if (length(ylim) == 1L) {
      return(setNames(rep(ylim, n), bw_labels))
    }
    if (length(ylim) != n) {
      stop(what, ": unnamed list needs one c(min, max) per track (got ",
           length(ylim), ", need ", n, ")", call. = FALSE)
    }
    return(setNames(ylim, bw_labels))
  }
  if (any(!nzchar(nm))) {
    stop(what, ": named windows must all carry a bw_labels name", call. = FALSE)
  }
  unknown <- setdiff(nm, bw_labels)
  if (length(unknown) > 0L) {
    warning(what, ": no track named ", paste(unknown, collapse = ", "),
            " in bw_labels; ignoring its window", call. = FALSE)
  }
  out <- setNames(vector("list", n), bw_labels)
  for (h in intersect(nm, bw_labels)) out[[h]] <- ylim[[h]]
  out
}


#' Multi-track bigwig signal browser plot
#'
#' Reads one or more bigWig files and renders a stacked track view with
#' optional gene annotation track. Each bigwig file becomes a horizontal
#' signal track with its own y-scale. Uses ggplot2 facet_wrap for clean
#' per-track layout (inspired by  trackVis).
#'
#' Save with \code{\link{save_plot}} - \code{width}/\code{height} are
#' attached to the returned plot as attributes, and \code{save_plot()}
#' honours them; a bare \code{ggsave()} does not, which is the usual reason
#' these two parameters appear to "have no effect".
#'
#' @param bw_files Character vector of paths to bigWig files (.bw / .bigwig).
#' @param gtf_file Path to GTF/GFF annotation file (bgzip+tabix indexed).
#' @param region browser-style region string \code{"chr:start-end"} defining the
#'   viewed window (default: derived from \code{gene} when given).
#' @param gene Query region by gene name (requires \code{gtf_file}).
#' @param upstream Upstream extension (bp) applied only when \code{gene}
#'   is given (default: 1000). Ignored when a region is supplied via
#'   \code{region}.
#' @param downstream Downstream extension (bp) applied only when \code{gene}
#'   is given (default: 1000). Ignored when a region is supplied via
#'   \code{region}.
#' @param y_scale \code{"free"} (per-track) or \code{"fixed"} (shared scale).
#' @param ylim Y-axis range. A length-2 numeric \code{c(min, max)} sets one
#'   shared window for every track (the view is clamped to it; negative values
#'   supported). A list sets per-track windows instead: unnamed elements map
#'   positionally onto the tracks in display order, or name them by
#'   \code{bw_labels} - \code{list(RNA = c(0, 10), Pacbio = c(0, 100))} caps
#'   two tracks while unlisted ones keep their free data-driven scale.
#'   Per-track windows imply \code{y_scale = "free"} (a warning is issued when
#'   \code{"fixed"}); windowed tracks report their window in the
#'   \code{show_ylim} range text. Not supported with \code{bw_ht} tiles
#'   (warns and is ignored).
#' @param ylim_pos_ratio X,Y position of y-axis range text as fraction of
#'   panel (default: \code{c(0.01, 0.8)}).
#' @param bw_labels Character vector of display labels (default: file basenames
#'   without extension).
#' @param bw_colors Character vector of fill colours (default: Set1 palette).
#' @param bw_order Character vector of signal-track labels in desired display
#'   order (top to bottom).
#' @param bw_space Vertical spacing between signal tracks in cm (default:
#'   0.5).
#' @param bw_label_pos Track label display mode: \code{"strip"} (facet strip
#'   text, default), \code{"inside"} (in-track text), or \code{"none"}.
#' @param bw_label_colors Track label colour(s) (default: \code{"black"}).
#'   Recycled over tracks when more than one is given.
#' @param bw_label_pos_ratio X,Y position as fraction of panel for in-track
#'   labels (default: \code{c(0.99, 0.8)}). Only used when
#'   \code{bw_label_pos = "inside"}.
#' @param bw_alpha Fill transparency (default: 0.7).
#' @param back_color Add alternating per-track background shading
#'   (default: FALSE).
#' @param back_alpha Background shading transparency (default: 0.15).
#' @param highlight_region Genomic interval(s) to highlight. Accepts:
#'   a single \code{"start-end"} string, a character vector of intervals,
#'   or a data.frame with \code{xmin}, \code{xmax} columns (and optional
#'   \code{color}, \code{alpha} columns for per-region styling).
#' @param highlight_color Fill colour for highlight regions (default:
#'   \code{"#FFE066"}). Overridden by per-row \code{color} column when
#'   \code{highlight_region} is a data.frame.
#' @param highlight_alpha Alpha transparency for highlight regions
#'   (default: 0.25).
#' @param bw_ht Render bigwig signal as heatmap tiles instead of filled bars.
#' @param bw_ht_low Low colour for heatmap gradient (default: \code{"#FFF7EC"}).
#' @param bw_ht_high High colour for heatmap gradient (default:
#'   \code{"#1A1A6B"}).
#' @param x_label X-axis label (default: chromosome coordinates). When
#'   \code{x_label_pos = "top"}, promoted to a centred plot title and the
#'   auto region subtitle (\code{chr:start-end}) is dropped. A bottom
#'   \code{x_label} that restates the region string is not drawn, so the
#'   coordinates render only once (as the region subtitle).
#' @param x_label_pos X-axis label position: \code{"bottom"} (default, axis
#'   title), \code{"top"} (centred plot title), or \code{"none"}. Mirrors
#'   \code{x_axis_pos}; \code{"top"} lets \code{x_label} (e.g. a coordinate
#'   string) headline the plot in place of the top-left region subtitle.
#' @param x_axis_pos X-axis position: \code{"bottom"}, \code{"top"},
#'   or \code{"none"}.
#' @param x_axis_breaks X-axis breaks: \code{NULL} (auto), an integer
#'   (exact number of evenly-spaced tick marks), or a numeric vector
#'   (exact positions).
#' @param x_axis_angle X-axis text angle in degrees (default: 0).
#' @param binSize Target bin size in bp for aggregation (default: NULL,
#'   uses finest bigwig zoom level).
#' @param show_ylim Show y-axis range text inside each track
#'   (e.g. \code{"[0-123]"}). Default: \code{TRUE}.
#' @param baseline_width Line width for the y=0 baseline (default: 0.3).
#' @param regions Character vector of region strings (\code{"chr:start-end"}) or
#'   a data.frame with \code{chrom}/\code{start}/\code{end} columns. When given
#'   (or when \code{genes} is given), enters multi-region grid mode and delegates
#'   to \code{\link{plot_bigwig_grid}}; single-region params are then ignored.
#' @param genes Character vector of gene names (requires \code{gtf_file}).
#'   Triggers multi-region grid mode, like \code{regions}.
#' @param gtf_tag GTF attribute tag for gene lookup (default \code{"gene_name"}).
#'   Grid mode only.
#' @param ncol Number of columns in the grid (default: 1). Grid mode only.
#' @param row_space Vertical spacer between stacked region bands (default 0.5).
#'   Grid mode only.
#' @param col_space Horizontal spacer between side-by-side region columns
#'   (default 0.08; only when \code{ncol > 1}). Grid mode only.
#' @param facet_yscale Y-axis scale across regions: \code{"free"} or
#'   \code{"fixed"} (default \code{"free"}). Grid mode only.
#' @param region_colors Optional per-region colours (mutually exclusive with
#'   \code{bw_colors}). Grid mode only.
#' @param gene_show Character vector of gene names to display (NULL = all).
#' @param gene_biotype Keep only genes with these GTF \code{gene_biotype}
#'   values (e.g. \code{c("protein_coding","lncRNA")}); NULL keeps all.
#'   Ignored with a warning when the GTF lacks the attribute.
#' @param exclude_genes Regular expression(s) matched against gene_name and
#'   gene_id; matching genes are dropped entirely (e.g. \code{"^Gm[0-9]+$"}
#'   hides mouse predicted Gm genes, which biotype filtering can't remove -
#'   many Gm genes are themselves protein_coding).
#' @param show_gene_track Render the gene annotation panel (default: TRUE).
#' @param gene_track_pos \code{"top"} (above signals) or \code{"bottom"}.
#' @param transcript_style Gene transcript display: \code{"collapse"} (merged,
#'   default) or \code{"expand"} (one labelled row per isoform, the genome browser "RefSeq
#'   All").
#' @param transcript_show Optional transcript names to keep in expand mode
#'   (\code{NULL} = all isoforms, longest first). Matches both the GTF
#'   \code{transcript_name} and \code{transcript_id} attribute, so UCSC
#'   RefSeq GTFs (which only carry \code{transcript_id}) work like GENCODE.
#' @param exon_height Exon/CDS rectangle height as a fraction of the row
#'   height (default 0.6).
#' @param exon_color Exon fill colour (\code{NULL} = the \code{gene_palette}
#'   colours). A single colour or one per gene; no outline is drawn.
#' @param exon_color_by Map per-gene / per-transcript colours from this GTF
#'   column (\code{"gene_name"}, \code{"gene_id"}, \code{"transcript_name"};
#'   transcript-level only in expand mode).
#' @param exon_color_palette Palette for the \code{exon_color_by} mapping.
#' @param intron_width Intron backbone line width (default 0.8).
#' @param intron_color Intron backbone colour (\code{NULL} = inherit exon
#'   fill).
#' @param intron_linetype Intron backbone line type (\code{"solid"},
#'   \code{"dashed"}, etc.).
#' @param arrow_size Overall chevron scale (default 1).
#' @param arrow_color Chevron colour (\code{NULL} = the genome browser behaviour - white on
#'   coding blocks, gene colour on introns).
#' @param arrow_type \code{"open"} (hollow, default) or \code{"closed"}.
#' @param arrow_height_ratio Chevron height as a fraction of the CDS block
#'   height (default 0.1, small the genome browser-like marks).
#' @param utr_height_ratio UTR height relative to CDS height (default 0.5,
#'   the the genome browser/ value - UTR is half the CDS height).
#' @param gene_palette Named-gene fill palette (\code{"browser"} default) used
#'   only when \code{exon_color} is \code{NULL}: one colour per gene, in
#'   panel order. Set \code{exon_color} directly to override.
#' @param chr_axis Chromosome axis strip on top of the stack:
#'   \code{"default"} (none) or \code{"ideogram"} (whole-chromosome strip
#'   with the viewed window highlighted in a red frame, and a centromere
#'   when the assembly's \code{acen} bands provide one; requires
#'   \code{cytoband_file}). Not supported in grid mode.
#' @param cytoband_file UCSC \code{cytoBand.txt(.gz)} path for
#'   \code{chr_axis = "ideogram"} (see \code{\link{read_cytoband}}).
#'   Note: the mouse mm10 cytoBand ships no \code{acen} rows, so its
#'   chromosomes render as one flat band block without a centromere; human
#'   hg38/hg19 cytobands carry full centromere data.
#' @param chr_ticklabels_pos Chromosome-axis tick label position:
#'   \code{"below"} (default), \code{"above"}, or \code{"none"}.
#' @param ht_matrix Gene expression matrix for a heatmap panel beside the
#'   signal tracks. Rows (or, failing that, columns) must match
#'   \code{bw_labels}; each row is one sample aligned with its bigwig track.
#' @param ht_color Gradient colours for the expression heatmap (default:
#'   two-colour blue-to-red). Any number of colours is allowed; with more
#'   than two they are spread evenly across \code{ht_color_range}.
#' @param ht_color_range Numeric gradient breaks for \code{ht_matrix}
#'   (default: \code{c(-2, 0, 2)}), i.e. the value window after scaling.
#'   When its length matches \code{ht_color}, colours anchor at these
#'   values; otherwise the colours spread evenly over the range.
#' @param ht_scale Row standardisation for \code{ht_matrix}: \code{"row"}
#'   (default, z-score per sample row) or \code{"none"} (raw values). With
#'   a single feature column the z-score is taken across samples instead -
#'   scaling each one-value row is undefined.
#' @param ht_pos Heatmap panel placement: \code{"right"} (default) or
#'   \code{"left"} of the track stack.
#' @param bed_files BED file path(s) for peak/annotation tracks below the
#'   signal. Each file becomes its own track row.
#' @param bed_labels Track labels for the BED files (default: basenames
#'   without extension, like \code{bw_labels}).
#' @param bed_colors Fill colour(s) for the BED track rectangles, one per BED
#'   file (default: \code{"black"}), or a single palette name resolved
#'   through \code{palette_colors()} (\code{"Set1"}, \code{"tab10"},
#'   \code{"viridis"}, \code{"browser"}, ...) as in \code{\link{plot_bed}}.
#' @param bed_order Character vector of \code{bed_labels} in desired
#'   top-to-bottom display order. \code{NULL} (default) keeps the input order.
#'   Colours/labels follow their track through the reordering.
#' @param bed_height Rectangle height of each BED track as a fraction of a
#'   track row (default: 0.1). Shared with \code{\link{plot_bed}}.
#' @param bed_label_colors Gutter label colour(s) for the BED tracks
#'   (default: \code{"black"}).
#' @param bed_space Vertical gap between BED track rows (default: 0.2),
#'   analogous to \code{bw_space}.
#' @param link_files Chromatin loops/links: file path(s), a data.frame with
#'   \code{start}/\code{end} columns, or a list of such data.frames. Each
#'   input becomes its own link track row. Plain BED5 files are supported -
#'   column 5 (score) becomes the \code{value} signal for colour mapping.
#' @param link_labels Track labels for the link inputs (default:
#'   \code{"link1"}, \code{"link2"}, ...).
#' @param link_colors Static colour per link track, recycled as needed. Only
#'   used when \code{link_color_col} has no numeric values to map. Colours
#'   follow their track when \code{link_order} reorders rows.
#' @param link_order Character vector of \code{link_labels} in desired
#'   top-to-bottom display order. \code{NULL} (default) keeps the input order.
#' @param link_space Vertical gap between link track rows (default: 0.2),
#'   analogous to \code{bw_space}.
#' @param link_color_col Column name for numeric signal/strength colour
#'   mapping (default: \code{"value"}; BED score is aliased automatically).
#'   Set to \code{NULL} to use static track colours.
#' @param link_palette Colours for the signal gradient when
#'   \code{link_color_col} is mapped: 2 values (low, high) or a gradientn
#'   vector.
#' @param link_linetype Link line type (default: \code{"solid"}).
#' @param link_linewidth Link line width (default: 0.5).
#' @param link_arc_orient Arc opening direction: \code{"down"} (default,
#'   arch/bead shape) or \code{"up"} (valley). See \code{\link{make_link_arcs}}.
#' @param link_label_colors Gutter label colour(s) for the link tracks
#'   (default: \code{"black"}).
#' @param link_arc_height Link arc apex height as a fraction of a track row
#'   (default: 0.5). Clamped to stay visible.
#' @param motif_files Motif site track(s): file path(s), a data.frame with
#'   \code{start}/\code{end} (and optionally a strand column), or a list of
#'   such data.frames. Each input becomes one motif row drawn as directional
#'   chevrons (\code{+} points right, \code{-} points left). When
#'   \code{motif_strand_col} is set and both strands occur, each file
#'   occupies two rows: \code{+} on top, \code{-} below, coloured by strand.
#' @param motif_labels Track labels for the motif inputs (default: file
#'   basenames without extension, like \code{bw_labels}; inputs carrying no
#'   filename, or dropped by the region filter, fall back to \code{"motif1"},
#'   \code{"motif2"}, ...).
#' @param motif_colors Fill colour(s) for the motif chevrons: one per track
#'   (default grey40), or a named vector \code{c("+"=..., "-"=...)} to colour by
#'   strand. With strand rows active and no named colours, defaults to
#'   \code{c("+"="#E41A1C", "-"="#377EB8")}.
#' @param motif_height Directional marker height as a fraction of a track row
#'   (default: 0.5).
#' @param motif_space Vertical gap between motif track rows (default: 0.2),
#'   analogous to \code{bw_space}.
#' @param motif_label_colors Gutter label colour(s) for the motif tracks
#'   (default: \code{"black"}).
#' @param motif_strand_col Column name holding the strand (default:
#'   \code{"strand"}); sites without this column are treated as \code{"+"}.
#'   Set to \code{NULL} to draw one single-colour row per file (no strand
#'   split).
#' @param grid Show panel grid lines? Default \code{FALSE}, so every theme
#'   (including \code{"bw"}, \code{"gray"}, \code{"light"}) renders a clean
#'   blank background like \code{"classic"}. Set \code{TRUE} to keep each
#'   theme's native grid.
#' @param theme ggplot2 theme name. Built-in: \code{"classic"} (default),
#'   \code{"bw"}, \code{"minimal"}, \code{"gray"}, \code{"dark"},
#'   \code{"light"}, \code{"void"}, \code{"nanopre"}, \code{"track"},
#'   \code{"chrom"}.
#' @param width Plot width in inches (default: 12). Honoured by
#'   \code{\link{save_plot}} (see also \code{height}).
#' @param height Plot height in inches (default: auto). Honoured by
#'   \code{\link{save_plot}}; \code{ggsave()} ignores plot attributes.
#' @param base_size Base font size (default: 10). The single font-size knob:
#'   all in-track text (track labels, y-range text, gene labels) and axis
#'   text are derived from this.
#' @param panel_ratio Numeric vector of relative panel heights (signal, and any
#'   of bed/link/motif/gene in display order). \code{NULL} (default) uses auto
#'   ratios.
#' @param frame_xlim Drawn-frame x window in genomic coordinates. The frames,
#'   gutter-label anchors and chr-axis window are anchored to this window
#'   while the data keeps the full \code{region}, so a composer
#'   (\code{\link{plot_multiomics}}) hands the same frame window to every
#'   block and the frames land strictly coincident under patchwork's panel
#'   alignment. \code{NULL} (default) = the region itself.
#' @param .return_panels Internal. When \code{TRUE}, return the un-assembled
#'   component panels (a list with \code{signal}, \code{gene}, \code{bed},
#'   \code{link}, \code{motif} ggplots plus \code{region_label} and
#'   \code{heights_by_type}) instead of an assembled plot. Used by
#'   \code{\link{plot_bigwig_grid}} to recompose regions into a flat design
#'   matrix for cross-region alignment.
#' @param ... Deprecated aliases (\code{sample_order}, \code{bed_color}, the
#'   pre-rename \code{label_pos}/{\code{label_color}}/{\code{label_pos_ratio}},
#'   \code{track_space}, \code{heatmap}/{\code{heatmap_low}}/{\code{heatmap_high}},
#'   \code{ticklabels_pos}) for backward compatibility.
#'
#' @return A ggplot2 object assembled by \code{patchwork}, with attributes
#'   \code{width} and \code{height}.
#' @seealso [plot_locus()], [plot_circos()]
#' @export
plot_bigwig <- function(bw_files,
                        gtf_file = NULL,
                        region = NULL,
                        gene = NULL,
                        upstream = 1000,
                        downstream = 1000,
                        ylim = NULL,
                        y_scale = c("free", "fixed"),
                        ylim_pos_ratio = c(0.01, 0.8),
                        bw_labels = NULL,
                        bw_colors = NULL,
                        bw_order = NULL,
                        bw_space = 0.5,
                        bw_label_pos = c("strip", "inside", "none"),
                        bw_label_colors = "black",
                        bw_label_pos_ratio = c(0.99, 0.8),
                        bw_alpha = 0.7,
                        back_color = FALSE,
                        back_alpha = 0.15,
                        highlight_region = NULL,
                        highlight_color = "#FFE066",
                        highlight_alpha = 0.25,
                        bw_ht = FALSE,
                        bw_ht_low = "#FFF7EC",
                        bw_ht_high = "#1A1A6B",
                        x_label = NULL,
                        x_label_pos = c("bottom", "top", "none"),
                        x_axis_pos = c("bottom", "top", "none"),
                        x_axis_breaks = NULL,
                        x_axis_angle = 0,
                        binSize = NULL,
                        show_ylim = TRUE,
                        baseline_width = 0.3,
                        regions = NULL,
                        genes = NULL,
                        gtf_tag = "gene_name",
                        ncol = 1L,
                        row_space = 0.5,
                        col_space = 0.08,
                        facet_yscale = c("free", "fixed"),
                        region_colors = NULL,
                        gene_show = NULL,
                        gene_biotype = NULL,
                        exclude_genes = NULL,
                        show_gene_track = TRUE,
                        gene_track_pos = c("bottom", "top"),
                        transcript_style = "collapse",
                        transcript_show = NULL,
                        exon_height = 0.6,
                        exon_color = NULL,
                        exon_color_by = NULL,
                        exon_color_palette = "Set2",
                        intron_width = 0.8,
                        intron_color = NULL,
                        intron_linetype = "solid",
                        arrow_size = 1,
                        arrow_color = NULL,
                        arrow_type = "open",
                        arrow_height_ratio = 0.1,
                        utr_height_ratio = 0.5,
                        gene_palette = "browser",
                        chr_axis = c("default", "ideogram"),
                        cytoband_file = NULL,
                        chr_ticklabels_pos = c("below", "above", "none"),
                        ht_matrix = NULL,
                        ht_color = c("#2166AC", "#B2182B"),
                        ht_color_range = c(-2, 0, 2),
                        ht_scale = c("row", "none"),
                        ht_pos = c("right", "left"),
                        bed_files = NULL,
                        bed_labels = NULL,
                        bed_colors = "black",
                        bed_order = NULL,
                        bed_height = 0.1,
                        bed_space = 0.2,
                        bed_label_colors = "black",
                        link_files = NULL,
                        link_labels = NULL,
                        link_colors = NULL,
                        link_order = NULL,
                        link_space = 0.2,
                        link_color_col = "value",
                        link_palette = NULL,
                        link_linetype = "solid",
                        link_linewidth = 0.5,
                        link_arc_orient = "down",
                        link_arc_height = 0.5,
                        link_label_colors = "black",
                        motif_files = NULL,
                        motif_labels = NULL,
                        motif_colors = NULL,
                        motif_height = 0.5,
                        motif_space = 0.2,
                        motif_strand_col = "strand",
                        motif_label_colors = "black",
                        grid = FALSE,
                        theme = c("classic", "bw", "minimal", "gray",
                                  "dark", "light", "void", "nanopre", "track",
                                  "chrom"),
                        width = 12, height = NULL,
                        base_size = 10,
                        panel_ratio = NULL,
                        frame_xlim = NULL,
                        .return_panels = FALSE,
                        ...) {
  if (length(bw_files) == 0) stop("No bigwig files provided.")

  # Backward-compatible aliases for renamed parameters. `sample_order` was
  # renamed to `bw_order` and `bed_color` to `bed_colors` to sit alongside
  # the plural `*_colors` / per-track `*_order` family; the 26-9-5 review
  # renamed the label/track/heatmap family to the bw_* names, folded
  # chrom/start/end into `region`, and dropped gene_label_size in favour of
  # the auto-fit driven by base_size.
  dots <- list(...)
  if (length(dots) > 0L) {
    if (!is.null(dots$sample_order) && is.null(bw_order)) {
      warning("`sample_order` is deprecated; use `bw_order`.")
      bw_order <- dots$sample_order
    }
    if (!is.null(dots$bed_color) && is.null(bed_colors)) {
      warning("`bed_color` is deprecated; use `bed_colors`.")
      bed_colors <- dots$bed_color
    }
    if (!is.null(dots$label_pos) && missing(bw_label_pos)) {
      warning("`label_pos` is deprecated; use `bw_label_pos`.")
      bw_label_pos <- dots$label_pos
    }
    if (!is.null(dots$label_color) && missing(bw_label_colors)) {
      warning("`label_color` is deprecated; use `bw_label_colors`.")
      bw_label_colors <- dots$label_color
    }
    if (!is.null(dots$bw_label_pos_ratio) && missing(bw_label_pos_ratio)) {
      warning("`label_pos_ratio` is deprecated; use `bw_label_pos_ratio`.")
      bw_label_pos_ratio <- dots$bw_label_pos_ratio
    }
    if (!is.null(dots$track_space) && missing(bw_space)) {
      warning("`track_space` is deprecated; use `bw_space`.")
      bw_space <- dots$track_space
    }
    if (!is.null(dots$heatmap) && missing(bw_ht)) {
      warning("`heatmap` is deprecated; use `bw_ht`.")
      bw_ht <- dots$heatmap
    }
    if (!is.null(dots$heatmap_low) && missing(bw_ht_low)) {
      warning("`heatmap_low` is deprecated; use `bw_ht_low`.")
      bw_ht_low <- dots$heatmap_low
    }
    if (!is.null(dots$heatmap_high) && missing(bw_ht_high)) {
      warning("`heatmap_high` is deprecated; use `bw_ht_high`.")
      bw_ht_high <- dots$heatmap_high
    }
    if (!is.null(dots$ticklabels_pos) && missing(chr_ticklabels_pos)) {
      warning("`ticklabels_pos` is deprecated; use `chr_ticklabels_pos`.")
      chr_ticklabels_pos <- dots$ticklabels_pos
    }
    known <- c("sample_order", "bed_color", "label_pos", "label_color",
               "label_pos_ratio", "track_space", "heatmap", "heatmap_low",
               "heatmap_high", "ticklabels_pos")
    unknown <- setdiff(names(dots), known)
    if (length(unknown) > 0L) {
      warning("Ignoring unknown plot_bigwig argument(s): ",
              paste(unknown, collapse = ", "))
    }
  }

  y_scale <- match.arg(y_scale)
  link_arc_orient <- match.arg(link_arc_orient, c("down", "up"))
  bw_label_pos <- match.arg(bw_label_pos)
  gene_track_pos <- match.arg(gene_track_pos)
  x_axis_pos <- match.arg(x_axis_pos)
  x_label_pos <- match.arg(x_label_pos)
  theme <- match.arg(theme)
  ht_scale <- match.arg(ht_scale)
  ht_pos <- match.arg(ht_pos)
  chr_axis <- match.arg(chr_axis)
  chr_ticklabels_pos <- match.arg(chr_ticklabels_pos)

  # The grid assembler recomposes a fixed panel set; the chromosome axis is a
  # single-region strip and is ignored in grid mode.
  if (chr_axis != "default" && (!is.null(regions) || !is.null(genes))) {
    warning("plot_bigwig: chr_axis is not supported in grid mode; ignoring.")
    chr_axis <- "default"
  }

  # The grid assembler recomposes only the vertical panel stack; a side
  # expression heatmap cannot be placed there yet.
  if ((!is.null(regions) || !is.null(genes)) && !is.null(ht_matrix)) {
    warning("plot_bigwig: expression heatmap (ht_*) is not supported in ",
            "grid mode; ignoring ht_matrix.")
    ht_matrix <- NULL
  }

  # Multi-region / multi-gene mode: delegate to the grid assembler. Callers
  # that specify region or gene (single-region) skip this and use the path
  # below unchanged.
  if (!is.null(regions) || !is.null(genes)) {
    return(plot_bigwig_grid(
      regions = regions, genes = genes,
      gtf_file = gtf_file, gtf_tag = gtf_tag,
      ncol = ncol, upstream = upstream, downstream = downstream,
      facet_yscale = match.arg(facet_yscale),
      row_space = row_space, col_space = col_space,
      region_colors = region_colors,
      width = width, height = height,
      bw_files = bw_files, bw_labels = bw_labels, bw_colors = bw_colors,
      binSize = binSize, baseline_width = baseline_width, bw_alpha = bw_alpha,
      x_label = x_label, bw_label_colors = bw_label_colors,
      base_size = base_size,
      theme = theme, ylim = ylim,
      highlight_region = highlight_region, highlight_color = highlight_color,
      highlight_alpha = highlight_alpha, bw_order = bw_order,
      gene_show = gene_show, show_gene_track = show_gene_track,
      gene_track_pos = gene_track_pos,
      gene_biotype = gene_biotype,
      exclude_genes = exclude_genes,
      transcript_style = transcript_style,
      transcript_show = transcript_show,
      exon_height = exon_height, exon_color = exon_color,
      exon_color_by = exon_color_by,
      exon_color_palette = exon_color_palette,
      intron_width = intron_width, intron_color = intron_color,
      intron_linetype = intron_linetype,
      arrow_size = arrow_size, arrow_color = arrow_color,
      arrow_type = arrow_type, arrow_height_ratio = arrow_height_ratio,
      panel_ratio = panel_ratio, bed_files = bed_files,
      bed_height = bed_height, bed_labels = bed_labels,
      bed_space = bed_space, bed_colors = bed_colors, bed_order = bed_order,
      link_files = link_files, link_labels = link_labels,
      link_colors = link_colors, link_color_col = link_color_col,
      link_palette = link_palette, link_linewidth = link_linewidth,
      link_linetype = link_linetype, link_arc_height = link_arc_height,
      link_space = link_space, link_order = link_order,
      link_arc_orient = link_arc_orient,
      motif_files = motif_files, motif_labels = motif_labels,
      motif_strand_col = motif_strand_col, motif_height = motif_height,
      motif_space = motif_space, motif_colors = motif_colors,
      bw_ht = bw_ht,
      bw_ht_low = bw_ht_low, bw_ht_high = bw_ht_high,
      back_color = back_color, back_alpha = back_alpha,
      show_ylim = show_ylim, ylim_pos_ratio = ylim_pos_ratio,
      bw_label_pos = bw_label_pos,
      bw_label_pos_ratio = bw_label_pos_ratio,
      y_scale = y_scale, x_label_pos = x_label_pos, grid = grid,
      x_axis_angle = x_axis_angle, x_axis_pos = x_axis_pos,
      x_axis_breaks = x_axis_breaks, bw_space = bw_space
    ))
  }

  if (is.null(region)) {
    if (is.null(gene))
      stop("Region required. Use region = \"chr:start-end\" or gene.")
    if (is.null(gtf_file)) stop("gtf_file is required when gene is used.")
    gcoords <- query_gene_coords(gene, gtf_file)
    if (is.null(gcoords)) stop("Gene '", gene, "' not found in GTF.")
    chrom <- gcoords$chrom
    start <- max(1L, gcoords$start - upstream)
    end   <- gcoords$end + downstream
  } else {
    parts <- strsplit(region, ":")[[1]]
    if (length(parts) != 2) stop("Invalid region format. Use: chr:start-end")
    coords <- as.integer(strsplit(parts[2], "-")[[1]])
    if (length(coords) != 2 || any(is.na(coords)))
      stop("Invalid region coordinates. Use: chr:start-end")
    chrom <- parts[1]
    start <- coords[1]
    end   <- coords[2]
    if (!is.null(gene)) {
      # region wins for the window; gene is then only a display filter
      if (is.null(gene_show)) gene_show <- gene
    }
  }

  if (is.null(bw_labels)) {
    bw_labels <- sub("\\.[bB][wW]$", "", sub("\\.[bB][iI][gG][wW][iI][gG]$", "",
                                             basename(bw_files)))
  }
  if (length(bw_labels) != length(bw_files)) {
    stop("Length of bw_labels must match length of bw_files.")
  }
  if (anyDuplicated(bw_labels)) {
    # Duplicate labels (e.g. same basename from different dirs) silently
    # overwrite tracks keyed by label
    stop("bw_labels must be unique; duplicates: ",
         paste(unique(bw_labels[duplicated(bw_labels)]), collapse = ", "))
  }

  region_width <- end - start + 1L

  # Frame window: like plot_locus's frame_xlim, an inset window the frames /
  # gutter labels / chr-axis window are anchored to while the data keeps the
  # full region. Composers (plot_multiomics) set it to the same frame window
  # they give the locus block so patchwork's panel alignment lands both
  # blocks' frames strictly coincident. Default = the data window.
  if (!is.null(frame_xlim)) {
    frame_xlim <- as.numeric(frame_xlim)
    if (length(frame_xlim) != 2L || anyNA(frame_xlim) ||
        frame_xlim[1] >= frame_xlim[2]) {
      stop("frame_xlim must be a numeric c(min, max) with min < max.")
    }
    frame_xlim <- range(frame_xlim)
  } else {
    frame_xlim <- c(start, end)
  }

  if (is.null(binSize) || binSize <= 0) {
    bins <- min(max(region_width, 1L), 10000L)
  } else {
    bins <- min(max(ceiling(region_width / binSize), 1L), 10000L)
  }

  if (!is.null(bw_order)) {
    file_levels <- intersect(bw_order, bw_labels)
    file_levels <- c(file_levels, setdiff(bw_labels, file_levels))
  } else {
    file_levels <- bw_labels
  }

  # -- Y windows: a shared pair, a positional list, or a named per-label list
  # (see normalize_ylim_windows). global_ylim keeps the historical single
  # coord window (identical for every track); per_track_ylim runs each facet
  # on its own window via anchor points below.
  ylim_windows <- normalize_ylim_windows(ylim, file_levels)
  win_set <- !vapply(ylim_windows, is.null, logical(1))
  global_ylim <- all(win_set) && length(unique(ylim_windows[win_set])) == 1L
  per_track_ylim <- any(win_set) && !global_ylim
  if (per_track_ylim && bw_ht) {
    warning("plot_bigwig: per-track ylim is not supported with bw_ht tiles; ",
            "ignoring the windows.")
    ylim_windows <- setNames(vector("list", length(file_levels)), file_levels)
    per_track_ylim <- FALSE
  }
  if (per_track_ylim && y_scale == "fixed") {
    warning("plot_bigwig: per-track ylim implies y_scale = \"free\"; ",
            "ignoring \"fixed\".")
    y_scale <- "free"
  }

  # Reconcile the query chromosome against the bigWig's actual chromosomes.
  # Handles the common Ensembl ("8") vs UCSC ("chr8") naming mismatch, which
  # otherwise silently empties the signal panel when the region comes from a GTF
  # gene query. Only the bigWig read uses the resolved name; the GTF gene panel
  # and the displayed region label keep the original chromosome name.
  bw_chrom <- reconcile_chrom(chrom, bw_files[1])
  if (bw_chrom != chrom)
    message("plot_bigwig: chromosome '", chrom, "' not found in bigWig; using '",
            bw_chrom, "'.")

  # -- Read bigWig data --
  track_data <- list()
  track_max  <- numeric(0)
  track_min  <- numeric(0)
  for (i in seq_along(bw_files)) {
    df <- read_bigwig(bw_files[i], bw_chrom, start, end, bins = bins)
    if (!is.null(df) && nrow(df) > 0) {
      df$file <- factor(bw_labels[i], levels = file_levels)
      track_data[[bw_labels[i]]] <- df
      track_max[bw_labels[i]] <- max(df$score, na.rm = TRUE)
      track_min[bw_labels[i]] <- min(df$score, na.rm = TRUE)
      if (is.infinite(track_max[bw_labels[i]])) track_max[bw_labels[i]] <- 0
      if (is.infinite(track_min[bw_labels[i]])) track_min[bw_labels[i]] <- 0
    } else {
      # Use a zero-score dummy row instead of empty data.frame so rbind
      # does not introduce NA coordinates that trigger geom_rect warnings.
      track_data[[bw_labels[i]]] <- data.frame(
        start = start, end = end, score = 0,
        file = factor(bw_labels[i], levels = file_levels),
        stringsAsFactors = FALSE
      )
      track_max[bw_labels[i]] <- 0
      track_min[bw_labels[i]] <- 0
    }
  }

  bw_combined <- do.call(rbind, unname(track_data))
  if (is.null(bw_combined) || nrow(bw_combined) == 0) {
    stop("No signal data for ", chrom, ":", start, "-", end)
  }
  bw_combined$file <- factor(bw_combined$file, levels = file_levels)

  # Clip bin coordinates to the requested region so edge bins stay visible
  bw_combined$start <- pmax(bw_combined$start, start)
  bw_combined$end   <- pmin(bw_combined$end, end)

  # Pad any file level absent from the data with a zero-score dummy row
  missing <- setdiff(file_levels, as.character(bw_combined$file))
  if (length(missing) > 0) {
    dummies <- lapply(missing, function(fn) data.frame(
      start = start, end = end, score = 0,
      file = factor(fn, levels = file_levels),
      stringsAsFactors = FALSE
    ))
    bw_combined <- do.call(rbind, c(list(bw_combined), dummies))
  }

  if (nrow(bw_combined) == 0) {
    stop("All signal values are zero in ", chrom, ":", start, "-", end)
  }

  if (is.null(bw_colors)) {
    bw_colors <- palette_colors("Set1", length(bw_files))
  }
  if (length(bw_colors) != length(bw_files)) {
    bw_colors <- rep(bw_colors, length.out = length(bw_files))
  }
  names(bw_colors) <- bw_labels

  # Resolve label colours uniformly
  label_colors <- rep(bw_label_colors, length.out = length(bw_files))
  names(label_colors) <- bw_labels

  # Gutter label colours for the annotation tracks (bed / link / motif). They
  # are black by default, independently of the signal-track label colours; an
  # explicit NULL (the CLI/webui pass their unset flags straight through) falls
  # back to bw_label_colors so the tracks can still be recoloured together.
  bed_label_colors   <- if (is.null(bed_label_colors)) bw_label_colors[1]
                        else rep(bed_label_colors, length.out = max(length(bed_files), 1L))[1]
  link_label_colors  <- if (is.null(link_label_colors)) bw_label_colors[1]
                        else rep(link_label_colors, length.out = max(length(link_files), 1L))[1]
  motif_label_colors <- if (is.null(motif_label_colors)) bw_label_colors[1]
                        else rep(motif_label_colors, length.out = max(length(motif_files), 1L))[1]

  # Native facet strip text carries a single colour for every strip, so per-track
  # strip colours need a manual coloured-text layer (see "Multi-colour strip
  # labels" below). Single-colour strips keep using the native facet strip.
  multi_color_strip <- bw_label_pos == "strip" && length(unique(label_colors)) > 1

  # -- Global y-scale --
  if (y_scale == "fixed") {
    data_min <- min(track_min, na.rm = TRUE)
    data_max <- max(track_max, na.rm = TRUE)
  }
  if (global_ylim) {
    # a single shared window is authoritative: clamp the view to exactly it
    w0 <- ylim_windows[[file_levels[1]]]
    y_min <- w0[1]
    y_max <- w0[2]
  } else if (y_scale == "fixed") {
    y_min <- if (is.finite(data_min)) data_min else 0
    y_max <- if (is.finite(data_max) && data_max > y_min) data_max else y_min + 1
  }

  # When a window clamps the view, cap the plotted signal at the clamp window
  # so the ribbon is truncated instead of overflowing past the limit. coord
  # keeps clip = "off" (in-plot / strip labels are drawn in the margin), so the
  # coord alone cannot clip the ribbon. score_plot stays equal to score with no
  # windows; per-track windows clamp each track to its own pair.
  bw_combined$score_plot <- bw_combined$score
  if (global_ylim) {
    bw_combined$score_plot <- pmin(pmax(bw_combined$score_plot, y_min), y_max)
  } else if (per_track_ylim) {
    file_chr <- as.character(bw_combined$file)
    for (fn in file_levels) {
      w <- ylim_windows[[fn]]
      if (is.null(w)) next
      sel <- file_chr == fn
      bw_combined$score_plot[sel] <-
        pmin(pmax(bw_combined$score_plot[sel], w[1]), w[2])
    }
  }

  # -- Resolve x_label --
  if (is.null(x_label)) {
    x_label <- paste0("Position on ", chrom, " (bp)")
  }
  # A user x_label that just restates the region string duplicates the auto
  # region subtitle (chr:start-end on the top panel); flag it so only one
  # coordinate string renders.
  x_label_is_region <- length(x_label) == 1 &&
    gsub("[,[:space:]]", "", x_label) ==
      sprintf("%s:%s-%s", chrom, start, end)

  # ============================================================
  # Build signal tracks plot (facet_wrap)
  # ============================================================
  region_range <- range(bw_combined$start, bw_combined$end, na.rm = TRUE)

  # Background shading data (one row per track)
  dback <- data.frame(
    file = factor(file_levels, levels = file_levels),
    stringsAsFactors = FALSE
  )

  p_signal <- ggplot2::ggplot(bw_combined)

  # Optional per-track background shading. FALSE/NULL = none; TRUE = the
  # legacy per-track tint (each facet in its own sample colour); a colour
  # string tints EVERY track in that colour (gxh 26-9-6: back_color = "pink"
  # used to crash on `if (back_color)` — the circos panel already shades
  # per-ring this way).
  back_is_color <- is.character(back_color) && nzchar(back_color)
  if (isTRUE(back_color) || back_is_color) {
    if (back_is_color) {
      p_signal <- p_signal +
        ggplot2::geom_rect(
          data = dback[1, , drop = FALSE],
          ggplot2::aes(xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf),
          fill = back_color,
          show.legend = FALSE, alpha = back_alpha
        )
    } else {
      p_signal <- p_signal +
        ggplot2::geom_rect(
          data = dback,
          ggplot2::aes(xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf,
                       fill = .data$file),
          show.legend = FALSE, alpha = back_alpha
        )
    }
  }

  # Signal rendering
  if (bw_ht) {
    tile_w <- region_width / max(2, bins)
    bw_combined$bin_mid <- (bw_combined$start + bw_combined$end) / 2
    p_signal <- p_signal +
      ggplot2::geom_tile(
        data = bw_combined,
        ggplot2::aes(x = .data$bin_mid, y = 0.5,
                     fill = .data$score, height = 0.9),
        width = tile_w
      )
  } else {
    # Ribbon mode - continuous filled polygon (pygenometracks-style smooth rendering)
    bw_combined$bin_mid <- (bw_combined$start + bw_combined$end) / 2
    p_signal <- p_signal +
      ggplot2::geom_ribbon(
        data = bw_combined,
        ggplot2::aes(x = .data$bin_mid, ymin = 0, ymax = .data$score_plot,
                     fill = .data$file),
        alpha = bw_alpha, show.legend = FALSE
      )
    # Baseline at y=0
    p_signal <- p_signal +
      ggplot2::annotate("segment",
        x = region_range[1], xend = region_range[2],
        y = 0, yend = 0,
        linewidth = baseline_width, color = "#333333")
  }

  # Facet for per-track panels
  if (bw_ht) {
    p_signal <- p_signal +
      ggplot2::facet_wrap(~file, ncol = 1, strip.position = "left",
                          scales = "free_y")
  } else {
    scales_facet <- if (y_scale == "fixed") "fixed" else "free_y"
    p_signal <- p_signal +
      ggplot2::facet_wrap(~file, ncol = 1, strip.position = "left",
                          scales = scales_facet)
  }

  # Per-track y windows: coord_cartesian cannot limit facets individually, so
  # invisible anchor points at each window's ends stretch the free facet scale
  # to exactly the window (coord expand = FALSE keeps the ends exact); the
  # per-track clamp above already truncates ribbons that overflow it.
  if (per_track_ylim && !bw_ht) {
    wn <- file_levels[!vapply(ylim_windows[file_levels], is.null, logical(1))]
    anchor_df <- do.call(rbind, lapply(wn, function(fn)
      data.frame(file = factor(fn, levels = file_levels),
                 y = ylim_windows[[fn]], stringsAsFactors = FALSE)))
    p_signal <- p_signal +
      ggplot2::geom_point(
        data = anchor_df,
        ggplot2::aes(x = region_range[1], y = .data$y),
        alpha = 0, size = 0, na.rm = TRUE,
        show.legend = FALSE, inherit.aes = FALSE)
  }

  # Y-axis break control for "fixed" mode (clipping via coord_cartesian below)
  if (y_scale == "fixed") {
    p_signal <- p_signal +
      ggplot2::scale_y_continuous(
        breaks = pretty(c(y_min, y_max), n = 4)
      )
  }

  # Color scales
  if (bw_ht) {
    # Quantile-spaced gradient: ChIP/mod signal is heavily right-skewed
    # (background ~0, sharp peaks), so a linear ramp maps the entire
    # background to the lowest colour and the plot reads as blank. Spacing
    # the ramp at the score quantiles keeps background light but visible
    # and saturates only the true peaks.
    hq <- as.numeric(stats::quantile(
      bw_combined$score, c(0, 0.5, 0.9, 1), na.rm = TRUE))
    hq <- if (length(unique(hq)) < 2) c(0, 1) else hq
    h_ramp <- grDevices::colorRampPalette(c(bw_ht_low, bw_ht_high))(4)
    p_signal <- p_signal +
      ggplot2::scale_fill_gradientn(
        colors = h_ramp,
        values = scales::rescale(hq),
        na.value = "#E8E8E8", name = "Signal"
      )
  } else {
    p_signal <- p_signal +
      ggplot2::scale_fill_manual(values = bw_colors)
  }

  # -- Highlight regions (span all tracks) --
  if (!is.null(highlight_region)) {
    hl_regions <- parse_highlight_regions(highlight_region,
                                           highlight_color, highlight_alpha)
    if (!is.null(hl_regions) && nrow(hl_regions) > 0) {
      for (i in seq_len(nrow(hl_regions))) {
        p_signal <- p_signal +
          ggplot2::annotate("rect",
            xmin = hl_regions$xmin[i], xmax = hl_regions$xmax[i],
            ymin = -Inf, ymax = Inf,
            fill = hl_regions$color[i],
            alpha = hl_regions$alpha[i], color = NA)
      }
    }
  }

  # -- Pre-compute per-track max/min values (used by show_ylim and bw_label_pos) --
  if (show_ylim || bw_label_pos == "inside" || multi_color_strip) {
    per_max_free <- if (y_scale == "free") {
      vapply(file_levels, function(fn) {
        sd <- bw_combined[bw_combined$file == fn, , drop = FALSE]
        if (nrow(sd) > 0) max(sd$score, na.rm = TRUE) else 0
      }, numeric(1))
    } else {
      NULL
    }
    per_min_free <- if (y_scale == "free") {
      vapply(file_levels, function(fn) {
        sd <- bw_combined[bw_combined$file == fn, , drop = FALSE]
        if (nrow(sd) > 0) min(sd$score, na.rm = TRUE) else 0
      }, numeric(1))
    } else {
      NULL
    }
    # When a window clamps the view, anchor in-plot text to the clamp window -
    # per_max_free may exceed it and would otherwise render off-screen.
    # Per-track windows anchor their track, free tracks keep their data max.
    free_anchor_max <- if (global_ylim) {
      y_max
    } else if (per_track_ylim) {
      vapply(file_levels, function(fn) {
        w <- ylim_windows[[fn]]
        if (is.null(w)) per_max_free[fn] else w[2]
      }, numeric(1))
    } else {
      per_max_free
    }
    # Lower edge of each track's own view. A per-track window clamps it, so
    # in-plot text lands at the same fraction of the visible track (and thus
    # reads as centred) instead of drifting toward the panel top.
    disp_min_all <- per_min_free
    disp_max_all <- per_max_free
    if (per_track_ylim) {
      for (fn in file_levels) {
        w <- ylim_windows[[fn]]
        if (!is.null(w)) { disp_min_all[fn] <- w[1]; disp_max_all[fn] <- w[2] }
      }
    }
    free_anchor_base <- if (global_ylim) y_min else disp_min_all
  }

  # -- In-plot y-axis range text (show_ylim) --
  if (show_ylim) {
    if (y_scale == "fixed") {
      yinfo <- data.frame(
        label = paste0("[", round(y_min, 1), "-", round(y_max, 1), "]"),
        x = region_range[1] + ylim_pos_ratio[1] *
          (region_range[2] - region_range[1]),
        # Position is a fraction of the VISIBLE window, so a clamped track
        # (ylim = c(0, 10)) puts the text at 50 percent of that window rather
        # than 80 percent of a data maximum that is off-screen.
        y = ylim_pos_ratio[2] * (if (bw_ht) 1 else (y_max - y_min)) +
          (if (bw_ht) 0 else y_min),
        stringsAsFactors = FALSE
      )
      p_signal <- p_signal +
        ggplot2::geom_text(
          data = yinfo,
          ggplot2::aes(x = .data$x, y = .data$y, label = .data$label),
          size = base_size / ggplot2::.pt, hjust = 0, inherit.aes = FALSE
        )
    } else {
      # Per-track windows display the window itself; free tracks the data
      # range, so a track capped at 10 reads "[0-10]" not "[0-7.3]".
      disp_min <- disp_min_all
      disp_max <- disp_max_all
      yinfo <- data.frame(
        label = paste0("[", round(disp_min, 1), "-",
                        round(disp_max, 1), "]"),
        file = factor(file_levels, levels = file_levels),
        x = region_range[1] + ylim_pos_ratio[1] *
          (region_range[2] - region_range[1]),
        y = if (bw_ht) ylim_pos_ratio[2] else
          ylim_pos_ratio[2] * (disp_max - disp_min) + disp_min,
        stringsAsFactors = FALSE
      )
      p_signal <- p_signal +
        ggplot2::geom_text(
          data = yinfo,
          ggplot2::aes(x = .data$x, y = .data$y, label = .data$label),
          size = base_size / ggplot2::.pt, hjust = 0, inherit.aes = FALSE
        )
    }
  }

  # -- In-plot sample labels (bw_label_pos = "inside") --
  if (bw_label_pos == "inside") {
    bw_label_pos_ratio <- rep(bw_label_pos_ratio, length.out = 2)
    label_x_ratio <- bw_label_pos_ratio[1]
    label_y_ratio <- bw_label_pos_ratio[2]
    if (y_scale == "fixed") {
      labelinfo <- data.frame(
        file = factor(file_levels, levels = file_levels),
        label = file_levels,
        x = region_range[1] + label_x_ratio *
          (region_range[2] - region_range[1]),
        y = label_y_ratio * (if (bw_ht) 1 else y_max),
        bw_label_colors = label_colors[file_levels],
        stringsAsFactors = FALSE
      )
    } else {
      labelinfo <- data.frame(
        file = factor(file_levels, levels = file_levels),
        label = file_levels,
        x = region_range[1] + label_x_ratio *
          (region_range[2] - region_range[1]),
        y = label_y_ratio * (if (bw_ht) 1 else free_anchor_max),
        bw_label_colors = label_colors[file_levels],
        stringsAsFactors = FALSE
      )
    }
    p_signal <- p_signal +
      ggplot2::geom_text(
        data = labelinfo,
        ggplot2::aes(x = .data$x, y = .data$y, label = .data$label,
                     color = .data$bw_label_colors),
        size = base_size / ggplot2::.pt, hjust = 1,
        fontface = "bold",
        show.legend = FALSE, inherit.aes = FALSE
      ) +
      ggplot2::scale_color_identity()
  }

  # -- Margins (needed by the multi-colour strip labels below) --
  # Left margin: widen when multi-colour strip labels are drawn outside the
  # panel. The labels are geom_text right-aligned just left of x = start,
  # spilling into this margin. Text height ~= base_size pt, and a bold
  # proportional glyph averages ~0.65x its height in width, so reserve ~0.8x
  # base_size per character (headroom for wide glyphs M/W and the boldest
  # faces) to avoid the leftmost characters being clipped at the plot edge.
  margin_l <- if (multi_color_strip)
    max(12, ceiling(max(nchar(file_levels)) * base_size * 0.8)) else 12

  # Horizontal margins: the x-axis uses expand = 0, so endpoint breaks sit at
  # the very panel edge and their centred tick labels (e.g. "86,000 kb")
  # overflow half a label width into the margins. Measure that half-width
  # precisely (strwidth at the axis font size) instead of guessing, so the
  # labels clear the canvas edge on BOTH sides.
  axis_lab_str <- paste0(
    format(round(max(abs(start), abs(end)) / 1e3), big.mark = ",",
           scientific = FALSE), " kb")
  half_lab_pt <- tryCatch({
    cex_val <- base_size / 12
    graphics::strwidth(axis_lab_str, units = "inches", cex = cex_val) * 72 / 2
  }, error = function(e) base_size * 2.2)
  margin_axis <- max(10, ceiling(half_lab_pt + 16))
  margin_l <- max(margin_l, margin_axis)
  margin_r <- margin_axis
  # A visible left facet strip sits between panel and margin, so the strip
  # width is ALREADY reserved on the left by ggplot. Do NOT mirror it into
  # margin_r: that doubled the reservation, and with long basenames (a 35-char
  # GSE label is ~227pt) it left the panel only a quarter of a 10-in figure
  # wide (and patchwork's shared panel column then collapsed to a hairline in
  # plot_multiomics, which stacks the bigwig block over the locus block).
  # Reserve it once, on the left, where the labels actually are.
  strip_shown <- bw_label_pos == "strip" && !multi_color_strip
  strip_w <- 0
  if (strip_shown) {
    strip_w <- max(nchar(file_levels)) * 0.62 * base_size + 10
    # Mirror the left strip into the right margin so both sides carry the same
    # whitespace, but only while the panel would still keep at least half the
    # figure: a 35-char label strip (~227pt) plus its mirror reserved ~2/3 of a
    # 10-in figure and collapsed the shared panel.
    if (margin_l + 2 * strip_w + margin_r <= 0.5 * width * 72) {
      margin_r <- margin_r + strip_w
    }
  }

  # Left inset of the signal panel box: margin + the facet strip it carries.
  # bed/link/motif/gene/chr panels reproduce it as a plain margin so their
  # panel boxes (and their gutter labels) align with the signal tracks.
  aux_margin_l <- margin_l
  aux_margin_r <- margin_r

  # Keep a fixed ~5pt gutter between the strip labels' right edge and the
  # panel border; x is genomic, so convert through the panel width in pt.
  # Anchored on the frame window: plot_multiomics sets frame_xlim so this gap
  # matches the locus block's gutter at the same panel width (gxh 26-9-25).
  panel_w_pt <- max(72, width * 72 - margin_l - margin_r)
  strip_gap_x <- 5 / panel_w_pt * (frame_xlim[2] - frame_xlim[1])

  # -- Multi-colour strip labels (native strip text supports only one colour) --
  if (multi_color_strip) {
    if (y_scale == "fixed") {
      strip_label_info <- data.frame(
        file = factor(file_levels, levels = file_levels),
        label = file_levels,
        x = start - strip_gap_x,
        y = (y_min + y_max) / 2,
        bw_label_colors = label_colors[file_levels],
        stringsAsFactors = FALSE
      )
    } else {
      strip_label_info <- data.frame(
        file = factor(file_levels, levels = file_levels),
        label = file_levels,
        x = start - strip_gap_x,
        # Centre of each track's VISIBLE window: with per-track ylim the data
        # range no longer matches the panel, so the label would sit off-centre.
        y = (disp_min_all + disp_max_all) / 2,
        bw_label_colors = label_colors[file_levels],
        stringsAsFactors = FALSE
      )
    }
    p_signal <- p_signal +
      ggplot2::geom_text(
        data = strip_label_info,
        ggplot2::aes(x = .data$x, y = .data$y, label = .data$label,
                     color = .data$bw_label_colors),
        size = base_size / ggplot2::.pt, fontface = "bold",
        hjust = 1, vjust = 0.5,
        show.legend = FALSE, inherit.aes = FALSE
      ) +
      ggplot2::scale_color_identity()
  }

  # -- Base theme --
  base_theme <- switch(theme,
    classic  = ggplot2::theme_classic(base_size = base_size),
    bw       = ggplot2::theme_bw(base_size = base_size),
    minimal  = ggplot2::theme_minimal(base_size = base_size),
    gray     = ggplot2::theme_gray(base_size = base_size),
    dark     = ggplot2::theme_dark(base_size = base_size),
    light    = ggplot2::theme_light(base_size = base_size),
    void     = ggplot2::theme_void(base_size = base_size),
    nanopre  = theme_ggmod("nanopre", base_size = base_size),
    track    = theme_ggmod("track", base_size = base_size, grid = FALSE),
    chrom    = theme_ggmod("chrom", base_size = base_size)
  )

  # Strip text: hidden for inside/none and for multi-colour strip (the manual
  # coloured-text layer above draws those labels into the left margin). The
  # right margin keeps the hjust = 1 text from touching the panel border.
  if (bw_label_pos %in% c("inside", "none") || multi_color_strip) {
    strip_text <- ggplot2::element_blank()
  } else {
    strip_text <- ggplot2::element_text(angle = 0, face = "bold",
                                         size = base_size,
                                         hjust = 1, vjust = 0.5,
                                         margin = ggplot2::margin(r = 4),
                                         color = bw_label_colors[1])
  }

  # -- Region subtitle --
  region_label <- sprintf("%s:%s-%s",
    chrom,
    format(start, big.mark = ",", scientific = FALSE),
    format(end,   big.mark = ",", scientific = FALSE))

  # Build bigwig-specific overrides on top of base_theme
  p_signal <- p_signal + base_theme +
    ggplot2::ylab("") +
    # x_label as bottom axis title only when x_label_pos = "bottom". "top"
    # promotes it to a centred plot title (added on the top panel below);
    # "none" shows no x-axis label. axis.title.x is blanked above for the
    # non-bottom cases, so the bottom title simply isn't drawn then. A bottom
    # x_label that restates the region string is skipped too: the auto region
    # subtitle already headlines the coordinates, so the axis title would
    # duplicate them.
    (if (x_label_pos == "bottom" && !x_label_is_region)
      ggplot2::xlab(x_label) else NULL) +
    ggplot2::coord_cartesian(
      xlim = frame_xlim,
      ylim = if (y_scale == "fixed" || global_ylim) c(y_min, y_max) else NULL,
      expand = FALSE, clip = "off"
    ) +
    # expand = c(0.045, 0): a ~+/- 4.5 percent expansion offsets the drawn
    # panel edge from the frame box by frame_frac of the span (gxh 26-9-24),
    # so a shared composer hands every block the same frame window and
    # patchwork's panel alignment keeps the frames strictly coincident
    # while each function still reads its own full region.
    ggplot2::scale_x_continuous(
      expand = c(0.045, 0),
      position = if (x_axis_pos == "top") "top" else "bottom",
      breaks = if (is.null(x_axis_breaks)) {
        ggplot2::waiver()
      } else if (length(x_axis_breaks) == 1 && is.numeric(x_axis_breaks) &&
                 x_axis_breaks <= 100 && x_axis_breaks == as.integer(x_axis_breaks)) {
        # Exactly N evenly-spaced breaks. pretty_breaks(n=) treats n only as a
        # hint and returns a different count when the range isn't "nicely"
        # divisible (e.g. it yields 9 breaks for both n=6 and n=10 here).
        function(limits) round(seq(limits[1], limits[2], length.out = x_axis_breaks))
      } else {
        x_axis_breaks
      },
      labels = scales::label_number(scale = 1e-3, suffix = " kb")
    ) +
    ggplot2::theme(
      strip.text.y.left  = strip_text,
      strip.placement    = "outside",
      strip.background   = ggplot2::element_rect(fill = NA, colour = NA),
      panel.spacing      = ggplot2::unit(bw_space, "cm"),
      legend.position    = "none",
      axis.ticks.y       = ggplot2::element_blank(),
      axis.text.y        = ggplot2::element_blank(),
      axis.title.y       = ggplot2::element_blank(),
      axis.text.x        = if (x_axis_pos == "none") {
        ggplot2::element_blank()
      } else {
        ggplot2::element_text(
          size = base_size,
          angle = x_axis_angle,
          hjust = if (x_axis_angle > 0) 1 else 0.5
        )
      },
      axis.ticks.x       = if (x_axis_pos == "none")
        ggplot2::element_blank() else ggplot2::element_line(),
      axis.title.x       = if (x_axis_pos == "none" || x_label_pos != "bottom")
        ggplot2::element_blank() else ggplot2::element_text(),
      # grid = FALSE (default) blanks panel grid for a clean track background
      # regardless of the base theme (bw/gray/light all ship grids), so theme
      # = "bw" renders as a blank white panel + dark frame, like "classic".
      # grid = TRUE defers to the base theme's panel.grid as before.
      panel.grid.major  = if (grid) NULL else ggplot2::element_blank(),
      panel.grid.minor  = if (grid) NULL else ggplot2::element_blank(),
      # Center the region subtitle + (when x_label_pos = "top") the top title.
      plot.subtitle     = ggplot2::element_text(hjust = 0.5),
      plot.title        = ggplot2::element_text(hjust = 0.5, face = "bold"),
      # only blank the x-axis line when the x-axis itself is suppressed.
      axis.line.x        = if (x_axis_pos == "none")
        ggplot2::element_blank() else NULL,
      plot.margin        = ggplot2::margin(t = 8, r = margin_r, b = 4, l = margin_l)
    )

  # ============================================================
  # Build gene annotation track (if requested)
  # ============================================================
  gene_model <- NULL
  n_tx <- 1L
  if (!is.null(gtf_file) && show_gene_track) {
    gene_model <- load_gtf_genes(gtf_file, chrom, start, end,
                                  genes = gene_show,
                                  transcript_style = transcript_style,
                                  transcript_show = transcript_show,
                                  gene_biotype = gene_biotype,
                                  exclude_genes = exclude_genes)
    # Drop genes that only poke into the window at an edge and clip the rest to
    # the view, so structures don't stick out past the panel (the gene panel
    # uses clip = "off" to keep labels visible).
    gene_model <- clip_genes_to_view(gene_model, start, end)
    # Total transcript rows in the gene panel. Collapse = 1 per gene.
    if (!is.null(gene_model) && length(gene_model) > 0) {
      n_tx <- if (!is.null(gene_model[[1]]$transcripts)) {
        sum(vapply(gene_model, function(gm) length(gm$transcripts), integer(1)))
      } else length(gene_model)
    }
  }

  # ============================================================
  # Build auxiliary panels (gene, BED, link)
  # ============================================================
  n_bed <- if (!is.null(bed_files)) length(bed_files) else 0L
  n_link <- if (!is.null(link_files)) length(link_files) else 0L
  n_motif <- if (!is.null(motif_files)) length(motif_files) else 0L

  # -- Gene panel --
  # Panel ratios are computed once here, before the gene panel build (the
  # panel's physical row height drives auto label / UTR sizing) and reused by
  # the assembly below. Gene panel height scales with transcript rows (capped
  # at 12 ratio units) but must not dwarf the signal tracks - over a
  # multi-transcript gene the ribbon panel otherwise collapses to a sliver
  # where the peaks are easy to miss, so the signal ratio keeps >= ~55% of
  # the stacked height (bounded at 3x its track-count minimum).
  sig_ratio <- max(2, length(file_levels))
  gene_ratio <- min(max(1, n_tx * 0.5), sig_ratio * 1.2, 12)
  sig_ratio <- max(sig_ratio, min(gene_ratio * 1.25, sig_ratio * 3))

  p_gene <- NULL
  if (!is.null(gene_model) && length(gene_model) > 0) {
    # Scale the gene panel with transcript count: one row per transcript,
    # fixed row height, so multi-transcript genes get a taller panel.
    bw_row_h <- 0.5
    bw_gene_h <- bw_row_h * n_tx
    extra_ratio <- (if (n_bed > 0) 0.2 * n_bed else 0) +
      (if (n_link > 0) 0.5 * n_link else 0)
    tot_ratio <- sig_ratio + gene_ratio + extra_ratio
    fig_h <- height %||% (tot_ratio * 1.1)
    # ~0.9 discount: axis/legend/margins eat into the stacked panel inches.
    row_in <- fig_h * (gene_ratio / tot_ratio) * 0.9 / max(n_tx, 1L)
    # Auto label size: labels are fixed-mm text over data-scaled rows; taller
    # than the row they stack onto the label above (floor 1.2mm ~ 3.4pt).
    lbl_auto <- min(max(row_in * 25.4 * 0.9, 1.2), base_size / ggplot2::.pt)
    # UTR rects at utr_height_ratio of the CDS: once the physical height drops
    # under ~0.3mm they read as hairlines - raise the ratio (capped at CDS
    # height, browser-style for tiny genes) to keep the shape visible.
    utr_eff <- utr_height_ratio
    utr_mm <- row_in * 25.4 * exon_height * utr_height_ratio
    if (utr_mm < 0.3)
      utr_eff <- min(1, 0.3 / (row_in * 25.4 * exon_height))
    p_gene <- ggplot2::ggplot() +
      layer_gene_model(gene_model, y_position = 0.1, gene_height = bw_gene_h,
                       exon_height = exon_height,
                       exon_color = exon_color %||%
                         palette_colors(gene_palette, length(gene_model)),
                       exon_color_by = exon_color_by,
                       exon_color_palette = exon_color_palette,
                       intron_width = intron_width,
                       intron_color = intron_color,
                       intron_linetype = intron_linetype,
                       arrow_size = arrow_size,
                       arrow_color = arrow_color,
                       arrow_type = arrow_type,
                       arrow_height_ratio = arrow_height_ratio,
                       transcript_style = transcript_style,
                       transcript_show = transcript_show,
                       utr_height_ratio = utr_eff,
                       gene_label = "gene_name",
                       label_size = lbl_auto,
                       show_gene_len = FALSE,
                       view_start = start, view_end = end) +
      ggplot2::coord_cartesian(xlim = c(start, end),
                               ylim = c(0, 0.1 + bw_gene_h + 0.3),
                               expand = FALSE, clip = "off") +
      ggplot2::scale_x_continuous(expand = c(0, 0)) +
      ggplot2::theme_void() +
      ggplot2::theme(
        plot.margin = ggplot2::margin(t = 2, r = aux_margin_r, b = 0,
                                      l = aux_margin_l))
  }

  # -- BED panel: one stacked row per BED file, gutter labels + frame --
  p_bed <- NULL
  if (n_bed > 0) {
    if (is.null(bed_labels)) {
      bed_labels <- sub("\\.bed$", "", sub("\\.BED$", "", basename(bed_files)))
    }
    if (length(bed_labels) != n_bed) {
      stop("Length of bed_labels must match length of bed_files.")
    }
    # Anchor colours to labels BEFORE reordering so bed_order can't scramble
    # them (same rule as bw_colors following bw_order). A single palette name
    # expands here too, matching plot_bed().
    bcols <- resolve_bed_colors(bed_colors, n_bed)
    names(bcols) <- bed_labels
    # Top-to-bottom display order override (bed_order lists bed_labels).
    if (!is.null(bed_order)) {
      b_idx <- match(bed_order, bed_labels)
      if (anyNA(b_idx)) {
        stop("bed_order names not present in bed_labels: ",
             paste(bed_order[is.na(b_idx)], collapse = ", "))
      }
      new_bed <- character(n_bed); new_lbl <- character(n_bed)
      for (p in seq_along(bed_order)) {
        r <- n_bed - p + 1L
        new_bed[r] <- bed_files[b_idx[p]]
        new_lbl[r] <- bed_labels[b_idx[p]]
      }
      bed_files <- new_bed; bed_labels <- new_lbl
    }
    bed_tracks <- build_bed_track_data(bed_files, bed_labels, bed_height,
                                       bed_space, chrom = bw_chrom,
                                       region_start = start, region_end = end)
    if (!is.null(bed_tracks) && nrow(bed_tracks$data) > 0) {
      bed_df <- bed_tracks$data
      bed_df$fill <- unname(bcols[as.character(bed_df$track)])
      bed_y_max <- n_bed * (1 + bed_space)
      p_bed <- ggplot2::ggplot(bed_df) +
        ggplot2::geom_rect(
          ggplot2::aes(xmin = .data$start, xmax = .data$end,
                       ymin = .data$ymin, ymax = .data$ymax),
          fill = bed_df$fill, color = NA) +
        ggplot2::geom_text(
          data = bed_tracks$labels,
          ggplot2::aes(x = start - strip_gap_x,
                       y = .data$y, label = .data$label),
          hjust = 1, vjust = 0.5, fontface = "bold",
          color = bed_label_colors,
          size = max(base_size / ggplot2::.pt * 0.8, 1.8)
        ) +
        ggplot2::annotate(
          "rect", xmin = frame_xlim[1], xmax = frame_xlim[2],
          ymin = 0, ymax = bed_y_max,
          fill = NA, color = "black", linewidth = 0.35) +
        ggplot2::coord_cartesian(
          xlim = frame_xlim,
          ylim = c(0, bed_y_max),
          expand = FALSE, clip = "off"
        ) +
        ggplot2::scale_x_continuous(expand = c(0, 0)) +
        ggplot2::theme_void() +
        ggplot2::theme(
          plot.margin = ggplot2::margin(t = 2, r = aux_margin_r, b = 0,
                                        l = aux_margin_l))
    }
  }

  # -- Link panel: one stacked row per link input, arcs + labels --
  p_link <- NULL
  if (n_link > 0) {
    link_items <- normalize_link_input(link_files, chrom = bw_chrom,
                                       region_start = start, region_end = end)
    if (length(link_items) > 0) {
      if (is.null(link_labels)) {
        link_labels <- paste0("link", seq_along(link_items))
      }
      if (length(link_labels) != length(link_items)) {
        stop("Length of link_labels must match the number of link tracks.")
      }
      if (is.null(link_colors)) {
        link_colors <- palette_colors("Set1", length(link_items))
      }
      link_colors <- rep(link_colors, length.out = length(link_items))
      # Name colours by label so link_order (which reorders rows inside the
      # builder) can't scramble them - scale_color_manual matches by name.
      if (is.null(names(link_colors))) names(link_colors) <- link_labels
      link_tracks <- build_link_track_data(
        link_items, link_labels, link_color_col,
        link_arc_height, link_space,
        chrom = bw_chrom, region_start = start, region_end = end,
        link_order = link_order, link_arc_orient = link_arc_orient
      )
      if (!is.null(link_tracks) && nrow(link_tracks$arcs) > 0) {
        arcs <- link_tracks$arcs
        if (link_tracks$has_value) {
          if (is.null(link_palette)) {
            link_palette <- c("#339933", "#FF9900")
          }
          p_link <- ggplot2::ggplot(arcs) +
            ggplot2::geom_path(
              ggplot2::aes(x = .data$x, y = .data$y,
                           group = .data$.id, color = .data$value),
              linewidth = link_linewidth, linetype = link_linetype)
          if (length(link_palette) == 2) {
            p_link <- p_link + ggplot2::scale_color_gradient(
              low = link_palette[1], high = link_palette[2],
              name = link_color_col)
          } else {
            p_link <- p_link + ggplot2::scale_color_gradientn(
              colors = link_palette, name = link_color_col)
          }
        } else {
          p_link <- ggplot2::ggplot(arcs) +
            ggplot2::geom_path(
              ggplot2::aes(x = .data$x, y = .data$y,
                           group = .data$.id, color = .data$.track),
              linewidth = link_linewidth, linetype = link_linetype) +
            ggplot2::scale_color_manual(values = link_colors, guide = "none")
        }
        p_link <- p_link +
          ggplot2::geom_text(
            data = link_tracks$labels,
            ggplot2::aes(x = start - strip_gap_x,
                         y = .data$y, label = .data$label),
            hjust = 1, vjust = 0.5, fontface = "bold",
            color = link_label_colors,
            size = max(base_size / ggplot2::.pt * 0.8, 1.8)
          ) +
          ggplot2::annotate(
            "rect", xmin = frame_xlim[1], xmax = frame_xlim[2],
            ymin = 0, ymax = link_tracks$y_max,
            fill = NA, color = "black", linewidth = 0.35) +
          ggplot2::coord_cartesian(
            xlim = frame_xlim, ylim = c(0, link_tracks$y_max),
            expand = FALSE, clip = "off"
          ) +
          ggplot2::scale_x_continuous(expand = c(0, 0)) +
          ggplot2::theme_void() +
          ggplot2::theme(
            plot.margin = ggplot2::margin(t = 2, r = aux_margin_r, b = 0,
                                          l = aux_margin_l))
      }
    }
  }

  # -- Motif panel: one slim row per motif file, directional chevrons --
  p_motif <- NULL
  if (n_motif > 0) {
    motif_items <- normalize_motif_input(
      motif_files, chrom = bw_chrom, region_start = start, region_end = end,
      strand_col = motif_strand_col)
    if (length(motif_items) > 0) {
      if (is.null(motif_labels)) {
        motif_labels <- default_track_labels(
          motif_files, length(motif_items), "motif",
          "\\.(bed|txt|tsv|csv|motif)$")
      }
      if (length(motif_labels) != length(motif_items)) {
        stop("Length of motif_labels must match the number of motif tracks.")
      }
      motif_tracks <- build_motif_track_data(
        motif_items, motif_labels, motif_strand_col,
        motif_height, motif_space,
        region_start = start, region_end = end,
        motif_colors = motif_colors)
      if (!is.null(motif_tracks) && nrow(motif_tracks$data) > 0) {
        mdf <- motif_tracks$data
        p_motif <- ggplot2::ggplot(mdf) +
          ggplot2::geom_polygon(
            ggplot2::aes(x = .data$x, y = .data$y, group = .data$.id),
            fill = mdf$fill, color = NA) +
          ggplot2::geom_text(
            data = motif_tracks$labels,
            ggplot2::aes(x = start - strip_gap_x,
                         y = .data$y, label = .data$label),
            hjust = 1, vjust = 0.5, fontface = "bold",
            color = motif_label_colors,
            size = max(base_size / ggplot2::.pt * 0.8, 1.8)) +
          ggplot2::annotate(
            "rect", xmin = frame_xlim[1], xmax = frame_xlim[2],
            ymin = 0, ymax = motif_tracks$y_max,
            fill = NA, color = "black", linewidth = 0.35) +
          ggplot2::coord_cartesian(
            xlim = frame_xlim, ylim = c(0, motif_tracks$y_max),
            expand = FALSE, clip = "off") +
          ggplot2::scale_x_continuous(expand = c(0, 0)) +
          ggplot2::theme_void() +
          ggplot2::theme(
            plot.margin = ggplot2::margin(t = 2, r = aux_margin_r, b = 0,
                                          l = aux_margin_l))
      }
    }
  }

  # -- Chromosome axis panel (top strip, ideogram) --
  p_chr <- NULL
  if (chr_axis == "ideogram") {
    cytoband <- NULL
    if (is.null(cytoband_file)) {
      warning("chr_axis = 'ideogram' needs cytoband_file; ",
              "no axis strip drawn.")
    } else {
      cytoband <- read_cytoband(cytoband_file, chrom)
      if (is.null(cytoband)) {
        warning("No cytobands for '", chrom, "' in ", cytoband_file,
                "; no axis strip drawn.")
      }
    }
    p_chr <- build_chr_axis_panel(
      start = start, end = end,
      window = frame_xlim,
      cytoband = cytoband,
      chr_ticklabels_pos = chr_ticklabels_pos,
      base_size = base_size)
    if (!is.null(p_chr)) {
      # same horizontal inset as the signal panel so ideogram and track
      # boxes share edges
      p_chr <- p_chr + ggplot2::theme(
        plot.margin = ggplot2::margin(t = 2, r = aux_margin_r, b = 2,
                                      l = aux_margin_l))
    }
  }

  # -- Expression heatmap panel (beside the track stack) --
  p_ht <- NULL
  if (!is.null(ht_matrix)) {
    p_ht <- build_bigwig_ht_panel(
      ht_matrix, bw_labels = file_levels, ht_color = ht_color,
      ht_color_range = ht_color_range, ht_scale = ht_scale,
      ht_pos = ht_pos, base_size = base_size
    )
  }

  # ============================================================
  # Assemble panels (order: signal -> BED -> link -> motif -> gene)
  # ============================================================
  # sig_ratio / gene_ratio were computed before the gene panel build above.
  auto_ratio <- c(
    signal = sig_ratio,
    bed    = 0.2 * max(1, n_bed),
    link   = 0.5 * max(1, n_link),
    motif  = 0.5 * max(1, n_motif),
    gene   = gene_ratio
  )

  # Internal hook: return the component panels (un-assembled) so callers like
  # plot_bigwig_grid() can recompose them into a flat design matrix for
  # cross-region alignment. Single-region rendering skips this branch.
  if (.return_panels) {
    return(list(
      signal         = p_signal,
      chr            = p_chr,
      gene           = p_gene,
      bed            = p_bed,
      link           = p_link,
      motif          = p_motif,
      ht             = p_ht,
      region_label   = region_label,
      heights_by_type = auto_ratio
    ))
  }

  # Build panel list: signal -> BED -> link -> motif -> gene (gene at bottom)
  panels <- list(signal = p_signal)
  panel_heights <- c(signal = if (!is.null(panel_ratio))
    panel_ratio[1] else auto_ratio["signal"])
  ri <- if (!is.null(panel_ratio)) 2L else 1L

  # Chromosome axis strip on the very top. Fixed slim ratio: it must not
  # consume user panel_ratio slots (those stay keyed to signal/bed/...).
  if (!is.null(p_chr)) {
    panels <- c(list(chr = p_chr), panels)
    panel_heights <- c(chr = 0.9, panel_heights)
  }

  # Gene at top (rare) - insert before signal
  if (!is.null(p_gene) && gene_track_pos == "top") {
    panels <- c(list(gene = p_gene), panels)
    gh <- if (!is.null(panel_ratio) && length(panel_ratio) >= ri)
      panel_ratio[ri] else auto_ratio["gene"]
    panel_heights <- c(gene = gh, panel_heights)
    ri <- ri + 1L
  }

  if (!is.null(p_bed)) {
    panels <- c(panels, list(bed = p_bed))
    bh <- if (!is.null(panel_ratio) && length(panel_ratio) >= ri)
      panel_ratio[ri] else auto_ratio["bed"]
    panel_heights <- c(panel_heights, bed = bh)
    ri <- ri + 1L
  }
  if (!is.null(p_link)) {
    panels <- c(panels, list(link = p_link))
    lh <- if (!is.null(panel_ratio) && length(panel_ratio) >= ri)
      panel_ratio[ri] else auto_ratio["link"]
    panel_heights <- c(panel_heights, link = lh)
    ri <- ri + 1L
  }
  if (!is.null(p_motif)) {
    panels <- c(panels, list(motif = p_motif))
    mh <- if (!is.null(panel_ratio) && length(panel_ratio) >= ri)
      panel_ratio[ri] else auto_ratio["motif"]
    panel_heights <- c(panel_heights, motif = mh)
    ri <- ri + 1L
  }
  # Gene at bottom (default)
  if (!is.null(p_gene) && gene_track_pos != "top") {
    panels <- c(panels, list(gene = p_gene))
    gh <- if (!is.null(panel_ratio) && length(panel_ratio) >= ri)
      panel_ratio[ri] else auto_ratio["gene"]
    panel_heights <- c(panel_heights, gene = gh)
  }

  # -- Region label / x_label placement on the top panel --
  # x_label_pos = "top" promotes x_label to a centred plot title and drops the
  # auto region subtitle (the user's label owns the top margin, e.g. when they
  # pass the coordinate string themselves via x_label). "bottom"/"none" keep
  # the region subtitle, now centred (plot.subtitle hjust = 0.5 above); a
  # region-restating bottom x_label was already skipped above, so the
  # coordinates render exactly once, at the top.
  if (x_label_pos == "top") {
    panels[[1]] <- panels[[1]] + ggplot2::labs(title = x_label)
  } else {
    panels[[1]] <- panels[[1]] + ggplot2::labs(subtitle = region_label)
  }

  # -- x-axis ownership --
  # The signal panel owns the coordinate axis: it is the one carrying the x
  # scale with the region's breaks/labels (chr/gene/bed/link/motif are
  # theme_void accessory strips). Blank the axis on every OTHER panel and let
  # the signal panel's own theme place it per x_axis_pos.
  # The old loop blanked panels 1..n-1 by INDEX ("hide on all but the bottom
  # panel"), which blanked the signal panel itself whenever a gene/BED/link/
  # motif row sat below it — so with a GTF, x_axis_pos = "top" and "bottom"
  # rendered byte-identically, with no axis at all.
  i_signal <- which(names(panels) == "signal")
  for (i in setdiff(seq_along(panels), i_signal)) {
    panels[[i]] <- panels[[i]] +
      ggplot2::theme(
        axis.text.x  = ggplot2::element_blank(),
        axis.ticks.x = ggplot2::element_blank(),
        axis.title.x = ggplot2::element_blank(),
        axis.line.x  = ggplot2::element_blank()
      )
  }

  # -- Final assembly --
  if (length(panels) == 1) {
    p <- panels[[1]]
  } else {
    p <- patchwork::wrap_plots(panels, ncol = 1, heights = panel_heights)
  }

  # Side expression heatmap: one row per sample, aligned with the signal
  # panel's facet rows - NOT the whole stack (bed/link/gene panels below
  # would stretch the rows off the tracks). The heatmap column mirrors the
  # signal panel's share of the stacked height, padded where the signal
  # panel itself carries the region subtitle (top) or the x-axis (bottom);
  # a spacer column keeps a visible gutter between tracks and tiles.
  if (!is.null(p_ht)) {
    i_sig <- which(names(panels) == "signal")
    sig_frac <- panel_heights[[i_sig]] / sum(panel_heights)
    top_pad <- if (i_sig == 1L)
      base_size * 1.8 else 2          # region subtitle strip
    bot_pad <- if (i_sig == length(panels))
      base_size * 1.7 else 2          # x-axis strip
    p_ht <- p_ht + ggplot2::theme(
      plot.margin = ggplot2::margin(t = top_pad, r = 4, b = bot_pad, l = 4)
    )
    ht_col <- patchwork::wrap_plots(
      p_ht, patchwork::plot_spacer(), ncol = 1,
      heights = c(sig_frac, 1 - sig_frac))
    gutter <- patchwork::plot_spacer()
    # the expression column is half its old width (reviewer: tiles too wide);
    # the Expr colour bar rides inside the panel, beside the tiles
    p <- if (ht_pos == "left") {
      patchwork::wrap_plots(ht_col, gutter, p, ncol = 3,
                            widths = c(0.115, 0.015, 1))
    } else {
      patchwork::wrap_plots(p, gutter, ht_col, ncol = 3,
                            widths = c(1, 0.015, 0.115))
    }
  }

  total_h <- sum(panel_heights) * 1.1
  attr(p, "width")  <- width
  attr(p, "height") <- if (!is.null(height)) height
                       else max(3, total_h)
  p
}


#' Plot bigwig tracks for multiple regions or genes in a grid
#'
#' Renders each region / gene as a column of tracks (signal +/- BED +/- link +/-
#' gene) and assembles them with a flat \code{patchwork} design matrix, so the
#' signal tracks and gene tracks of neighbouring columns align on a shared
#' baseline. Shared parameters (\code{bw_files}, \code{bw_colors}, etc.) are passed
#' through \code{...} to \code{\link{plot_bigwig}}.
#'
#' A gene-structure track is shown by default whenever a GTF is available
#' (via \code{gtf_file} or \code{--gtf} in \code{...}); pass
#' \code{show_gene_track = FALSE} in \code{...} to suppress it.
#'
#' @param regions Data frame with columns \code{chrom}, \code{start},
#'   \code{end}, or a character vector of browser-style region strings
#'   (\code{"chr:start-end"}).
#' @param genes Character vector of gene names (requires \code{gtf_file}).
#' @param gtf_file Path to a bgzip+tabix indexed GTF file (required
#'   when \code{genes} is used).
#' @param gtf_tag GTF attribute tag to match genes against (default:
#'   \code{"gene_name"}). Use \code{"gene_id"} for Ensembl IDs,
#'   \code{"transcript_id"} for transcript-level queries, or any other
#'   tag present in your GTF attributes column.
#' @param ncol Number of columns in the grid (default: 1).
#' @param upstream Upstream extension (bp) when resolving \code{genes} to
#'   coordinates (default: 1000). Only used with \code{genes}; ignored for
#'   \code{regions}.
#' @param downstream Downstream extension (bp) when resolving \code{genes} to
#'   coordinates (default: 1000). Only used with \code{genes}; ignored for
#'   \code{regions}.
#' @param facet_yscale Y-axis scale mode across panels: \code{"free"}
#'   (each panel auto-scaled) or \code{"fixed"} (shared y-range across
#'   all regions). Default: \code{"free"}.
#' @param row_space Vertical spacing between stacked region bands, as the
#'   relative height of an empty spacer row (default: \code{0.5}). Set to
#'   \code{0} to remove inter-band spacing.
#' @param col_space Horizontal spacing between side-by-side region columns,
#'   as the relative width of an empty spacer column (default: \code{0.08}).
#'   Only used when \code{ncol > 1}; set to \code{0} for flush columns or
#'   increase (e.g. \code{0.3}) for wider separation.
#' @param region_colors Per-region fill colours, applied to all files within
#'   each region. When set, file-level \code{bw_colors} are overridden and
#'   tracks within a region share the same colour. Cannot be used together
#'   with \code{bw_colors}.
#' @param ... Other arguments passed to \code{\link{plot_bigwig}} for
#'   every region (e.g. \code{bw_files}, \code{bw_colors}, \code{gtf_file},
#'   \code{show_gene_track}).
#' @return A ggplot2 object assembled by \code{patchwork}, with
#'   attributes \code{width} and \code{height}.
#' @seealso [plot_bigwig()]
#' @export
plot_bigwig_grid <- function(regions = NULL, genes = NULL,
                              gtf_file = NULL,
                              gtf_tag = "gene_name",
                              ncol = 1,
                              upstream = 1000,
                              downstream = 1000,
                              facet_yscale = c("free", "fixed"),
                              row_space = 0.5,
                              col_space = 0.08,
                              region_colors = NULL, ...) {
  facet_yscale <- match.arg(facet_yscale)
  region_list <- list()

  if (!is.null(genes)) {
    if (is.null(gtf_file))
      stop("gtf_file is required when using genes.")
    for (gn in genes) {
      gcoords <- query_gene_coords(gn, gtf_file, gtf_tag = gtf_tag)
      if (is.null(gcoords)) {
        warning("Gene '", gn, "' not found in GTF (field: ", gtf_tag, "), skipping.")
        next
      }
      region_list[[gn]] <- list(
        chrom = gcoords$chrom,
        start = max(1L, gcoords$start - upstream),
        end   = gcoords$end + downstream
      )
    }
  }

  if (!is.null(regions)) {
    if (is.character(regions)) {
      for (r in regions) {
        parsed <- parse_interval(r)
        if (is.null(parsed)) {
          warning("Invalid region '", r, "', skipping.")
          next
        }
        region_list[[r]] <- parsed
      }
    } else if (is.data.frame(regions)) {
      stopifnot(all(c("chrom", "start", "end") %in% names(regions)))
      for (i in seq_len(nrow(regions))) {
        rname <- rownames(regions)[i]
        if (is.null(rname) || rname == as.character(i))
          rname <- sprintf("%s:%d-%d",
            regions$chrom[i], regions$start[i], regions$end[i])
        region_list[[rname]] <- list(
          chrom = as.character(regions$chrom[i]),
          start = as.integer(regions$start[i]),
          end   = as.integer(regions$end[i])
        )
      }
    }
  }

  if (length(region_list) == 0)
    stop("No valid regions or genes provided.")

  # Build per-region plots
  dots <- list(...)

  # Validate region_colors vs bw_colors
  if (!is.null(region_colors) && !is.null(dots$bw_colors)) {
    stop("`region_colors` and `bw_colors` cannot be used together. ",
         "Use `region_colors` to colour by region, or `bw_colors` to colour by file.")
  }

  if (facet_yscale == "fixed") dots$y_scale <- "fixed"

  # Default: show the gene track whenever a GTF is available, so gene-name
  # and annotated queries render gene structure without forcing the flag.
  resolved_gtf <- dots$gtf_file %||% gtf_file
  dots$show_gene_track <- dots$show_gene_track %||% !is.null(resolved_gtf)
  dots$gtf_file <- resolved_gtf

  # The design matrix needs identical row structure across region columns, so
  # the gene track is forced to the bottom in grid mode.
  if (!is.null(dots$gene_track_pos) && !isTRUE(dots$gene_track_pos == "bottom")) {
    warning("plot_bigwig_grid forces gene_track_pos = 'bottom'; '",
            dots$gene_track_pos, "' ignored.")
  }
  dots$gene_track_pos <- "bottom"

  # Pull grid-only params out of dots (not plot_bigwig() args).
  grid_ylim   <- dots$ylim
  grid_height <- dots$height
  grid_width  <- dots$width
  dots$ylim   <- NULL
  dots$height <- NULL
  dots$width  <- NULL

  # Per-region ratio overrides may be passed as a list (one entry per region),
  # mirroring grid_ylim. Pull them out of dots and resolve element i in the
  # build loop below so each region can get its own label/ylim text position.
  grid_label_ratio <- dots$bw_label_pos_ratio
  grid_ylim_ratio  <- dots$ylim_pos_ratio
  dots$bw_label_pos_ratio <- NULL
  dots$ylim_pos_ratio  <- NULL

  # Fixed y-scale: unify the y-range across regions UP FRONT by pre-scanning
  # the data, then build every panel once on the global range. This keeps
  # in-track text (anchored to the y-range) and gridline breaks consistent
  # across columns. It replaces the old post-hoc coord replacement, which
  # stretched the coord after the fact and left text positioned by per-region
  # max (vertical drift) plus mismatched gridline spacing under the new coord.
  if (facet_yscale == "fixed" && is.null(grid_ylim)) {
    gmin <- Inf; gmax <- -Inf
    bwf <- dots$bw_files
    if (!is.null(bwf) && length(bwf) > 0) {
      # Enable the call-scoped read cache and match the panel build's default
      # bin count, so the build loop below hits the cache instead of
      # decompressing every (file, region) cell a second time
      if (is.null(bigwig_read_cache)) {
        bigwig_read_cache <<- new.env(parent = emptyenv())
        on.exit(bigwig_read_cache <<- NULL, add = TRUE)
      }
      for (r in region_list) {
        for (f in bwf) {
          nb <- min(max(r$end - r$start + 1L, 1L), 10000L)
          df <- read_bigwig(f, reconcile_chrom(r$chrom, f), r$start, r$end, bins = nb)
          if (!is.null(df) && nrow(df) > 0) {
            gmin <- min(gmin, min(df$score, na.rm = TRUE))
            gmax <- max(gmax, max(df$score, na.rm = TRUE))
          }
        }
      }
      if (is.finite(gmin) && is.finite(gmax) && gmax > gmin) {
        dots$ylim <- c(gmin, gmax + (gmax - gmin) * 0.05)
      }
    }
  }

  n_regions    <- length(region_list)
  region_names <- names(region_list)
  if (!is.null(region_colors)) {
    region_colors <- rep(region_colors, length.out = n_regions)
  }

  # exon_color_by: each per-region panel builds its own value->colour map from
  # the genes present IN that region, so a multi-region grid would hand
  # palette slot 1 to every column's (only) gene. Resolve one global map
  # across all regions instead and pass each region its genes' colours
  # positionally. Transcript-level mapping stays per-region (transcripts
  # rarely repeat across regions).
  region_exon_colors <- NULL
  if (!is.null(dots$exon_color_by) &&
      !identical(dots$exon_color_by, "transcript_name") &&
      isTRUE(dots$show_gene_track) && !is.null(resolved_gtf)) {
    per_region_keys <- vector("list", n_regions)
    all_keys <- character(0)
    for (i in seq_len(n_regions)) {
      r <- region_list[[i]]
      gm <- load_gtf_genes(resolved_gtf, r$chrom, r$start, r$end,
                           genes = dots$gene_show,
                           gene_biotype = dots$gene_biotype,
                           exclude_genes = dots$exclude_genes)
      ks <- if (!is.null(gm)) {
        unique(vapply(gm, function(g)
          as.character(g[[dots$exon_color_by]] %||% ""), character(1)))
      } else character(0)
      ks <- ks[nzchar(ks)]
      per_region_keys[[i]] <- ks
      all_keys <- c(all_keys, setdiff(ks, all_keys))
    }
    if (length(all_keys) > 0) {
      gmap <- palette_colors(dots$exon_color_palette %||% "Set2",
                             length(all_keys))
      names(gmap) <- all_keys
      region_exon_colors <- lapply(per_region_keys, function(ks)
        unname(gmap[ks]))
      dots$exon_color_by <- NULL
      dots$exon_color_palette <- NULL
    }
  }

  # -- Build component panels per region (un-assembled, via .return_panels) --
  panels_list <- vector("list", n_regions)
  for (i in seq_len(n_regions)) {
    r <- region_list[[i]]
    args <- c(list(region = sprintf("%s:%d-%d", r$chrom, r$start, r$end)), dots)
    if (!is.null(region_exon_colors))
      args$exon_color <- region_exon_colors[[i]]
    if (!is.null(region_colors)) {
      n_files <- length(dots$bw_files %||% character(0))
      if (n_files > 0) args$bw_colors <- rep(region_colors[i], n_files)
    }
    if (!is.null(grid_ylim)) {
      args$ylim <- if (is.list(grid_ylim))
        grid_ylim[[min(i, length(grid_ylim))]] else grid_ylim
    }
    if (!is.null(grid_label_ratio)) {
      args$bw_label_pos_ratio <- if (is.list(grid_label_ratio))
        grid_label_ratio[[min(i, length(grid_label_ratio))]] else grid_label_ratio
    }
    if (!is.null(grid_ylim_ratio)) {
      args$ylim_pos_ratio <- if (is.list(grid_ylim_ratio))
        grid_ylim_ratio[[min(i, length(grid_ylim_ratio))]] else grid_ylim_ratio
    }
    panels_list[[i]] <- tryCatch(
      do.call(plot_bigwig, c(args, list(.return_panels = TRUE))),
      error = function(e) {
        warning("Region '", region_names[i], "' failed: ", conditionMessage(e))
        NULL
      }
    )
  }

  ok <- !vapply(panels_list, is.null, logical(1))
  # A multi-region grid should not take every column down with one bad region,
  # but the per-region warnings scroll away: say the whole story once.
  if (any(!ok))
    warning(sum(!ok), " of ", n_regions, " region(s) could not be plotted and ",
            "were dropped from the grid: ",
            paste(region_names[!ok], collapse = ", "))
  panels_list   <- panels_list[ok]
  region_names  <- region_names[ok]
  if (!is.null(region_colors)) region_colors <- region_colors[ok]
  n_regions <- length(panels_list)
  if (n_regions == 0) stop("No regions could be plotted.")

  # -- Determine which panel types are present (assume uniform across regions) --
  has_gene <- any(vapply(panels_list, function(x) !is.null(x$gene),  logical(1)))
  has_bed  <- any(vapply(panels_list, function(x) !is.null(x$bed),   logical(1)))
  has_link <- any(vapply(panels_list, function(x) !is.null(x$link),  logical(1)))
  has_motif <- any(vapply(panels_list, function(x) !is.null(x$motif), logical(1)))
  type_order <- c("signal")
  if (has_bed)  type_order <- c(type_order, "bed")
  if (has_link) type_order <- c(type_order, "link")
  if (has_motif) type_order <- c(type_order, "motif")
  if (has_gene) type_order <- c(type_order, "gene")
  n_types <- length(type_order)
  # Size each panel-type row by the MAXIMUM across regions, so a gene row is tall
  # enough for the gene with the most transcripts in any column (not just region 1).
  type_heights <- vapply(type_order, function(ty)
    max(vapply(panels_list, function(x) x$heights_by_type[[ty]], numeric(1)),
        na.rm = TRUE), numeric(1))

  # -- Build a flat patchwork design matrix: rows = panel types, cols =
  #    regions, so sub-panels align across columns. Empty '#' cells are
  #    inter-column gaps (width = col_space) and inter-band spacers
  #    (height = row_space). --
  use_gap_col <- col_space > 0 && ncol > 1
  n_dcols <- if (use_gap_col) ncol + (ncol - 1) else ncol
  plot_col <- if (use_gap_col) seq(1, n_dcols, by = 2) else seq_len(ncol)

  n_bands <- ceiling(n_regions / ncol)
  use_band_gap <- row_space > 0 && n_bands > 1

  # patchwork string designs cap at 26 areas; fall back to area() beyond that.
  use_area <- n_regions * n_types > 26L

  widths <- if (use_gap_col) c(1, rep(c(col_space, 1), ncol - 1)) else rep(1, ncol)

  design_rows <- character()
  heights     <- numeric()
  plot_list   <- list()
  area_list   <- list()
  li <- 1L
  cur_row <- 0L

  for (b in seq_len(n_bands)) {
    if (use_band_gap && b > 1) {
      design_rows <- c(design_rows, strrep("#", n_dcols))
      heights <- c(heights, row_space)
      cur_row <- cur_row + 1L
    }
    band_regs <- seq((b - 1) * ncol + 1L, min(b * ncol, n_regions))
    for (ty in type_order) {
      cur_row <- cur_row + 1L
      heights <- c(heights, type_heights[[ty]])
      row_chars <- rep("#", n_dcols)
      for (ji in seq_along(band_regs)) {
        gi <- band_regs[ji]
        p <- panels_list[[gi]][[ty]]
        if (is.null(p)) next
        col <- plot_col[ji]
        if (ty == "signal")
          p <- p + ggplot2::labs(subtitle = region_names[gi])
        if (use_area) {
          area_list[[length(area_list) + 1L]] <-
            patchwork::area(cur_row, col, cur_row, col)
          plot_list[[length(plot_list) + 1L]] <- p
        } else {
          lt <- LETTERS[li]; li <- li + 1L
          row_chars[col] <- lt
          plot_list[[lt]] <- p
        }
      }
      if (!use_area) design_rows <- c(design_rows, paste(row_chars, collapse = ""))
    }
  }

  if (use_area) {
    p <- do.call(patchwork::wrap_plots,
                 c(plot_list, list(design = area_list,
                                   heights = heights, widths = widths)))
  } else {
    p <- do.call(patchwork::wrap_plots,
                 c(plot_list, list(design = paste(design_rows, collapse = "\n"),
                                   heights = heights, widths = widths)))
  }

  n_drows <- length(heights)
  attr(p, "width")  <- grid_width  %||% min(16, 4 + 6 * ncol)
  # Scale height with the summed row heights (content-driven), not just the row
  # count, so gene-heavy grids (many transcript rows) get enough vertical room
  # instead of compressing every track into a short fixed height.
  attr(p, "height") <- grid_height %||% max(3, sum(heights) * 1.1)
  p
}


#' Parse highlight region specifications
#'
#' Normalises \code{highlight_region} to a data.frame with columns
#' \code{xmin}, \code{xmax}, \code{color}, \code{alpha}.
#'
#' @param x A string \code{"start-end"} or \code{"chr:start-end"}, a
#'   character vector of intervals, or a data.frame with \code{xmin}/
#'   \code{xmax} columns.
#' @param default_color Default fill colour.
#' @param default_alpha Default alpha transparency.
#' @return A data.frame with columns xmin, xmax, color, alpha, or NULL.
#' @keywords internal
parse_highlight_regions <- function(x, default_color = "#FFE066",
                                    default_alpha = 0.25) {
  if (is.null(x)) return(NULL)

  # Character vector of "start-end" strings
  if (is.character(x)) {
    if (length(x) == 0) return(NULL)
    xmin <- integer(0)
    xmax <- integer(0)
    for (s in x) {
      toks <- strsplit(trimws(s), "[-:]")[[1]]
      # Drop an optional "chr" prefix ("chr1:100-200" -> "100-200") so the
      # chromosome-qualified interval spelling matches locus'; the genomic
      # x-range is already one chromosome, so the chrom part is only a label.
      # Only drop when the first token is non-numeric (a bare "100-200" keeps
      # its leading coordinate).
      if (length(toks) >= 3 && grepl("[A-Za-z]", toks[1])) {
        toks <- toks[-1]
      }
      parts <- suppressWarnings(as.integer(toks))
      if (length(parts) >= 2 && !any(is.na(parts))) {
        xmin <- c(xmin, parts[1])
        xmax <- c(xmax, parts[2])
      }
    }
    if (length(xmin) == 0) return(NULL)
    return(data.frame(
      xmin  = xmin,
      xmax  = xmax,
      color = rep(default_color, length(xmin)),
      alpha = rep(default_alpha, length(xmin)),
      stringsAsFactors = FALSE
    ))
  }

  # Data frame form
  if (is.data.frame(x)) {
    if (!all(c("xmin", "xmax") %in% names(x))) {
      if (all(c("start", "end") %in% names(x))) {
        x$xmin <- x$start
        x$xmax <- x$end
      } else {
        stop("highlight_region data.frame must have 'xmin' and 'xmax' columns")
      }
    }
    if (!"color" %in% names(x)) x$color <- default_color
    if (!"alpha" %in% names(x)) x$alpha <- default_alpha
    return(x[, c("xmin", "xmax", "color", "alpha"), drop = FALSE])
  }

  stop("highlight_region must be a string, character vector, or data.frame")
}


#' Build the expression heatmap panel shown beside bigwig tracks
#'
#' Renders \code{ht_matrix} as a tile heatmap with one row per bigwig sample
#' (aligned with the signal track stack). Rows are preferred over columns as
#' the sample axis; values are optionally z-scored per row
#' (\code{ht_scale = "row"}), then clipped to \code{ht_color_range} on a
#' gradient from \code{ht_color} (evenly spread unless colour and break
#' counts match).
#'
#' @param ht_matrix numeric matrix/data.frame of expression values.
#' @param bw_labels sample labels, one tile row each.
#' @param ht_color gradient colours.
#' @param ht_color_range gradient breaks (value window after scaling).
#' @param ht_scale \code{"row"} (z-score) or \code{"none"}.
#' @param ht_pos panel side, \code{"right"} or \code{"left"} (legend placement
#'   is beside the tiles either way).
#' @param base_size base font size.
#' @keywords internal
build_bigwig_ht_panel <- function(ht_matrix, bw_labels, ht_color,
                                  ht_color_range, ht_scale, ht_pos,
                                  base_size) {
  # Explicit NULLs (do.call with a partial arg list) fall back to the
  # plot_bigwig defaults instead of breaking rescale/colorRampPalette.
  ht_color <- ht_color %||% c("#2166AC", "#B2182B")
  ht_color_range <- ht_color_range %||% c(-2, 0, 2)
  m <- as.data.frame(ht_matrix)
  if (nrow(m) == 0 || ncol(m) == 0) {
    stop("ht_matrix must be a non-empty matrix or data.frame.")
  }
  # Orientation: rows = samples (one per bigwig track); fall back to columns
  # when the rownames don't match but the colnames do.
  rows_ok  <- !is.null(rownames(m)) &&
    all(bw_labels %in% rownames(m)) &&
    length(unique(rownames(m))) == length(rownames(m))
  cols_ok  <- !is.null(colnames(m)) &&
    all(bw_labels %in% colnames(m)) &&
    length(unique(colnames(m))) == length(colnames(m))
  if (!rows_ok && cols_ok) {
    m <- as.data.frame(t(m))
  }
  if (!all(bw_labels %in% rownames(m))) {
    stop("ht_matrix rows (or columns) must match bw_labels: ",
         paste(bw_labels, collapse = ", "))
  }
  m <- m[bw_labels, , drop = FALSE]
  num <- suppressWarnings(as.matrix(m))
  if (!is.numeric(num)) {
    stop("ht_matrix must contain numeric values.")
  }

  if (ht_scale == "row") {
    if (ncol(num) >= 2) {
      num <- t(scale(t(num)))
    } else if (nrow(num) >= 2) {
      # A single feature column makes per-row z-scores undefined; scale the
      # values across samples instead (z-score of the original matrix rows).
      num[] <- as.numeric(scale(num[, 1]))
    }
  }
  # clip to the colour range so extreme outliers don't dominate the gradient
  lo <- min(ht_color_range); hi <- max(ht_color_range)
  num[num < lo] <- lo
  num[num > hi] <- hi

  df <- data.frame(
    sample = factor(rep(bw_labels, ncol(num)), levels = rev(bw_labels)),
    feature = factor(rep(colnames(num), each = nrow(num)),
                     levels = colnames(num)),
    value = as.numeric(num),
    stringsAsFactors = FALSE
  )
  # Colour placement: gradient break values anchor the colours when they come
  # in the same count; otherwise spread the colours evenly across the range
  # (the old ramp-to-n_col trick silently dropped colours whenever the two
  # lengths differed, e.g. blue/pink/yellow + c(-2, 2) rendered blue->yellow).
  vals <- if (length(ht_color_range) == length(ht_color)) {
    v <- scales::rescale(as.numeric(ht_color_range))
    if (any(!is.finite(v))) NULL else v
  }

  # Sample labels are deliberately omitted: rows align 1:1 with the signal
  # tracks, which already carry their own labels - repeating them on the tiles
  # just clutters the gradient.
  ramp <- grDevices::colorRampPalette(ht_color)(max(length(ht_color), 2))
  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$feature, y = .data$sample,
                                        fill = .data$value)) +
    ggplot2::geom_tile(color = NA) +
    ggplot2::scale_fill_gradientn(
      colors = ramp, values = vals,
      limits = c(lo, hi), na.value = "grey90", name = "Expr"
    ) +
    ggplot2::scale_y_discrete(expand = c(0, 0)) +
    ggplot2::scale_x_discrete(expand = c(0, 0)) +
    ggplot2::theme_void(base_size = base_size) +
    ggplot2::theme(
      axis.text.y = ggplot2::element_blank(),
      # the Expr colour bar sits beside the tiles (reviewer: "place Expr
      # alongside the heatmap"), vertical, title above the key
      legend.position = "right",
      legend.direction = "vertical",
      legend.title = ggplot2::element_text(size = base_size * 0.8),
      legend.key.height = ggplot2::unit(1.4, "line"),
      legend.text = ggplot2::element_text(size = base_size * 0.7),
      plot.margin = ggplot2::margin(t = 2, r = 4, b = 4, l = 4)
    )
  p
}


# Motif helpers: read/normalise site files and emit directional chevrons.
read_motif_annotations <- function(path, chrom = NULL,
                                   region_start = NULL, region_end = NULL,
                                   strand_col = "strand") {
  if (!file.exists(path)) {
    stop("Motif file not found: ", path)
  }
  con <- gzfile(path, "r")
  on.exit(close(con), add = TRUE)
  first <- readLines(con, n = 1L, warn = FALSE)
  if (length(first) == 0L) return(NULL)
  fields <- strsplit(first, "[ \t]+")[[1]]
  fields <- fields[nzchar(fields)]
  is_header <- any(tolower(fields) %in%
    c("chrom", "chr", "start", "end", "strand", "value", "score", "name"))
  df <- utils::read.table(path, header = is_header, sep = "\t",
                          quote = "", comment.char = "#",
                          stringsAsFactors = FALSE, fill = TRUE)
  if (nrow(df) == 0) return(NULL)
  if (!is_header) {
    nms <- c("chrom", "start", "end", "label", "score", "strand")
    names(df) <- nms[seq_len(ncol(df))]
  }
  if (!"start" %in% names(df)) return(NULL)
  bad <- !is.finite(suppressWarnings(as.numeric(df$start))) |
         !is.finite(suppressWarnings(as.numeric(df$end)))
  # Malformed rows must at least be counted: silent drops are the kind of
  # fallback that hides upstream file problems.
  if (any(bad))
    warning("Motif file ", path, ": dropped ", sum(bad),
            " row(s) with non-numeric start/end.")
  df$start <- suppressWarnings(as.numeric(df$start))
  df$end   <- suppressWarnings(as.numeric(df$end))
  df <- df[!bad, , drop = FALSE]
  if (nrow(df) == 0) return(NULL)
  if (!is.null(strand_col)) {
    if (!strand_col %in% names(df)) df[[strand_col]] <- "+"
    st <- toupper(as.character(df[[strand_col]]))
    st[!st %in% c("+", "-")] <- "+"
    df[[strand_col]] <- st
  }
  if (!is.null(chrom) && "chrom" %in% names(df)) {
    df <- df[as.character(df$chrom) == chrom, , drop = FALSE]
  }
  if (!is.null(region_start) && !is.null(region_end)) {
    df <- df[df$end >= region_start & df$start <= region_end, , drop = FALSE]
  }
  if (nrow(df) == 0) return(NULL)
  df
}


normalize_motif_input <- function(motif_files, chrom = NULL,
                                  region_start = NULL, region_end = NULL,
                                  strand_col = "strand") {
  items <- if (is.character(motif_files)) {
    lapply(motif_files, read_motif_annotations, chrom = chrom,
           region_start = region_start, region_end = region_end,
           strand_col = strand_col)
  } else if (is.data.frame(motif_files)) {
    list(motif_files)
  } else if (is.list(motif_files)) {
    motif_files
  } else {
    stop("motif_files must be file path(s), a data.frame, or a list of ",
         "data.frames.")
  }
  # Mirror the file reader's region clipping for in-memory frames.
  items <- lapply(items, function(df) {
    if (is.null(df) || nrow(df) == 0) return(df)
    if (!all(c("start", "end") %in% names(df))) return(df)
    df$start <- suppressWarnings(as.numeric(df$start))
    df$end   <- suppressWarnings(as.numeric(df$end))
    df <- df[is.finite(df$start) & is.finite(df$end), , drop = FALSE]
    if (nrow(df) == 0) return(df)
    if (!is.null(strand_col)) {
      if (!strand_col %in% names(df)) df[[strand_col]] <- "+"
      st <- toupper(as.character(df[[strand_col]]))
      st[!st %in% c("+", "-")] <- "+"
      df[[strand_col]] <- st
    }
    if (!is.null(chrom) && "chrom" %in% names(df)) {
      df <- df[as.character(df$chrom) == chrom, , drop = FALSE]
    }
    if (!is.null(region_start) && !is.null(region_end)) {
      df <- df[df$end >= region_start & df$start <= region_end, , drop = FALSE]
    }
    df
  })
  items <- items[!vapply(items, function(x) is.null(x) || nrow(x) == 0,
                         logical(1))]
  if (length(items) == 0) stop("No motif data provided.")
  items
}


# Motif markers use the triangle glyphs (> right, < left) so orientation stays
# readable at any genomic scale; a bp-sized polygon would collapse to a sliver.
# With a strand column present and both strands occurring (motif_strand_col
# set), each file splits into two rows - "+" on top, "-" below - coloured by
# strand; motif_strand_col = NULL keeps one single-colour row per file.
build_motif_track_data <- function(motif_items, motif_labels, strand_col,
                                   motif_height, motif_space,
                                   region_start = NULL, region_end = NULL,
                                   motif_colors = NULL) {
  n <- length(motif_items)
  if (is.null(motif_labels)) motif_labels <- paste0("motif", seq_len(n))
  if (length(motif_labels) != n) {
    stop("Length of motif_labels must match the number of motif tracks.")
  }
  # Colour resolution: named "+"/"-" colours strand-split rows; a plain
  # vector colours per file (recycled). No colours + strand rows active ->
  # the documented default pair (matches plot_motif's red/blue convention).
  strand_colors <- NULL
  if (!is.null(motif_colors) && !is.null(names(motif_colors)) &&
      any(names(motif_colors) %in% c("+", "-"))) {
    strand_colors <- unlist(motif_colors[c("+", "-")])
  }
  if (is.null(motif_colors)) motif_colors <- rep("#4D4D4D", n)
  motif_colors <- rep(motif_colors, length.out = n)
  split_strand <- !is.null(strand_col) &&
    any(vapply(motif_items, function(d) {
      !is.null(d) && nrow(d) > 0 && any(d[[strand_col]] == "-",
                                         na.rm = TRUE)
    }, logical(1)))
  if (split_strand && is.null(strand_colors)) {
    if (!is.null(motif_colors) && length(motif_colors) == 2 && n == 1) {
      strand_colors <- c("+" = motif_colors[1], "-" = motif_colors[2])
    } else {
      strand_colors <- c("+" = "#E41A1C", "-" = "#377EB8")
    }
  }
  if (is.null(region_start) || is.null(region_end)) {
    all_st <- unlist(lapply(motif_items, function(d) d$start), use.names = FALSE)
    all_en <- unlist(lapply(motif_items, function(d) d$end), use.names = FALSE)
    region_start <- min(all_st, na.rm = TRUE); region_end <- max(all_en, na.rm = TRUE)
  }
  span <- max(region_end - region_start, 1)
  w <- 0.009 * span
  h <- max(min(motif_height, 0.95), 0.05) / 2
  pts <- list()
  labels <- list()
  next_id <- 1L
  li <- 1L
  for (i in seq_len(n)) {
    df <- motif_items[[i]]
    if (is.null(df) || nrow(df) == 0) next
    if (split_strand) {
      block_rows <- numeric(0)
      for (st in c("-", "+")) {  # bottom row first: "-" below "+"
        sub <- df[df[[strand_col]] == st, , drop = FALSE]
        if (nrow(sub) == 0) next
        cy <- (li - 1) * (1 + motif_space) + 0.5
        li <- li + 1L
        block_rows <- c(block_rows, cy)
        col <- unname(strand_colors[[st]] %||% motif_colors[i])
        x0 <- (sub$start + sub$end) / 2
        # scalar strand: plain arithmetic (ifelse() with a length-1 test
        # collapses the vectors to length 1 - the strand-split bug)
        xs1 <- if (st == "+") x0 - w else x0 + w
        xs2 <- if (st == "+") x0 + w else x0 - w
        gid <- next_id + seq_along(x0) - 1L
        next_id <- next_id + length(x0)
        pts[[length(pts) + 1L]] <- data.frame(
          x      = c(rbind(xs1, xs1, xs2)),
          y      = rep(c(cy - h, cy + h, cy), length(x0)),
          .id    = rep(gid, each = 3),
          .track = factor(motif_labels[i], levels = motif_labels),
          fill   = col,
          stringsAsFactors = FALSE
        )
      }
      if (length(block_rows) == 0) next
      labels[[length(labels) + 1L]] <- data.frame(
        y = mean(block_rows), label = motif_labels[i],
        stringsAsFactors = FALSE)
    } else {
      cy <- (li - 1) * (1 + motif_space) + 0.5
      li <- li + 1L
      x0 <- (df$start + df$end) / 2
      fwd <- if (is.null(strand_col)) rep(TRUE, nrow(df)) else
        df[[strand_col]] == "+"
      xs1 <- ifelse(fwd, x0 - w, x0 + w)
      xs2 <- ifelse(fwd, x0 + w, x0 - w)
      gid <- next_id + seq_along(x0) - 1L
      next_id <- next_id + length(x0)
      pts[[length(pts) + 1L]] <- data.frame(
        x      = c(rbind(xs1, xs1, xs2)),
        y      = rep(c(cy - h, cy + h, cy), length(x0)),
        .id    = rep(gid, each = 3),
        .track = factor(motif_labels[i], levels = motif_labels),
        fill   = motif_colors[i],
        stringsAsFactors = FALSE
      )
      labels[[length(labels) + 1L]] <- data.frame(
        y = cy, label = motif_labels[i], stringsAsFactors = FALSE)
    }
  }
  if (length(pts) == 0) return(NULL)
  data <- do.call(rbind, pts)
  labels <- do.call(rbind, labels)
  list(data = data, labels = labels, y_max = (li - 1L) * (1 + motif_space))
}
