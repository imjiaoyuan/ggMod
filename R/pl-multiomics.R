#' Integrated genome-browser view: bigWig tracks + nanopore read methylation
#'
#' Stacks \code{\link{plot_bigwig}()} (chromosome ideogram -> gene models ->
#' bigWig signal -> BED / link / motif tracks) on top of
#' \code{\link{plot_locus}()} (reads -> mod-link -> raw probability -> smoothed
#' frequency -> coverage) over one shared region. Both blocks keep their own
#' function as the single source of truth for data handling and styling — the
#' browser only fixes the panel order, de-duplicates the region label / x-axis
#' and aligns the two stacks.
#'
#' The two blocks are assembled as a SINGLE-LEVEL patchwork: both are built
#' with their internal \code{.return_panels = TRUE} hooks and every track
#' band (ideogram -> genes -> signal -> reads -> ... -> coverage) enters one
#' \code{wrap_plots()} call, all carrying the same coordinate window (the
#' locus block is rendered first and its resolved \code{eff_xlim} becomes
#' the bigWig block's \code{region}). Same-shaped panels
#' make patchwork merge their layouts, so the panel columns of the two
#' blocks coincide EXACTLY and a shared highlight rectangle lands at the
#' same x position in every band. The previous nested patchwork (two whole
#' blocks stacked) could not merge the blocks' column layouts — the locus
#' block's panel column came out wider and highlights misaligned between
#' signal and reads (gxh 26-9-27). Because every band is a separate panel,
#' each one's y window is its own frame box and neighbouring boxes are
#' contiguous, so the border two bands share still draws as ONE line
#' (windowing the padded band slots instead doubled every inter-band rule,
#' gxh 26-9-28).
#'
#' The left gutter is one shared label column: the bigWig tracks keep their
#' right-aligned left-strip names and the locus block draws matching
#' right-aligned sample names beside its smooth band (rotated panel names —
#' Genes/Reads/... — are dropped, \code{gutter_labels = FALSE} is the
#' composer default here; pass \code{gutter_labels = TRUE} through
#' \code{locus_args} to restore them).
#'
#' Common parameters are exposed directly; everything else goes through the
#' passthrough lists or \code{...}:
#' \itemize{
#'   \item \code{...} and \code{locus_args} — forwarded to
#'     \code{\link{plot_locus}()} (\code{mods}, thresholds, \code{show_*},
#'     \code{max_reads}, \code{rna_mode}, \code{raster_reads},
#'     \code{raster_dpi}, ...). \code{chr_axis}, \code{cytoband_file},
#'     the shared highlight family and \code{width} are owned by the
#'     browser: passing them in \code{locus_args} warns and the composer's
#'     value wins (each block's theme is its own since the unified one was
#'     dropped — set it through \code{locus_args$theme}). With both blocks drawn the bigWig block
#'     owns the gene models, so the locus Genes band is skipped unless
#'     \code{show_gene_panel = TRUE} is passed here (a locus-only figure —
#'     no \code{bw_files} — always keeps its Genes band). Default sample
#'     labels are compacted from the BAM file names (shared leading/trailing
#'     tokens dropped: \code{Mouse_NC_dorado_..._sort.bam} -> \code{NC})
#'     and drawn right-aligned in the shared left label column beside the
#'     smooth band; pass \code{bam_labels} to override.
#'   \item \code{bigwig_args} — forwarded to \code{\link{plot_bigwig}()}
#'     (\code{bw_labels}/\code{bw_colors}, \code{ylim}, \code{y_scale},
#'     \code{bed_files}, \code{link_files}, \code{motif_files}, ...).
#'     \code{region}, \code{gtf_file}, \code{chr_axis},
#'     \code{cytoband_file}, \code{chr_ticklabels_pos},
#'     \code{width} and the x-axis placement are owned by the browser
#'     (each block's \code{theme} is its own since the unified one was
#'     dropped).
#' }
#'
#' @param region browser-style region string \code{"chr:start-end"} (or a
#'   \code{c(chrom, start, end)} vector). Required — both blocks must share
#'   exactly one window for the tracks to align.
#' @param bam_files BAM file(s) for the read-methylation block (passed to
#'   \code{\link{plot_locus}()}). \code{NULL} renders only the bigWig block.
#' @param bw_files bigWig file(s) for the signal block. \code{NULL} renders
#'   only the locus block.
#' @param gtf_file GTF for both blocks' gene models.
#' @param cytoband_file UCSC cytoBand file for the ideogram strip (both blocks
#'   share one strip, drawn by the bigWig block at the top).
#' @param chr_axis \code{"ideogram"} draws the chromosome karyotype strip on
#'   top (default); \code{"default"} skips it.
#' @param chr_ticklabels_pos Tick-letter placement for the ideogram, forwarded
#'   to \code{\link{plot_bigwig}()}.
#' @param bw_height_ratio Multiplier on the bigWig block's auto height (the
#'   locus block keeps its own); raise it to give the signal tracks more room.
#' @param x_axis Where the shared coordinate axis lives: \code{"bottom"}
#'   (default, under the locus block) or \code{"top"} (above the signal
#'   block). The other block's axis is dropped so coordinates render once.
#' @param highlight_region Genomic interval(s) highlighted in BOTH blocks
#'   (region string, character vector, data.frame with \code{xmin}/\code{xmax}
#'   — or \code{start}/\code{end} — columns, or a BED path). One unified parse
#'   resolves every input form up front; the same interval list is forwarded
#'   as \code{highlight_region} to \code{\link{plot_bigwig}()} and as
#'   \code{highlight_regions} to \code{\link{plot_locus}()}, so both blocks
#'   always draw identical highlights.
#' @param highlight_color Fill colour for the highlighted interval(s).
#' @param highlight_alpha Fill transparency for the highlighted interval(s).
#' @param theme Deprecated. The blocks are no longer forced onto one theme —
#'   the signal block looks best on \code{"bw"} and the reads block on
#'   \code{"classic"} (each keeps its own function's default). Pass
#'   \code{bigwig_args$theme} / \code{locus_args$theme} to style them
#'   individually; passing \code{theme} here still warns, and its value seeds
#'   both blocks for backwards compatibility (an explicit
#'   \code{bigwig_args$theme} / \code{locus_args$theme} wins over it).
#' @param width Figure width in inches; both blocks share it. \code{NULL}
#'   auto-fits from the region span the way \code{\link{plot_locus}()} does.
#' @param height Figure height in inches; \code{NULL} sums the blocks' auto
#'   heights.
#' @param bigwig_args Named list of extra \code{\link{plot_bigwig}()}
#'   arguments.
#' @param locus_args Named list of extra \code{\link{plot_locus}()}
#'   arguments. Browser-reserved parameters (\code{chr_axis},
#'   \code{cytoband_file}, the \code{highlight_*} family, \code{width})
#'   are rejected here with a warning — the composer's own values win.
#' @param ... Extra \code{\link{plot_locus}()} arguments (shorthand for
#'   \code{locus_args}).
#' @return A patchwork object with \code{width}/\code{height} attributes;
#'   save with \code{\link{save_plot}()}.
#' @seealso [plot_bigwig()], [plot_locus()], [plot_bigwig_grid()]
#' @export
plot_multiomics <- function(
    region,
    bam_files = NULL,
    bw_files = NULL,
    gtf_file = NULL,
    cytoband_file = NULL,
    chr_axis = c("ideogram", "default"),
    chr_ticklabels_pos = c("below", "above", "none"),
    bw_height_ratio = 1,
    x_axis = c("bottom", "top"),
    highlight_region = NULL,
    highlight_color = "#FFE066",
    highlight_alpha = 0.25,
    theme = NULL,
    width = NULL,
    height = NULL,
    bigwig_args = list(),
    locus_args = list(),
    ...) {
  chr_axis <- match.arg(chr_axis)
  chr_ticklabels_pos <- match.arg(chr_ticklabels_pos)
  x_axis <- match.arg(x_axis)

  # Themes are per-block (gxh 26-9-26): the signal block reads best on the
  # "bw" theme, the reads block on "classic" — one unified name always
  # short-changed one of them, so the outer parameter is gone. A stale caller
  # still gets its intent honoured instead of a silent revert: an explicit
  # theme here seeds BOTH blocks (legacy behaviour), but a block that already
  # carries its own theme through the passthrough lists wins over it.
  if (!is.null(theme) && !(length(theme) == 1L && is.character(theme) &&
                           is.na(theme))) {
    if (length(theme) != 1L || !is.character(theme) || is.na(theme) ||
        !nzchar(theme)) {
      stop("theme must be a single theme name (or NULL)")
    }
    warning("plot_multiomics(theme=) is deprecated: the bigwig block defaults ",
            "to theme \"bw\" and the locus block to \"classic\". Set ",
            "bigwig_args$theme / locus_args$theme instead.", call. = FALSE)
    if (is.null(bigwig_args$theme)) bigwig_args$theme <- theme
    if (is.null(locus_args$theme)) locus_args$theme <- theme
  }

  # Region: accept "chr:start-end" or c(chrom, start, end)
  if (is.character(region) && length(region) == 3L) {
    region <- sprintf("%s:%s-%s", region[1], region[2], region[3])
  }
  if (!is.character(region) || length(region) != 1L || is.na(region)) {
    stop("plot_multiomics() needs one shared window: region = \"chr:start-end\".")
  }
  parsed <- parse_interval(region)
  if (is.null(parsed) || is.null(parsed$chrom)) {
    stop("Invalid region format. Use: chr:start-end")
  }

  # Highlights are resolved ONCE here via the locus parser (which handles
  # every input form the unified parameter documents): region string,
  # character vector, BED path, data.frame (xmin/xmax or start/end columns)
  # and list of pairs. A data.frame used to fall through to the locus block's
  # string-oriented reader and come out garbled — the outermost highlight
  # silently vanished (gxh 26-9-25). Both blocks receive the same
  # already-parsed interval list.
  hl <- parse_locus_highlights(highlight_region, highlight_color,
                               chrom = parsed$chrom,
                               r_start = parsed$start, r_end = parsed$end)
  highlight_region <- if (length(hl) > 0) {
    data.frame(
      xmin  = vapply(hl, function(h) h$start, numeric(1)),
      xmax  = vapply(hl, function(h) h$end, numeric(1)),
      color = vapply(hl, function(h) h$color, character(1)),
      alpha = highlight_alpha,
      stringsAsFactors = FALSE)
  } else NULL

  # A reads block exists only when a reads source is actually named: locus_args
  # carrying styling alone (a signal-only MultiOmics figure) must not force an
  # empty reads panel, nor trip the "needs data" check below.
  reads_src <- c("bam_files", "ctbam_files", "modcalls_dir", "extract_files",
                 "bedmethyl_files")
  has_bw <- length(bw_files) > 0 && any(nzchar(bw_files))
  has_reads <- length(bam_files[nzchar(bam_files)]) > 0 ||
    any(reads_src %in% c(names(locus_args), names(list(...))))

  if (!has_bw && !has_reads) {
    stop("plot_multiomics() needs data: pass bw_files (signal block), bam_files ",
         "(reads block) or a reads source inside locus_args.")
  }

  # One shared width — the locus auto rule, so both blocks agree
  span_kb <- (parsed$end - parsed$start + 1L) / 1e3
  fig_width <- width %||% max(10, min(16, span_kb / 8))

  # -- Lower block first: reads -> mod-link -> raw -> smooth -> coverage ---
  # The locus block is built BEFORE the bigWig block because its resolved
  # frame window (eff_xlim, the window every band frame anchors on) becomes
  # the bigWig block's region, so both blocks' panels carry identical coord
  # windows. BOTH blocks are built with .return_panels = TRUE and assembled
  # as a SINGLE-LEVEL patchwork: a nested patchwork cannot merge its column
  # layout with the outer one, so the two blocks' panels ended up different
  # physical widths and the shared highlight rectangles landed at different
  # x positions (gxh 26-9-27).
  dots <- list(...)
  # Browser-reserved params must not ride in on locus_args: the bigWig block
  # is the composer's own for these (ideogram, unified highlight family,
  # figure width), so an attempt is flagged loudly but does not abort the
  # figure — the composer's values win (gxh 26-9-27).
  .bw_reserved <- c("chr_axis", "cytoband_file", "highlight_regions",
                    "highlight_color", "highlight_alpha", "width")
  hit <- .bw_reserved[.bw_reserved %in% names(locus_args)]
  if (length(hit) > 0) {
    warning("locus_args contains browser-reserved parameter(s) ",
            paste(sprintf("'%s'", hit), collapse = ", "),
            "; ignored — plot_multiomics() owns these (set them via its own " ,
            "arguments).", call. = FALSE)
    locus_args[hit] <- NULL
  }
  frame_window <- NULL
  loc <- NULL
  p_loc <- if (has_reads) {
    args <- list(
      bam_files = bam_files,
      region = region,
      gtf_file = gtf_file,
      # the ideogram already sits on the bigWig block
      chr_axis = "default",
      # The axis belongs to the block it is drawn beside: the bigWig block owns
      # the top of the figure, the locus block the bottom. The other block is
      # told to draw none (plot_locus(x_axis_pos = "none")), or the coordinates
      # render twice — x_axis = "top" used to print "chr19 (kb)" above the
      # Genes panel as well as the bigWig block's own top axis.
      x_axis_pos = if (x_axis == "bottom") "bottom" else "none",
      # locus spells the highlight region plural; the browser exposes one
      # unified highlight_* family on top of both spellings
      highlight_regions = highlight_region,
      highlight_color = highlight_color,
      highlight_alpha = highlight_alpha,
      # theme is NOT forced here: the locus block keeps plot_locus()'s own
      # default ("classic"), overridable via locus_args$theme (or the
      # deprecated outer theme=, which seeds it above when set)
      width = fig_width
    )
    # precedence: base < ... shorthand < locus_args (explicit list wins);
    # unnamed ... entries are dropped (nothing sensible to match them to)
    if (length(dots) > 0) {
      dots <- dots[nzchar(names(dots) %||% rep_len("", length(dots)))]
      for (nm in names(dots)) if (!nm %in% names(args)) args[[nm]] <- dots[[nm]]
    }
    for (nm in names(locus_args)) args[[nm]] <- locus_args[[nm]]
    args$chr_axis <- "default"  # browser-owned, not overridable
    args$highlight_regions <- highlight_region
    args$highlight_color <- highlight_color
    args$highlight_alpha <- highlight_alpha
    args$.return_panels <- TRUE
    # Gene models: with the bigWig block present the ideogram -> genes ->
    # signal stack already draws them, and the locus Genes band repeated the
    # same models right below (Pomc twice). The band survives only as the
    # sole gene owner (locus-only figure) or on an explicit
    # show_gene_panel = TRUE from the caller.
    if (!is.null(bw_files) && length(bw_files) > 0 &&
        !isTRUE(args$show_gene_panel)) {
      args$show_gene_panel <- FALSE
    }
    # Left gutter becomes one shared label column (right-aligned sample /
    # track names beside every band, matching the bigWig tracks) — the
    # rotated Genes/Reads/... panel names are the composer's to own.
    if (is.null(args$gutter_labels)) args$gutter_labels <- FALSE
    # Default sample labels: full nanopore filenames overflow the shared
    # bottom legend. Compact the BAM basenames once here (explicit
    # bam_labels from the caller already sit in args and win; other reads
    # sources keep plot_locus' own defaults).
    if (is.null(args$bam_labels) && any(nzchar(args$bam_files %||% character()))) {
      args$bam_labels <- .compact_sample_labels(args$bam_files)
    }
    loc <- do.call(plot_locus, args)
    # Recover the frame window the locus block actually drew its frames on.
    frame_window <- attr(loc, "frame_xlim") %||% loc$frame_xlim
    loc
  } else NULL

  # -- Upper block: ideogram -> genes -> signal -> bed/link/motif ----------
  p_bw <- if (!is.null(bw_files) && length(bw_files) > 0) {
    args <- list(
      bw_files = bw_files,
      region = region,
      gtf_file = gtf_file,
      cytoband_file = cytoband_file,
      chr_axis = chr_axis,
      chr_ticklabels_pos = chr_ticklabels_pos,
      # coordinates render once: either above the signal block ("top") or,
      # when the locus block owns them, nowhere at all
      x_axis_pos = if (x_axis == "top") "top" else "none",
      highlight_region = highlight_region,
      highlight_color = highlight_color,
      highlight_alpha = highlight_alpha,
      # The signal block's default theme: "bw" (the tracks' grey panel grid
      # reads better for signal than classic's bare white). Overridable via
      # bigwig_args$theme (or the deprecated outer theme=).
      theme = bigwig_args$theme %||% "bw",
      width = fig_width
    )
    for (nm in names(bigwig_args)) args[[nm]] <- bigwig_args[[nm]]
    # browser-owned, not overridable
    args$chr_axis <- chr_axis
    args$chr_ticklabels_pos <- chr_ticklabels_pos
    args$cytoband_file <- cytoband_file
    args$region <- region
    # theme stays whatever bigwig_args carried (default "bw", seeded above)
    args$width <- fig_width
    args$x_axis_pos <- if (x_axis == "top") "top" else "none"
    args$highlight_region <- highlight_region
    args$highlight_color <- highlight_color
    args$highlight_alpha <- highlight_alpha
    # The locus block resolves a frame window of its own (eff_xlim — the
    # window its band frames anchor on; equals the nominal region unless the
    # caller widened it via x_axis_limits). Anchor the bigWig block on the
    # SAME window via its region: identical coord windows are what makes the
    # flattened patchwork merge the panel columns edge to edge.
    if (!is.null(frame_window)) {
      args$region <- sprintf("%s:%d-%d", parsed$chrom,
                             as.integer(frame_window[1]),
                             as.integer(frame_window[2]))
    }
    args$.return_panels <- TRUE
    do.call(plot_bigwig, args)
  } else NULL

  if (is.null(p_bw)) {
    p <- if (is.null(loc)) p_loc else {
      # Locus-only figure: same single-level assembly (one band per panel).
      do.call(patchwork::wrap_plots,
              c(loc$panels, list(ncol = 1, heights = loc$heights)))
    }
  } else if (is.null(loc)) {
    # bigWig-only: let plot_bigwig assemble its own stack (default path —
    # .return_panels = TRUE is only passed when a locus block joins). The
    # figure keeps plot_bigwig's own size attributes: the shared height math
    # below needs both blocks' band lists, and this branch has no locus block
    # to combine with (gxh 26-9-28).
    args <- list(bw_files = bw_files, region = region, gtf_file = gtf_file,
                 cytoband_file = cytoband_file, chr_axis = chr_axis,
                 chr_ticklabels_pos = chr_ticklabels_pos,
                 x_axis_pos = if (x_axis == "top") "top" else "none",
                 highlight_region = highlight_region,
                 highlight_color = highlight_color,
                 highlight_alpha = highlight_alpha,
                 theme = bigwig_args$theme %||% "bw", width = fig_width)
    for (nm in names(bigwig_args)) args[[nm]] <- bigwig_args[[nm]]
    p <- do.call(plot_bigwig, args)
    if (is.null(attr(p, "width")))  attr(p, "width")  <- fig_width
    if (is.null(attr(p, "height"))) attr(p, "height") <- height %||% 6
    return(p)
  } else {
    # One region label: the bigWig block's subtitle (top of figure) wins; the
    # locus title would repeat the coordinates mid-figure.
    subtitle <- if (!is.null(p_bw$region_label)) p_bw$region_label else loc$region_label

    # Collect the bigWig block's panels in its own top-down order (chr ->
    # signal -> bed -> link -> motif -> gene; heights_by_type is keyed by
    # TYPE, and the chr strip takes its fixed 0.9 when drawn). The locus
    # panels follow in band order.
    bw_types <- intersect(c("chr", "signal", "bed", "link", "motif", "gene"),
                          names(p_bw))
    bw_types <- bw_types[!vapply(bw_types, function(t) is.null(p_bw[[t]]),
                                 logical(1))]
    bw_panels  <- p_bw[bw_types]
    bw_heights <- vapply(bw_types, function(t) {
      if (t == "chr") 0.9 else as.numeric(p_bw$heights_by_type[[t]])
    }, numeric(1))
    names(bw_heights) <- bw_types

    # Single-level patchwork: every band of BOTH blocks is its own panel in
    # one wrap_plots(), all carrying the same coord window (the bigWig
    # block's region was rewritten to the locus block's resolved frame
    # window). patchwork merges the layouts of these same-shaped panels, so
    # the panel columns coincide EXACTLY — a shared highlight rectangle now
    # lands at the same x fraction in every band (gxh 26-9-27; the nested
    # wrap_plots(p_bw, p_loc) version left the two blocks' panels different
    # widths, so highlights misaligned between signal and reads).
    panels  <- c(bw_panels, loc$panels)
    heights <- c(bw_heights, loc$heights)
    idx_signal <- which(names(panels) == "signal")
    if (length(idx_signal) == 1L && !is.null(subtitle))
      panels[[idx_signal]] <- panels[[idx_signal]] +
        ggplot2::labs(subtitle = subtitle)
    p <- do.call(patchwork::wrap_plots,
                 c(panels, list(ncol = 1, heights = heights)))
  }

  h_bw  <- if (is.null(p_bw)) 0 else sum(bw_heights) * 1.1
  h_loc <- if (is.null(loc)) 0 else sum(loc$heights) * 1.1
  attr(p, "width") <- fig_width
  attr(p, "height") <- height %||% max(3, h_bw * bw_height_ratio + h_loc)
  p
}

# Compact raw file paths into short legend labels: strip the extension, then
# drop the tokens every name shares from the left and right
# (Mouse_NC_dorado_5mC_..._sort.bam / Mouse_Treat1_... / Mouse_Treat2_... ->
# NC / Treat1 / Treat2). Full nanopore filenames overflow the shared bottom
# legend of the assembled MultiOmics figure. Falls back to the plain
# basenames when the trim would collapse or merge them.
.compact_sample_labels <- function(paths) {
  paths <- paths[!is.na(paths) & nzchar(paths)]
  if (length(paths) == 0) return(character(0))
  base <- sub("\\.[^.]+$", "", basename(paths))
  if (length(base) == 1) return(base)
  trim_side <- function(ts, from_start) {
    repeat {
      if (any(lengths(ts) <= 1L)) break
      edge <- vapply(ts, function(x) if (from_start) x[1L] else x[length(x)], "")
      if (length(unique(edge)) != 1L || !nzchar(edge[1L])) break
      ts <- lapply(ts, function(x) if (from_start) x[-1L] else x[-length(x)])
    }
    ts
  }
  toks <- trim_side(trim_side(strsplit(base, "[._ -]+"), TRUE), FALSE)
  short <- vapply(toks, paste, "", collapse = "_")
  if (any(!nzchar(short)) || length(unique(short)) < length(unique(base))) {
    short <- base
  }
  short
}
