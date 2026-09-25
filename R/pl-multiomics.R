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
#' The two blocks are assembled as a nested patchwork: genomic absolute
#' coordinates with \code{expand = c(0, 0)} on both sides make the panels
#' align, and the frame flanks are equalised by measuring each block's real
#' panel insets (the same device-measured spacer trick
#' \code{\link{plot_locus}()} uses for its ideogram strip) and padding the
#' narrower side's plot margins.
#'
#' Common parameters are exposed directly; everything else goes through the
#' passthrough lists or \code{...}:
#' \itemize{
#'   \item \code{...} and \code{locus_args} — forwarded to
#'     \code{\link{plot_locus}()} (\code{mods}, thresholds, \code{show_*},
#'     \code{max_reads}, \code{rna_mode}, \code{raster_reads},
#'     \code{raster_dpi}, ...). \code{chr_axis}, \code{cytoband_file},
#'     \code{theme} and the shared highlight are owned by the browser and
#'     cannot be overridden here. With both blocks drawn the bigWig block
#'     owns the gene models, so the locus Genes band is skipped unless
#'     \code{show_gene_panel = TRUE} is passed here (a locus-only figure —
#'     no \code{bw_files} — always keeps its Genes band). Default sample
#'     labels are compacted from the BAM file names (shared leading/trailing
#'     tokens dropped: \code{Mouse_NC_dorado_..._sort.bam} -> \code{NC});
#'     pass \code{bam_labels} to override.
#'   \item \code{bigwig_args} — forwarded to \code{\link{plot_bigwig}()}
#'     (\code{bw_labels}/\code{bw_colors}, \code{ylim}, \code{y_scale},
#'     \code{bed_files}, \code{link_files}, \code{motif_files}, ...).
#'     \code{region}, \code{gtf_file}, \code{chr_axis},
#'     \code{cytoband_file}, \code{chr_ticklabels_pos}, \code{theme},
#'     \code{width} and the x-axis placement are owned by the browser.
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
#'   (region string, character vector, data.frame, or a BED path). Forwarded
#'   as \code{highlight_region} to \code{\link{plot_bigwig}()} and as
#'   \code{highlight_regions} to \code{\link{plot_locus}()}.
#' @param highlight_color Fill colour for the highlighted interval(s).
#' @param highlight_alpha Fill transparency for the highlighted interval(s).
#' @param theme Theme name applied to both blocks. One unified set:
#'   \code{"classic"} (default), \code{"bw"}, \code{"minimal"}, \code{"gray"},
#'   \code{"dark"}, \code{"light"}, \code{"void"}, \code{"nanopre"}, \code{"track"},
#'   \code{"chrom"}.
#' @param width Figure width in inches; both blocks share it. \code{NULL}
#'   auto-fits from the region span the way \code{\link{plot_locus}()} does.
#' @param height Figure height in inches; \code{NULL} sums the blocks' auto
#'   heights.
#' @param bigwig_args Named list of extra \code{\link{plot_bigwig}()}
#'   arguments.
#' @param locus_args Named list of extra \code{\link{plot_locus}()}
#'   arguments.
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
    theme = "classic",
    width = NULL,
    height = NULL,
    bigwig_args = list(),
    locus_args = list(),
    ...) {
  chr_axis <- match.arg(chr_axis)
  chr_ticklabels_pos <- match.arg(chr_ticklabels_pos)
  x_axis <- match.arg(x_axis)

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

  # A highlight given as a BED-file path must be resolved once, because the
  # bigwig block's parser only accepts region strings / a data.frame (locus
  # reads a BED path itself). Read it into plain start/end pairs here so both
  # blocks draw the same highlight.
  if (is.character(highlight_region) && length(highlight_region) == 1 &&
      !is.na(highlight_region) && file.exists(highlight_region)) {
    bed_df <- read_bed_annotations(highlight_region, parsed$chrom,
                                   parsed$start, parsed$end)
    highlight_region <- if (nrow(bed_df) > 0) {
      data.frame(xmin = bed_df$start, xmax = bed_df$end,
                 stringsAsFactors = FALSE)
    } else NULL
  }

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
      theme = theme,
      width = fig_width
    )
    for (nm in names(bigwig_args)) args[[nm]] <- bigwig_args[[nm]]
    # browser-owned, not overridable
    args$chr_axis <- chr_axis
    args$chr_ticklabels_pos <- chr_ticklabels_pos
    args$cytoband_file <- cytoband_file
    args$region <- region
    args$theme <- theme
    args$width <- fig_width
    args$x_axis_pos <- if (x_axis == "top") "top" else "none"
    args$highlight_region <- highlight_region
    args$highlight_color <- highlight_color
    args$highlight_alpha <- highlight_alpha
    do.call(plot_bigwig, args)
  } else NULL

  # -- Lower block: reads -> mod-link -> raw -> smooth -> coverage ---------
  dots <- list(...)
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
      theme = theme,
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
    # Gene models: with the bigWig block present the ideogram -> genes ->
    # signal stack already draws them, and the locus Genes band repeated the
    # same models right below (Pomc twice). The band survives only as the
    # sole gene owner (locus-only figure) or on an explicit
    # show_gene_panel = TRUE from the caller.
    if (!is.null(p_bw) && !isTRUE(args$show_gene_panel)) {
      args$show_gene_panel <- FALSE
    }
    # Default sample labels: full nanopore filenames overflow the shared
    # bottom legend. Compact the BAM basenames once here (explicit
    # bam_labels from the caller already sit in args and win; other reads
    # sources keep plot_locus' own defaults).
    if (is.null(args$bam_labels) && any(nzchar(args$bam_files %||% character()))) {
      args$bam_labels <- .compact_sample_labels(args$bam_files)
    }
    do.call(plot_locus, args)
  } else NULL

  if (is.null(p_bw)) {
    p <- p_loc
  } else if (is.null(p_loc)) {
    p <- p_bw
  } else {
    # One region label: the bigWig block's subtitle (top of figure) wins; the
    # locus title would repeat the coordinates mid-figure.
    # The axis itself is settled above, by the x_axis_pos each block is given.
    p_loc <- p_loc + ggplot2::theme(plot.title = ggplot2::element_blank())

    # Equalise the panel flanks: measure each block's real left/right panel
    # insets and pad the narrower side (same device-measured spacer trick the
    # locus ideogram strip uses). Only left/right matter — the shared frame
    # column must line up; vertical padding is each block's own business.
    in_bw <- .panel_insets(p_bw)
    in_loc <- .panel_insets(p_loc)
    if (!is.null(in_bw) && !is.null(in_loc)) {
      # Padding must ADD to the block's existing margins, not replace them:
      # setting `margin(l = dl)` wholesale clobbers the current left margin (so
      # a 40pt block padded by 156.8pt ended up at 156.8pt, still short of the
      # 196.8pt target) and zeros the vertical margins. The current margin is
      # re-read and the delta is added so the panel box lands exactly on the
      # shared frame column.
      pad_flank <- function(p, have, want) {
        dl <- max(0, want$left - have$left)
        dr <- max(0, want$right - have$right)
        if (dl <= 0 && dr <= 0) return(p)
        cur <- p$theme$plot.margin
        v <- if (is.null(cur)) rep(0, 4) else as.numeric(cur)  # t, r, b, l
        p + ggplot2::theme(plot.margin = ggplot2::margin(
          t = v[1], r = v[2] + dr, b = v[3], l = v[4] + dl
        ))
      }
      want <- list(left = max(in_bw$left, in_loc$left),
                   right = max(in_bw$right, in_loc$right))
      p_bw <- pad_flank(p_bw, in_bw, want)
      p_loc <- pad_flank(p_loc, in_loc, want)
    }
    p <- patchwork::wrap_plots(p_bw, p_loc, ncol = 1,
                               heights = c(attr(p_bw, "height") %||% 6,
                                           attr(p_loc, "height") %||% 6))
  }

  h_bw <- attr(p_bw, "height") %||% 0
  h_loc <- attr(p_loc, "height") %||% 0
  attr(p, "width") <- fig_width
  attr(p, "height") <- height %||% max(3, h_bw * bw_height_ratio + h_loc)
  p
}


#' Measure a plot's real panel insets (device-safe)
#'
#' Opens a throwaway pdf device, builds the grob and reports how much space
#' the plot reserves left/right of, above/below its panel — margins plus any
#' axis/label strips. Used by [plot_multiomics()] to equalise the flanks of the
#' two stacked blocks.
#' @param p A ggplot or patchwork object.
#' @return Named list of insets in points, or NULL if measurement fails.
#' @keywords internal
.panel_insets <- function(p) {
  out <- tryCatch({
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off(), add = TRUE)
    g <- ggplot2::ggplotGrob(p)
    w <- grid::convertWidth(g$widths, "pt", valueOnly = TRUE)
    h <- grid::convertHeight(g$heights, "pt", valueOnly = TRUE)
    # plain ggplot names its panel "panel"; patchwork names them
    # "panel_<row>_<col>" — match the prefix so both assemble paths work
    i <- which(grepl("^panel", g$layout$name))
    if (!length(i)) return(NULL)
    tail_sum <- function(x, from) {
      if (from >= length(x)) 0 else sum(x[seq.int(from + 1L, length(x))])
    }
    list(
      left   = sum(w[seq_len(min(g$layout$l[i], na.rm = TRUE) - 1L)]),
      right  = tail_sum(w, max(g$layout$r[i], na.rm = TRUE))
    )
  }, error = function(e) NULL)
  if (!is.null(out) && !all(vapply(out, is.finite, logical(1)))) return(NULL)
  out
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
