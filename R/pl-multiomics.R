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
#'     \code{max_reads}, \code{rna_mode}, ...). \code{chr_axis},
#'     \code{cytoband_file} and \code{theme} are owned by the browser and
#'     cannot be overridden here.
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
#' @param raster_reads Forwarded to \code{\link{plot_locus}()}: rasterise the
#'   reads panel inside the PDF (see there).
#' @param raster_dpi Resolution for \code{raster_reads}.
#' @param theme Theme name applied to both blocks (validated against
#'   \code{\link{plot_locus}()}'s set, which is a superset of bigwig's).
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
    raster_reads = FALSE,
    raster_dpi = 300,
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
      x_axis_pos = if (x_axis == "bottom") "bottom" else "top",
      theme = theme,
      width = fig_width,
      raster_reads = raster_reads,
      raster_dpi = raster_dpi
    )
    # precedence: base < ... shorthand < locus_args (explicit list wins);
    # unnamed ... entries are dropped (nothing sensible to match them to)
    if (length(dots) > 0) {
      dots <- dots[nzchar(names(dots) %||% rep_len("", length(dots)))]
      for (nm in names(dots)) if (!nm %in% names(args)) args[[nm]] <- dots[[nm]]
    }
    for (nm in names(locus_args)) args[[nm]] <- locus_args[[nm]]
    args$chr_axis <- "default"  # browser-owned, not overridable
    do.call(plot_locus, args)
  } else NULL

  if (is.null(p_bw)) {
    p <- p_loc
  } else if (is.null(p_loc)) {
    p <- p_bw
  } else {
    # One region label: the bigWig block's subtitle (top of figure) wins; the
    # locus title would repeat the coordinates mid-figure.
    p_loc <- p_loc + ggplot2::theme(plot.title = ggplot2::element_blank())
    # The locus block owns the bottom axis when x_axis = "bottom"
    if (x_axis == "bottom") {
      p_bw <- p_bw & ggplot2::theme(
        axis.text.x.bottom = ggplot2::element_blank(),
        axis.ticks.x.bottom = ggplot2::element_blank(),
        axis.title.x.bottom = ggplot2::element_blank())
    } else {
      p_loc <- p_loc + ggplot2::theme(
        axis.text.x = ggplot2::element_blank(),
        axis.ticks.x = ggplot2::element_blank(),
        axis.title.x = ggplot2::element_blank())
    }

    # Equalise the panel flanks: measure each block's real left/right panel
    # insets and pad the narrower side (same device-measured spacer trick the
    # locus ideogram strip uses). Only left/right matter — the shared frame
    # column must line up; vertical padding is each block's own business.
    in_bw <- .panel_insets(p_bw)
    in_loc <- .panel_insets(p_loc)
    if (!is.null(in_bw) && !is.null(in_loc)) {
      pad_flank <- function(p, have, want) {
        dl <- max(0, want$left - have$left)
        dr <- max(0, want$right - have$right)
        if (dl <= 0 && dr <= 0) return(p)
        # `&` reaches every sub-plot of the (possibly nested) patchwork, and
        # an equal shift on each keeps the block's own panels aligned
        p & ggplot2::theme(plot.margin = ggplot2::margin(l = dl, r = dr,
                                                         t = 0, b = 0))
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
