#' Gene-body methylation profile with flanks
#'
#' Aggregates modification calls over gene bodies scaled to [0,1] with
#' fixed-bp upstream/downstream flanks, producing a meta-gene profile.
#' Bin assignment runs in C (\code{C_metagene_bins}); minus-strand genes are
#' flipped so the 5' flank always sits left of the body.
#'
#' @param mod_data data.frame as returned by [read_mod_bam()] /
#'   [read_rna_bam()] (needs chr, pos, call, mod_name, strand).
#' @param genes Either a data.frame with columns chrom, start, end, strand
#'   (optional name), or the gene list returned by [load_gtf_genes()] (which
#'   carries no chromosome — supply `chrom` or a single-chromosome mod_data).
#' @param chrom Chromosome of the genes when `genes` is a list. Default:
#'   the unique chr of `mod_data`.
#' @param upstream,downstream Flank sizes in bp (default 2000 each).
#' @param n_bins Gene-body bins (default 40).
#' @param flank_bins Bins per flank (default 20).
#' @param mod Modification type(s) to plot (NULL = all present).
#' @param min_reads Minimum calls per bin to draw a fraction (default 1).
#' @param alpha,linewidth Ribbon transparency and line width.
#' @param colors Optional named vector of mod colors.
#' @param base_size Theme base size.
#' @param width,height Saved-size attributes for [save_plot()].
#'
#' @return A ggplot with x in relative coordinates: upstream [-1,0), body
#'   [0,1], downstream (1,2]; breaks at the TSS/TES. Bins below `min_reads`
#'   carry NA fractions.
#' @export
plot_metagene_genes <- function(mod_data, genes, chrom = NULL,
                                upstream = 2000, downstream = 2000,
                                n_bins = 40, flank_bins = 20,
                                mod = NULL, min_reads = 1,
                                alpha = 0.2, linewidth = 0.8,
                                colors = NULL, base_size = 10,
                                width = 8, height = 4) {
  need <- c("chr", "pos", "call", "mod_name")
  missing_cols <- setdiff(need, names(mod_data))
  if (length(missing_cols) > 0)
    stop("mod_data is missing column(s): ", paste(missing_cols, collapse = ", "))

  # Normalize genes to a data.frame
  if (is.data.frame(genes)) {
    gneed <- c("chrom", "start", "end", "strand")
    gmissing <- setdiff(gneed, names(genes))
    if (length(gmissing) > 0)
      stop("genes data.frame is missing column(s): ",
           paste(gmissing, collapse = ", "))
    gdf <- genes
  } else if (is.list(genes)) {
    chrom <- chrom %||% {
      u <- unique(mod_data$chr)
      if (length(u) > 1)
        stop("genes list carries no chromosome and mod_data spans ",
             length(u), " chromosomes; pass chrom = ")
      u
    }
    gdf <- data.frame(
      chrom  = chrom,
      start  = vapply(genes, function(g) as.integer(g$start), integer(1)),
      end    = vapply(genes, function(g) as.integer(g$end), integer(1)),
      strand = vapply(genes, function(g) as.character(g$strand), character(1)),
      stringsAsFactors = FALSE
    )
  } else {
    stop("genes must be a data.frame or a list of gene entries")
  }

  chrom <- chrom %||% unique(mod_data$chr)
  gdf <- gdf[gdf$chrom == chrom, , drop = FALSE]
  if (nrow(gdf) == 0) stop("no genes on chromosome ", chrom)

  mods <- mod %||% unique(mod_data$mod_name)
  md <- mod_data[mod_data$chr == chrom & mod_data$mod_name %in% mods, , drop = FALSE]
  if (nrow(md) == 0) stop("no modification calls on chromosome ", chrom)

  # Flank-inclusive windows (strand-aware); overlapping genes keep first hit
  win_start <- ifelse(gdf$strand == "+", gdf$start - upstream, gdf$start - downstream)
  win_end   <- ifelse(gdf$strand == "+", gdf$end + downstream, gdf$end + upstream)
  win_gr <- GenomicRanges::GRanges(gdf$chrom,
    IRanges::IRanges(win_start, win_end))
  call_gr <- GenomicRanges::GRanges(md$chr, IRanges::IRanges(md$pos, md$pos))
  hits <- GenomicRanges::findOverlaps(call_gr, win_gr, select = "first",
                                      ignore.strand = TRUE)
  gene_idx <- as.integer(hits)
  gene_idx[is.na(gene_idx)] <- 0L

  profiles <- do.call(rbind, lapply(mods, function(m) {
    sel <- md$mod_name == m
    if (!any(sel)) return(NULL)
    bins <- metagene_bins_cpp(md$pos[sel], md$call[sel], gene_idx[sel],
      gdf$start, gdf$end, gdf$strand, n_bins, flank_bins, upstream, downstream)
    keep <- bins$n_total >= min_reads
    frac <- rep(NA_real_, nrow(bins))
    frac[keep] <- bins$n_mod[keep] / bins$n_total[keep]
    se <- rep(NA_real_, nrow(bins))
    p <- frac[keep]
    se[keep] <- sqrt(p * (1 - p) / bins$n_total[keep])
    b <- bins$bin
    data.frame(
      x = ifelse(b < flank_bins,
                 -1 + (b + 0.5) / flank_bins,
                 ifelse(b < flank_bins + n_bins,
                        (b - flank_bins + 0.5) / n_bins,
                        1 + (b - flank_bins - n_bins + 0.5) / flank_bins)),
      frac = frac, se = se, n = bins$n_total,
      mod_name = m, stringsAsFactors = FALSE
    )
  }))
  if (is.null(profiles)) stop("none of the requested mods found in mod_data")

  fmt_kb <- function(bp) paste0(ifelse(bp %% 1000 == 0,
                                       bp / 1000, bp / 1000), "kb")
  colors <- colors %||% {
    known <- MOD_CONSTANTS$MOD_COLORS[profiles$mod_name]
    unknown <- setdiff(profiles$mod_name, names(MOD_CONSTANTS$MOD_COLORS))
    if (length(unknown) > 0) {
      extra <- setNames(palette_colors("tab10", length(unknown)), unknown)
      known <- c(known, extra)
    }
    known
  }

  p <- ggplot2::ggplot(profiles, ggplot2::aes(x = .data$x, y = .data$frac)) +
    ggplot2::geom_line(ggplot2::aes(color = .data$mod_name),
                       linewidth = linewidth, na.rm = TRUE) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$frac - .data$se,
                                      ymax = .data$frac + .data$se,
                                      fill = .data$mod_name),
                         alpha = alpha, na.rm = TRUE) +
    ggplot2::scale_color_manual(values = colors, name = NULL) +
    ggplot2::scale_fill_manual(values = colors, name = NULL) +
    ggplot2::scale_x_continuous(
      breaks = c(-1, 0, 1, 2),
      labels = c(fmt_kb(upstream), "TSS", "TES", paste0("+", fmt_kb(downstream))),
      expand = ggplot2::expansion(mult = 0.02)
    ) +
    ggplot2::scale_y_continuous(limits = c(0, NA)) +
    ggplot2::labs(x = NULL, y = "Methylation fraction") +
    ggplot2::theme_classic(base_size = base_size) +
    ggplot2::theme(
      panel.border = ggplot2::element_rect(fill = NA, colour = "black"),
      axis.line = ggplot2::element_blank(),
      legend.position = "bottom"
    )

  attr(p, "width") <- width
  attr(p, "height") <- height
  p
}
