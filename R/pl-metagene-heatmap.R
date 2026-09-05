# per-gene per-gene gene-body metagene heatmap ---------------------------

# Rows = genes, columns = flank-inclusive gene-body bins, fill = methylation
# fraction from per-call data. Binning runs in C (C_metagene_bins_matrix, the
# per-gene sibling of C_metagene_bins); rendering is native ggplot2/patchwork.

#' Gene-body metagene heatmap
#'
#' per-gene heatmap of per-gene methylation over scaled gene bodies
#' with fixed-bp flanks: one tile row per gene, columns following the same
#' relative layout as \code{\link{plot_metagene_genes}} (upstream [-1,0),
#' body [0,1], downstream (1,2]), with an aggregate mean profile on top and
#' optional row clustering. Multiple samples draw side-by-side facets sharing
#' one row order (computed from the pooled counts).
#'
#' @param mod_data Per-call modification data in one of three forms: a
#'   data.frame as returned by \code{\link[=read_mod_bam]{read_mod_bam}()}
#'   (needs chr, pos, call, mod_name; an optional \code{sample} column splits
#'   samples), a named list of such data.frames (names = sample labels), or a
#'   named character vector of \code{.modcalls} directory paths (read via
#'   \code{\link{read_modcalls}} over the gene span).
#' @param genes Gene set: a data.frame (chrom, start, end, strand, optional
#'   gene_name), a gene list from \code{\link{load_gtf_genes}} (supply
#'   \code{chrom}) or \code{\link{annotate_regions}}-style entries (which
#'   carry \code{$chrom}), or NULL with \code{gtf_file} to collect genes over
#'   the \code{mod_data} chrom span.
#' @param gtf_file GTF path used when \code{genes = NULL}.
#' @param chrom Chromosome to plot (default: the unique chr of the data).
#' @param upstream,downstream Flank sizes in bp.
#' @param n_bins,flank_bins Gene-body bins and bins per flank.
#' @param mod Single modification type to plot (NULL = first found).
#' @param min_reads Minimum calls per gene x bin for a fraction tile (NA
#'   otherwise).
#' @param cluster_rows Order rows by hierarchical clustering of the pooled
#'   fractions (complete rows only; NA rows follow in genomic order).
#' @param max_rows Row cap — \code{stats::dist()} is O(n^2); above the cap
#'   genes are truncated in genomic order with a warning. For >1000 genes
#'   prefer PNG output over PDF.
#' @param show_mean_profile Draw the aggregate profile panel on top.
#' @param gene_label_max Show gene names on the rows up to this many rows.
#' @param palette,na_color Fill gradient palette name and NA tile colour.
#' @param base_size Theme base size.
#' @param width,height Saved-size attributes for \code{\link[=save_plot]{save_plot()}}.
#'
#' @return A patchwork composite (mean profile over heatmap, facets per
#'   sample) with width/height attributes.
#' @seealso \code{\link{plot_metagene_genes}} for the aggregate line profile
#' @export
#' @examples
#' \dontrun{
#' md <- read_mod_bam("sample.bam", chrom = "chr8", region = "chr8:105535000-105650000")
#' genes <- load_gtf_genes(gtf, "chr8", 105535000, 105650000)
#' plot_metagene_heatmap(md, genes = genes, chrom = "chr8", mod = "5mC")
#' }
plot_metagene_heatmap <- function(mod_data,
                                  genes             = NULL,
                                  gtf_file          = NULL,
                                  chrom             = NULL,
                                  upstream          = 2000,
                                  downstream        = 2000,
                                  n_bins            = 40,
                                  flank_bins        = 20,
                                  mod               = NULL,
                                  min_reads         = 1,
                                  cluster_rows      = TRUE,
                                  max_rows          = 2000L,
                                  show_mean_profile = TRUE,
                                  gene_label_max    = 60L,
                                  palette           = "Blues",
                                  na_color          = "#F3F4F6",
                                  base_size         = 10,
                                  width             = 9,
                                  height            = NULL) {
  samples <- .metagene_heatmap_samples(mod_data, chrom)
  if (is.null(chrom)) {
    u <- unique(unlist(lapply(samples, function(d) unique(d$chr)),
                       use.names = FALSE))
    if (length(u) > 1L) {
      stop("mod_data spans ", length(u), " chromosomes; pass chrom = ")
    }
    chrom <- u
  }
  samples <- lapply(samples, function(d) d[d$chr == chrom, , drop = FALSE])

  gdf <- .metagene_heatmap_genes(genes, gtf_file, chrom, samples, mod,
                                 upstream, downstream)
  if (nrow(gdf) == 0L) stop("no genes on chromosome ", chrom)

  mod <- mod %||% {
    found <- unique(unlist(lapply(samples, function(d) unique(d$mod_name)),
                           use.names = FALSE))
    if (length(found) == 0L) stop("no modification calls on chromosome ", chrom)
    if (length(found) > 1L) message("metagene heatmap: using mod '", found[1],
                                    "' (pass mod = to choose another)")
    found[1]
  }

  per_sample <- lapply(samples, function(d) {
    d <- d[d$mod_name == mod, , drop = FALSE]
    if (nrow(d) == 0L) return(NULL)
    .metagene_heatmap_matrix(d, gdf, upstream, downstream, n_bins, flank_bins,
                             min_reads)
  })
  per_sample <- Filter(Negate(is.null), per_sample)
  if (length(per_sample) == 0L) {
    stop("no calls of mod '", mod, "' on chromosome ", chrom)
  }

  # Row cap first, in genomic order — dist() is O(n^2) so the cap must bind
  # before clustering, and genomic truncation is predictable.
  if (nrow(gdf) > max_rows) {
    warning("metagene heatmap: ", nrow(gdf), " genes exceed max_rows = ",
            max_rows, "; keeping the first ", max_rows, " in genomic order")
    gdf <- gdf[seq_len(max_rows), , drop = FALSE]
    per_sample <- lapply(per_sample, function(m) {
      list(frac   = m$frac[seq_len(max_rows), , drop = FALSE],
           n_mod   = m$n_mod[seq_len(max_rows), , drop = FALSE],
           n_total = m$n_total[seq_len(max_rows), , drop = FALSE])
    })
  }

  # Pooled fractions drive the shared row order: clustering on one sample
  # would reorder the other facets' rows arbitrarily. Rows with NA bins
  # (no coverage) can't enter dist() and follow the cluster in genomic order.
  pooled_mod <- Reduce(`+`, lapply(per_sample, function(m) m$n_mod))
  pooled_total <- Reduce(`+`, lapply(per_sample, function(m) m$n_total))
  ord <- seq_len(nrow(gdf))
  if (cluster_rows) {
    pooled_frac <- pooled_mod / pooled_total
    pooled_frac[!is.finite(pooled_frac)] <- NA_real_
    complete <- rowSums(is.na(pooled_frac)) == 0L
    if (sum(complete) >= 3L) {
      hc <- stats::hclust(stats::dist(pooled_frac[complete, , drop = FALSE]))
      ord <- c(which(complete)[hc$order], which(!complete))
    }
  }
  gdf <- gdf[ord, , drop = FALSE]
  per_sample <- lapply(per_sample, function(m) {
    list(frac   = m$frac[ord, , drop = FALSE],
         n_mod   = m$n_mod[ord, , drop = FALSE],
         n_total = m$n_total[ord, , drop = FALSE])
  })

  bins <- seq_len(2 * flank_bins + n_bins) - 1L
  x <- ifelse(bins < flank_bins,
              -1 + (bins + 0.5) / flank_bins,
              ifelse(bins < flank_bins + n_bins,
                     (bins - flank_bins + 0.5) / n_bins,
                     1 + (bins - flank_bins - n_bins + 0.5) / flank_bins))

  fmt_kb <- function(bp) paste0(bp / 1000, "kb")
  x_scale <- ggplot2::scale_x_continuous(
    breaks = c(-1, 0, 1, 2),
    labels = c(fmt_kb(upstream), "TSS", "TES", paste0("+", fmt_kb(downstream))),
    expand = ggplot2::expansion(mult = 0.02))
  fill_scale <- ggplot2::scale_fill_gradientn(
    colors = palette_colors(palette, 9), limits = c(0, 1), na.value = na_color,
    name = "Methylation\nfraction")

  # Gene 1 sits at the bottom of the row axis (stacking matches the bigwig
  # track convention); labels only when the row count stays readable.
  show_labels <- nrow(gdf) <= gene_label_max
  row_labels <- if (show_labels) gdf$label else NULL
  hm_panels <- lapply(names(per_sample), function(s) {
    m <- per_sample[[s]]
    long <- data.frame(
      x      = rep(x, times = nrow(m$frac)),
      row    = factor(rep(seq_len(nrow(m$frac)), times = ncol(m$frac))),
      fill   = as.vector(m$frac),   # column-major: bin blocks of gene rows
      stringsAsFactors = FALSE
    )
    ggplot2::ggplot(long, ggplot2::aes(x = .data$x, y = .data$row,
                                       fill = .data$fill)) +
      ggplot2::geom_tile(color = NA) +
      fill_scale + x_scale +
      (if (show_labels)
        ggplot2::scale_y_discrete(labels = row_labels)
        else ggplot2::scale_y_discrete()) +
      ggplot2::labs(x = NULL, y = NULL, title = s) +
      ggplot2::theme_classic(base_size = base_size) +
      ggplot2::theme(
        panel.border = ggplot2::element_rect(fill = NA, colour = "black"),
        axis.line = ggplot2::element_blank(),
        axis.text.y = ggplot2::element_text(size = base_size * 0.6),
        plot.title = ggplot2::element_text(size = base_size * 0.9,
                                           hjust = 0.5),
        legend.position = "none"
      )
  })

  profile_panels <- lapply(names(per_sample), function(s) {
    m <- per_sample[[s]]
    frac <- colSums(m$n_mod) / colSums(m$n_total)
    df <- data.frame(x = x, frac = frac, stringsAsFactors = FALSE)
    ggplot2::ggplot(df, ggplot2::aes(x = .data$x, y = .data$frac)) +
      ggplot2::geom_line(linewidth = 0.8, na.rm = TRUE) +
      x_scale +
      ggplot2::scale_y_continuous(limits = c(0, NA)) +
      ggplot2::labs(x = NULL, title = s) +
      ggplot2::theme_classic(base_size = base_size) +
      ggplot2::theme(
        panel.border = ggplot2::element_rect(fill = NA, colour = "black"),
        axis.line = ggplot2::element_blank(),
        axis.text.x = ggplot2::element_blank(),
        axis.ticks.x = ggplot2::element_blank(),
        plot.title = ggplot2::element_text(size = base_size * 0.9,
                                           hjust = 0.5)
      )
  })

  # Legend only on the last heatmap panel
  n_hm <- length(hm_panels)
  hm_panels[[n_hm]] <- hm_panels[[n_hm]] +
    ggplot2::theme(legend.position = "bottom")

  top <- if (show_mean_profile) patchwork::wrap_plots(profile_panels, ncol = n_hm)
  bottom <- patchwork::wrap_plots(hm_panels, ncol = n_hm)
  p <- if (show_mean_profile) {
    top + bottom + patchwork::plot_layout(heights = c(1, 4))
  } else bottom

  n_rows <- nrow(gdf)
  height <- height %||% max(5, min(60, 0.1 * n_rows + 2))
  attr(p, "width") <- width
  attr(p, "height") <- height
  p
}

#' Normalise mod_data input to a named list of per-sample call tables
#' @keywords internal
.metagene_heatmap_samples <- function(mod_data, chrom) {
  if (is.character(mod_data)) {
    if (!is.null(chrom)) {
      # .modcalls dirs: read once over the full chrom (span refined later)
      out <- lapply(mod_data, function(path) {
        d <- read_modcalls(path, chrom)
        if (is.null(d) || nrow(d) == 0L) {
          stop("no calls in .modcalls dir for ", chrom, ": ", path)
        }
        d
      })
    } else {
      # chrom unknown yet: defer to the caller's chrom resolution by reading
      # each dir's first chromosome via a full read
      out <- lapply(mod_data, function(path) {
        d <- read_modcalls(path, NULL)
        if (is.null(d) || nrow(d) == 0L) stop("no calls in .modcalls dir: ", path)
        d
      })
    }
    names(out) <- names(mod_data) %||% basename(mod_data)
    return(out)
  }
  if (is.data.frame(mod_data)) {
    need <- c("chr", "pos", "call", "mod_name")
    miss <- setdiff(need, names(mod_data))
    if (length(miss) > 0L) {
      stop("mod_data is missing column(s): ", paste(miss, collapse = ", "))
    }
    if (!is.null(mod_data$sample)) {
      out <- split(mod_data, mod_data$sample)
      return(out[order(names(out))])
    }
    return(list(sample = mod_data))
  }
  if (is.list(mod_data)) {
    bad <- !vapply(mod_data, is.data.frame, logical(1))
    if (any(bad)) stop("mod_data list entries must be data.frames")
    names(mod_data) <- names(mod_data) %||% paste0("sample", seq_along(mod_data))
    return(mod_data)
  }
  stop("mod_data must be a data.frame, a list of them, or .modcalls paths")
}

#' Normalise the gene set to a labelled data.frame
#' @keywords internal
.metagene_heatmap_genes <- function(genes, gtf_file, chrom, samples, mod,
                                    upstream, downstream) {
  if (is.null(genes)) {
    if (is.null(gtf_file)) {
      stop("provide genes = (data.frame or gene list) or gtf_file =")
    }
    pos_all <- unlist(lapply(samples, function(d) range(d$pos)), use.names = FALSE)
    genes <- collect_gtf_genes(
      gtf_file,
      data.frame(region_id = "span", chrom = chrom,
                 start = min(pos_all), end = max(pos_all),
                 stringsAsFactors = FALSE),
      verbose = FALSE)
  }
  if (is.data.frame(genes)) {
    gneed <- c("chrom", "start", "end", "strand")
    miss <- setdiff(gneed, names(genes))
    if (length(miss) > 0L) {
      stop("genes data.frame is missing column(s): ", paste(miss, collapse = ", "))
    }
    label <- if (!is.null(genes$gene_name)) genes$gene_name else
      if (!is.null(genes$name)) genes$name else
        if (!is.null(genes$label)) genes$label else
          paste0(genes$chrom, ":", genes$start)
    return(data.frame(chrom = as.character(genes$chrom),
                      start = as.integer(genes$start),
                      end = as.integer(genes$end),
                      strand = as.character(genes$strand),
                      label = as.character(label),
                      stringsAsFactors = FALSE))
  }
  if (is.list(genes)) {
    has_chrom <- all(vapply(genes, function(g) !is.null(g$chrom), logical(1)))
    if (!has_chrom && is.null(chrom)) {
      stop("gene list entries carry no $chrom; pass chrom = (load_gtf_genes ",
           "output needs it, collect_gtf_genes output does not)")
    }
    return(data.frame(
      chrom  = vapply(genes, function(g) g$chrom %||% chrom, character(1)),
      start  = vapply(genes, function(g) as.integer(g$start), integer(1)),
      end    = vapply(genes, function(g) as.integer(g$end), integer(1)),
      strand = vapply(genes, function(g) as.character(g$strand), character(1)),
      label  = vapply(genes, function(g) {
        as.character(g$gene_name %||% g$id %||% g$gene_id %||% "")
      }, character(1)),
      stringsAsFactors = FALSE
    ))
  }
  stop("genes must be a data.frame, a gene list, or NULL with gtf_file")
}

#' One sample -> frac/n_mod/n_total matrices over the gene set
#' @keywords internal
.metagene_heatmap_matrix <- function(d, gdf, upstream, downstream, n_bins,
                                     flank_bins, min_reads) {
  win_start <- ifelse(gdf$strand == "+", gdf$start - upstream,
                      gdf$start - downstream)
  win_end   <- ifelse(gdf$strand == "+", gdf$end + downstream,
                      gdf$end + upstream)
  win_gr <- GenomicRanges::GRanges(gdf$chrom,
    IRanges::IRanges(pmax(1, win_start), win_end))
  call_gr <- GenomicRanges::GRanges(d$chr, IRanges::IRanges(d$pos, d$pos))
  hits <- GenomicRanges::findOverlaps(call_gr, win_gr, select = "first",
                                      ignore.strand = TRUE)
  gene_idx <- as.integer(hits)
  gene_idx[is.na(gene_idx)] <- 0L

  m <- metagene_bins_matrix_cpp(d$pos, d$call, gene_idx,
                                gdf$start, gdf$end, gdf$strand,
                                n_bins, flank_bins, upstream, downstream)
  n_total <- m$n_total
  frac <- matrix(NA_real_, nrow(n_total), ncol(n_total))
  ok <- n_total >= min_reads
  frac[ok] <- m$n_mod[ok] / n_total[ok]
  list(frac = frac, n_mod = m$n_mod, n_total = n_total)
}
