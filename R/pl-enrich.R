# Native enrichment visualisations (ggplot2 rewrites of the clusterProfiler
# dotplot/barplot ideas) for the DMR downstream chain. The goal is a
# self-contained figure layer: annotate_regions()/assign_region_genes() feed
# enrich_go()/enrich_kegg()/enrich_great()/enrich_features(), and these
# plot_enrich_*() functions draw the results WITHOUT enrichplot - so the
# pipeline figure can honestly say "ggMod visualisation" rather than
# delegating the last step to another package.
#
# Every function accepts ANY of:
#   - a clusterProfiler/ReactomePA enrichResult (or a plain result data.frame
#     with GeneRatio/BgRatio columns),
#   - the enrich_great() stacked table (fold_enrichment/pvalue columns),
#   - the enrich_features() table (count_query/total_query/... columns).
# `terms =` selects entries by term ID or description (both accepted,
# case-insensitive); NULL takes the top `n_terms` rows by pvalue.
# `colors =` takes a palette name (viridis/mako/...) or an explicit colour
# vector for the value gradient; `theme =` picks the figure frame
# (default "bw" = framed panels, per the DMR review).

#' Resolve gradient colours: palette name or explicit colour vector
#'
#' The value gradients (pvalue/padj ramp) accept either a palette name
#' (resolved through [palette_colors()]) or an explicit colour vector used
#' verbatim as gradient stops; NULL falls back to viridis.
#'
#' @param colors Palette name or colour vector (NULL = "viridis").
#' @param n Number of stops to interpolate for a palette name.
#' @return Character vector of colour stops.
#' @keywords internal
#' @noRd
.enrich_gradient_colors <- function(colors, n = 10) {
  if (is.null(colors) || !length(colors)) colors <- "viridis"
  if (!is.character(colors)) {
    stop("colors must be a palette name or a colour vector")
  }
  explicit <- all(grepl("^#([0-9A-Fa-f]{6}|[0-9A-Fa-f]{8})$", colors) |
                    colors %in% grDevices::colors())
  if (explicit) unname(colors) else palette_colors(colors, n)
}

#' Normalise any enrichment result into plotting columns
#'
#' One internal shape for all sources: \code{data.frame(ID, description,
#' gene_ratio, count, fold, pvalue, padj)} where \code{gene_ratio} is the
#' numeric k/n. clusterProfiler rows keep their GeneRatio string as the
#' display form; GREAT/feature tables derive counts from their own columns.
#' Adds a \code{.source} attribute naming the detected input kind.
#'
#' @param x Any accepted enrichment result (see pl-enrich.R header).
#' @return data.frame with plotting columns; attr "source".
#' @keywords internal
.enrich_as_table <- function(x) {
  if (inherits(x, "enrichResult") || inherits(x, "gseaResult") ||
      inherits(x, "compareClusterResult")) {
    x <- as.data.frame(x)
  }
  if (!is.data.frame(x) || nrow(x) == 0L) {
    stop("empty or unsupported enrichment result - nothing to draw")
  }

  if (!is.null(x$ID) && !is.null(x$Description) &&
      !is.null(x$GeneRatio)) {
    # clusterProfiler shape (enrichGO/enrichKEGG output, possibly
    # as.data.frame'd). ratio = k/n from the "3/219" strings.
    gr <- vapply(strsplit(as.character(x$GeneRatio), "/", fixed = TRUE),
                 function(p) as.numeric(p[1]) / as.numeric(p[2]), numeric(1))
    br <- if (!is.null(x$BgRatio)) {
      vapply(strsplit(as.character(x$BgRatio), "/", fixed = TRUE),
             function(p) as.numeric(p[1]) / as.numeric(p[2]), numeric(1))
    } else rep(NA_real_, nrow(x))
    cnt <- suppressWarnings(as.integer(
      sub("/.*$", "", as.character(x$GeneRatio))))
    out <- data.frame(
      ID = as.character(x$ID), description = as.character(x$Description),
      gene_ratio = gr, bg_ratio = br, count = cnt,
      fold = if (!is.null(x$foldEnrichment)) as.numeric(x$foldEnrichment)
             else gr / br,
      pvalue = as.numeric(x$pvalue),
      padj = if (!is.null(x$p.adjust)) as.numeric(x$p.adjust)
             else as.numeric(x$pvalue),
      stringsAsFactors = FALSE, row.names = NULL)
    src <- "clusterProfiler"
  } else if (!is.null(x$description) && !is.null(x$pvalue) &&
             !is.null(x$fold_enrichment)) {
    # enrich_great() stacked table (columns normalised there)
    out <- data.frame(
      ID = as.character(x$ID %||% x$description),
      description = as.character(x$description),
      gene_ratio = NA_real_, bg_ratio = NA_real_, count = NA_integer_,
      fold = as.numeric(x$fold_enrichment), pvalue = as.numeric(x$pvalue),
      padj = if (!is.null(x$padj)) as.numeric(x$padj)
             else as.numeric(x$pvalue),
      stringsAsFactors = FALSE, row.names = NULL)
    src <- "great"
  } else if (!is.null(x$term) && !is.null(x$count_query)) {
    # enrich_features() over-representation table
    out <- data.frame(
      ID = as.character(x$term), description = as.character(x$term),
      gene_ratio = x$count_query / x$total_query,
      bg_ratio = x$count_bg / x$total_bg, count = as.integer(x$count_query),
      fold = as.numeric(x$fold_enrichment), pvalue = as.numeric(x$pvalue),
      padj = if (!is.null(x$padj)) as.numeric(x$padj)
             else as.numeric(x$pvalue),
      stringsAsFactors = FALSE, row.names = NULL)
    src <- "features"
  } else {
    stop("unsupported enrichment table - pass an enrich_go()/enrich_kegg()/",
         "enrich_great()/enrich_features() result")
  }
  out <- out[order(out$pvalue, -xtfrm(out$fold)), , drop = FALSE]
  rownames(out) <- NULL
  attr(out, "source") <- src
  out
}

#' Resolve which rows to draw
#'
#' \code{terms} matches against BOTH the ID and description columns
#' (case-insensitive, exact or regex - an exact hit wins; no hit stops with
#' the valid choices listed, mirroring how canonical_mod_names() behaves).
#' NULL keeps the top \code{n_terms} by pvalue.
#'
#' @param tab Normalised table from \code{.enrich_as_table()}.
#' @param terms Character of IDs/descriptions/regexes, or NULL.
#' @param n_terms Top-N cutoff when \code{terms} is NULL.
#' @return Filtered table in DRAW order (best term last for horizontal bars).
#' @keywords internal
.enrich_select_terms <- function(tab, terms, n_terms) {
  if (is.null(terms)) {
    tab <- head(tab, n_terms)
    return(tab[rev(seq_len(nrow(tab))), , drop = FALSE])  # bars read bottom-up
  }
  # Both branches MUST return row indices: a bare logical from the regex arm
  # unlists into 0/1 integers when mixed with the exact-match arm and the
  # selection silently selects the wrong rows.
  keep <- lapply(terms, function(t) {
    ex_id <- tolower(tab$ID) == tolower(t)
    ex_de <- tolower(tab$description) == tolower(t)
    if (any(ex_id | ex_de)) return(which(ex_id | ex_de))
    which(grepl(t, tab$ID, ignore.case = TRUE) |
            grepl(t, tab$description, ignore.case = TRUE))
  })
  idx <- sort(unique(unlist(keep)))
  missing <- vapply(keep, function(k) length(k) == 0L, logical(1))
  if (any(missing)) {
    stop("terms not found in the enrichment result: ",
         paste(terms[missing], collapse = ", "),
         "\navailable (top by pvalue): ",
         paste(utils::head(tab$description, 20), collapse = " | "),
         call. = FALSE)
  }
  # Rows come back in table (pvalue) order; drawing re-sorts rows by
  # x_metric, so this order only drives the top-N cut and tie-breaking.
  tab[idx, , drop = FALSE]
}

#' Long description labels: wrap at a width, keeping plots legible
#' @keywords internal
.enrich_wrap_labels <- function(x, width = 38) {
  vapply(x, function(s) {
    s <- gsub("_", " ", s)
    ifelse(nchar(s) <= width, s,
           trimws(gsub(paste0("(.{1,", width, "})(\\s|$)"), "\\1\n", s)))
  }, character(1), USE.NAMES = FALSE)
}

#' p-value colour scale shared by the dot/bar/lollipop figures
#'
#' pvalue/padj columns span orders of magnitude (1e-9 ... 1e-2), so the
#' gradient maps -log10(p): the colourbar reads plain numbers (3, 6, 9)
#' where bigger always means more significant, and a term with p = 1e-3
#' sits exactly on the tick 3. Raw p on a linear scale printed meaningless
#' 0.002/0.004 ticks while every strong term sat indistinguishably at the
#' gradient's first colour; labelling the raw-p bar 1e-09 ... 1e-03 then
#' made the numbers grow toward the weaker terms, reading backwards
#' (gxh 26-11-30). Limits snap to enclosing integers so the decade ticks
#' always fall inside the window.
#' @keywords internal
.enrich_p_scale <- function(pal, color_by, aesthetics = "colour", vals = NULL) {
  limits <- NULL
  if (!is.null(vals)) {
    ok <- is.finite(vals)
    if (any(ok))
      limits <- c(floor(min(vals[ok])), ceiling(max(vals[ok])))
  }
  fn <- if (identical(aesthetics, "fill"))
    ggplot2::scale_fill_gradientn else ggplot2::scale_colour_gradientn
  # integer decade ticks (3, 6, 9 ...); pretty halves like 2.5 read as raw
  # p again, so only fall back to them for the pathological wide spans an
  # exact-0 p clamp produces
  breaks <- if (!is.null(limits) && diff(limits) <= 12)
    scales::breaks_width(1) else scales::breaks_pretty(n = 3)
  fn(
    colours = pal, name = paste0("-log10(", color_by, ")"),
    limits = limits,
    breaks = breaks,
    guide = ggplot2::guide_colourbar(title.position = "top",
      theme = ggplot2::theme(legend.key.width = grid::unit(4.5, "cm"),
                             legend.key.height = grid::unit(0.6, "cm"))))
}

#' X-axis metric shared by the dot/bar/lollipop geoms
#'
#' "fold" (fold enrichment, NA-free; falls back to -log10 p when the source
#' carries no fold column - GREAT covers it) or "-log10(p)".
#' @keywords internal
.enrich_x_values <- function(tab, x_metric) {
  x_metric <- match.arg(x_metric, c("fold", "log10p"))
  if (x_metric == "fold") {
    x <- tab$fold
    if (all(is.na(x))) {
      warning("no fold enrichment in this result - falling back to -log10(p)",
              call. = FALSE)
      x <- -log10(pmax(tab$pvalue, .Machine$double.xmin))
    }
    return(x)
  }
  -log10(pmax(tab$pvalue, .Machine$double.xmin))
}

#' Enrichment dotplot (bubble chart)
#'
#' clusterProfiler-style bubble chart rewritten natively in ggplot2: one row
#' per term, x = fold enrichment (or -log10 p), bubble size = gene count,
#' bubble colour = pvalue / padj. Accepts an \code{enrich_go()} /
#' \code{enrich_kegg()} result object (or its data.frame), an
#' \code{enrich_great()} stacked table, or an \code{enrich_features()} table.
#'
#' @param x Enrichment result: clusterProfiler result object, the
#'   \code{enrich_great()} stacked table, or the \code{enrich_features()}
#'   table.
#' @param terms Character: select entries by term ID or description (both
#'   work, case-insensitive; entries are matched exactly first, then by
#'   case-insensitive regex). NULL (default) draws the top \code{n_terms} by
#'   pvalue. NOT mutually exclusive with \code{n_terms}: explicit terms
#'   always win.
#' @param n_terms Top-N cutoff by pvalue when \code{terms} is NULL.
#' @param x_metric \code{"fold"} (fold enrichment; falls back to -log10 p
#'   when the source has none) or \code{"log10p"} (-log10 pvalue).
#' @param color_by \code{"pvalue"} or \code{"padj"} for the colour gradient.
#'   The gradient maps -log10(p) (the conventional display): the colourbar
#'   reads plain numbers (3, 6, 9) where bigger always means more
#'   significant, a term with p = 1e-3 sits exactly on the tick 3, and the
#'   limits snap to enclosing integers so decade ticks fall inside the
#'   window.
#' @param size_by \code{"count"} (gene count) or \code{"ratio"}
#'   (gene ratio); features/GREAT tables without counts fall back to
#'   \code{"ratio"} with a warning.
#' @param label_wrap Wrap term labels at this many characters.
#' @param title Passed to the plot title.
#' @param colors Palette name (viridis/mako/...) or explicit colour vector
#'   for the value gradient.
#' @param theme Theme name resolved by [resolve_theme_choice()] (default
#'   `"bw"` = framed panels).
#' @param label_terms Label each bubble with its (wrapped) term text in a
#'   left gutter sized to the longest wrapped line, right-aligned clear of
#'   the largest bubble (no bubble overlap, identical point coordinates to
#'   `label_terms = FALSE`) instead of drawing a y axis - the compact variant
#'   figures use; keep FALSE (axis labels) for the familiar look.
#' @return ggplot figure with \code{width}/\code{height} attributes (pass to
#'   \code{\link{save_plot}}).
#' @seealso \code{\link{plot_enrich_barplot}}, \code{\link{plot_enrich_lollipop}}
#' @export
#' @examples
#' \dontrun{
#' ego <- enrich_go(ga$targets, universe = ga$universe, species = "mouse")
#' plot_enrich_dotplot(ego, n_terms = 10)
#' # draw specific terms by ID or description fragment
#' plot_enrich_dotplot(ego, terms = c("GO:0006354", "translation"))
#' }
plot_enrich_dotplot <- function(x,
                                terms      = NULL,
                                n_terms    = 10,
                                x_metric   = c("fold", "log10p"),
                                color_by   = c("pvalue", "padj"),
                                size_by    = c("count", "ratio"),
                                label_wrap = 38,
                                title      = NULL,
                                colors     = "viridis",
                                theme      = "bw",
                                label_terms = FALSE) {
  x_metric <- match.arg(x_metric); color_by <- match.arg(color_by)
  size_by <- match.arg(size_by)
  tab <- .enrich_as_table(x)
  src <- attr(tab, "source")
  sel <- .enrich_select_terms(tab, terms, n_terms)
  if (nrow(sel) == 0L) stop("no terms to draw")

  if (size_by == "count" && all(is.na(sel$count))) {
    warning("this result carries no gene counts (", src,
            " shape) - sizing by gene ratio instead", call. = FALSE)
    size_by <- "ratio"
  }
  x_vals <- .enrich_x_values(sel, x_metric)
  size_vals <- if (size_by == "count") sel$count else sel$gene_ratio
  # colour runs on -log10(p): bigger always means more significant; clamp
  # an exact 0 p to the smallest positive double so the log stays finite
  col_vals <- -log10(pmax(sel[[color_by]], .Machine$double.xmin))

  # Term labels: wrapped
  labs <- .enrich_wrap_labels(sel$description, label_wrap)
  # ascending x so the bubble line rises from the bottom-left corner
  ord <- order(x_vals)
  sel <- sel[ord, , drop = FALSE]
  labs <- labs[ord]; x_vals <- x_vals[ord]
  size_vals <- size_vals[ord]; col_vals <- col_vals[ord]
  y_seq <- seq_len(nrow(sel))

  size_name <- if (size_by == "count") "Count" else "GeneRatio"
  pal <- .enrich_gradient_colors(colors, 10)

  p <- ggplot2::ggplot(
      data.frame(y = y_seq, x = x_vals, size = size_vals, col = col_vals),
      ggplot2::aes(x = .data$x, y = .data$y)) +
    ggplot2::geom_point(ggplot2::aes(size = .data$size,
                                     colour = .data$col), alpha = 0.9) +
    .enrich_p_scale(pal, if (color_by == "pvalue") "pvalue" else "padj",
                    vals = col_vals) +
    ggplot2::scale_size_continuous(range = c(2.5, 7.5), name = size_name,
      guide = ggplot2::guide_legend(title.position = "top",
        theme = ggplot2::theme(legend.key.height = grid::unit(0.6, "cm")))) +
    ggplot2::scale_y_continuous(
      breaks = y_seq,
      labels = if (label_terms) rep("", nrow(sel)) else labs) +
    ggplot2::labs(
      x = if (x_metric == "fold")
            ifelse(all(!is.na(sel$fold)), "Fold enrichment",
                   expression(-log[10](p)))
          else expression(-log[10](p)),
      y = NULL,
      title = title %||% paste0("Enrichment dotplot (", src, ")")) +
    resolve_theme_choice(theme, base_size = 11) +
    ggplot2::theme(axis.line = ggplot2::element_blank(),
                   legend.position = "bottom",
                   panel.grid.major.y = ggplot2::element_line(
                     colour = "grey90", linewidth = 0.3))
  # Visual width of a wrapped label is its widest LINE, not its nchar total;
  # drives both the gutter estimate and the figure width.
  L <- max(vapply(strsplit(labs, "\n", fixed = TRUE),
                  function(l) max(nchar(l)), numeric(1)))
  if (label_terms) {
    # Reserve a left label gutter sized from the longest wrapped line and
    # right-align the labels just past the largest bubble's left edge -
    # identical point coordinates as label_terms = FALSE, no bubble overlap.
    # (Labels drawn AT min(x) crashed into the smallest bubbles and the -0.5
    # expand_limits shifted the whole x axis, gxh 26-11-29; the bubble-radius
    # margin keeps the min(x) bubble clear of its own label, gxh 26-11-29.)
    width_in <- 4.2 + 0.09 * L
    panel_pt <- max(width_in * 72 * 0.8, 60)
    char_pt <- 2.6 * ggplot2::.pt * 0.52
    span <- diff(range(x_vals))
    band <- span * (L * char_pt) / max(panel_pt - L * char_pt, 1) * 1.08
    # bubble radius in x units: the size scale tops at 7.5 mm diameter
    bm <- (7.5 / 2) * ggplot2::.pt * (span + band) / panel_pt
    p <- p +
      ggplot2::annotate("text", x = min(x_vals) - bm - band * 0.01, y = y_seq,
                        label = labs, hjust = 1, vjust = 0.5, size = 2.6) +
      ggplot2::expand_limits(x = min(x_vals) - bm - band)
  }
  attr(p, "width") <- 4.2 + 0.09 * L
  attr(p, "height") <- max(3, 1.1 + 0.32 * nrow(sel))
  p
}

#' Enrichment barplot
#'
#' Horizontal bars ordered by the x metric; bar fill maps the same colour
#' scale as \code{\link{plot_enrich_dotplot}}. Same input family and
#' \code{terms =}/\code{n_terms =} selection semantics.
#'
#' @inheritParams plot_enrich_dotplot
#' @param show_counts Append "(k/n)" gene counts to the bar labels when the
#'   source carries them (clusterProfiler/features shapes).
#' @return ggplot figure with \code{width}/\code{height} attributes.
#' @seealso \code{\link{plot_enrich_dotplot}}
#' @export
#' @examples
#' \dontrun{
#' plot_enrich_barplot(ego, terms = "GO:0006354")
#' }
plot_enrich_barplot <- function(x,
                                terms       = NULL,
                                n_terms     = 10,
                                x_metric    = c("fold", "log10p"),
                                color_by    = c("pvalue", "padj"),
                                label_wrap  = 38,
                                show_counts = TRUE,
                                title       = NULL,
                                colors      = "viridis",
                                theme       = "bw") {
  x_metric <- match.arg(x_metric); color_by <- match.arg(color_by)
  tab <- .enrich_as_table(x)
  src <- attr(tab, "source")
  sel <- .enrich_select_terms(tab, terms, n_terms)
  if (nrow(sel) == 0L) stop("no terms to draw")
  x_vals <- .enrich_x_values(sel, x_metric)
  # ascending x so the bar line rises from the bottom-left corner
  ord <- order(x_vals)
  sel <- sel[ord, , drop = FALSE]; x_vals <- x_vals[ord]

  labs <- .enrich_wrap_labels(sel$description, label_wrap)
  if (show_counts && !all(is.na(sel$count))) {
    ratio_txt <- ifelse(!is.na(sel$count),
                        paste0(" (", sel$count, "/", round(
                          sel$count / pmax(sel$gene_ratio, 1e-9)), ")"), "")
    labs <- paste0(labs, ratio_txt)
  }
  y_seq <- seq_along(labs)
  pal <- .enrich_gradient_colors(colors, 10)
  col_vals <- -log10(pmax(sel[[color_by]], .Machine$double.xmin))

  p <- ggplot2::ggplot(
      data.frame(y = y_seq, x = x_vals, col = col_vals),
      ggplot2::aes(x = .data$x, y = .data$y, fill = .data$col)) +
    ggplot2::geom_col(width = 0.68, colour = "grey25", linewidth = 0.2,
                      orientation = "y") +
    .enrich_p_scale(pal, if (color_by == "pvalue") "pvalue" else "padj",
                    aesthetics = "fill", vals = col_vals) +
    ggplot2::scale_y_continuous(breaks = y_seq, labels = labs) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, .08))) +
    ggplot2::labs(
      x = if (x_metric == "fold")
            ifelse(all(!is.na(sel$fold)), "Fold enrichment",
                   expression(-log[10](p)))
          else expression(-log[10](p)),
      y = NULL,
      title = title %||% paste0("Enrichment barplot (", src, ")")) +
    resolve_theme_choice(theme, base_size = 11) +
    ggplot2::theme(axis.line = ggplot2::element_blank(),
                   legend.position = "bottom",
                   panel.grid.major.y = ggplot2::element_blank())
  attr(p, "width") <- 4.2 + 0.09 * max(nchar(labs))
  attr(p, "height") <- max(3, 1.1 + 0.32 * nrow(sel))
  p
}

#' Enrichment lollipop
#'
#' Stem + tip variant of the dotplot (clusterProfiler has no direct
#' equivalent; it reads better than bubbles when counts are similar).
#' Same input family and selection semantics as
#' \code{\link{plot_enrich_dotplot}}.
#'
#' @inheritParams plot_enrich_dotplot
#' @return ggplot figure with \code{width}/\code{height} attributes.
#' @seealso \code{\link{plot_enrich_dotplot}}
#' @export
plot_enrich_lollipop <- function(x,
                                 terms      = NULL,
                                 n_terms    = 10,
                                 x_metric   = c("fold", "log10p"),
                                 color_by   = c("pvalue", "padj"),
                                 label_wrap = 38,
                                 title      = NULL,
                                 colors     = "viridis",
                                 theme      = "bw") {
  x_metric <- match.arg(x_metric); color_by <- match.arg(color_by)
  tab <- .enrich_as_table(x)
  src <- attr(tab, "source")
  sel <- .enrich_select_terms(tab, terms, n_terms)
  if (nrow(sel) == 0L) stop("no terms to draw")
  # ascending x so the lollipop line rises from the bottom-left corner
  x_vals <- .enrich_x_values(sel, x_metric)
  ord <- order(x_vals)
  sel <- sel[ord, , drop = FALSE]; x_vals <- x_vals[ord]
  labs <- .enrich_wrap_labels(sel$description, label_wrap)
  y_seq <- seq_along(labs)
  pal <- .enrich_gradient_colors(colors, 10)
  col_vals <- -log10(pmax(sel[[color_by]], .Machine$double.xmin))

  p <- ggplot2::ggplot(
      data.frame(y = y_seq, x = x_vals, col = col_vals),
      ggplot2::aes(x = .data$x, y = .data$y)) +
    ggplot2::geom_segment(ggplot2::aes(x = 0, xend = .data$x,
                                       y = .data$y, yend = .data$y),
                          colour = "grey55", linewidth = 0.4) +
    ggplot2::geom_point(ggplot2::aes(colour = .data$col), size = 3,
                        alpha = 0.9) +
    .enrich_p_scale(pal, if (color_by == "pvalue") "pvalue" else "padj",
                    vals = col_vals) +
    ggplot2::scale_y_continuous(breaks = y_seq, labels = labs) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, .08))) +
    ggplot2::labs(
      x = if (x_metric == "fold")
            ifelse(all(!is.na(sel$fold)), "Fold enrichment",
                   expression(-log[10](p)))
          else expression(-log[10](p)),
      y = NULL,
      title = title %||% paste0("Enrichment lollipop (", src, ")")) +
    resolve_theme_choice(theme, base_size = 11) +
    ggplot2::theme(axis.line = ggplot2::element_blank(),
                   legend.position = "bottom",
                   panel.grid.major.y = ggplot2::element_blank())
  attr(p, "width") <- 4.2 + 0.09 * max(nchar(labs))
  attr(p, "height") <- max(3, 1.1 + 0.32 * nrow(sel))
  p
}

#' Enrichment category bubbling (clusterProfiler emap/cnet alternative)
#'
#' A compact one-figure alternative to cnetplot/emapplot: genes on the x axis
#' (ordered by membership), terms on the y axis, a filled cell where a gene
#' belongs to a term. Needs a result object that still carries the
#' geneID column (clusterProfiler shapes) - GREAT/features tables have no
#' gene lists and stop with a message.
#'
#' @inheritParams plot_enrich_dotplot
#' @param max_genes Cap the gene columns (top rows by term count, then
#'   alphabetical); gene labels rotate 90 degrees.
#' @param title Plot title.
#' @return ggplot figure with \code{width}/\code{height} attributes.
#' @export
plot_enrich_genes <- function(x,
                              terms     = NULL,
                              n_terms   = 10,
                              max_genes = 30,
                              title     = NULL,
                              colors    = "viridis",
                              theme     = "bw") {
  if (inherits(x, "enrichResult") || inherits(x, "gseaResult") ||
      inherits(x, "compareClusterResult")) x <- as.data.frame(x)
  if (is.null(x$geneID)) {
    stop("plot_enrich_genes() needs the per-term gene lists (geneID column) -",
         " only clusterProfiler-shaped results carry them; GREAT/features ",
         "tables do not")
  }
  tab <- .enrich_as_table(x)
  sel <- .enrich_select_terms(tab, terms, n_terms)
  ids <- as.character(x$ID)
  gid <- strsplit(as.character(x$geneID), "/", fixed = TRUE)
  names(gid) <- ids
  rows <- do.call(rbind, lapply(sel$ID, function(tm) {
    g <- unique(gid[[tm]]); if (length(g) == 0L) return(NULL)
    data.frame(ID = tm, gene = g, stringsAsFactors = FALSE)
  }))
  if (is.null(rows)) stop("no gene-term memberships to draw")
  keep_genes <- names(sort(table(rows$gene), decreasing = TRUE))
  keep_genes <- utils::head(sort(keep_genes[
    order(-table(rows$gene)[keep_genes])]), max_genes)
  rows <- rows[rows$gene %in% keep_genes, , drop = FALSE]
  rows$gene <- factor(rows$gene, levels = keep_genes)
  rows$ID <- factor(rows$ID, levels = rev(sel$ID))  # best term on top
  # The cell grid is drawn implicitly by the filled tiles; empty space is
  # background. Fill = presence (all one colour - the term axis carries the
  # statistics already).
  p <- ggplot2::ggplot(rows, ggplot2::aes(x = .data$gene, y = .data$ID)) +
    ggplot2::geom_tile(fill = .enrich_gradient_colors(colors, 10)[4],
                       colour = "white", linewidth = 0.4) +
    ggplot2::scale_x_discrete(guide = ggplot2::guide_axis(angle = 90)) +
    ggplot2::scale_y_discrete(
      labels = .enrich_wrap_labels(as.character(levels(rows$ID)), 38)) +
    ggplot2::labs(x = NULL, y = NULL,
                  title = title %||% "Term x gene membership") +
    resolve_theme_choice(theme, base_size = 10) +
    ggplot2::theme(axis.line = ggplot2::element_blank(),
                   axis.ticks = ggplot2::element_blank(),
                   legend.position = "none")
  attr(p, "width") <- max(6, 0.22 * length(keep_genes))
  attr(p, "height") <- max(3, 1.2 + 0.3 * nrow(sel))
  p
}
