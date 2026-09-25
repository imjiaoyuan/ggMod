# DMR result plots -------------------------------------------------------------
#
# Two standard summary figures for two-sample DMR results (dmr_test() long
# tables and read_modkit_dmr() tables — the shared column names below accept
# both). There is currently no other DMR-summary visualisation in the package:
# plot_scatter() covers the per-interval frac-vs-frac view, these two cover
# the population-level views.

#' Volcano plot of a two-sample DMR result
#'
#' X axis is the effect size, Y axis the significance, one point per region x
#' modification. Accepts a \code{\link{dmr_test}()} long table
#' (effect = \code{log2or}, significance = \code{padj}), a
#' \code{\link{read_modkit_dmr}()} table (effect = \code{diff_frac},
#' significance = \code{padj} on single-site files or the score-ranking
#' \code{significant} flag on regions files), or a modkit segments table
#' (\code{\link{read_modkit_segments}()}, effect = \code{diff_frac},
#' all points drawn in one colour). Significant points (where the column
#' exists) colour by direction; the rest are grey.
#'
#' @param dmr_data DMR result: a \code{dmr_test()} / \code{read_modkit_dmr()}
#'   / \code{read_modkit_segments()} data.frame.
#' @param mods Modification types to show (NULL = all).
#' @param effect_col,padj_col Override the auto-detected effect/p-value
#'   columns (must exist in \code{dmr_data}).
#' @param min_effect Effect-size cutoff drawn as vertical dashed lines
#'   (default 1 = |log2OR| scale of \code{dmr_test()}; pass 0.1 for modkit
#'   fraction-difference tables). Ignored for segments tables.
#' @param alpha Significance cutoff drawn as a horizontal dashed line
#'   (-log10 scale). Ignored when the y axis carries no p-values.
#' @param max_padj Points above this adjusted-p threshold are thinned to the
#'   background cloud (default 0.9) — thousands of null regions render as
#'   grey ink otherwise. NULL shows everything.
#' @param label_top Label the top \code{n} significant points by effect size
#'   with their \code{name}/\code{region_id} (default 0 = none). Requires the
#'   \code{ggrepel} namespace at draw time when n > 0.
#' @param label_max Length at which labels are truncated (default 24).
#' @param palette Colour palette for the up/down/point directions
#'   (\code{\link{palette_colors()}}, default \code{"Set1"}).
#' @param title Plot title; NULL auto-builds one from samples/mods.
#' @param width,height Figure size in inches.
#' @return A ggplot object with attributes \code{width} and \code{height}.
#' @seealso [dmr_test()], [read_modkit_dmr()], [plot_scatter()] for the
#'   per-interval frac-vs-frac view.
#' @export
plot_dmr_volcano <- function(dmr_data,
                             mods = NULL,
                             effect_col = NULL, padj_col = NULL,
                             min_effect = 1, alpha = 0.05,
                             max_padj = 0.9, label_top = 0, label_max = 24,
                             palette = "Set1",
                             title = NULL, width = 7, height = 6) {
  if (!is.data.frame(dmr_data) || nrow(dmr_data) == 0L) {
    stop("dmr_data must be a non-empty DMR result data.frame")
  }
  df <- as.data.frame(dmr_data)

  # ---- resolve effect / significance columns --------------------------------
  is_segments <- !is.null(attr(dmr_data, "source")) &&
    attr(dmr_data, "source") == "modkit_segments"
  if (is.null(effect_col)) {
    if ("log2or" %in% names(df)) {
      effect_col <- "log2or"
    } else if ("diff_frac" %in% names(df)) {
      effect_col <- "diff_frac"
    } else if ("effect_size" %in% names(df)) {
      effect_col <- "effect_size"
    } else {
      stop("no effect column found (log2or/diff_frac/effect_size)")
    }
  }
  if (is.null(padj_col) && !is_segments) {
    cand <- intersect(c("padj", "map_pvalue", "pvalue"), names(df))
    padj_col <- if (length(cand) > 0L) cand[1] else NA_character_
  }
  if (is.na(padj_col) || is.null(padj_col)) padj_col <- NA_character_

  # ---- mod filter ------------------------------------------------------------
  if (!is.null(mods) && "mod" %in% names(df)) {
    keep <- canonical_mod_names(mods)
    df <- df[tolower(df$mod) %in% tolower(c(mods, keep)), , drop = FALSE]
    if (nrow(df) == 0L) {
      stop("no rows match mods = '", paste(mods, collapse = ", "), "'")
    }
  }

  eff <- as.numeric(df[[effect_col]])
  ok <- !is.na(eff)
  if (!any(ok)) {
    stop("effect column '", effect_col, "' holds no finite values")
  }
  has_p <- !is.na(padj_col) && padj_col %in% names(df)
  pv <- if (has_p) as.numeric(df[[padj_col]]) else rep(NA_real_, nrow(df))

  # Direction / significance state per point. With p-values: up/down by
  # effect sign gated on padj < alpha & |eff| >= min_effect; without: the
  # precomputed `significant` flag (modkit regions mode) or one flat class
  # (segments).
  sig <- if ("significant" %in% names(df)) {
    sig_flag <- df$significant
    !is.na(sig_flag) & (sig_flag %in% TRUE | sig_flag == "Y")
  } else {
    rep(FALSE, nrow(df))
  }
  if (has_p) {
    sig <- !is.na(pv) & pv < alpha & !is.na(eff) & abs(eff) >= min_effect
  }
  direction <- ifelse(sig & !is.na(eff) & eff > 0, "Up",
                      ifelse(sig & !is.na(eff) & eff < 0, "Down", "ns"))
  # Flat class: segments tables, or tables with no significance info at all
  if (is_segments || !any(c("significant", padj_col) %in% names(df))) {
    direction <- rep("point", nrow(df))
  }

  # Label priority: dmr name -> region_id -> dmr_test seg columns -> none
  lbl <- if ("name" %in% names(df) && !all(is.na(df$name))) {
    as.character(df$name)
  } else if ("region_id" %in% names(df)) {
    as.character(df$region_id)
  } else if ("seg_name" %in% names(df)) {
    as.character(df$seg_name)
  } else if ("seg_id" %in% names(df)) {
    as.character(df$seg_id)
  } else {
    rep(NA_character_, nrow(df))
  }

  plot_df <- data.frame(
    eff = eff,
    y = if (has_p) -log10(pmax(pv, .Machine$double.xmin)) else seq_along(eff),
    direction = direction,
    mod = if ("mod" %in% names(df)) as.character(df$mod) else NA_character_,
    label = lbl,
    stringsAsFactors = FALSE
  )
  # Thinning: keep every significant/labelled point + a slice of the null
  # cloud (pv <= max_padj) so a 100k-site single-site file stays plottable.
  if (!is.null(max_padj) && has_p) {
    keep <- plot_df$direction != "ns" | pv <= max_padj | is.na(pv)
    plot_df <- plot_df[keep, , drop = FALSE]
  }
  if (nrow(plot_df) == 0L) stop("no plottable points after filtering")

  n_mods <- length(unique(stats::na.omit(plot_df$mod)))
  by_mod <- n_mods > 1L

  y_label <- if (has_p) {
    paste0("-log10(", padj_col, ")")
  } else if (is_segments) {
    "regions (rank order)"
  } else {
    "regions (table order)"
  }
  x_label <- switch(effect_col,
                    log2or     = "log2 odds ratio",
                    diff_frac  = expression(Delta~"fraction modified"),
                    effect_size = expression(Delta~"fraction modified"),
                    effect_col)
  if (is.null(title)) {
    s1 <- attr(dmr_data, "sample1"); s2 <- attr(dmr_data, "sample2")
    parts <- NULL
    if (!is.null(s1) && !anyNA(s1)) parts <- paste(s1, "vs", s2)
    if (by_mod) parts <- c(parts, paste(sort(unique(plot_df$mod)),
                                        collapse = "/"))
    title <- paste(c("DMR volcano", parts), collapse = " - ")
  }

  # Direction (or mod) colour scale; ns/point points stay grey
  pal <- palette_colors(palette, max(2L, if (by_mod) n_mods else 2L))
  if (by_mod) {
    mod_levels <- sort(unique(stats::na.omit(plot_df$mod)))
    pal <- pal[seq_along(mod_levels)]
    names(pal) <- mod_levels
    plot_df$color_key <- ifelse(is.na(plot_df$mod), "ns", plot_df$mod)
  } else {
    keys <- c("Up", "Down", "ns", "point")
    keys <- keys[keys %in% unique(plot_df$direction)]
    pal <- pal[seq_along(keys)]
    names(pal) <- keys
    plot_df$color_key <- plot_df$direction
  }

  p <- ggplot2::ggplot(plot_df,
                       ggplot2::aes(x = .data$eff, y = .data$y)) +
    ggplot2::geom_point(
      ggplot2::aes(color = .data$color_key, alpha = .data$direction),
      size = 1.4, na.rm = TRUE) +
    ggplot2::scale_alpha_manual(
      values = c(Up = 0.9, Down = 0.9, point = 0.7, ns = 0.25),
      guide = "none") +
    ggplot2::scale_color_manual(values = pal, name = NULL) +
    ggplot2::labs(x = x_label, y = y_label, title = title) +
    theme_nanopre(base_size = 11) +
    ggplot2::theme(
      axis.line = ggplot2::element_blank(),
      legend.position = "bottom"
    )

  if (has_p) {
    p <- p + ggplot2::geom_hline(yintercept = -log10(alpha),
                                 linetype = "dashed",
                                 color = "#9CA3AF", linewidth = 0.4)
  }
  if (!is_segments && !by_mod && any(plot_df$direction %in% c("Up", "Down"))) {
    p <- p + ggplot2::geom_vline(xintercept = c(-min_effect, min_effect),
                                 linetype = "dashed",
                                 color = "#9CA3AF", linewidth = 0.4)
  }

  # Label the strongest significant points (by |effect|), if asked
  if (is.numeric(label_top) && label_top > 0) {
    cand <- plot_df[plot_df$direction %in% c("Up", "Down") |
                      plot_df$direction == "point", , drop = FALSE]
    cand <- cand[order(-abs(cand$eff)), , drop = FALSE]
    cand <- head(cand, label_top)
    if (nrow(cand) > 0) {
      lbl <- substr(cand$label, 1L, label_max)
      has_ggrepel <- requireNamespace("ggrepel", quietly = TRUE)
      if (has_ggrepel) {
        p <- p + ggrepel::geom_text_repel(
          data = cand, ggplot2::aes(label = lbl),
          size = 2.6, max.overlaps = 20, segment.color = "#9CA3AF",
          min.segment.length = 0, seed = 1, na.rm = TRUE)
      } else {
        p <- p + ggplot2::geom_text(
          data = cand, ggplot2::aes(label = lbl),
          size = 2.4, hjust = 0, vjust = 0.5, nudge_x = 0.02, na.rm = TRUE)
      }
    }
  }
  attr(p, "width") <- width
  attr(p, "height") <- height
  p
}

#' Bar plot of region annotation categories
#'
#' Plots the category distribution of a
#' \code{\link{summarize_region_features}()} table (or an
#' \code{\link{annotate_regions}()} result, summarised first) as a horizontal
#' bar chart, one facet per category column (feature / cpg_context / …).
#'
#' @param summary A \code{summarize_region_features()} data.frame
#'   (category/term/n/percent), or an \code{annotate_regions()} result, which
#'   is summarised first with the default categories.
#' @param palette Colour palette for the bars.
#' @param label_bars Print "n (percent)" at the bar ends (default TRUE).
#' @param title Plot title; NULL auto-builds one.
#' @param width,height Figure size in inches.
#' @return A ggplot object with attributes \code{width} and \code{height}.
#' @seealso [summarize_region_features()], [annotate_regions()],
#'   [plot_dmr_volcano()].
#' @export
plot_annotation_bar <- function(summary, palette = "Set1",
                                label_bars = TRUE, title = NULL,
                                width = 7, height = NULL) {
  if (is.data.frame(summary) && !all(c("category", "term", "n") %in%
                                     names(summary))) {
    summary <- summarize_region_features(summary)
  }
  if (!is.data.frame(summary) || nrow(summary) == 0L) {
    stop("summary must be a non-empty summarize_region_features() table")
  }
  need <- c("category", "term", "n")
  miss <- setdiff(need, names(summary))
  if (length(miss) > 0L) {
    stop("summary is missing column(s): ", paste(miss, collapse = ", "))
  }
  summary <- as.data.frame(summary)
  summary$n <- as.numeric(summary$n)
  if (!"percent" %in% names(summary)) {
    summary$percent <- ave(summary$n, summary$category,
                           FUN = function(x) round(100 * x / sum(x), 1))
  }
  summary$percent <- as.numeric(summary$percent)
  # Order bars by count within each category (largest at top)
  summary <- summary[order(summary$category, summary$n, decreasing = TRUE), ,
                     drop = FALSE]
  summary$term <- factor(summary$term,
                         levels = rev(unique(summary$term)))
  summary$category <- factor(summary$category,
                             levels = unique(summary$category))
  n_cat <- length(unique(summary$category))
  if (is.null(title)) title <- "Region annotation"
  if (is.null(height)) height <- 1.2 + 0.28 * nrow(summary) + 0.6 * n_cat

  n_terms <- length(unique(summary$term))
  pal <- palette_colors(palette, max(n_terms, 2L))
  names(pal) <- as.character(unique(summary$term))

  p <- ggplot2::ggplot(summary,
                       ggplot2::aes(x = .data$n, y = .data$term,
                                    fill = .data$term)) +
    ggplot2::geom_col(width = 0.72, show.legend = FALSE) +
    ggplot2::facet_wrap(~category, scales = "free") +
    ggplot2::scale_fill_manual(values = pal) +
    ggplot2::scale_y_discrete(labels = function(x) {
      substr(x, 1L, 32)
    }) +
    ggplot2::labs(x = "regions", y = NULL, title = title) +
    theme_nanopre(base_size = 11) +
    ggplot2::theme(
      axis.line = ggplot2::element_blank(),
      strip.background = ggplot2::element_rect(fill = "grey92", color = NA)
    )
  if (label_bars) {
    p <- p + ggplot2::geom_text(
      ggplot2::aes(label = paste0(format(summary$n), " (",
                                  format(summary$percent), "%)")),
      hjust = -0.08, size = 2.7)
    p <- p + ggplot2::expand_limits(
      x = max(summary$n, na.rm = TRUE) * 1.22)
  }
  attr(p, "width") <- width
  attr(p, "height") <- height
  p
}
