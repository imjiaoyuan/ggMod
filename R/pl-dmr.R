# DMR result plots -------------------------------------------------------------
#
# Standard summary figures for two-sample DMR results (dmr_test() long tables
# and read_modkit_dmr() tables — the shared column names below accept both):
# the volcano (effect vs significance, one point per region x modification)
# and the up/down methylation heatmap. plot_scatter()/plot_meth_scatter()
# covers the per-interval frac-vs-frac view.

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
#' exists) colour by direction; the rest render as a clearly visible grey
#' background cloud - by default ALL points are drawn, including the null
#' regions a significant-only figure would misread as "everything is DMR".
#'
#' @param dmr_data DMR result: a \code{dmr_test()} / \code{read_modkit_dmr()}
#'   / \code{read_modkit_segments()} data.frame.
#' @param mods Modification types to show (NULL = all).
#' @param logfc_col,pval_col Override the auto-detected effect/significance
#'   columns (must exist in \code{dmr_data}); \code{pval_col = "pvalue"}
#'   plots raw p-values instead of adjusted ones. Auto-detection prefers
#'   \code{log2frac}/\code{padj} (the \code{dmr_test()} defaults) and falls
#'   back to \code{log2or}/\code{diff_frac} for modkit tables.
#' @param logfc_cutoff Absolute effect-size cutoff drawn as vertical dashed
#'   lines and used to gate up/down (default 1 = the |log2| scale of
#'   \code{dmr_test()}; pass 0.1 for modkit fraction-difference tables).
#'   Applies to whichever column \code{logfc_col} selected.
#' @param pval_cutoff Significance cutoff drawn as a horizontal dashed line
#'   on the -log10 scale (default 0.05). Applies to whichever column
#'   \code{pval_col} selected. Ignored when the y axis carries no p-values.
#' @param bg_padj Points above this adjusted-p threshold are thinned to the
#'   background cloud (default NULL = draw everything, so the null regions
#'   stay visible). Pass e.g. 0.9 to thin the null cloud of a 100k-site file.
#' @param label_top Label the top \code{n} significant points by effect size
#'   with their \code{name}/\code{region_id} (default 0 = none). Requires the
#'   \code{ggrepel} namespace at draw time when n > 0.
#' @param label_width Length at which labels are truncated (default 24).
#' @param dmr_label Character vector of \code{seg_id}/\code{seg_name} (or
#'   \code{name}/\code{region_id}) values to label explicitly, in addition to
#'   the top \code{label_top} (default NULL = none).
#' @param colors Palette name or explicit colours for the up/down/ns (and
#'   per-mod) classes; unnamed vectors fill Up, Down, ns positionally, named
#'   vectors match case-insensitively (e.g. \code{c(up = "#E64B35FF",
#'   down = "#4DBBD5FF", ns = "#3C5488FF")}). Defaults to red/teal with a
#'   grey null cloud.
#' @param point_size Point size (default 1.4).
#' @param point_alpha Point transparency; NULL uses the per-class defaults
#'   (0.9 for up/down, 0.45 for the null cloud so it reads as background
#'   without disappearing), a number applies the same alpha to every point.
#' @param x_lab,y_lab Axis labels; NULL uses the auto-built defaults.
#' @param title Plot title; NULL auto-builds one from samples/mods.
#' @param theme Theme name resolved by [resolve_theme_choice()] (default
#'   \code{"bw"} = framed panels).
#' @param width,height Figure size in inches.
#' @param ... Deprecated argument names redirect with a warning:
#'   \code{effect_col}/\code{x_col} to \code{logfc_col},
#'   \code{padj_col}/\code{y_col} to \code{pval_col},
#'   \code{min_effect}/\code{effect_cutoff} to \code{logfc_cutoff},
#'   \code{alpha}/\code{padj_cutoff} to \code{pval_cutoff},
#'   \code{max_padj} to \code{bg_padj},
#'   \code{label_max} to \code{label_width}, \code{palette} to
#'   \code{colors}.
#' @return A ggplot object with attributes \code{width} and \code{height}.
#' @seealso [dmr_test()], [plot_dmr_heatmap()] for the up/down methylation
#'   matrix, [plot_meth_scatter()] for the per-interval frac-vs-frac view.
#' @export
plot_dmr_volcano <- function(dmr_data,
                             mods = NULL,
                             logfc_col = NULL, pval_col = NULL,
                             logfc_cutoff = 1, pval_cutoff = 0.05,
                             bg_padj = NULL,
                             label_top = 0, label_width = 24,
                             dmr_label = NULL,
                             colors = NULL,
                             point_size = 1.4, point_alpha = NULL,
                             x_lab = NULL, y_lab = NULL,
                             title = NULL,
                             theme = "bw",
                             width = 7, height = 6,
                             ...) {
  # Deprecated argument names (pre-rename) redirect with a warning
  dots <- list(...)
  alias_map <- list(effect_col = "logfc_col", x_col = "logfc_col",
                    padj_col = "pval_col", y_col = "pval_col",
                    min_effect = "logfc_cutoff",
                    effect_cutoff = "logfc_cutoff",
                    alpha = "pval_cutoff", padj_cutoff = "pval_cutoff",
                    max_padj = "bg_padj", label_max = "label_width",
                    palette = "colors")
  for (old in names(alias_map)) {
    if (!is.null(dots[[old]])) {
      warning(sprintf("plot_dmr_volcano(%s = ) is deprecated; use %s = ",
                      old, alias_map[[old]]), call. = FALSE)
      if (is.null(get(alias_map[[old]]))) {
        assign(alias_map[[old]], dots[[old]])
      }
      dots[[old]] <- NULL
    }
  }
  if (length(dots)) {
    warning("unknown plot_dmr_volcano argument(s) ignored: ",
            paste(names(dots), collapse = ", "), call. = FALSE)
  }

  if (!is.data.frame(dmr_data) || nrow(dmr_data) == 0L) {
    stop("dmr_data must be a non-empty DMR result data.frame")
  }
  df <- as.data.frame(dmr_data)

  # ---- resolve effect / significance columns --------------------------------
  is_segments <- !is.null(attr(dmr_data, "source")) &&
    attr(dmr_data, "source") == "modkit_segments"
  if (is.null(logfc_col)) {
    # dmr_test defaults to log2frac, so the auto-detect prefers it too;
    # modkit tables fall back to log2or/diff_frac/effect_size.
    if ("log2frac" %in% names(df)) {
      logfc_col <- "log2frac"
    } else if ("log2or" %in% names(df)) {
      logfc_col <- "log2or"
    } else if ("diff_frac" %in% names(df)) {
      logfc_col <- "diff_frac"
    } else if ("effect_size" %in% names(df)) {
      logfc_col <- "effect_size"
    } else {
      stop("no effect column found (log2frac/log2or/diff_frac/effect_size)")
    }
  }
  if (is.null(pval_col) && !is_segments) {
    cand <- intersect(c("padj", "map_pvalue", "pvalue"), names(df))
    pval_col <- if (length(cand) > 0L) cand[1] else NA_character_
  }
  if (is.na(pval_col) || is.null(pval_col)) pval_col <- NA_character_

  # ---- mod filter ------------------------------------------------------------
  if (!is.null(mods) && "mod" %in% names(df)) {
    keep <- canonical_mod_names(mods)
    df <- df[tolower(df$mod) %in% tolower(c(mods, keep)), , drop = FALSE]
    if (nrow(df) == 0L) {
      stop("no rows match mods = '", paste(mods, collapse = ", "), "'")
    }
  }

  eff <- as.numeric(df[[logfc_col]])
  ok <- !is.na(eff)
  if (!any(ok)) {
    stop("effect column '", logfc_col, "' holds no finite values")
  }
  has_p <- !is.na(pval_col) && pval_col %in% names(df)
  pv <- if (has_p) as.numeric(df[[pval_col]]) else rep(NA_real_, nrow(df))

  # Direction / significance state per point. With p-values: up/down by
  # effect sign gated on pval_col < pval_cutoff & |eff| >= logfc_cutoff;
  # without: the precomputed `significant` flag (modkit regions mode) or
  # one flat class (segments).
  sig <- if ("significant" %in% names(df)) {
    sig_flag <- df$significant
    !is.na(sig_flag) & (sig_flag %in% TRUE | sig_flag == "Y")
  } else {
    rep(FALSE, nrow(df))
  }
  if (has_p) {
    sig <- !is.na(pv) & pv < pval_cutoff & !is.na(eff) &
      abs(eff) >= logfc_cutoff
  }
  direction <- ifelse(sig & !is.na(eff) & eff > 0, "Up",
                      ifelse(sig & !is.na(eff) & eff < 0, "Down", "ns"))
  # Flat class: segments tables, or tables with no significance info at all
  if (is_segments || !any(c("significant", pval_col) %in% names(df))) {
    direction <- rep("point", nrow(df))
  }

  # Label priority: dmr name -> region_id -> dmr_test seg columns -> none.
  # Keep the id column alongside so dmr_label can match either spelling.
  if ("name" %in% names(df) && !all(is.na(df$name))) {
    lbl_name <- as.character(df$name); lbl_id <- lbl_name
  } else if ("region_id" %in% names(df)) {
    lbl_name <- as.character(df$region_id); lbl_id <- lbl_name
  } else {
    lbl_name <- if ("seg_name" %in% names(df)) as.character(df$seg_name) else
      rep(NA_character_, nrow(df))
    lbl_id <- if ("seg_id" %in% names(df)) as.character(df$seg_id) else
      rep(NA_character_, nrow(df))
  }
  if (is.null(lbl_name)) lbl_name <- rep(NA_character_, nrow(df))
  if (is.null(lbl_id)) lbl_id <- lbl_name

  plot_df <- data.frame(
    eff = eff,
    y = if (has_p) -log10(pmax(pv, .Machine$double.xmin)) else seq_along(eff),
    direction = direction,
    mod = if ("mod" %in% names(df)) as.character(df$mod) else NA_character_,
    label = lbl_name,
    forced = (!is.na(lbl_name) & lbl_name %in% dmr_label) |
             (!is.na(lbl_id) & lbl_id %in% dmr_label),
    stringsAsFactors = FALSE
  )
  # Thinning (bg_padj): keep every significant/labelled point + a slice of
  # the null cloud so a 100k-site single-site file stays plottable. Default
  # NULL draws everything - the ns cloud is the point of a volcano figure.
  if (!is.null(bg_padj) && has_p) {
    keep <- plot_df$direction != "ns" | pv <= bg_padj | is.na(pv) |
      plot_df$forced
    plot_df <- plot_df[keep, , drop = FALSE]
  }
  # Rows with no effect size (untestable intervals) carry NA on both axes;
  # drop them instead of letting the device warn per removed row.
  plot_df <- plot_df[!is.na(plot_df$eff), , drop = FALSE]
  if (nrow(plot_df) == 0L) stop("no plottable points after filtering")

  n_mods <- length(unique(stats::na.omit(plot_df$mod)))
  by_mod <- n_mods > 1L

  y_label <- y_lab %||% if (has_p) {
    paste0("-log10(", pval_col, ")")
  } else if (is_segments) {
    "regions (rank order)"
  } else {
    "regions (table order)"
  }
  x_label <- x_lab %||% switch(logfc_col,
    log2or      = "log2 odds ratio",
    log2frac    = "log2 fraction ratio",
    diff_frac   = expression(Delta~"fraction modified"),
    effect_size = expression(Delta~"fraction modified"),
    logfc_col)
  if (is.null(title)) {
    s1 <- attr(dmr_data, "sample1"); s2 <- attr(dmr_data, "sample2")
    parts <- NULL
    if (!is.null(s1) && !anyNA(s1)) parts <- paste(s1, "vs", s2)
    if (by_mod) parts <- c(parts, paste(sort(unique(plot_df$mod)),
                                        collapse = "/"))
    title <- paste(c("DMR Volcano", parts), collapse = " - ")
  }

  # Direction (or mod) colour scale. The null cloud stays a clearly visible
  # grey so "all these ns regions are still here" reads at a glance.
  if (by_mod) {
    mod_levels <- sort(unique(stats::na.omit(plot_df$mod)))
    pal <- resolve_colors(colors, mod_levels, recycle = TRUE)
    if (anyNA(pal)) {
      fallback <- stats::setNames(palette_colors("tab10", length(mod_levels)),
                                  mod_levels)
      pal[is.na(pal)] <- fallback[is.na(pal)]
    }
    plot_df$color_key <- ifelse(is.na(plot_df$mod), "ns", plot_df$mod)
    pal <- c(stats::setNames(pal, mod_levels), ns = "#B0BEC5")
    pal <- pal[names(pal) %in% unique(plot_df$color_key)]
  } else {
    # resolve_colors marks unset entries NA, and NA fails the %||% fallback,
    # so defaults must be applied positionally after the resolve
    cols <- resolve_colors(colors, c("Up", "Down", "ns", "point"))
    pal <- c(Up = "#E64B35FF", Down = "#4DBBD5FF",
             ns = "#B0BEC5", point = "#9CA3AF")
    hit <- !is.na(cols[names(pal)])
    pal[hit] <- cols[names(pal)][hit]
    pal <- pal[names(pal) %in% unique(plot_df$direction)]
    plot_df$color_key <- plot_df$direction
  }

  base_theme <- resolve_theme_choice(theme, base_size = 11)
  if (is.null(point_alpha)) {
    # Per-class transparency: the null cloud reads as background (0.45)
    # without vanishing the way the old 0.25 did.
    alphas <- c(Up = 0.9, Down = 0.9, point = 0.7, ns = 0.45)
    alphas <- alphas[names(alphas) %in% unique(plot_df$direction)]
    point_layer <- ggplot2::geom_point(
      ggplot2::aes(color = .data$color_key, alpha = .data$direction),
      size = point_size, na.rm = TRUE)
    alpha_scale <- ggplot2::scale_alpha_manual(values = alphas, guide = "none")
  } else {
    point_layer <- ggplot2::geom_point(
      ggplot2::aes(color = .data$color_key),
      size = point_size, alpha = point_alpha, na.rm = TRUE)
    alpha_scale <- NULL
  }

  p <- ggplot2::ggplot(plot_df,
                       ggplot2::aes(x = .data$eff, y = .data$y)) +
    point_layer +
    ggplot2::scale_color_manual(values = pal, name = NULL) +
    ggplot2::labs(x = x_label, y = y_label, title = title) +
    base_theme +
    ggplot2::theme(
      axis.line = ggplot2::element_blank(),
      legend.position = "bottom"
    )
  if (!is.null(alpha_scale)) p <- p + alpha_scale

  if (has_p) {
    p <- p + ggplot2::geom_hline(yintercept = -log10(pval_cutoff),
                                 linetype = "dashed",
                                 color = "#9CA3AF", linewidth = 0.4)
  }
  if (!is_segments && !by_mod &&
      any(plot_df$direction %in% c("Up", "Down"))) {
    p <- p + ggplot2::geom_vline(xintercept = c(-logfc_cutoff, logfc_cutoff),
                                 linetype = "dashed",
                                 color = "#9CA3AF", linewidth = 0.4)
  }

  # Label the strongest significant points (by |effect|) + any dmr_label hit
  if ((is.numeric(label_top) && label_top > 0) || any(plot_df$forced)) {
    cand <- plot_df[plot_df$forced | plot_df$direction %in% c("Up", "Down") |
                      plot_df$direction == "point", , drop = FALSE]
    cand <- cand[order(-as.numeric(cand$forced), -abs(cand$eff)), , drop = FALSE]
    if (label_top > 0) cand <- head(cand, max(label_top, sum(cand$forced)))
    cand <- cand[!is.na(cand$label), , drop = FALSE]
    if (nrow(cand) > 0) {
      lbl <- substr(cand$label, 1L, label_width)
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

#' Heatmap of up/down DMR methylation across the two samples
#'
#' One row per DMR region, two columns (experimental then control), tile fill
#' = modified fraction with a diverging red-white-blue ramp. Rows are grouped
#' into an up block above a down block (dmr_test() \code{group} column), each
#' sorted by effect size so the ramp runs top-to-bottom.
#'
#' @param dmr_data A \code{dmr_test()} long table (or any table with
#'   \code{group}/\code{seg_id}/\code{seg_name} and the two fraction columns).
#' @param mod Modification to show; NULL uses the first row's mod (a mixed
#'   table stops - the two fractions are per-mod values).
#' @param exper_col,control_col Columns holding the experimental/control
#'   methylation fractions (defaults \code{frac1}/\code{frac2}).
#' @param meth_colors Diverging ramp: low, middle, high methylation.
#' @param meth_range Fill scale limits for \code{scale = "none"} (default
#'   the full 0-1). Ignored under \code{scale = "row"}, which uses a
#'   symmetric z-score range around 0.
#' @param scale Row standardisation: \code{"row"} (default) z-scores each
#'   row across the exper/control columns so small-but-consistent contrasts
#'   read as loudly as large ones; \code{"none"} plots the raw modified
#'   fractions on \code{meth_range}.
#' @param meth_alpha Tile transparency (default 0.5).
#' @param group_show Which \code{group} classes to draw, in display order
#'   (default up block above down block). A table without a \code{group}
#'   column draws every row as one block.
#' @param show_labels Label rows with \code{seg_name}/\code{seg_id}; rows
#'   beyond 80 fall back to an unlabelled axis (too dense to read).
#' @param dmr_labels Character vector of \code{seg_name}/\code{seg_id} values
#'   to label explicitly (default NULL = the automatic axis). When given,
#'   ONLY matching rows are labelled - every other row renders blank - and
#'   the 80-row label budget is waived, so a handful of regions can be read
#'   out of a tall table. Entries matching nothing are reported with a
#'   warning; needs \code{show_labels = TRUE} (the default).
#' @param theme Theme name resolved by [resolve_theme_choice()].
#' @param width,height Figure size in inches; \code{height} is a floor - the
#'   figure grows past it when there are many rows.
#' @return A ggplot object with attributes \code{width} and \code{height}.
#' @seealso [dmr_test()], [plot_dmr_volcano()], [plot_meth_heatmap()] for the
#'   run_segmeth() per-interval matrix.
#' @export
plot_dmr_heatmap <- function(dmr_data,
                             mod = NULL,
                             exper_col = "frac1", control_col = "frac2",
                             meth_colors = c("#E64B35FF", "#FFFFFF",
                                             "#4DBBD5FF"),
                             meth_range = c(0, 1),
                             meth_alpha = 0.5,
                             scale = c("row", "none"),
                             group_show = c("up", "down"),
                             show_labels = TRUE,
                             dmr_labels = NULL,
                             theme = "bw",
                             width = 8, height = 7) {
  scale <- match.arg(scale)
  if (!is.data.frame(dmr_data) || nrow(dmr_data) == 0L) {
    stop("dmr_data must be a non-empty DMR result data.frame")
  }
  df <- as.data.frame(dmr_data)
  need <- c("seg_id", exper_col, control_col)
  miss <- setdiff(need, names(df))
  if (length(miss) > 0L) {
    stop("dmr_data is missing column(s): ", paste(miss, collapse = ", "))
  }
  if (length(meth_colors) != 3L) {
    stop("meth_colors must hold exactly three colours (low/mid/high)")
  }
  if (is.null(mod) && "mod" %in% names(df)) mod <- df$mod[1]
  if (!is.null(mod) && "mod" %in% names(df)) {
    df <- df[tolower(df$mod) == tolower(mod), , drop = FALSE]
    if (nrow(df) == 0L) stop("no rows match mod = '", mod, "'")
  }

  # Row filter + display order: group blocks in group_show order, effect
  # size descending inside each block so the colour ramp reads top-down.
  has_group <- "group" %in% names(df)
  if (has_group) {
    requested <- group_show
    group_show <- intersect(group_show, unique(stats::na.omit(df$group)))
    if (length(group_show) == 0L) {
      stop("no rows match group_show = ",
           paste(requested, collapse = ", "))
    }
    df <- df[!is.na(df$group) & df$group %in% group_show, , drop = FALSE]
    eff_col <- if ("log2or" %in% names(df)) "log2or" else
      if ("log2frac" %in% names(df)) "log2frac" else "diff_frac"
    eff <- as.numeric(df[[eff_col]])
    ord <- unlist(lapply(group_show, function(g) {
      idx <- which(df$group == g)
      idx[order(-eff[idx], na.last = TRUE)]
    }))
    df <- df[ord, , drop = FALSE]
  }

  n <- nrow(df)
  label <- if ("seg_name" %in% names(df) && !all(is.na(df$seg_name))) {
    as.character(df$seg_name)
  } else as.character(df$seg_id)
  label <- substr(label, 1L, 40)

  # Manual label picking (gxh req 26-11-30): dmr_labels selects rows by
  # seg_name/seg_id; the other rows label blank and the 80-row budget is
  # waived so a few names can be read out of a tall table.
  label_pick <- NULL
  if (!is.null(dmr_labels)) {
    hit <- !is.na(match(as.character(df$seg_name), dmr_labels)) |
      !is.na(match(as.character(df$seg_id), dmr_labels))
    if (any(hit)) {
      miss <- setdiff(dmr_labels, unique(c(as.character(df$seg_name),
                                           as.character(df$seg_id))))
      if (length(miss) > 0L) {
        warning("dmr_labels: ", length(miss), " entr",
                if (length(miss) == 1L) "y" else "ies",
                " match no row (", paste(head(miss, 5), collapse = ", "),
                ")", call. = FALSE)
      }
      label_pick <- ifelse(hit, label, NA_character_)
    } else {
      warning("dmr_labels: no entry matches seg_name/seg_id - ",
              "keeping the automatic axis", call. = FALSE)
    }
  }

  s1 <- attr(dmr_data, "sample1"); s2 <- attr(dmr_data, "sample2")
  key_labels <- c(
    exper   = if (!is.null(s1) && !anyNA(s1)) s1 else exper_col,
    control = if (!is.null(s2) && !anyNA(s2)) s2 else control_col
  )
  v1 <- as.numeric(df[[exper_col]])
  v2 <- as.numeric(df[[control_col]])
  if (scale == "row") {
    # Row z-score across the two columns (sample sd, n = 2). sd == 0 or a
    # missing side maps to NA so the row reads as missing, not as contrast.
    rmean <- rowMeans(cbind(v1, v2))
    rsd <- sqrt((v1 - rmean)^2 + (v2 - rmean)^2)
    z1 <- ifelse(is.na(rsd) | rsd == 0, NA_real_, (v1 - rmean) / rsd)
    z2 <- ifelse(is.na(rsd) | rsd == 0, NA_real_, (v2 - rmean) / rsd)
    fill_values <- list(exper = z1, control = z2)
    lim <- suppressWarnings(max(abs(c(z1, z2)), na.rm = TRUE))
    if (!is.finite(lim) || lim == 0) lim <- 1
    fill_range <- c(-lim, lim)
    fill_mid <- 0
    fill_name <- "Row\nz-score"
  } else {
    fill_values <- list(exper = v1, control = v2)
    fill_range <- meth_range
    fill_mid <- mean(meth_range)
    fill_name <- "Modified\nfraction"
  }
  long <- rbind(
    data.frame(row = seq_len(n), key = "exper",
               value = fill_values$exper, stringsAsFactors = FALSE),
    data.frame(row = seq_len(n), key = "control",
               value = fill_values$control, stringsAsFactors = FALSE)
  )
  # y as per-row ids (labels may repeat); axis text resolves through the
  # label vector, so duplicate seg_names never collapse rows.
  long$row_id <- factor(long$row, levels = seq_len(n))
  long$key <- factor(key_labels[long$key], levels = unname(key_labels))
  if (has_group) {
    long$group <- factor(df$group[long$row], levels = group_show)
  }

  label <- if (!is.null(label_pick)) label_pick else label
  label_rows <- show_labels && (!is.null(label_pick) || n <= 80L)
  height <- max(height, 1.6 + 0.045 * n)

  base_theme <- resolve_theme_choice(theme, base_size = 11)
  # No grey behind/beside the tiles regardless of theme: the review flagged
  # the grey92 facet strip and panel fill as unremovable through theme()
  # (theme functions don't define strip.background, so what the plot bakes
  # in wins). Blank them here instead.
  base_theme <- base_theme +
    ggplot2::theme(axis.line = ggplot2::element_blank(),
                   panel.background = ggplot2::element_blank(),
                   panel.grid = ggplot2::element_blank())
  if (!label_rows) {
    base_theme <- base_theme +
      ggplot2::theme(axis.text.y = ggplot2::element_blank(),
                     axis.ticks.y = ggplot2::element_blank())
    if (show_labels && is.null(label_pick)) {
      message("plot_dmr_heatmap: ", n, " rows exceed the 80-row label ",
              "budget; drawing an unlabelled axis (use dmr_labels = to ",
              "pick rows explicitly)")
    }
  }

  p <- ggplot2::ggplot(long,
                       ggplot2::aes(x = .data$key, y = .data$row_id,
                                    fill = .data$value)) +
    ggplot2::geom_tile(alpha = meth_alpha, color = "white", linewidth = 0.2) +
    ggplot2::scale_fill_gradient2(
      low = meth_colors[1], mid = meth_colors[2], high = meth_colors[3],
      midpoint = fill_mid, limits = fill_range,
      na.value = "#F3F4F6",
      name = fill_name) +
    ggplot2::scale_x_discrete(position = "top") +
    ggplot2::scale_y_discrete(
      labels = function(b) label[as.integer(as.character(b))]) +
    ggplot2::labs(x = NULL, y = NULL,
                  title = paste(c("DMR methylation",
                                  if (!is.null(mod) &&
                                      "mod" %in% names(df) &&
                                      length(unique(df$mod)) == 1L) mod),
                                collapse = " - ")) +
    base_theme

  if (has_group) {
    p <- p + ggplot2::facet_grid(group ~ ., scales = "free_y",
                                 space = "free_y") +
      ggplot2::theme(strip.background = ggplot2::element_blank())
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
