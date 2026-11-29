# ==========================================================================
# QC: shared data preparation, sample scale and theme dispatch
# ==========================================================================

# Combine several per-call data.frames (as returned by read_mod_bam() /
# read_rna_bam()/read_ct_bam()) into one for multi-sample QC plots. Each
# frame gains a `sample` column from its name; frames passed positionally
# are labelled Sample1..SampleN. One loader for the QC family: everything
# downstream just splits on `sample` when the column is present.

#' Combine per-call data.frames for multi-sample QC plots
#'
#' Stacks several mod-call data.frames (as returned by read_mod_bam() and
#' friends) into one with a `sample` factor column; every QC plot function
#' switches to per-sample comparison when that column carries more than one
#' level.
#'
#' @param ... One or more mod-call data.frames (named arguments give sample
#'   names); a single unnamed list may be passed instead
#' @param samples Optional character vector of sample names overriding the
#'   argument names
#' @return A single data.frame with an extra `sample` factor column; columns
#'   are unioned across inputs
#' @examples
#' \dontrun{
#' comb <- combine_mod_data(NC = read_mod_bam(bam1), Treat1 = read_mod_bam(bam2))
#' plot_mod_frequency(comb, sample = "facet")
#' }
#' @export
combine_mod_data <- function(..., samples = NULL) {
  dots <- list(...)
  if (length(dots) == 1L && is.list(dots[[1]]) && !is.data.frame(dots[[1]])) {
    dots <- dots[[1]]
  }
  dots <- dots[!vapply(dots, is.null, logical(1))]
  if (length(dots) == 0) stop("combine_mod_data(): no input data.frames")
  is_df <- vapply(dots, is.data.frame, logical(1))
  if (!all(is_df)) stop("combine_mod_data(): all inputs must be data.frames")

  nm <- names(dots) %||% character(0)
  if (length(nm) < length(dots)) {
    nm <- c(nm, rep("", length(dots) - length(nm)))
  }
  if (!is.null(samples)) {
    if (length(samples) != length(dots)) {
      stop("combine_mod_data(): samples length (", length(samples),
           ") != number of inputs (", length(dots), ")")
    }
    nm <- as.character(samples)
  }
  blank <- !nzchar(nm)
  if (any(blank)) nm[blank] <- paste0("Sample", which(blank))
  if (anyDuplicated(nm)) {
    stop("combine_mod_data(): duplicate sample names: ",
         paste(unique(nm[duplicated(nm)]), collapse = ", "))
  }

  out <- lapply(seq_along(dots), function(i) {
    d <- as.data.frame(dots[[i]])
    d$sample <- nm[i]
    d
  })
  # different readers may carry different column sets -- union them so rbind()
  # cannot silently drop or reorder anything
  cols <- unique(unlist(lapply(out, names)))
  out <- lapply(out, function(d) {
    for (m in setdiff(cols, names(d))) d[[m]] <- NA
    d[cols]
  })
  combined <- do.call(rbind, out)
  combined$sample <- factor(combined$sample, levels = nm)
  combined
}

# QC sample display labels: rename the `sample` factor levels in place (the
# legend/facet strips follow the levels), leaving the data untouched. NULL or
# a length-0 vector keeps the existing levels; a named vector maps BY LEVEL
# (qc_sample_colors convention) so partial renames are safe; an unnamed vector
# must cover every level in display order.
qc_apply_sample_labels <- function(df, sample_labels = NULL) {
  if (!("sample" %in% names(df))) return(df)
  lv <- levels(df$sample)
  if (is.null(sample_labels) || length(sample_labels) == 0L) return(df)
  if (!is.null(names(sample_labels))) {
    hit <- intersect(names(sample_labels), lv)
    if (length(hit)) {
      lv[match(hit, lv)] <- sample_labels[hit]
    }
  } else {
    if (length(sample_labels) != length(lv)) {
      stop("sample_labels length (", length(sample_labels),
           ") differs from the number of samples (", length(lv), ")")
    }
    lv <- as.character(sample_labels)
  }
  if (anyDuplicated(lv)) {
    stop("sample_labels produce duplicate names: ",
         paste(unique(lv[duplicated(lv)]), collapse = ", "))
  }
  levels(df$sample) <- lv
  df
}

# Named sample-colour vector shared by the multi-sample QC plots, or NULL
# when there is nothing to map (no `sample` column / a single sample -- the
# plot keeps its mod colours). Several samples map onto palette_colors() BY
# NAME: positional matching scrambles user-supplied vectors (same trap as
# the bigwig track colours).
qc_sample_colors <- function(df, sample_colors = NULL) {
  if (!("sample" %in% names(df))) return(NULL)
  s <- sort(unique(as.character(df$sample)))
  if (length(s) <= 1) return(NULL)
  cols <- sample_colors %||% palette_colors("Set1", length(s))
  if (!is.null(names(cols))) {
    missing <- setdiff(s, names(cols))
    if (length(missing)) {
      stop("sample_colors is named but misses levels: ",
           paste(missing, collapse = ", "))
    }
    cols <- cols[s]
  } else if (length(cols) < length(s)) {
    stop("sample_colors too short: ", length(cols), " for ", length(s),
         " samples")
  }
  names(cols) <- s
  cols
}

# QC theme dispatch. classic is forced onto a panel.border here (theme_classic
# strips it; the repo convention is a dark border on every panel) so each QC
# plot reads as a framed box; bw/minimal/... keep their own look.
qc_theme <- function(theme = "classic", base_size = 11) {
  if (!is.character(theme) || length(theme) != 1L || is.na(theme) ||
      !nzchar(theme)) {
    stop("theme must be a single theme name")
  }
  base <- switch(theme,
    classic  = ggplot2::theme_classic(base_size = base_size),
    bw       = ggplot2::theme_bw(base_size = base_size),
    minimal  = ggplot2::theme_minimal(base_size = base_size),
    gray     = ggplot2::theme_gray(base_size = base_size),
    dark     = ggplot2::theme_dark(base_size = base_size),
    light    = ggplot2::theme_light(base_size = base_size),
    void     = ggplot2::theme_void(base_size = base_size),
    nanopre  = theme_ggmod("nanopre", base_size = base_size),
    track    = theme_ggmod("track", base_size = base_size),
    chrom    = theme_ggmod("chrom", base_size = base_size),
    stop("Unknown theme '", theme, "'. Valid: classic, bw, minimal, gray, ",
         "dark, light, void, nanopre, track, chrom")
  )
  if (identical(theme, "classic")) {
    # theme_classic adds axis.line.y -- with a border drawn too the frame
    # doubles up along the left edge; border replaces the axis line entirely.
    base <- base + ggplot2::theme(
      panel.border = ggplot2::element_rect(
        color = "black", fill = NA, linewidth = 0.4
      ),
      axis.line = ggplot2::element_blank()
    )
  }
  base
}

# colour-half of the merged sample legend (fill half added by the caller)
sample_scale_color <- function(sample_cols) {
  ggplot2::scale_color_manual(values = sample_cols, name = "Sample")
}

# Resolve the `calls_show` argument shared by the frequency/composition QC
# plots: which `call` classes the figure counts. A length-2 vector selects an
# explicit pair, c("all") keeps every class present. The ambiguous class only
# exists when the reader kept it (keep_ambiguous = TRUE) -- otherwise the
# figure still draws modified/canonical and the warning says why it is missing.
qc_resolve_calls <- function(calls_show, have) {
  if (is.null(calls_show) || !length(calls_show)) calls_show <- "modified"
  valid <- c("all", "modified", "canonical", "ambiguous")
  # match.arg(several.ok) silently drops unknown entries -- an explicit class
  # the data cannot have must warn instead
  unknown <- setdiff(calls_show, valid)
  if (length(unknown)) {
    stop("Unknown call class(es): ", paste(unknown, collapse = ", "),
         " -- valid: ", paste(valid[-1], collapse = ", "))
  }
  calls_show <- match.arg(calls_show, valid, several.ok = TRUE)
  # "all" means everything the data carries -- no warning; an EXPLICIT class
  # the reader dropped (ambiguous without keep_ambiguous = TRUE) warns
  if (length(calls_show) == 1L && calls_show == "all") {
    keep <- intersect(c("modified", "canonical", "ambiguous"), have)
  } else {
    missing <- setdiff(calls_show, have)
    if (length(missing)) {
      warning("call class(es) not in the data: ",
              paste(missing, collapse = ", "),
              " -- read with keep_ambiguous = TRUE to retain ambiguous calls")
    }
    keep <- intersect(calls_show, have)
  }
  if (!length(keep)) {
    stop("No calls left after filtering: the data has none of ",
         paste(calls_show, collapse = ", "))
  }
  keep
}

# y-axis title of the frequency bars follows the counted classes: canonical
# and ambiguous calls are not modifications, so one selected class names
# itself and several classes count every call alike.
qc_calls_ylabel <- function(keep) {
  if (length(keep) > 1L) return("Call sites")
  switch(keep[[1]],
         modified  = "Modification sites",
         canonical = "Canonical sites",
         ambiguous = "Ambiguous sites",
         "Call sites")
}

# Fill/colour scale for the call-class dimension: one grey family (modified
# darkest), shared by the frequency bars and the composition donut ring so
# both figures read the same classes the same way.
qc_call_colors <- function(calls) {
  palette <- c(modified = "#E41A1C", canonical = "#377EB8",
               ambiguous = "#999999")
  palette[calls]
}

# Shared QC opacity knob: one number in [0, 1], 1 = opaque (the historical
# look). Each layer multiplies its designed default by it, so the intended
# relative transparency (density area vs line vs points) survives shading.
qc_check_alpha <- function(sample_alpha) {
  if (!is.numeric(sample_alpha) || length(sample_alpha) != 1L ||
      is.na(sample_alpha) || sample_alpha < 0 || sample_alpha > 1) {
    stop("sample_alpha must be a single number in [0, 1]")
  }
  sample_alpha
}

# RNA/DNA display names. read_rna_bam() already names ambiguous letter codes
# m6A/m5C, but RNA data read through read_mod_bam() (or older frames) carries
# the DNA names 6mA/5mC -- RNA_mode = TRUE renames them so RNA figures never
# label a modification with the DNA convention. Unambiguous names pass through.
qc_rename_mods <- function(mods, RNA_mode = FALSE) {
  if (!isTRUE(RNA_mode)) return(mods)
  rename <- c(`6mA` = "m6A", `5mC` = "m5C")
  hit <- rename[as.character(mods)]
  ifelse(is.na(hit), as.character(mods), unname(hit))
}

# QC entry validation: fail at the boundary with a named list of what is
# missing instead of an obscure stats::aggregate() error two layers deep.
qc_check_columns <- function(df, needed, what = "mod_data") {
  miss <- setdiff(needed, names(df))
  if (length(miss)) {
    stop(what, " is missing required column(s): ",
         paste(miss, collapse = ", "))
  }
  invisible(TRUE)
}

# Mod colour palette including the RNA aliases (m6A/m5C share their DNA
# counterparts' colours): MOD_COLORS alone has no m6A/m5C entries, so
# RNA-named factors would all fall back to grey.
qc_mod_palette <- function() {
  c(MOD_COLORS,
    `m6A` = MOD_COLORS[["6mA"]],
    `m5C` = MOD_COLORS[["5mC"]])
}

# Per-mod colours for the composition donut: mod_colors overrides the
# registry palette, unmapped mods fall back to grey.
qc_mod_colors <- function(mods, mod_colors = NULL) {
  cols <- (qc_check_mod_colors(mod_colors) %||% qc_mod_palette())[mods]
  cols[is.na(cols)] <- "#999999"
  unname(cols)
}

# Assign every call to one of the named genomic regions ("chr:start-end",
# names become the display labels). Grouping the frequency bars by REGION
# instead of chromosome is the only way two regions on one chromosome stay
# comparable -- a chromosome merge silently pools them. Calls outside every
# region are dropped with a warning rather than silently inflating nothing.
qc_region_assign <- function(df, regions) {
  if (is.null(regions) || !length(regions)) {
    if (!("region" %in% names(df))) {
      stop("group_by = \"region\" needs named regions (regions = c(Label = ",
           "\"chr:start-end\", ...)) or a `region` column in mod_data")
    }
    return(as.character(df$region))
  }
  bounds <- parse_region_bounds(as.character(regions))
  labels <- if (!is.null(names(regions)) && all(nzchar(names(regions)))) {
    as.character(names(regions))
  } else {
    sprintf("Region%d", seq_len(nrow(bounds)))
  }
  if (length(labels) != nrow(bounds)) {
    stop("regions labels (", length(labels), ") != regions (",
         nrow(bounds), ")")
  }
  out <- rep(NA_character_, nrow(df))
  chr <- as.character(df$chr)
  pos <- as.numeric(df$pos)
  for (i in seq_len(nrow(bounds))) {
    hit <- is.na(out) & chr == bounds$chr[i] &
      pos >= bounds$start[i] & pos <= bounds$end[i]
    out[hit] <- labels[i]
  }
  out
}

# Validate a named mod -> colour vector for the composition donut: names are
# mod names, values must parse as R colours. NULL/empty keeps the registry
# palette (MOD_COLORS).
qc_check_mod_colors <- function(mod_colors) {
  if (is.null(mod_colors) || !length(mod_colors)) return(NULL)
  if (is.null(names(mod_colors)) || !all(nzchar(names(mod_colors)))) {
    stop("mod_colors must be a named colour vector (names = mod names)")
  }
  bad <- vapply(mod_colors, function(cl) {
    tryCatch({ grDevices::col2rgb(cl); FALSE }, error = function(e) TRUE)
  }, logical(1))
  if (any(bad)) {
    stop("mod_colors: not a valid colour: ",
         paste(unique(mod_colors[bad]), collapse = ", "))
  }
  mod_colors
}

# Mod display order for the composition donuts: an explicit mod_colors names
# the order, otherwise the overall abundance ranking. Character in, so the
# (mod, class) segment keys can look up their mod prefix's order too.
qc_mod_order <- function(mods, mod_colors = NULL) {
  if (!is.null(qc_check_mod_colors(mod_colors))) {
    ord <- intersect(names(mod_colors), as.character(mods))
    if (length(ord)) return(ord)
  }
  names(sort(table(mods), decreasing = TRUE))
}

# Push labels that would collide along the circumference apart. Each pass
# clamps the highest label to `hi`, pushes earlier ones `gap` below their
# upper neighbour, then re-lifts any crushed `gap` above their lower one.
# Only the ceiling matters: labels just clockwise of 12 o'clock (y near 0)
# extend AWAY from the seam, while labels just counterclockwise of it (y
# near 1) must stay under `hi` -- coord_polar has no theta expansion, so
# anything past 1 falls off the circle and clips at 12 o'clock. A `lo`
# clamp would swap label order across the two seam sides.
qc_declutter <- function(y, gap = 0.035, hi = 0.94) {
  n <- length(y)
  if (!n) return(y)
  o <- order(y)
  v <- y[o]
  if (n > 1L) {
    for (iter in 1:20) {
      changed <- FALSE
      if (v[n] > hi) { v[n] <- hi; changed <- TRUE }
      for (i in (n - 1L):1) {
        if (v[i] > v[i + 1] - gap) { v[i] <- v[i + 1] - gap; changed <- TRUE }
      }
      for (i in 2:n) {
        if (v[i] < v[i - 1] + gap) { v[i] <- v[i - 1] + gap; changed <- TRUE }
      }
      if (!changed) break
    }
  } else v[1] <- min(v[1], hi)
  y[o] <- v
  y
}

# Thin-segment labels: a leader from the segment's rim midpoint angling out
# to the decluttered label row, then the percentage at two decimals. The
# label moves along the circumference (never radially -- labels crowding at
# 12 o'clock sit 2 degrees apart and only angular separation gives their
# text room). hjust follows the anchor's half of the circle: left-half
# anchors right-align their text so it grows AWAY from the disc -- growing
# toward the disc runs into the leader's own bow
qc_outside_layers <- function(outside, color = "#111111", size = 3.1) {
  outside$hjust <- ifelse(outside$label_y > 0.5, 1, 0)
  list(
    geom_segment(
      data = outside,
      aes(x = 4.02, y = label_pos, xend = 4.12, yend = label_pos),
      color = color, linewidth = 0.4
    ),
    geom_segment(
      data = outside,
      aes(x = 4.12, y = label_pos, xend = 4.12, yend = label_y),
      color = color, linewidth = 0.4
    ),
    geom_text(
      data = outside,
      aes(x = 4.2, y = label_y, label = pct, hjust = hjust),
      size = size, color = color
    )
  )
}

# Radial window of the composition chart: a donut hole spans 45% of the
# disc radius (r0 = 3 -> window at (3 - 0.45*4)/(1 - 0.45)), a pie starts at
# the centre point so the disc is solid (an inner-padded window would render
# as a fake hole). Rim margin to 5.0 leaves headroom for the outside labels
# so they never clip at the panel edge.
qc_comp_xlim <- function(chart_type) {
  if (chart_type == "donut") c((3 - 0.45 * 4) / 0.55, 5) else c(0, 5)
}

#' Plot modification frequency per chromosome
#'
#' By default the bars count modified calls only (the historical per-mod
#' figure). With several call classes selected via `calls_show`, each
#' chromosome gets one side-by-side bar per class (red = modified, blue =
#' canonical, grey = ambiguous) and per-sample data facets one panel per
#' sample.
#'
#' @param mod_data data.frame from read_mod_bam(); with several samples
#'   (combine_mod_data()) bars are dodged per sample, or stacked per sample
#'   when `sample_position = "fill"`-style comparison is preferred
#' @param calls_show Which `call` classes to count: "modified" (default -- the
#'   historical per-mod figure), "all" (every class present, ambiguous
#'   included only when the reader kept it), or an explicit subset such as
#'   c("modified", "canonical") / "ambiguous". Requesting a class the reader
#'   dropped warns (ambiguous needs `read_mod_bam(keep_ambiguous = TRUE)`);
#'   selecting exactly one keeps the per-mod figure, two or more switch to
#'   per-class dodged bars
#' @param sample_alpha Overall layer opacity in [0, 1] (default 1 = opaque);
#'   shared by every QC plot
#' @param sample_labels Sample display names, replacing the `sample` factor
#'   levels in the legend/strips: a named vector maps by level (partial
#'   renames safe), an unnamed vector must cover every sample in order
#' @param sample_colors Named colour vector for the `sample` levels (default:
#'   `palette_colors("Set1", n)`; matched against the RENAMED levels when
#'   `sample_labels` is given); single-sample data ignores it
#' @param top_n Number of top chromosomes (or regions under
#'   `group_by = "region"`) to show
#' @param group_by What the x axis groups: `"chrom"` (default -- one bar
#'   group per chromosome) or `"region"` (one bar group per named genomic
#'   region; the only way two regions on the same chromosome stay comparable,
#'   a chromosome merge silently pools them)
#' @param regions Named region strings used when `group_by = "region"`, e.g.
#'   `c(gapdh = "chr7:73600000-73760000", tubulin = "chr12:53000000-53200000")`;
#'   labels may also come from a `region` column already present in
#'   `mod_data` (then `regions` stays NULL). Calls outside every region are
#'   dropped with a warning
#' @param sample When the data carries multiple samples (`sample` column):
#'   `"dodge"` groups bars side by side, `"stack"` stacks them, `"facet"`
#'   facets one panel per sample, `NULL` (single-sample data) ignores it
#' @param RNA_mode If TRUE, DNA-ambiguous mod names (`6mA`/`5mC`) display
#'   under their RNA names (`m6A`/`m5C`); unambiguous names are unchanged
#' @param theme Theme name: classic (default, framed), bw, minimal, gray,
#'   dark, light, void, nanopre, track, chrom
#' @return A ggplot object
#' @export
#' @param ... Deprecated RNA-family spellings (`rna_mode` etc.) still arrive
#'   here and redirect to the capitalised name with a warning; anything else
#'   is reported as an unknown argument.
plot_mod_frequency <- function(mod_data, calls_show = "modified",
                               top_n = NULL,
                               group_by = c("chrom", "region"),
                               regions = NULL,
                               sample = c("dodge", "stack", "facet", NULL),
                               sample_labels = NULL, sample_colors = NULL,
                               sample_alpha = 1, theme = "classic",
                               RNA_mode = FALSE, ...) {
  # RNA-family rename redirect (gxh 26-11-29): the old lower-case spellings
  # keep resolving through `...` with a deprecation warning.
  dots_rna <- list(...)
  dots_rna <- dots_rna[!vapply(dots_rna, is.null, logical(1))]
  rna_renamed <- c(rna_mode = "RNA_mode")
  rna_old <- intersect(names(dots_rna), names(rna_renamed))
  for (nm in rna_old)
    warning("`", nm, "` is deprecated; use `", rna_renamed[[nm]], "`.",
            call. = FALSE)
  if (length(rna_old) && !"RNA_mode" %in% names(match.call())[-1])
    RNA_mode <- dots_rna[[rna_old[1L]]]
  dots_rna[rna_old] <- NULL
  if (length(dots_rna))
    warning("Ignoring unknown plot_mod_frequency argument(s): ",
            paste(names(dots_rna), collapse = ", "), call. = FALSE)

  group_by <- match.arg(group_by)
  sample <- match.arg(sample)
  alpha <- qc_check_alpha(sample_alpha)
  df <- as.data.frame(mod_data)
  df <- qc_apply_sample_labels(df, sample_labels)
  df$mod_name <- qc_rename_mods(df$mod_name, RNA_mode)
  qc_check_columns(df, c("chr", "call", "mod_name"))

  keep <- qc_resolve_calls(calls_show, unique(as.character(df$call)))
  df <- df[df$call %in% keep, , drop = FALSE]

  if (group_by == "region") {
    # one pass: assignment and the filter that drops out-of-region calls
    # must use the same vector, or the factor and the bars desync
    reg <- qc_region_assign(df, regions)
    if (anyNA(reg)) {
      warning("dropped ", sum(is.na(reg)),
              " call(s) outside every region")
    }
    df <- df[!is.na(reg), , drop = FALSE]
    df$chr <- factor(reg[!is.na(reg)], levels = unique(reg[!is.na(reg)]))
    x_lab <- "Region"
  } else {
    if (!is.null(top_n)) {
      chr_counts <- sort(table(df$chr), decreasing = TRUE)
      top_chrs <- names(chr_counts)[seq_len(min(top_n, length(chr_counts)))]
      df <- df[df$chr %in% top_chrs, ]
    }
    df$chr <- chrom_factor(df$chr)
    x_lab <- "Chromosome"
  }
  df$mod_name <- factor(df$mod_name,
    levels = intersect(names(qc_mod_palette()), unique(df$mod_name))
  )

  by_call <- length(keep) > 1L
  mod_colors <- qc_mod_palette()[levels(df$mod_name)]
  has_sample <- "sample" %in% names(df) && length(unique(df$sample)) > 1
  if (!has_sample) sample <- NULL
  sample_cols <- qc_sample_colors(df, sample_colors)

  if (by_call) {
    # class split: one DODGED bar per call class (modified/canonical/...),
    # the mod dimension moves to the x axis -- several mods x several classes
    # dodge side by side per chromosome, sample comparison stays in `sample`
    df$call <- factor(as.character(df$call), levels = keep)
    p <- ggplot(df, aes(x = chr, fill = call)) +
      geom_bar(position = ggplot2::position_dodge2(preserve = "single"),
               width = 0.7, color = NA, alpha = alpha)
    # sample-aware facets only when the data carries the column -- single-sample
    # frames have no `sample` and a ~sample facet aborts in ggplot_build
    if (!is.null(sample)) p <- p + facet_wrap(~sample)
    # a single explicit class fills the whole plot -- say which one, "Call"
    # alone describes a split the bars don't make
    p <- p + scale_fill_manual(values = qc_call_colors(keep),
                               name = if (by_call) "Call" else
                                 sprintf("Call (%s)", keep[1]))
  } else if (identical(sample, "facet")) {
    p <- ggplot(df, aes(x = chr, fill = mod_name)) +
      geom_bar(position = "stack", width = 0.7, color = NA, alpha = alpha) +
      facet_wrap(~sample) +
      scale_fill_manual(values = mod_colors, name = "Modification")
  } else if (!is.null(sample)) {
    # per-sample COLOUR (Set1), not alpha shading -- three opacities of one hue
    # are indistinguishable and a grey legend key matches nothing on the bars;
    # the mod dimension moves to facet panels so both stay readable
    p <- ggplot(df, aes(x = chr, fill = sample)) +
      geom_bar(position = sample, width = 0.7, color = NA, alpha = alpha) +
      facet_wrap(~mod_name) +
      scale_fill_manual(values = sample_cols, name = "Sample")
  } else {
    p <- ggplot(df, aes(x = chr, fill = mod_name)) +
      geom_bar(position = "stack", width = 0.7, color = NA, alpha = alpha) +
      scale_fill_manual(values = mod_colors, name = "Modification")
  }

  p <- p + labs(x = x_lab, y = qc_calls_ylabel(keep)) +
    scale_y_continuous(labels = function(x) format(x, big.mark = ",",
                                                   scientific = FALSE)) +
    qc_theme(theme) + ggplot2::theme(legend.position = "bottom")
  p
}


#' Plot modification probability distributions
#'
#' Smooth probability-bin percentages, using a Gaussian smoother with a
#' bandwidth of one bin followed by shape-preserving cubic interpolation.
#' The y axis is the approximate percentage of calls per `prob_binwidth`
#' (default 0.02), rather than probability density. Smoothing preserves the
#' total binned percentage within each sample/modification, stays nonnegative,
#' and is restricted to [0, 1]. Peaks may be lower than the raw bin counts.
#'
#' @param mod_data data.frame from read_mod_bam(); with several samples
#'   (combine_mod_data()) each sample draws its own curve, coloured by
#'   `sample_colors` (facet columns stay per-modification)
#' @param separate If TRUE, use separate facets per modification type
#' @param sample_labels Sample display names, replacing the `sample` factor
#'   levels in the legend/strips: a named vector maps by level (partial
#'   renames safe), an unnamed vector must cover every sample in order
#' @param sample_colors Named colour vector for the `sample` levels (default:
#'   `palette_colors("Set1", n)`; matched against the RENAMED levels when
#'   `sample_labels` is given); single-sample data keeps the mod colours
#' @param sample_alpha Overall layer opacity in [0, 1] (default 1 = opaque);
#'   scales the area fill's built-in 0.3 shading, the outline stays opaque
#' @param prob_binwidth Probability bin width for the percentage histogram
#'   (default: 0.02, i.e. 50 bins over [0, 1])
#' @param meth_thresh Modified base probability threshold used when the data
#'   was read (default: 0.8, matching read_mod_bam()); marks the modified
#'   cutoff with a dashed line
#' @param can_thresh Canonical base probability threshold used when the data
#'   was read (default: 0.8, matching read_mod_bam()); marks the canonical
#'   cutoff at `1 - can_thresh` with a dashed line
#' @param RNA_mode If TRUE, DNA-ambiguous mod names (`6mA`/`5mC`) display
#'   under their RNA names (`m6A`/`m5C`); unambiguous names are unchanged
#' @param theme Theme name: classic (default, framed), bw, minimal, gray,
#'   dark, light, void, nanopre, track, chrom
#' @return A ggplot object
#' @export
#' @param ... Deprecated RNA-family spellings (`rna_mode` etc.) still arrive
#'   here and redirect to the capitalised name with a warning; anything else
#'   is reported as an unknown argument.
plot_mod_density <- function(mod_data, separate = TRUE,
                             sample_labels = NULL, sample_colors = NULL,
                             sample_alpha = 1, prob_binwidth = 0.02,
                             meth_thresh = 0.8, can_thresh = 0.8,
                             theme = "classic", RNA_mode = FALSE, ...) {
  # RNA-family rename redirect (gxh 26-11-29): the old lower-case spellings
  # keep resolving through `...` with a deprecation warning.
  dots_rna <- list(...)
  dots_rna <- dots_rna[!vapply(dots_rna, is.null, logical(1))]
  rna_renamed <- c(rna_mode = "RNA_mode")
  rna_old <- intersect(names(dots_rna), names(rna_renamed))
  for (nm in rna_old)
    warning("`", nm, "` is deprecated; use `", rna_renamed[[nm]], "`.",
            call. = FALSE)
  if (length(rna_old) && !"RNA_mode" %in% names(match.call())[-1])
    RNA_mode <- dots_rna[[rna_old[1L]]]
  dots_rna[rna_old] <- NULL
  if (length(dots_rna))
    warning("Ignoring unknown plot_mod_density argument(s): ",
            paste(names(dots_rna), collapse = ", "), call. = FALSE)

  alpha <- qc_check_alpha(sample_alpha)
  df <- as.data.frame(mod_data)
  df <- qc_apply_sample_labels(df, sample_labels)
  df$mod_name <- qc_rename_mods(df$mod_name, RNA_mode)
  qc_check_columns(df, c("probability", "mod_name"))
  df$mod_name <- factor(df$mod_name,
    levels = intersect(names(qc_mod_palette()), unique(df$mod_name))
  )

  mod_colors <- qc_mod_palette()[levels(df$mod_name)]
  sample_cols <- qc_sample_colors(df, sample_colors)
  by_sample <- !is.null(sample_cols)

  # percentage histogram: y = share of a curve's calls inside each bin,
  # summing to 100 over [0, 1] (see roxygen for why not kernel density)
  probs <- pmin(pmax(df$probability, 0), 1)
  bins <- seq(0, 1, by = prob_binwidth)
  centres <- head(bins, -1) + prob_binwidth / 2
  df$prob_bin <- centres[pmin(floor(probs / prob_binwidth),
                              length(centres) - 1L) + 1L]

  grp <- if (by_sample) c("sample", "mod_name") else "mod_name"
  agg <- aggregate(cbind(n = rep(1, nrow(df))), df[c(grp, "prob_bin")],
                   FUN = length)
  # zero-fill the bin grid so every curve is a full polygon (geom_area)
  grid <- expand.grid(c(lapply(df[grp], function(x) sort(unique(x))),
                        list(prob_bin = centres)))
  agg <- merge(grid, agg, all.x = TRUE)
  agg$n[is.na(agg$n)] <- 0
  tot <- do.call(ave, c(list(agg$n), agg[grp], list(FUN = sum)))
  agg$pct <- ifelse(tot > 0, 100 * agg$n / tot, 0)
  agg <- agg[order(agg$prob_bin), ]

  # Smooth each curve independently; normalize at the boundaries so calls
  # near probability 0 or 1 are not lost outside the probability domain.
  weights <- exp(-0.5 * (outer(centres, centres, "-") / prob_binwidth)^2)
  weights <- sweep(weights, 2, colSums(weights), "/")
  groups <- do.call(interaction, c(agg[grp], list(drop = TRUE)))
  curves <- lapply(split(agg, groups), function(d) {
    d <- d[order(d$prob_bin), ]
    y <- as.vector(weights %*% d$pct)
    x <- seq(min(centres), max(centres), length.out = max(512L, length(centres)))
    curve <- if (length(centres) > 1L) {
      stats::splinefun(centres, y, method = "monoH.FC")(x)
    } else {
      rep(y, length(x))
    }
    out <- d[rep(1L, length(x)), , drop = FALSE]
    out$prob_bin <- x
    out$pct <- pmax(0, curve)
    out
  })
  agg <- do.call(rbind, curves)

  if (by_sample) {
    p <- ggplot(agg, aes(x = prob_bin, y = pct,
                         fill = sample, colour = sample))
  } else {
    p <- ggplot(agg, aes(x = prob_bin, y = pct,
                         fill = mod_name, colour = mod_name))
  }
  p <- p + geom_area(position = "identity", alpha = 0.3 * alpha,
                     linewidth = 0.7)
  if (separate) p <- p + facet_wrap(~mod_name, scales = "free_y", ncol = 2)
  if (by_sample) {
    p <- p + ggplot2::scale_fill_manual(values = sample_cols,
                                        name = "Sample") +
      sample_scale_color(sample_cols)
  } else if (separate) {
    p <- p +
      scale_fill_manual(values = mod_colors, guide = "none") +
      scale_color_manual(values = mod_colors, guide = "none")
  } else {
    p <- p +
      scale_fill_manual(values = mod_colors, name = "Modification") +
      scale_color_manual(values = mod_colors, name = "Modification")
  }

  p <- p +
    geom_vline(
      xintercept = 1 - can_thresh, linetype = "dashed", color = "#9CA3AF",
      linewidth = 0.4
    ) +
    geom_vline(
      xintercept = meth_thresh, linetype = "dashed", color = "#9CA3AF",
      linewidth = 0.4
    ) +
    scale_x_continuous(
      breaks = seq(0, 1, 0.2),
      labels = function(x) sprintf("%.2f", x)
    ) +
    labs(x = "Modification probability", y = "Percentage (%)") +
    qc_theme(theme) +
    coord_cartesian(xlim = c(0, 1)) +
    ggplot2::theme(legend.position = "bottom")

  p
}


#' Plot modification composition (donut or pie)
#'
#' One ring/solid disc per sample over the `calls_show` call classes.
#' Segments carry their percentage at two decimals (1.86%, not 2%): thin
#' segments keep an exact share instead of vanishing into a rounded 0%.
#' Labels sit inside the segment where they fit (fraction >= `label_min`)
#' and outside the rim with a leader line otherwise -- never dropped.
#'
#' @param mod_data data.frame from read_mod_bam(); with several samples
#'   (combine_mod_data() or a multi-path read) one ring/solid disc per
#'   sample is faceted
#' @param chart_type "donut" (default, ring with a hollow centre) or "pie"
#'   (solid disc)
#' @param calls_show Which `call` classes to include: "modified" (default --
#'   the historical per-mod donut), "all" (every class present, ambiguous
#'   only when the reader kept it) or an explicit subset such as
#'   c("modified", "canonical"). Requesting a class the reader dropped
#'   warns (ambiguous needs `read_mod_bam(keep_ambiguous = TRUE)`); when
#'   a single class fills the whole disc the legend title names it,
#'   "Modification (modified)"
#' @param sample_labels Sample display names, replacing the `sample` factor
#'   levels in the facet strips: a named vector maps by level (partial renames
#'   safe), an unnamed vector must cover every sample in order
#' @param mod_colors Optional named colour vector overriding the mod palette
#'   (names = mod names, e.g. `c("5mC" = "#ff7f0e")`); also fixes the segment
#'   stacking order to the named order; mods without an entry fall back to
#'   grey #999999
#' @param sample_alpha Segment opacity in [0, 1] (default 1 = opaque)
#' @param label_min Inside-label floor as a segment fraction (default 0.05);
#'   thinner segments move their percentage label outside the rim
#' @param RNA_mode If TRUE, display shared DNA mod names with RNA naming
#'   (6mA as m6A, 5mC as m5C); unambiguous names are unchanged.
#' @return A ggplot object
#' @export
#' @param ... Deprecated RNA-family spellings (`rna_mode` etc.) still arrive
#'   here and redirect to the capitalised name with a warning; anything else
#'   is reported as an unknown argument.
plot_mod_composition <- function(mod_data, calls_show = "modified",
                                 chart_type = c("donut", "pie"),
                                 sample_labels = NULL, mod_colors = NULL,
                                 sample_alpha = 1, label_min = 0.05,
                                 RNA_mode = FALSE, ...) {
  # RNA-family rename redirect (gxh 26-11-29): the old lower-case spellings
  # keep resolving through `...` with a deprecation warning.
  dots_rna <- list(...)
  dots_rna <- dots_rna[!vapply(dots_rna, is.null, logical(1))]
  rna_renamed <- c(rna_mode = "RNA_mode")
  rna_old <- intersect(names(dots_rna), names(rna_renamed))
  for (nm in rna_old)
    warning("`", nm, "` is deprecated; use `", rna_renamed[[nm]], "`.",
            call. = FALSE)
  if (length(rna_old) && !"RNA_mode" %in% names(match.call())[-1])
    RNA_mode <- dots_rna[[rna_old[1L]]]
  dots_rna[rna_old] <- NULL
  if (length(dots_rna))
    warning("Ignoring unknown plot_mod_composition argument(s): ",
            paste(names(dots_rna), collapse = ", "), call. = FALSE)

  chart_type <- match.arg(chart_type)
  alpha <- qc_check_alpha(sample_alpha)
  if (!is.numeric(label_min) || length(label_min) != 1L ||
      is.na(label_min) || label_min < 0 || label_min > 1) {
    stop("label_min must be a single number in [0, 1]")
  }
  df <- as.data.frame(mod_data)
  df <- qc_apply_sample_labels(df, sample_labels)
  df$mod_name <- qc_rename_mods(df$mod_name, RNA_mode)
  qc_check_columns(df, c("call", "mod_name"))

  keep <- qc_resolve_calls(calls_show, unique(as.character(df$call)))
  df <- df[df$call %in% keep, , drop = FALSE]

  by_sample <- "sample" %in% names(df) && length(unique(df$sample)) > 1
  by_call <- length(keep) > 1L
  mod_order <- qc_mod_order(df$mod_name, mod_colors)
  if (by_sample) {
    # one donut per sample: fractions stay within-sample, the shared scale
    # keeps the panels comparable. Single class -> mod colour per segment;
    # several classes -> one segment per (mod, class) pair, shaded by class
    # so modified vs canonical is readable at a glance
    key <- if (by_call) interaction(df$mod_name, df$call, sep = " ") else
      factor(as.character(df$mod_name))
    counts <- as.data.frame(table(key, df$sample), responseName = "count")
    names(counts)[1:2] <- c("seg_key", "sample")
    counts$count <- as.integer(counts$count)
    counts <- counts[counts$count > 0, , drop = FALSE]
    counts$fraction <- counts$count / ave(counts$count, counts$sample,
                                          FUN = sum)
    # table() already factors the sample column with the observed levels in
    # data order; re-levelling from df$sample (still a character when the
    # caller passed raw frames, so levels() is NULL and every row NA-facets
    # into one panel) is exactly the bug this droplevels() replaces
    counts$sample <- droplevels(counts$sample)
    counts$mod_name <- sub(" [a-z]+$", "", as.character(counts$seg_key))
    counts$mod_name <- factor(counts$mod_name, levels = mod_order)
    seg_order <- if (by_call) {
      # group segments by mod, classes in the resolved keep order inside
      seg_cols <- as.character(counts$seg_key)
      seg_rank <- ave(seq_len(nrow(counts)), counts$mod_name,
                      FUN = function(i) {
        match(sub(".* ", "", seg_cols[i]), keep)
      })
      order(counts$sample, match(counts$mod_name, mod_order), seg_rank)
    } else {
      order(counts$sample, -counts$count)
    }
    counts <- counts[seg_order, ]
    counts$ymax <- ave(counts$fraction, counts$sample, FUN = cumsum)
    counts$ymin <- counts$ymax - counts$fraction
    counts$label_pos <- (counts$ymin + counts$ymax) / 2
    # legend keys in stacking order: mods by display order, classes grouped
    seg_levels <- unique(as.character(counts$seg_key))
    counts$seg_key <- factor(counts$seg_key, levels = seg_levels)
    # one colour per LEVEL -- indexing by the row column would repeat a mod
    # once it appears in several samples and misalign the setNames() recycling
    seg_colors <- if (by_call) {
      qc_call_colors(sub(".* ", "", seg_levels))
    } else {
      qc_mod_colors(sub(" [a-z]+$", "", seg_levels), mod_colors)
    }
    # percentages sit ON their segment (white, only where they fit) at two
    # decimals; thinner segments carry their percentage outside the rim with
    # a leader line instead of vanishing -- the mod names stay in the bottom
    # legend
    counts$pct <- paste0(sprintf("%.2f", counts$fraction * 100), "%")
    inside <- counts[counts$fraction >= label_min, , drop = FALSE]
    outside <- counts[counts$fraction < label_min, , drop = FALSE]
    # the leader keeps the segment anchor (label_pos); only the label row
    # spreads out (label_y), so each line still points at its own segment
    outside$label_y <- qc_declutter(outside$label_pos)
    r0 <- if (chart_type == "donut") 3 else 0
    r_mid <- (r0 + 4) / 2
    legend_title <- if (by_call) "Modification (call)" else
      if (length(keep) == 1) sprintf("Modification (%s)", keep) else
        "Modification"
    p <- ggplot(counts, aes(
      ymin = ymin, ymax = ymax, xmin = r0, xmax = 4,
      fill = seg_key
    )) +
      scale_fill_manual(values = setNames(seg_colors, seg_levels),
                        name = legend_title) +
      geom_rect(color = "white", linewidth = 1, alpha = alpha) +
      geom_text(
        data = inside,
        aes(x = r_mid, y = label_pos, label = pct),
        size = 3.2, color = "white", fontface = "bold"
      )
    p <- p + qc_outside_layers(outside)
    p <- p +
      coord_polar(theta = "y") +
      # expand = 0 so the disc boundary sits exactly at the window edges: a
      # pie reaches the centre point, a donut hole spans 45% of the radius
      scale_x_continuous(limits = qc_comp_xlim(chart_type),
                         expand = c(0, 0)) +
      facet_wrap(~sample) +
      theme_void() +
      theme(
        plot.margin = margin(10, 10, 10, 10),
        strip.text = element_text(color = "#374151", face = "bold"),
        legend.text = element_text(color = "#374151"),
        legend.title = element_text(color = "#374151", face = "bold"),
        legend.position = "bottom"
      )
    return(p)
  }

  # segment keys: mods alone, or (mod, class) pairs when the class split is
  # on -- a mod spanning several classes must decompose, not piggyback the
  # colour of whichever class its first row happened to carry
  seg_key <- if (length(keep) > 1L) paste(df$mod_name, df$call) else
    as.character(df$mod_name)
  tab <- table(seg_key)
  # order by total calls per mod so the ring stays big-segment first
  mod_tot <- table(df$mod_name)
  ord <- order(-mod_tot[sub(" .*", "", names(tab))])
  tab <- tab[ord]
  seg_levels <- names(tab)
  comp <- data.frame(
    mod_name = factor(sub(" .*", "", seg_levels), levels = mod_order),
    seg_key = factor(seg_levels, levels = seg_levels),
    count = as.integer(tab),
    fraction = as.numeric(tab / sum(tab)),
    stringsAsFactors = FALSE
  )

  comp$ymax <- cumsum(comp$fraction)
  comp$ymin <- c(0, comp$ymax[-length(comp$ymax)])
  comp$label_pos <- (comp$ymin + comp$ymax) / 2
  comp$pct <- paste0(sprintf("%.2f", comp$fraction * 100), "%")

  # single sample: mod names previously sat beside the ring with the
  # percentages (1 decimal); they move to the bottom legend with the class
  # in the title, percentages label their segments (white inside where they
  # fit, outside with a leader on the rim otherwise) at two decimals
  r0 <- if (chart_type == "donut") 3 else 0
  r_mid <- (r0 + 4) / 2
  inside <- comp[comp$fraction >= label_min, , drop = FALSE]
  outside <- comp[comp$fraction < label_min, , drop = FALSE]
  outside$label_y <- qc_declutter(outside$label_pos)
  seg_colors <- if (length(keep) > 1L) {
    qc_call_colors(sub(".* ", "", seg_levels))
  } else {
    qc_mod_colors(seg_levels, mod_colors)
  }
  p <- ggplot(comp, aes(
    ymin = ymin, ymax = ymax, xmin = r0, xmax = 4,
    fill = seg_key
  )) +
    scale_fill_manual(values = setNames(seg_colors, seg_levels),
      name = if (length(keep) > 1L) "Modification (call)" else
        if (length(keep) == 1) sprintf("Modification (%s)", keep) else
          "Modification") +
    geom_rect(color = "white", linewidth = 1, alpha = alpha) +
    geom_text(
      data = inside,
      aes(x = r_mid, y = label_pos, label = pct),
      size = 3.2, color = "white", fontface = "bold"
    )
  p <- p + qc_outside_layers(outside)
  p <- p +
    coord_polar(theta = "y") +
    scale_x_continuous(limits = qc_comp_xlim(chart_type),
                       expand = c(0, 0)) +
    theme_void() +
    theme(
      plot.margin = margin(10, 10, 10, 10),
      legend.text = element_text(color = "#374151"),
      legend.title = element_text(color = "#374151", face = "bold"),
      legend.position = "bottom"
    )

  p
}


#' Plot modification landscape across chromosomes
#'
#' @param mod_data data.frame from read_mod_bam(); with several samples
#'   (combine_mod_data()) each sample draws its own line per panel
#' @param bin_width Bin width for position aggregation (default: 100kb)
#' @param chroms Chromosomes to include (NULL = all)
#' @param sample_labels Sample display names, replacing the `sample` factor
#'   levels in the legend: a named vector maps by level (partial renames
#'   safe), an unnamed vector must cover every sample in order
#' @param sample_colors Named colour vector for the `sample` levels (default:
#'   `palette_colors("Set1", n)`; matched against the RENAMED levels when
#'   `sample_labels` is given); single-sample data keeps the mod colours
#' @param sample_alpha Overall layer opacity in [0, 1] (default 1 = opaque);
#'   scales the line/point transparency
#' @param RNA_mode If TRUE, DNA-ambiguous mod names (`6mA`/`5mC`) display
#'   under their RNA names (`m6A`/`m5C`); unambiguous names are unchanged
#' @param theme Theme name: classic (default, framed), bw, minimal, gray,
#'   dark, light, void, nanopre, track, chrom
#' @return A ggplot object
#' @export
#' @param ... Deprecated RNA-family spellings (`rna_mode` etc.) still arrive
#'   here and redirect to the capitalised name with a warning; anything else
#'   is reported as an unknown argument.
plot_mod_landscape <- function(mod_data, bin_width = 1e5, chroms = NULL,
                               sample_labels = NULL, sample_colors = NULL,
                               sample_alpha = 1, theme = "classic",
                               RNA_mode = FALSE, ...) {
  # RNA-family rename redirect (gxh 26-11-29): the old lower-case spellings
  # keep resolving through `...` with a deprecation warning.
  dots_rna <- list(...)
  dots_rna <- dots_rna[!vapply(dots_rna, is.null, logical(1))]
  rna_renamed <- c(rna_mode = "RNA_mode")
  rna_old <- intersect(names(dots_rna), names(rna_renamed))
  for (nm in rna_old)
    warning("`", nm, "` is deprecated; use `", rna_renamed[[nm]], "`.",
            call. = FALSE)
  if (length(rna_old) && !"RNA_mode" %in% names(match.call())[-1])
    RNA_mode <- dots_rna[[rna_old[1L]]]
  dots_rna[rna_old] <- NULL
  if (length(dots_rna))
    warning("Ignoring unknown plot_mod_landscape argument(s): ",
            paste(names(dots_rna), collapse = ", "), call. = FALSE)

  alpha <- qc_check_alpha(sample_alpha)
  df <- as.data.frame(mod_data)
  df <- qc_apply_sample_labels(df, sample_labels)
  df$mod_name <- qc_rename_mods(df$mod_name, RNA_mode)
  qc_check_columns(df, c("chr", "pos", "mod_name"))

  if (!is.null(chroms)) {
    df <- df[df$chr %in% chroms, ]
  }

  df$mod_name <- factor(df$mod_name,
    levels = intersect(names(qc_mod_palette()), unique(df$mod_name))
  )

  # one aggregate per sample keeps the C batch key sample-free; the QC
  # sample count is small, the per-sample loop stays in R
  by_sample <- "sample" %in% names(df) && length(unique(df$sample)) > 1
  if (by_sample) {
    parts <- lapply(split(df, df$sample), function(d) {
      c <- aggregate_mod_counts_cpp(
        chr      = d$chr,
        pos      = d$pos,
        mod_name = as.character(d$mod_name),
        bin_width = as.integer(bin_width)
      )
      c$sample <- d$sample[1]
      c
    })
    counts <- do.call(rbind, parts)
    counts$sample <- factor(counts$sample, levels = unique(df$sample))
  } else {
    counts <- aggregate_mod_counts_cpp(
      chr      = df$chr,
      pos      = df$pos,
      mod_name = as.character(df$mod_name),
      bin_width = as.integer(bin_width)
    )
  }
  counts$chr <- chrom_factor(counts$chr)
  counts$pos_mb <- counts$pos / 1e6
  names(counts)[names(counts) == "n_calls"] <- "count"

  mod_colors <- qc_mod_palette()[levels(df$mod_name)]

  if (by_sample) {
    # colour identifies the sample; the mod type already labels the row facet
    sample_cols <- qc_sample_colors(df, sample_colors)
    p <- ggplot(counts, aes(x = pos_mb, y = count, color = sample)) +
      sample_scale_color(sample_cols)
  } else {
    p <- ggplot(counts, aes(x = pos_mb, y = count, color = mod_name)) +
      scale_color_manual(values = mod_colors, guide = "none")
  }

  p <- p +
    geom_line(linewidth = 0.3, alpha = 0.6 * alpha) +
    geom_point(size = 0.3, alpha = 0.3 * alpha) +
    facet_grid(mod_name ~ chr, scales = "free") +
    scale_y_continuous(expand = c(0, 0)) +
    labs(
      x = "Genomic position (Mb)",
      y = paste0("Sites per ", format(bin_width, big.mark = ",",
                                     scientific = FALSE), " bp")
    ) +
    qc_theme(theme, base_size = 10) +
    ggplot2::theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = rel(0.7)),
      strip.text.x = element_text(size = rel(0.7)),
      strip.text.y = element_text(size = rel(0.85))
    )

  p
}


#' Plot modification track for a genomic region
#'
#' @param mod_data data.frame from read_mod_bam(); with several samples
#'   (combine_mod_data()) each sample draws its own smoothed track
#' @param chrom Chromosome to plot
#' @param start Start position
#' @param end End position
#' @param bin_width Bin width for aggregation (default: 200bp)
#' @param smooth_method Smoothing method: "loess" or "none"
#' @param smooth_span Span for loess smoothing (default: 0.1)
#' @param sample_labels Sample display names, replacing the `sample` factor
#'   levels in the legend: a named vector maps by level (partial renames
#'   safe), an unnamed vector must cover every sample in order
#' @param sample_colors Named colour vector for the `sample` levels (default:
#'   `palette_colors("Set1", n)`; matched against the RENAMED levels when
#'   `sample_labels` is given); single-sample data keeps the mod colours
#' @param sample_alpha Overall layer opacity in [0, 1] (default 1 = opaque);
#'   every layer multiplies its designed default by it.
#' @param RNA_mode If TRUE, DNA-ambiguous mod names (`6mA`/`5mC`) display
#'   under their RNA names (`m6A`/`m5C`); unambiguous names are unchanged
#' @param theme Theme name: classic (default, framed), bw, minimal, gray,
#'   dark, light, void, nanopre, track, chrom
#' @return A ggplot object
#' @export
#' @param ... Deprecated RNA-family spellings (`rna_mode` etc.) still arrive
#'   here and redirect to the capitalised name with a warning; anything else
#'   is reported as an unknown argument.
plot_genome_track <- function(mod_data, chrom, start = NULL, end = NULL,
                              bin_width = 200, smooth_method = c("loess", "none"),
                              smooth_span = 0.1, sample_labels = NULL,
                              sample_colors = NULL, sample_alpha = 1,
                              theme = "classic", RNA_mode = FALSE, ...) {
  # RNA-family rename redirect (gxh 26-11-29): the old lower-case spellings
  # keep resolving through `...` with a deprecation warning.
  dots_rna <- list(...)
  dots_rna <- dots_rna[!vapply(dots_rna, is.null, logical(1))]
  rna_renamed <- c(rna_mode = "RNA_mode")
  rna_old <- intersect(names(dots_rna), names(rna_renamed))
  for (nm in rna_old)
    warning("`", nm, "` is deprecated; use `", rna_renamed[[nm]], "`.",
            call. = FALSE)
  if (length(rna_old) && !"RNA_mode" %in% names(match.call())[-1])
    RNA_mode <- dots_rna[[rna_old[1L]]]
  dots_rna[rna_old] <- NULL
  if (length(dots_rna))
    warning("Ignoring unknown plot_genome_track argument(s): ",
            paste(names(dots_rna), collapse = ", "), call. = FALSE)

  smooth_method <- match.arg(smooth_method)
  alpha <- qc_check_alpha(sample_alpha)

  df <- as.data.frame(mod_data)
  df <- qc_apply_sample_labels(df, sample_labels)
  df$mod_name <- qc_rename_mods(df$mod_name, RNA_mode)
  qc_check_columns(df, c("chr", "pos", "mod_name"))
  if (nrow(df) == 0) stop("No data for chromosome: ", chrom)

  if (is.null(start) || is.na(start)) start <- min(df$pos, na.rm = TRUE)
  if (is.null(end) || is.na(end)) end <- max(df$pos, na.rm = TRUE)

  df <- df[!is.na(df$pos) & df$pos >= start & df$pos <= end, ]
  if (nrow(df) == 0) stop("No data in specified region")

  # unmapped codes arrive as junk tokens (numbered names); they carry no real
  # mod identity and would inflate the frequency denominator
  n_all <- nrow(df)
  df <- df[df$mod_name %in% names(qc_mod_palette()), ]
  if (nrow(df) == 0) stop("No modification calls with known mod names in region")
  if (nrow(df) < n_all) {
    warning("plot_genome_track(): dropped ", n_all - nrow(df),
            " call(s) with unregistered mod names")
  }

  df$mod_name <- factor(df$mod_name,
    levels = intersect(names(qc_mod_palette()), unique(df$mod_name))
  )

  by_sample <- "sample" %in% names(df) && length(unique(df$sample)) > 1
  if (by_sample) {
    parts <- lapply(split(df, df$sample), function(d) {
      c <- aggregate_mod_counts_cpp(
        pos       = d$pos,
        mod_name  = as.character(d$mod_name),
        bin_width = as.integer(bin_width)
      )
      c$sample <- d$sample[1]
      c
    })
    counts <- do.call(rbind, parts)
    counts$sample <- factor(counts$sample, levels = unique(df$sample))
  } else {
    counts <- aggregate_mod_counts_cpp(
      pos       = df$pos,
      mod_name  = as.character(df$mod_name),
      bin_width = as.integer(bin_width)
    )
  }
  counts$pos_mb <- counts$pos / 1e6
  names(counts)[names(counts) == "n_calls"] <- "n_mod"
  names(counts)[names(counts) == "total_calls"] <- "total"
  counts$freq <- counts$n_mod / counts$total
  counts <- counts[counts$n_mod > 0, ]

  mod_colors <- qc_mod_palette()[levels(df$mod_name)]

  if (by_sample) {
    # multi-sample data overlays one coloured line per sample; single-sample
    # data keeps per-mod colours
    sample_cols <- qc_sample_colors(df, sample_colors)
    p <- ggplot(counts, aes(x = pos_mb, y = freq, color = sample)) +
      sample_scale_color(sample_cols)
  } else {
    p <- ggplot(counts, aes(x = pos_mb, y = freq, color = mod_name))
  }

  if (smooth_method == "loess" && nrow(counts) > 20) {
    p <- p + geom_smooth(
      method = "loess", span = smooth_span,
      se = FALSE, linewidth = 0.8, alpha = 0.6 * alpha
    )
  } else {
    p <- p + geom_line(linewidth = 0.4, alpha = 0.7 * alpha)
  }

  p <- p +
    geom_point(size = 0.3, alpha = 0.3 * alpha) +
    scale_y_continuous(
      limits = c(0, 1), expand = c(0, 0.02),
      labels = function(x) paste0(round(x * 100), "%")
    ) +
    labs(
      x = paste0(chrom, " (Mb)"),
      y = "Modification frequency",
      color = if (by_sample) "Sample" else NULL
    ) +
    qc_theme(theme) +
    ggplot2::theme(legend.position = "right")

  p
}


#' Plot global modification profile along reads
#'
#' @param mod_data data.frame from read_mod_bam()
#' @param n_bins Number of relative position bins
#' @param sample_labels Sample display names, replacing the `sample` factor
#'   levels in the legend: a named vector maps by level (partial renames
#'   safe), an unnamed vector must cover every sample in order
#' @param sample_colors Named colour vector for the `sample` levels
#'   (combine_mod_data() input; matched against the RENAMED levels when
#'   `sample_labels` is given); single-sample data ignores it
#' @param sample_alpha Overall layer opacity in [0, 1] (default 1 = opaque);
#'   scales the line/point/ribbon transparency
#' @param RNA_mode If TRUE, DNA-ambiguous mod names (`6mA`/`5mC`) display
#'   under their RNA names (`m6A`/`m5C`); unambiguous names are unchanged
#' @param theme Theme name: classic (default, framed), bw, minimal, gray,
#'   dark, light, void, nanopre, track, chrom
#' @return A ggplot object
#' @export
#' @param ... Deprecated RNA-family spellings (`rna_mode` etc.) still arrive
#'   here and redirect to the capitalised name with a warning; anything else
#'   is reported as an unknown argument.
plot_metagene <- function(mod_data, n_bins = 50, sample_labels = NULL,
                          sample_colors = NULL, sample_alpha = 1,
                          theme = "classic", RNA_mode = FALSE, ...) {
  # RNA-family rename redirect (gxh 26-11-29): the old lower-case spellings
  # keep resolving through `...` with a deprecation warning.
  dots_rna <- list(...)
  dots_rna <- dots_rna[!vapply(dots_rna, is.null, logical(1))]
  rna_renamed <- c(rna_mode = "RNA_mode")
  rna_old <- intersect(names(dots_rna), names(rna_renamed))
  for (nm in rna_old)
    warning("`", nm, "` is deprecated; use `", rna_renamed[[nm]], "`.",
            call. = FALSE)
  if (length(rna_old) && !"RNA_mode" %in% names(match.call())[-1])
    RNA_mode <- dots_rna[[rna_old[1L]]]
  dots_rna[rna_old] <- NULL
  if (length(dots_rna))
    warning("Ignoring unknown plot_metagene argument(s): ",
            paste(names(dots_rna), collapse = ", "), call. = FALSE)

  alpha <- qc_check_alpha(sample_alpha)
  df <- as.data.frame(mod_data)
  df <- qc_apply_sample_labels(df, sample_labels)
  df$mod_name <- qc_rename_mods(df$mod_name, RNA_mode)
  qc_check_columns(df, c("read_id", "read_pos", "mod_name"))
  df$mod_name <- factor(df$mod_name,
    levels = intersect(names(qc_mod_palette()), unique(df$mod_name))
  )

  read_ends <- stats::aggregate(read_pos ~ read_id, data = df, max)
  names(read_ends)[2] <- "read_len"
  df <- merge(df, read_ends, by = "read_id")
  df$rel_pos <- df$read_pos / df$read_len
  df$rel_bin <- floor(df$rel_pos * n_bins) / n_bins

  by_sample <- "sample" %in% names(df) && length(unique(df$sample)) > 1
  if (by_sample) {
    # per-sample profile of the dominant mod story: aggregate over
    # (sample, rel_bin) after collapsing mods, so each sample is one line
    meta <- stats::aggregate(probability ~ rel_bin + sample, data = df,
      FUN = function(x) c(mean = mean(x, na.rm = TRUE),
                          se = stats::sd(x, na.rm = TRUE) /
                            sqrt(max(1, sum(!is.na(x))))))
  } else {
    # Single aggregation pass: compute mean and SE together
    meta <- stats::aggregate(probability ~ rel_bin + mod_name, data = df,
      FUN = function(x) c(mean = mean(x, na.rm = TRUE),
                          se = stats::sd(x, na.rm = TRUE) /
                            sqrt(max(1, sum(!is.na(x))))))
  }
  meta <- do.call(data.frame, meta)
  names(meta)[names(meta) == "probability.mean"] <- "probability"
  names(meta)[names(meta) == "probability.se"] <- "se"

  mod_colors <- qc_mod_palette()[levels(df$mod_name)]

  if (by_sample) {
    sample_cols <- qc_sample_colors(df, sample_colors)
    p <- ggplot(meta, aes(
      x = rel_bin, y = probability, color = sample, fill = sample
    )) +
      ggplot2::scale_fill_manual(values = sample_cols, name = "Sample") +
      sample_scale_color(sample_cols)
  } else {
    p <- ggplot(meta, aes(
      x = rel_bin, y = probability, color = mod_name,
      fill = mod_name
    )) +
      scale_color_manual(values = mod_colors) +
      scale_fill_manual(values = mod_colors, guide = "none")
  }

  p <- p +
    geom_ribbon(
      aes(
        ymin = pmax(0, probability - se),
        ymax = pmin(1, probability + se)
      ),
      alpha = 0.15 * alpha, color = NA
    ) +
    geom_line(linewidth = 0.8, alpha = alpha) +
    scale_x_continuous(labels = function(x) paste0(round(x * 100), "%")) +
    scale_y_continuous(limits = c(0, NA), labels = function(x) paste0(round(x * 100), "%")) +
    labs(
      x = "Relative position along read (5' to 3')",
      y = "Mean modification probability"
    ) +
    qc_theme(theme) +
    ggplot2::theme(legend.position = "bottom")

  p
}


#' Plot modification co-occurrence per read
#'
#' One bar per distinct modification COMBINATION carried by a read.
#'
#' The bar label prints the mod names, e.g. "5mC+6mA", together with the
#' read count and its share of all reads. Combinations beyond `max_sets`
#' by read count fold into a trailing "Other" bar whose label reports how
#' many combination sets were folded.
#'
#' @param mod_data data.frame from read_mod_bam()
#' @param sample_labels Sample display names, replacing the `sample` factor
#'   levels in the legend: a named vector maps by level (partial renames
#'   safe), an unnamed vector must cover every sample in order
#' @param sample_colors Named colour vector for the `sample` levels
#'   (combine_mod_data() input; matched against the RENAMED levels when
#'   `sample_labels` is given); single-sample data ignores it
#' @param sample_alpha Bar opacity in [0, 1] (default 1 = opaque; the bar
#'   design value is 0.85)
#' @param RNA_mode If TRUE, DNA-ambiguous mod names (`6mA`/`5mC`) display
#'   under their RNA names (`m6A`/`m5C`); unambiguous names are unchanged
#' @param theme Theme name: classic (default, framed), bw, minimal, gray,
#'   dark, light, void, nanopre, track, chrom
#' @param max_sets Number of combination bars kept before the rest fold into
#'   "Other" (default 12)
#' @return A ggplot object
#' @export
#' @param ... Deprecated RNA-family spellings (`rna_mode` etc.) still arrive
#'   here and redirect to the capitalised name with a warning; anything else
#'   is reported as an unknown argument.
plot_cooccurrence <- function(mod_data, sample_labels = NULL,
                              sample_colors = NULL, sample_alpha = 1,
                              theme = "classic", max_sets = 12,
                              RNA_mode = FALSE, ...) {
  # RNA-family rename redirect (gxh 26-11-29): the old lower-case spellings
  # keep resolving through `...` with a deprecation warning.
  dots_rna <- list(...)
  dots_rna <- dots_rna[!vapply(dots_rna, is.null, logical(1))]
  rna_renamed <- c(rna_mode = "RNA_mode")
  rna_old <- intersect(names(dots_rna), names(rna_renamed))
  for (nm in rna_old)
    warning("`", nm, "` is deprecated; use `", rna_renamed[[nm]], "`.",
            call. = FALSE)
  if (length(rna_old) && !"RNA_mode" %in% names(match.call())[-1])
    RNA_mode <- dots_rna[[rna_old[1L]]]
  dots_rna[rna_old] <- NULL
  if (length(dots_rna))
    warning("Ignoring unknown plot_cooccurrence argument(s): ",
            paste(names(dots_rna), collapse = ", "), call. = FALSE)

  alpha <- qc_check_alpha(sample_alpha)
  df <- as.data.frame(mod_data)
  df <- qc_apply_sample_labels(df, sample_labels)
  df$mod_name <- qc_rename_mods(df$mod_name, RNA_mode)
  qc_check_columns(df, c("read_id", "mod_name"))

  by_sample <- "sample" %in% names(df) && length(unique(df$sample)) > 1
  if (by_sample) {
    cooccur_parts <- lapply(split(df, df$sample), function(d) {
      c <- read_mod_sets_cpp(
        as.character(d$read_id), as.character(d$mod_name)
      )
      c$sample <- d$sample[1]
      c
    })
    cooccur <- do.call(rbind, cooccur_parts)
    cooccur$sample <- factor(cooccur$sample, levels = unique(df$sample))
  } else {
    cooccur <- read_mod_sets_cpp(
      as.character(df$read_id), as.character(df$mod_name)
    )
    # sample-free path shares the folding/aggregation code below
    cooccur$sample <- NA_character_
  }

  # reads with zero calls never enter the sets table -- the denominator is
  # the number of DISTINCT call-carrying reads per sample (rows are calls,
  # a read contributes one row per mod it carries)
  if (by_sample) {
    reads_per_sample <- tapply(df$read_id, df$sample, function(r) {
      length(unique(as.character(r)))
    })[levels(cooccur$sample)]
  } else {
    reads_per_sample <- length(unique(as.character(df$read_id)))
    names(reads_per_sample) <- NULL
  }

  # "2 types" is unreadable -- resolve each combination set to its mod names
  # so the axis reads "5mC+6mA"; combinations beyond max_sets fold into an
  # "Other" bar whose label reports how many combinations were folded
  cooccur$n_reads <- as.integer(cooccur$n_reads)
  cooccur <- cooccur[order(-cooccur$n_reads), , drop = FALSE]
  top <- head(cooccur$mods, max_sets)
  cooccur$combo <- ifelse(cooccur$mods %in% top, cooccur$mods, "Other")
  if (any(cooccur$combo == "Other")) {
    n_other <- sum(cooccur$combo == "Other")
    # sum Other reads per sample directly (aggregate drops NA group rows,
    # and a single NA sample yields an empty tapply -- split keeps one group)
    grp <- if (by_sample) cooccur$sample else rep(1L, nrow(cooccur))
    other_reads <- vapply(split(seq_len(nrow(cooccur)), grp), function(idx) {
      sum(cooccur$n_reads[idx][cooccur$combo[idx] == "Other"]) }, numeric(1))
    if (!by_sample) names(other_reads) <- NULL
    other_rows <- data.frame(
      combo = "Other",
      sample = if (by_sample) names(other_reads) else rep(NA_character_, length(other_reads)),
      n_reads = as.integer(other_reads),
      stringsAsFactors = FALSE
    )
    cooccur <- rbind(
      cooccur[cooccur$combo != "Other", c("combo", "sample", "n_reads")],
      other_rows
    )
    cooccur$n_other <- ifelse(cooccur$combo == "Other", n_other, 0L)
  } else {
    cooccur$n_other <- 0L
  }
  # display order: combinations by total reads (largest leftmost), Other last
  combo_totals <- tapply(cooccur$n_reads, cooccur$combo, sum)
  combo_order <- names(sort(combo_totals[combo_totals > 0], decreasing = TRUE))
  combo_order <- c(setdiff(combo_order, "Other"), intersect("Other", combo_order))
  cooccur$combo <- factor(cooccur$combo, levels = combo_order)

  if (by_sample) {
    # per-sample fractions use that sample's read count
    cooccur$fraction <- cooccur$n_reads /
      as.integer(reads_per_sample[as.character(cooccur$sample)])
  } else {
    cooccur$fraction <- cooccur$n_reads / reads_per_sample
  }

  # the x tick already names the combination (the Other tick appends how
  # many sets were folded) -- bars carry just n (%), one line, rotated when
  # samples sit side by side
  lab <- paste0(format(cooccur$n_reads, big.mark = ","), " (",
                round(cooccur$fraction * 100, 1), "%)")
  n_other_sets <- if (any(cooccur$combo == "Other")) {
    cooccur$n_other[cooccur$combo == "Other"][1]
  } else 0L

  if (by_sample) {
    sample_cols <- qc_sample_colors(df, sample_colors)
    p <- ggplot(cooccur,
      aes(x = combo, y = n_reads, fill = sample)
    ) +
      geom_col(
        position = ggplot2::position_dodge2(preserve = "single"),
        alpha = 0.85 * alpha, width = 0.6, color = NA
      ) +
      ggplot2::scale_fill_manual(values = sample_cols, name = "Sample")
  } else {
    p <- ggplot(cooccur, aes(x = combo, y = n_reads)) +
      geom_col(fill = "#56B4E9", alpha = 0.85 * alpha, width = 0.6)
  }

  p <- p +
    geom_text(
      aes(label = lab),
      size = 3, color = "#374151",
      # several samples side by side: rotate along the bar so the labels of
      # neighbouring combos do not collide (they used to overlap horizontally)
      angle = if (by_sample) 90 else 0,
      hjust = if (by_sample) 0 else 0.5,
      vjust = if (by_sample) 0.5 else -0.5,
      position = if (by_sample) {
        ggplot2::position_dodge2(width = 0.6, preserve = "single")
      } else "identity"
    ) +
    scale_y_continuous(
      expand = expansion(mult = c(0, 0.2)),
      limits = c(0, max(cooccur$n_reads) * 1.15)
    ) +
    labs(
      x = "Modification combination per read",
      y = "Number of reads"
    ) +
    qc_theme(theme) +
    ggplot2::theme(legend.position = "bottom", axis.text.x = element_text(
      angle = 30, hjust = 1
    )) +
    { if (n_other_sets > 0) ggplot2::scale_x_discrete(
      labels = function(lv) ifelse(lv == "Other", paste0("Other (", n_other_sets, " sets)"), lv)
    ) else NULL }

  p
}


#' Sample correlation heatmap from segmeth data
#'
#' Computes pairwise Pearson or Spearman correlations between samples using
#' per-interval methylation fractions, then renders a correlation heatmap.
#' Useful for QC: biological replicates should cluster together.
#'
#' @param segmeth_data data.frame from `run_segmeth()`.
#' @param mod Mod type to use for correlation. `NULL` uses the first detected.
#' @param method Correlation method: `"pearson"` or `"spearman"`.
#' @param min_calls Minimum total calls per interval required in ALL samples.
#' @param palette Color palette name (default: `"Blues"`).
#' @param show_values Display correlation values in tiles. Auto if `NULL`.
#' @param reorder Reorder samples by hierarchical clustering.
#' @param theme Theme name: classic (default, framed), bw, minimal, gray,
#'   dark, light, void, nanopre, track, chrom
#' @param width Plot width in inches. Auto if `NULL`.
#' @param height Plot height in inches. Auto if `NULL`.
#' @return A ggplot object.
#' @export
plot_correlation <- function(
  segmeth_data, mod = NULL,
  method = c("pearson", "spearman"),
  min_calls = 10, palette = "Blues",
  show_values = NULL, reorder = TRUE,
  theme = "classic",
  width = NULL, height = NULL
) {
  method <- match.arg(method)
  df <- as.data.frame(segmeth_data)
  if (nrow(df) == 0) stop("Empty segmeth data")

  col_info <- parse_segmeth_cols(names(df))
  samples <- col_info$samples
  mods <- col_info$mods
  if (length(samples) < 2) stop("Need at least 2 samples for correlation")

  m <- if (!is.null(mod)) mod else mods[1]
  if (!m %in% mods) stop("Mod '", m, "' not found. Available: ", paste(mods, collapse = ", "))

  meth_matrix <- extract_methfrac_cpp(df, samples, m, min_calls)

  valid_cols <- apply(meth_matrix, 2, function(x) sum(!is.na(x)) > 1)
  meth_matrix <- meth_matrix[, valid_cols, drop = FALSE]
  if (ncol(meth_matrix) < 2) stop("Fewer than 2 samples with valid data after filtering")

  cor_matrix <- stats::cor(meth_matrix, use = "pairwise.complete.obs", method = method)

  if (reorder && ncol(cor_matrix) > 2) {
    ord <- stats::hclust(stats::as.dist(1 - cor_matrix))$order
    cor_matrix <- cor_matrix[ord, ord, drop = FALSE]
  }

  sample_names <- colnames(cor_matrix)
  plot_data <- expand.grid(
    s1 = factor(sample_names, levels = sample_names),
    s2 = factor(sample_names, levels = sample_names),
    stringsAsFactors = FALSE
  )
  plot_data$r <- cor_matrix[cbind(
    as.character(plot_data$s1), as.character(plot_data$s2)
  )]

  n_s <- length(sample_names)
  show_vals <- if (!is.null(show_values)) show_values else n_s <= 12

  pal_colors <- palette_colors(palette, 9)
  p <- ggplot2::ggplot(
    plot_data,
    ggplot2::aes(x = .data$s1, y = .data$s2, fill = .data$r)
  ) +
    ggplot2::geom_tile(color = "white", linewidth = 0.5) +
    ggplot2::scale_fill_gradientn(
      colors = pal_colors, limits = c(-1, 1),
      name = paste0(method, "\nr")
    ) +
    ggplot2::coord_fixed() +
    ggplot2::labs(
      x = NULL, y = NULL,
      title = paste("Sample correlation -", m, "(", method, ")")
    ) +
    qc_theme(theme, base_size = 10) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, size = 8),
      axis.text.y = ggplot2::element_text(size = 8),
      panel.grid = ggplot2::element_blank(),
      legend.key.height = ggplot2::unit(0.8, "lines")
    )
  if (show_vals) {
    p <- p + ggplot2::geom_text(
      ggplot2::aes(label = sprintf("%.2f", .data$r)),
      size = 2.6, color = "#333333"
    )
  }

  attr(p, "width")  <- if (!is.null(width))  width  else max(5, n_s * 0.7)
  attr(p, "height") <- if (!is.null(height)) height else max(5, n_s * 0.7)
  p
}


#' Arrange ggplots into a composite layout
#'
#' Uses base grid to build a composite grob - no extra package dependencies.
#' Returns a gTree that \code{grid.draw()} can render, compatible with
#' \code{ggplot2::ggsave()}.
#'
#' @param plots List of ggplot objects.
#' @param ncol Number of columns.
#' @param nrow Number of rows (auto if NULL).
#' @param design Optional layout matrix, e.g. \code{c("AB", "CD")}.
#' @param widths Relative column widths (auto if NULL).
#' @param heights Relative row heights (auto if NULL).
#' @return A patchwork wrapped composition, suitable for plotting or saving.
#' @export
arrange_plots <- function(plots, ncol = 2, nrow = NULL, design = NULL,
                          widths = NULL, heights = NULL) {
  n <- length(plots)
  if (is.null(nrow)) nrow <- ceiling(n / ncol)
  if (is.null(widths)) widths <- rep(1, ncol)
  if (is.null(heights)) heights <- rep(1, nrow)

  if (!is.null(design)) {
    design <- paste(design, collapse = "\n")
  } else {
    nrow <- ceiling(n / ncol)
    # pad with NAs so matrix() accepts an odd count; NAs render as empty cells
    mat <- matrix(c(seq_len(n), rep(NA_integer_, nrow * ncol - n)),
      nrow = nrow, ncol = ncol, byrow = TRUE
    )
    design <- apply(mat, 1, function(row) {
      paste(ifelse(is.na(row), "#", LETTERS[row]), collapse = "")
    })
    design <- paste(design, collapse = "\n")
  }

  # Assemble through patchwork: hand-rolled viewport layouts misplace panels
  # once panel/legend heights differ between plots (donut dark-hole artefact).
  # The design string grammar (A/B rows, # = empty) matches the old matrix form.
  layout <- patchwork::plot_layout(
    ncol = ncol, nrow = nrow, widths = widths, heights = heights,
    design = design
  )
  patch <- plots[[1]] + layout
  if (n > 1) {
    for (i in seq_len(n)[-1]) patch <- patch + plots[[i]] + layout
  }

  # Contract: callers grid.draw() the result; it is a grob
  patchwork::wrap_elements(full = patch)
}


#' Composite summary methylation plots (2 figures, 7 plots total)
#'
#' Produces two composite figures:
#'
#' **Figure 1 -- Composition** (2x2 layout):
#' \enumerate{
#'   \item Donut chart: modification type proportions
#'   \item Density plot: modification probability distributions (per-mod facet)
#'   \item Bar chart: co-occurrence of multiple mod types per read
#'   \item Line plot: metagene profile along reads (5'->3')
#' }
#'
#' **Figure 2 -- Genomic** (1x2 + full-width landscape):
#' \enumerate{
#'   \item Genome track: modification frequency in a single region
#'   \item Landscape: per-chromosome modification density (faceted)
#'   \item Bar chart: per-chromosome modification site counts (full width bottom)
#' }
#'
#' @param mod_data data.frame from read_mod_bam(); with several samples
#'   (combine_mod_data()) every panel switches to per-sample comparison
#' @param type "composition" (Figure 1) or "genomic" (Figure 2).
#' @param chrom Chromosome for genome_track (auto-detected if NULL).
#' @param bin_width Bin width for landscape (default: 1e5).
#' @param prob_binwidth Probability bin width passed to the density panel
#'   (default: 0.02, see [plot_mod_density()]).
#' @param sample_labels Sample display names, replacing the `sample` factor
#'   levels in every panel's legend/strips: a named vector maps by level
#'   (partial renames safe), an unnamed vector must cover every sample in order
#' @param sample_colors Named colour vector for the `sample` levels (default:
#'   `palette_colors("Set1", n)`; matched against the RENAMED levels when
#'   `sample_labels` is given).
#' @param sample_alpha Overall layer opacity in [0, 1] (default 1 = opaque),
#'   passed to every panel.
#' @param mod_colors Optional named colour vector for the composition donut
#'   (see [plot_mod_composition()]).
#' @param chart_type "donut" (default) or "pie" for the composition panel
#'   (see [plot_mod_composition()]).
#' @param RNA_mode If TRUE, DNA-ambiguous mod names (`6mA`/`5mC`) display
#'   under their RNA names (`m6A`/`m5C`) in every panel.
#' @param theme Theme name passed to every panel: classic (default, framed),
#'   bw, minimal, gray, dark, light, void, nanopre, track, chrom
#' @param output_dir Output directory for PDFs. If NULL, returns grob without saving.
#' @return A patchwork wrapped composition; also saves PDFs to
#'   \code{output_dir} if provided.
#' @export
#' @param ... Deprecated RNA-family spellings (`rna_mode` etc.) still arrive
#'   here and redirect to the capitalised name with a warning; anything else
#'   is reported as an unknown argument.
plot_summary_composite <- function(
  mod_data,
  type = c("composition", "genomic"),
  chrom = NULL, bin_width = 1e5,
  sample_labels = NULL, sample_colors = NULL, sample_alpha = 1,
  mod_colors = NULL, chart_type = "donut", prob_binwidth = 0.02,
  theme = "classic", RNA_mode = FALSE,
  ...,
  output_dir = NULL
) {
  # RNA-family rename redirect (gxh 26-11-29): the old lower-case spellings
  # keep resolving through `...` with a deprecation warning.
  dots_rna <- list(...)
  dots_rna <- dots_rna[!vapply(dots_rna, is.null, logical(1))]
  rna_renamed <- c(rna_mode = "RNA_mode")
  rna_old <- intersect(names(dots_rna), names(rna_renamed))
  for (nm in rna_old)
    warning("`", nm, "` is deprecated; use `", rna_renamed[[nm]], "`.",
            call. = FALSE)
  if (length(rna_old) && !"RNA_mode" %in% names(match.call())[-1])
    RNA_mode <- dots_rna[[rna_old[1L]]]
  dots_rna[rna_old] <- NULL
  if (length(dots_rna))
    warning("Ignoring unknown plot_summary_composite argument(s): ",
            paste(names(dots_rna), collapse = ", "), call. = FALSE)

  type <- match.arg(type)
  alpha <- qc_check_alpha(sample_alpha)

  if (!is.null(output_dir)) {
    dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  }

  if (type == "composition") {
    p1 <- plot_mod_composition(mod_data, chart_type = chart_type,
                               sample_labels = sample_labels,
                               mod_colors = mod_colors, sample_alpha = alpha, RNA_mode = RNA_mode)
    p2 <- plot_mod_density(mod_data, sample_labels = sample_labels,
                           sample_colors = sample_colors, sample_alpha = alpha,
                           prob_binwidth = prob_binwidth, theme = theme, RNA_mode = RNA_mode)
    p3 <- plot_cooccurrence(mod_data, sample_labels = sample_labels,
                            sample_colors = sample_colors, sample_alpha = alpha,
                            theme = theme, RNA_mode = RNA_mode)
    p4 <- plot_metagene(mod_data, sample_labels = sample_labels,
                        sample_colors = sample_colors, sample_alpha = alpha,
                        theme = theme, RNA_mode = RNA_mode)
    grob <- arrange_plots(list(p1, p2, p3, p4),
      design = c("AB", "CD")
    )
    if (!is.null(output_dir)) {
      pdf(file.path(output_dir, "QC_composition.pdf"), width = 12, height = 10)
      grid::grid.draw(grob)
      dev.off()
      message("Saved: ", file.path(output_dir, "QC_composition.pdf"))
    }
  } else {
    df <- as.data.frame(mod_data)
    if (is.null(chrom)) {
      chr_counts <- sort(table(df$chr), decreasing = TRUE)
      chrom <- names(chr_counts)[1]
      if (!is.na(chrom)) {
        message("plot_summary_composite(): chrom not given, using the most ",
                "abundant chromosome \"", chrom, "\"")
      }
    }
    pos <- df$pos[df$chr == chrom]
    pos <- pos[!is.na(pos)]
    if (length(pos) > 0) {
      reg_start <- max(1, min(pos) - 5000)
      reg_end <- max(pos) + 5000
    } else {
      # an empty frame cannot locate a window: fail loudly instead of
      # plotting a fabricated chr...:1-100000 rectangle
      stop("plot_summary_composite(): no positioned calls for chromosome \"",
           chrom, "\" -- cannot derive a genomic window")
    }

    p1 <- plot_genome_track(mod_data,
      chrom = chrom,
      start = reg_start, end = reg_end,
      sample_labels = sample_labels, sample_colors = sample_colors,
      sample_alpha = alpha, theme = theme, RNA_mode = RNA_mode
    )
    p2 <- plot_mod_landscape(mod_data, bin_width = bin_width,
                             sample_labels = sample_labels,
                             sample_colors = sample_colors,
                             sample_alpha = alpha, theme = theme,
                             RNA_mode = RNA_mode)
    p3 <- plot_mod_frequency(mod_data, sample_labels = sample_labels,
                             sample_colors = sample_colors,
                             sample_alpha = alpha, theme = theme,
                             RNA_mode = RNA_mode)

    grob <- arrange_plots(list(p1, p2, p3),
      design = c("AC", "BB")
    )
    if (!is.null(output_dir)) {
      pdf(file.path(output_dir, "QC_genomic.pdf"), width = 14, height = 10)
      grid::grid.draw(grob)
      dev.off()
      message("Saved: ", file.path(output_dir, "QC_genomic.pdf"))
    }
  }

  invisible(grob)
}
