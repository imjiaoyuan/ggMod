
#' Unified ggMod ggplot2 theme
#'
#' A single theme entry-point that covers all three ggMod plot contexts:
#' \code{"nanopre"} (general-purpose), \code{"track"} (track-level, no
#' y-axis), and \code{"chrom"} (chromosome-level, angled x-axis labels).
#'
#' @param type Character: \code{"nanopre"} (default), \code{"track"}, or
#'   \code{"chrom"}.
#' @param base_size Base font size (default 11 in theme_ggmod; standalone
#'   wrappers default to 12 for nanopre, 10 for track and 11 for chrom).
#' @param base_family Base font family (default: \code{""}).
#' @param grid Logical; show panel grid lines? (default: \code{TRUE}).
#' @param base_color Primary text/line colour applied to axis text, axis
#'   lines, and strip text (default: \code{"#374151"}).
#' @param ... Additional theme elements passed to \code{ggplot2::theme()}.
#' @return A ggplot2 theme object.
#' @export
theme_ggmod <- function(type = c("nanopre", "track", "chrom"),
                        base_size = 11, base_family = "",
                        grid = TRUE, base_color = "#374151", ...) {
  type <- match.arg(type)

  t <- ggplot2::theme_bw(base_size = base_size, base_family = base_family) +
    ggplot2::theme(
      plot.title       = ggplot2::element_text(
        face = "bold", size = ggplot2::rel(1.2), hjust = 0,
        margin = ggplot2::margin(b = 8)
      ),
      plot.subtitle    = ggplot2::element_text(
        face = "plain", size = ggplot2::rel(0.9), hjust = 0,
        color = "#6B7280",
        margin = ggplot2::margin(b = 10)
      ),
      plot.caption     = ggplot2::element_text(
        color = "#9CA3AF", size = ggplot2::rel(0.75), hjust = 1
      ),
      strip.background = ggplot2::element_rect(
        fill = "#F3F4F6", color = NA
      ),
      strip.text       = ggplot2::element_text(
        face   = "bold", size = ggplot2::rel(0.9),
        color  = base_color
      ),
      axis.title       = ggplot2::element_text(
        face = "plain", size = ggplot2::rel(0.95), color = base_color
      ),
      axis.text        = ggplot2::element_text(color = base_color),
      legend.position  = "bottom",
      legend.title     = ggplot2::element_text(
        face = "bold", size = ggplot2::rel(0.85)
      ),
      legend.text      = ggplot2::element_text(size = ggplot2::rel(0.8)),
      legend.key.size  = ggplot2::unit(0.8, "lines"),
      panel.spacing    = ggplot2::unit(1.5, "lines"),
      panel.border     = ggplot2::element_blank()
    )

  if (!grid) {
    t <- t + ggplot2::theme(
      panel.grid.major = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank()
    )
  }

  if (type == "track") {
    t <- t + ggplot2::theme(
      axis.title.y        = ggplot2::element_blank(),
      axis.text.y         = ggplot2::element_blank(),
      axis.ticks.y        = ggplot2::element_blank(),
      panel.border        = ggplot2::element_blank(),
      axis.line.x         = ggplot2::element_line(
        color = base_color, linewidth = 0.3
      ),
      panel.grid.major.y  = ggplot2::element_blank(),
      panel.grid.minor.y  = ggplot2::element_blank()
    )
  } else if (type == "chrom") {
    t <- t + ggplot2::theme(
      axis.text.x = ggplot2::element_text(
        angle = 45, hjust = 1, size = ggplot2::rel(0.85)
      ),
      panel.grid.major.x = ggplot2::element_blank()
    )
  }

  # Apply explicit overrides last; passing them beside the defaults made
  # duplicate elements such as axis.text fail with "multiple actual arguments".
  overrides <- list(...)
  if (length(overrides)) t <- t + do.call(ggplot2::theme, overrides)
  t
}


# Backward-compatible aliases

#' @export
#' @rdname theme_ggmod
theme_nanopre <- function(base_size = 12, base_family = "", grid = TRUE) {
  theme_ggmod("nanopre", base_size = base_size, base_family = base_family,
              grid = grid)
}

#' @export
#' @rdname theme_ggmod
theme_track <- function(base_size = 10, base_family = "") {
  theme_ggmod("track", base_size = base_size, base_family = base_family,
              grid = FALSE)
}

#' @export
#' @rdname theme_ggmod
theme_chrom <- function(base_size = 11, base_family = "") {
  theme_ggmod("chrom", base_size = base_size, base_family = base_family)
}


#' Resolve a theme name to a complete ggplot2 theme
#'
#' Shared resolution for the `theme =` argument of the standalone plot
#' functions (scatter, volcano, heatmap, ...). The default `"bw"` keeps the
#' dark `panel.border` frame those figures are reviewed against; "nanopre"
#' is the frameless house theme.
#'
#' @param theme Theme name; see [plot_locus()] for the full list.
#' @param base_size Base font size.
#' @return A ggplot2 theme object.
#' @keywords internal
resolve_theme_choice <- function(
  theme = c("bw", "classic", "minimal", "gray", "dark", "light", "void",
            "nanopre", "track", "chrom"),
  base_size = 11
) {
  theme <- match.arg(theme)
  switch(theme,
    bw       = ggplot2::theme_bw(base_size = base_size),
    classic  = ggplot2::theme_classic(base_size = base_size),
    minimal  = ggplot2::theme_minimal(base_size = base_size),
    gray     = ggplot2::theme_gray(base_size = base_size),
    dark     = ggplot2::theme_dark(base_size = base_size),
    light    = ggplot2::theme_light(base_size = base_size),
    void     = ggplot2::theme_void(base_size = base_size),
    nanopre  = theme_ggmod("nanopre", base_size = base_size),
    track    = theme_ggmod("track", base_size = base_size),
    chrom    = theme_ggmod("chrom", base_size = base_size)
  )
}


#' Resolve a colours argument that accepts a palette name or explicit colours
#'
#' The plot-level `colors =` arguments accept either a palette name (resolved
#' through [palette_colors()]) or explicit colours (`#RRGGBB[AA]` hex or R
#' colour names) - passing a hex vector used to fall through to the unknown
#' palette-name path and silently render tab10 blue.
#'
#' @param colors Palette name, or a character vector of colours. A named
#'   vector matches `keys` case-insensitively (unknown names error); an
#'   unnamed vector fills `keys` positionally, leaving uncovered slots NA.
#' @param keys Key names the colours apply to.
#' @param recycle Recycle an unnamed vector to cover every key (mod scales).
#' @return Named character vector aligned to `keys`; slots the argument did
#'   not cover are NA (callers substitute their own defaults).
#' @keywords internal
resolve_colors <- function(colors, keys, recycle = FALSE) {
  if (is.null(colors) || !length(colors)) {
    return(stats::setNames(rep(NA_character_, length(keys)), keys))
  }
  if (!is.character(colors)) {
    stop("colors must be a palette name or a colour vector")
  }
  explicit <- all(grepl("^#([0-9A-Fa-f]{6}|[0-9A-Fa-f]{8})$", colors) |
                    colors %in% grDevices::colors())
  if (!explicit) {
    cols <- palette_colors(colors, max(length(keys), 2L))
    cols <- rep(cols, length.out = length(keys))[seq_along(keys)]
    return(stats::setNames(cols, keys))
  }
  nm <- names(colors)
  named <- !is.null(nm) && any(nzchar(nm))
  if (named) {
    hit <- match(tolower(nm[nzchar(nm)]), tolower(keys))
    if (anyNA(hit)) {
      stop("unknown colour name(s): ",
           paste(nm[nzchar(nm)][is.na(hit)], collapse = ", "))
    }
    out <- stats::setNames(rep(NA_character_, length(keys)), keys)
    out[hit] <- unname(colors)[nzchar(nm)]
    out
  } else if (recycle) {
    stats::setNames(rep(unname(colors), length.out = length(keys)), keys)
  } else {
    out <- stats::setNames(rep(NA_character_, length(keys)), keys)
    n <- min(length(colors), length(keys))
    out[seq_len(n)] <- unname(colors)[seq_len(n)]
    out
  }
}


#' Resolve a named colour palette to hex colours
#'
#' Returns a character vector of `n` hex colours from a named palette
#' (viridis, magma, mako, Blues, tab10, Set1) or an auto-generated ramp.
#'
#' @param palette_name Character string naming the palette.
#' @param n Integer number of colours to return.
#' @return Character vector of hex colour strings.
#' @keywords internal
palette_colors <- function(palette_name, n) {
  if (n <= 0) {
    return(character(0))
  }
  palettes <- list(
    "viridis" = c(
      "#440154", "#482878", "#3E4A89", "#31688E", "#26828E",
      "#1F9E89", "#35B779", "#6DCD59", "#B4DE2C", "#FDE725"
    ),
    "magma" = c(
      "#000004", "#180F3D", "#440F76", "#721F81", "#9E2F7F",
      "#CD4071", "#F1605D", "#FD9567", "#FECA8D", "#FCFDBF"
    ),
    "mako" = c(
      "#0B0405", "#1A2637", "#224B5E", "#2C6C6E", "#3B8C6E",
      "#56A968", "#80C45E", "#B6D953", "#F0E946", "#DEF5E5"
    ),
    "Blues" = c(
      "#F7FBFF", "#DEEBF7", "#C6DBEF", "#9ECAE1", "#6BAED6",
      "#4292C6", "#2171B5", "#08519C", "#08306B"
    ),
    "tab10" = c(
      "#1F77B4", "#FF7F0E", "#2CA02C", "#D62728", "#9467BD",
      "#8C564B", "#E377C2", "#7F7F7F", "#BCBD22", "#17BECF"
    ),
    "Set1" = c(
      "#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#FF7F00",
      "#FFFF33", "#A65628", "#F781BF", "#999999"
    ),
    "highlight" = c(
      "#FCBBA1", "#F79F7E", "#F2825C", "#EE6539", "#E94716"
    ),
    "browser" = c(
      "#2F6FB6", "#6BAED6", "#2171B5", "#08519C", "#9ECAE1",
      "#3E7FBF", "#1F4E79", "#7FB3D8"
    )
  )
  cols <- if (palette_name %in% names(palettes)) {
    palettes[[palette_name]]
  } else {
    c(
      "#1F77B4", "#FF7F0E", "#2CA02C", "#D62728", "#9467BD",
      "#8C564B", "#E377C2", "#7F7F7F", "#BCBD22", "#17BECF"
    )
  }
  if (n <= length(cols)) {
    return(cols[1:n])
  }
  grDevices::colorRampPalette(cols)(n)
}
