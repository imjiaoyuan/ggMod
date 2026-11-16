#' BED annotation utilities
#'


#' Read BED annotations within a genomic region
#'
#' @param path Path to BED file
#' @param chrom Chromosome to filter (NULL = all)
#' @param region_start Start of region (1-based genomic)
#' @param region_end End of region (1-based genomic)
#' @return A data.frame with chrom, start (1-based inclusive), end (1-based
#'   inclusive), label, strand and color; an empty typed frame if no rows overlap.
#' @export
read_bed_annotations <- function(path, chrom = NULL, region_start = NULL,
                                 region_end = NULL) {
  empty_bed <- function() data.frame(
    chrom = character(0), start = integer(0), end = integer(0),
    label = character(0), strand = character(0), color = character(0),
    stringsAsFactors = FALSE
  )
  if (!file.exists(path)) {
    stop("BED file not found: ", path)
  }

  # Stream in chunks (gzfile handles plain and gzipped transparently): a
  # genome-wide peak BED materialised in one readLines was hundreds of MB,
  # then double-filtered in R before the C parser discarded the rest
  con <- gzfile(path, "rb")
  on.exit(close(con), add = TRUE)
  chunks <- list()
  repeat {
    lines <- readLines(con, n = 1000000L, warn = FALSE)
    if (length(lines) == 0L) break
    lines <- lines[substr(lines, 1L, 1L) != "#" & nzchar(trimws(lines))]
    if (length(lines) == 0L) next
    df <- parse_bed_lines_cpp(lines, chrom, region_start, region_end)
    if (!is.null(df) && nrow(df) > 0) chunks[[length(chunks) + 1L]] <- df
  }
  if (length(chunks) == 0L) return(empty_bed())
  result <- do.call(rbind, chunks)
  if (is.null(result) || nrow(result) == 0) {
    return(data.frame(
      chrom = character(0), start = integer(0), end = integer(0),
      label = character(0), strand = character(0), color = character(0),
      stringsAsFactors = FALSE
    ))
  }
  result
}


#' Read UCSC cytoband annotations
#'
#' Reads a UCSC \code{cytoBand.txt} file (5 tab-separated columns: chrom,
#' chromStart, chromEnd, band name, gieStain) and returns the bands of one
#' chromosome as 1-based inclusive coordinates. Plain and gzip/bgzip
#' compressed files are read transparently. Naming styles are bridged
#' automatically (a \code{"chr1"} query matches \code{"1"} rows and vice
#' versa). Download per assembly from UCSC, e.g.
#' \code{https://hgdownload.soe.ucsc.edu/goldenPath/mm10/database/cytoBand.txt.gz}.
#' Mitochondrial chromosomes carry no cytobands and return NULL.
#'
#' @param path Path to cytoBand.txt or cytoBand.txt.gz.
#' @param chrom Chromosome to keep (NULL = all chromosomes).
#' @return data.frame with columns chrom, start (1-based), end (1-based,
#'   inclusive), name, gieStain; NULL when the chromosome has no bands.
#' @export
read_cytoband <- function(path, chrom = NULL) {
  if (!file.exists(path)) stop("Cytoband file not found: ", path)
  con <- gzfile(path, "rt")  # text mode: read.table() pushBack needs it
  on.exit(close(con), add = TRUE)
  df <- utils::read.table(
    con, sep = "\t", quote = "", comment.char = "#",
    colClasses = "character", fill = TRUE, header = FALSE
  )
  if (ncol(df) < 5L) stop("Cytoband file must have 5 columns: ", path)
  df <- df[seq_len(5L)]
  names(df) <- c("chrom", "start0", "end0", "name", "gieStain")
  vals <- suppressWarnings(as.integer(df$start0))
  df <- df[!is.na(vals), , drop = FALSE]  # drop any header row
  df$start <- as.integer(df$start0) + 1L  # 0-based half-open -> 1-based inclusive
  df$end   <- as.integer(df$end0)
  df <- df[, c("chrom", "start", "end", "name", "gieStain")]
  if (is.null(chrom)) return(df)
  hits <- df[df$chrom == chrom, , drop = FALSE]
  if (nrow(hits) == 0L) {
    alt <- if (startsWith(chrom, "chr")) sub("^chr", "", chrom)
           else paste0("chr", chrom)
    hits <- df[df$chrom == alt, , drop = FALSE]
  }
  if (nrow(hits) == 0L) return(NULL)
  hits
}


#' Pack BED annotations to avoid overlapping labels
#'
#' @param bed_data data.frame from read_bed_annotations()
#' @param region_start Region start for relative positioning
#' @param padding Vertical gap between annotation rows (unused, kept for compat)
#' @return Input rows sorted by start, with added ypos (row index),
#'   rel_start and rel_end. Genomic start/end columns are retained.
#' @export
pack_bed_annotations <- function(bed_data, region_start, padding = 0.7) {
  if (nrow(bed_data) == 0) {
    bed_data$ypos <- integer(0)
    bed_data$rel_start <- integer(0)
    bed_data$rel_end <- integer(0)
    return(bed_data)
  }

  # Sort by start position for efficient packing
  bed_data <- bed_data[order(bed_data$start), ]

  # Call C++ implementation
  result <- pack_bed_annotations_cpp(bed_data$start, bed_data$end, region_start)

  bed_data$ypos <- result[[1]]
  bed_data$rel_start <- result[[2]]
  bed_data$rel_end <- result[[3]]

  bed_data
}


#' Create a ggplot2 layer for BED annotations
#'
#' @param bed_data data.frame from read_bed_annotations() after pack_bed_annotations()
#' @param height Height of each annotation block in y-units (default: 0.8)
#' @param colors Named or indexed vector of fill colors
#' @param show_labels Show annotation labels (default: TRUE)
#' @param label_size Font size for labels
#' @return A list of ggplot2 layer objects
#' @export
layer_bed_annotations <- function(bed_data, height = 0.8,
                                  colors = NULL, show_labels = TRUE,
                                  label_size = 3) {
  if (nrow(bed_data) == 0) {
    return(list(ggplot2::geom_blank()))
  }

  layers <- list()

  # Default colors
  if (is.null(colors)) {
    colors <- rep("#4A90D9", nrow(bed_data))
  }
  # Map colors to rows
  if (length(colors) < nrow(bed_data)) {
    colors <- rep(colors, length.out = nrow(bed_data))
  }

  # Use per-row colors if specified in the data
  row_colors <- ifelse(
    !is.na(bed_data$color) & nchar(bed_data$color) > 0,
    bed_data$color,
    colors[seq_len(nrow(bed_data))]
  )

  # Rectangles for each annotation block. Prefer the genomic start/end when
  # present: rel_start/rel_end are region-relative (0-based offsets) and were
  # the original standalone-plot coordinates, but the layer is also composed
  # into panels that use absolute genomic coordinates (panel_genes) — mixing
  # the two expands the x-scale from ~0 to ~chr-coordinate and squeezes every
  # other layer against the right edge.
  bed_xmin <- if (!is.null(bed_data$start)) bed_data$start else bed_data$rel_start
  bed_xmax <- if (!is.null(bed_data$end)) bed_data$end else bed_data$rel_end
  rect_data <- data.frame(
    xmin = bed_xmin,
    xmax = bed_xmax,
    ymin = bed_data$ypos,
    ymax = bed_data$ypos + height,
    color = row_colors,
    stringsAsFactors = FALSE
  )

  # show.legend = FALSE: the fill/colour aesthetics are `I()`-wrapped (fixed
  # per row, no scale), so ggplot2 falls back to the geom's default key — a
  # grey `draw_key_rect` square (GeomRect's default fill is col_mix(ink,
  # paper, 0.35) = #595959, times the layer alpha) that sat next to every
  # sample key in the locus legend and made the samples look grey-filled.
  # The BED track is already named in the left gutter, so it needs no key.
  layers[[length(layers) + 1]] <- ggplot2::geom_rect(
    data = rect_data,
    mapping = ggplot2::aes(
      xmin = .data$xmin, xmax = .data$xmax,
      ymin = .data$ymin, ymax = .data$ymax,
      fill = I(.data$color), color = I(.data$color)
    ),
    alpha = 0.8,
    linewidth = 0.2,
    show.legend = FALSE
  )

  # Labels
  if (show_labels) {
    label_data <- data.frame(
      x = bed_xmin,
      y = bed_data$ypos + height / 2,
      label = ifelse(!is.na(bed_data$label), bed_data$label, ""),
      stringsAsFactors = FALSE
    )
    label_data <- label_data[nchar(label_data$label) > 0, , drop = FALSE]

    if (nrow(label_data) > 0) {
      layers[[length(layers) + 1]] <- ggplot2::geom_text(
        data = label_data,
        mapping = ggplot2::aes(x = .data$x, y = .data$y, label = .data$label),
        hjust = 0,
        size = label_size,
        color = "black",
        show.legend = FALSE
      )
    }
  }

  layers
}
