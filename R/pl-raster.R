# Reads-panel rasterisation (ggrastr-backed)
#
# Deep single-sample locus data (hundreds of reads x hundreds of calls) paints
# hundreds of thousands of vector dots/segments into the PDF — tens of MB that
# editors struggle to open. Delegating to ggrastr::rasterise() re-renders a
# layer through an offscreen bitmap and splices the pixels back as a single
# raster grob, so the panel reads identically while the PDF carries one image
# per rasterised layer. Text, frames, gutters and every other panel stay
# vector. (A hand-rolled grob-offscreen variant was tried first and abandoned:
# under ggplot2 4.x + cairo the nested device capture interacted with the
# running page — panels came out empty.)
#
# The captured image must NOT be the first graphic after a semi-transparent
# FILL on the base pdf() device: that device tracks fill opacity (PDF `ca`)
# in its graphics state and only rewrites the state when the next fill CHANGES
# it — vector strokes/points touch only stroke opacity (`CA`), so after a
# translucent highlight rect (or a translucent smooth/coverage fill) the
# leaked ca multiplies every pixel of the following raster image and the whole
# panel washes out. ggrastr's own /AIS gs cannot fix it (AIS only routes the
# image mask through alpha, it does not set ca). Drawing any OPAQUE fill
# first makes the device emit a ca=1 state, so panel_reads inserts a
# zero-area reset rect after the highlight rects and BEFORE the rasterised
# layers (ggplot draws layers strictly in order, so "before the images" is
# the only position that works); cairo_pdf (which pushes state per primitive)
# and screen/PNG devices are unaffected either way.

#' Rasterise one ggplot2 layer (or pass anything else through)
#'
#' @param lay A ggplot2 layer object (LayerInstance); non-layers pass through.
#' @param raster_dpi Raster resolution in dots per inch.
#' @return The layer with its data ink rasterised.
#' @keywords internal
rasterize_layer <- function(lay, raster_dpi = 300) {
  # scale_* objects sit in the same L list as layers; pass them through
  if (!inherits(lay, "Layer")) return(lay)
  if (!requireNamespace("ggrastr", quietly = TRUE)) {
    stop("Rasterising the reads panel needs the 'ggrastr' package: ",
         "install.packages('ggrastr')")
  }
  ggrastr::rasterise(lay, dpi = raster_dpi)
}

#' Reset the base pdf() device fill-opacity state before rasterised layers
#'
#' A zero-area opaque fill. The base `pdf()` device only rewrites the PDF
#' fill-opacity graphics state when an emitted fill's alpha differs from the
#' current state; after a semi-transparent fill (highlight boxes, smooth
#' ribbons, ...) the stale `ca` silently multiplies the next drawn RASTER
#' image — with ggrastr-rasterised layers this washed out the whole reads
#' panel. An (invisible) opaque fill forces the device to emit a ca=1 state
#' before the image XObjects; on cairo_pdf/screen devices it is a harmless
#' no-op grob.
#'
#' @return A zero-area rectGrob; insert it AFTER any translucent fills and
#'   BEFORE the rasterised layers, at finite data coordinates (Inf rows are
#'   dropped by ggplot2's remove_missing and the fill would never be emitted).
#' @keywords internal
raster_state_reset <- function(x, y) {
  ggplot2::annotate("rect",
    xmin = x, xmax = x, ymin = y, ymax = y,
    fill = "white", alpha = 1, color = NA, linewidth = 0)
}
