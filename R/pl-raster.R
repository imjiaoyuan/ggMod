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
