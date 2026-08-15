#' Mod-space coordinate system
#'
#' @references  et al. (2022) , Bioinformatics 38(11):3109-3112


#' Convert genomic positions to mod-space indices
#'
#' @param positions Numeric vector of genomic positions (1-based)
#' @return Integer vector of mod-space indices, same length as positions
#' @export
to_mod_space <- function(positions) {
  if (length(positions) == 0) {
    return(integer(0))
  }
  to_mod_space_cpp(positions)
}


#' Build the mapping between genomic and mod-space coordinates
#'
#' @param positions Numeric vector of genomic positions (1-based)
#' @return data.frame with columns: genomic_pos, mod_space_pos
#' @export
build_mod_space_map <- function(positions) {
  if (length(positions) == 0) {
    return(data.frame(genomic_pos = integer(0), mod_space_pos = integer(0)))
  }
  result <- build_mod_space_map_cpp(positions)
  data.frame(
    genomic_pos = result[[1]],
    mod_space_pos = result[[2]],
    stringsAsFactors = FALSE
  )
}


#' Convert mod-space index back to genomic position
#'
#' @param mod_pos Integer vector of mod-space indices
#' @param mod_map data.frame from build_mod_space_map()
#' @return Numeric vector of genomic positions (NA for indices not in map)
#' @export
mod_to_genomic <- function(mod_pos, mod_map) {
  mod_map$genomic_pos[match(mod_pos, mod_map$mod_space_pos)]
}


#' Build data for the mod-space link panel
#'
#' @param mod_map data.frame from build_mod_space_map()
#' @param genomic_start Start of the genomic region
#' @param genomic_end End of the genomic region
#' @return data.frame with columns: x (genomic pos), xend, y, yend
#' @export
build_mod_space_link_data <- function(mod_map, genomic_start, genomic_end) {
  if (nrow(mod_map) == 0) {
    return(data.frame(
      x = numeric(0), xend = numeric(0),
      y = numeric(0), yend = numeric(0)
    ))
  }
  data.frame(
    x = mod_map$genomic_pos,
    xend = mod_map$genomic_pos,
    y = 0,
    yend = 1,
    stringsAsFactors = FALSE
  )
}


#' Calculate auto mod-space spacing
#'
#' @param mod_map data.frame from build_mod_space_map()
#' @param max_ticks Maximum number of ticks to display (default: 1200)
#' @return Integer spacing value
#' @export
auto_mod_space <- function(mod_map, max_ticks = 1200) {
  n <- nrow(mod_map)
  if (n <= max_ticks) {
    return(1L)
  }
  as.integer(round(n / max_ticks))
}


#' Filter mod-space map to display ticks at regular intervals
#'
#' @param mod_map data.frame from build_mod_space_map()
#' @param spacing Integer spacing between displayed ticks
#' @return data.frame filtered to every spacing-th row
#' @export
subsample_mod_space <- function(mod_map, spacing = 1) {
  if (spacing <= 1 || nrow(mod_map) == 0) {
    return(mod_map)
  }
  idx <- seq(1, nrow(mod_map), by = spacing)
  mod_map[idx, , drop = FALSE]
}
