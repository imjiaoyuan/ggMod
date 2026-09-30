
#' Phasing: split reads by haplotype (HP/PS tags from WhatsHap)
#'
#' When reads carry HP (haplotype) tags, they can be grouped by parental
#' origin. This module extracts HP/PS tags from BAM files and restructures
#' the sample list so each haplotype group is plotted as a virtual sample.

#' Scan a BAM region for HP/PS phasing tags plus full modification data
#'
#' Reads all alignments in the given region with HP and MM/ML tags so the
#' chunk can be reused by the main modification extraction loop, avoiding
#' a duplicate scanBam call.
#'
#' @param bam_path Path to indexed BAM file.
#' @param chrom Chromosome name.
#' @param start Region start (1-based).
#' @param end Region end (1-based).
#' @param ignore_ps If TRUE, skip PS tag; read HP only.
#' @param min_mapq Minimum MAPQ filter (0 = no filter).
#' @return A list with \code{chunk} (scanBam result) and \code{hp_map}
#'   (named integer vector: read_id -> HP value).
#' @keywords internal
scan_phased_bam <- function(bam_path, chrom, start, end,
                            ignore_ps = FALSE, min_mapq = 0L) {
  what_fields <- c("qname", "flag", "pos", "cigar", "seq")
  tag_fields <- c(mod_tag_fields(), "HP")
  if (!ignore_ps) tag_fields <- c(tag_fields, "PS")
  if (min_mapq > 0L) what_fields <- c(what_fields, "mapq")

  sbp <- Rsamtools::ScanBamParam(
    what = what_fields,
    which = GenomicRanges::GRanges(chrom, IRanges::IRanges(start, end)),
    tag  = tag_fields
  )
  chunk <- Rsamtools::scanBam(bam_path, param = sbp)[[1]]
  chunk$tag <- coalesce_mod_tags(chunk$tag)

  hp_vals <- if (is.null(chunk$tag$HP)) {
    rep(0L, length(chunk$qname))
  } else {
    chunk$tag$HP
  }
  hp_vals[is.na(hp_vals)] <- 0L
  hp_map <- setNames(hp_vals, chunk$qname)

  list(chunk = chunk, hp_map = hp_map)
}


#' Build haplotype-grouped sample lists from HP maps
#'
#' Given per-BAM HP maps, creates expanded sample lists where each
#' haplotype group (HP1, HP2, ...) becomes a virtual sample with a
#' suffixed label. Optionally includes unphased reads (HP=0).
#'
#' @param hp_by_read Named list of HP maps (one per original BAM).
#' @param labels Original sample labels.
#' @param colors Original sample colours.
#' @param bam_paths Original BAM paths.
#' @param include_unphased If TRUE, include HP=0 reads as "unphased" group.
#' @param phase_labels Custom HP labels, in either accepted form: a named
#'   vector (\code{c(HP1 = "Maternal", HP2 = "Paternal")}) or
#'   -style "hp:name" strings
#'   (\code{c("1:Father", "2:Mother")} — also accepted as one
#'   comma-separated string).
#' @return A list with \code{bam_paths}, \code{labels}, \code{colors}
#'   (all character vectors for the expanded virtual samples),
#'   \code{orig_index} (source sample index per virtual sample, so per-BAM
#'   metadata like \code{is_ct} can follow the expansion),
#'   \code{hp_by_read} (the input, passed through),
#'   and \code{hp_label_map} (resolved label lookup).
#' @keywords internal
build_haplotype_groups <- function(hp_by_read, labels, colors, bam_paths,
                                   include_unphased = FALSE,
                                   phase_labels = NULL) {
  # Parse custom phase labels
  hp_label_map <- parse_phase_labels(phase_labels)

  phased_bams   <- character(0)
  phased_labels <- character(0)
  phased_colors <- character(0)
  orig_index    <- integer(0)   # source sample per emitted group

  for (s in seq_along(bam_paths)) {
    hp_map <- hp_by_read[[bam_paths[s]]]
    unique_hps <- sort(unique(hp_map))

    # An unphased BAM (no HP tags at all) must not silently contribute zero
    # virtual samples - keep it unsplit instead
    if (all(unique_hps == 0)) {
      message(labels[s], ": no HP tags found (unphased) - keeping sample unsplit")
      phased_bams   <- c(phased_bams, bam_paths[s])
      phased_labels <- c(phased_labels, labels[s])
      phased_colors <- c(phased_colors, colors[s])
      orig_index    <- c(orig_index, s)
      next
    }

    for (hp in unique_hps) {
      if (hp == 0 && !include_unphased) next
      hp_key  <- if (hp == 0) "unphased" else paste0("HP", hp)
      hp_name <- hp_label_map[[hp_key]] %||% hp_key
      phased_bams   <- c(phased_bams, bam_paths[s])
      phased_labels <- c(phased_labels, paste(labels[s], hp_name, sep = "_"))
      phased_colors <- c(phased_colors, colors[s])
      orig_index    <- c(orig_index, s)
    }
  }

  list(
    bam_paths     = phased_bams,
    labels        = phased_labels,
    colors        = phased_colors,
    orig_index    = orig_index,
    hp_by_read    = hp_by_read,
    hp_label_map  = hp_label_map
  )
}


#' Parse user-supplied phase labels into an HP-key lookup
#
#' Accepts either form for every entry:
#' \itemize{
#'   \item named vector: \code{c(HP1 = "Maternal", HP2 = "Paternal")}
#'   (also the older \code{"HP1=Maternal"} string spelling);
#'   \item -style \code{"hp:name"} strings:
#'     \code{c("1:Father", "2:Mother")} - one entry per haplotype, or a
#'     single comma-separated string \code{"1:Father,2:Mother"}.
#' }
#' Keys normalise to \code{HP1}/\code{HP2}/.../\code{unphased}; an
#' unrecognised entry warns and is dropped.
#
#' @param phase_labels Character vector in either form above.
#' @return Named list keyed by \code{HP<N>}/\code{unphased}.
#' @keywords internal
parse_phase_labels <- function(phase_labels) {
  if (is.null(phase_labels) || length(phase_labels) == 0) return(list())
  # A single comma-separated  string ("1:Father,2:Mother")
  # splits into entries; named-vector and "HP1=X" forms contain no comma.
  if (length(phase_labels) == 1 && grepl(",", phase_labels, fixed = TRUE) &&
      is.null(names(phase_labels))) {
    phase_labels <- strsplit(phase_labels, ",", fixed = TRUE)[[1]]
  }
  hp_label_map <- list()
  for (i in seq_along(phase_labels)) {
    pl <- phase_labels[[i]]
    nm <- names(phase_labels)[i]
    # Named element c(HP1 = "Maternal"): the name IS the key.
    if (!is.null(nm) && nzchar(nm)) {
      kv <- c(nm, pl)
    } else if (grepl(":", pl, fixed = TRUE)) {
      kv <- strsplit(pl, ":", fixed = TRUE)[[1]]
    } else if (grepl("=", pl, fixed = TRUE)) {
      kv <- strsplit(pl, "=", fixed = TRUE)[[1]]
    } else {
      kv <- NULL
    }
    if (is.null(kv) || length(kv) != 2) {
      warning("Unrecognised phase_labels entry: '", pl, "' ", call. = FALSE)
      next
    }
    key <- trimws(kv[1])
    if (grepl("^[0-9]+$", key)) key <- paste0("HP", key)
    val <- trimws(kv[2])
    if (!grepl("^(HP[0-9]+|unphased)$", key)) {
      warning("phase_labels key must be HP<N> or a number, got: '", key,
              "'", call. = FALSE)
      next
    }
    hp_label_map[[key]] <- val
  }
  hp_label_map
}


#' Resolve HP filter value from a phased sample label
#'
#' Given a label like \code{"sample_HP1"} or \code{"sample_Maternal"},
#' returns the integer HP value to filter on, or NULL if unresolvable.
#'
#' @param label A sample label possibly suffixed with \code{_HP<N>},
#'   \code{_unphased}, or a custom phase label.
#' @param hp_label_map Resolved label map from \code{build_haplotype_groups()}.
#' @return Integer HP value or NULL.
#' @keywords internal
resolve_hp_filter <- function(label, hp_label_map) {
  hp_suffix <- strsplit(label, "_")[[1]]
  hp_suffix <- hp_suffix[length(hp_suffix)]

  if (grepl("^HP", hp_suffix)) {
    hp_filter <- as.integer(sub("^HP", "", hp_suffix))
    if (is.na(hp_filter)) return(0L)
    return(hp_filter)
  }

  if (hp_suffix == "unphased") {
    return(0L)
  }

  # Custom label: look up original HP key
  for (key in names(hp_label_map)) {
    if (hp_label_map[[key]] == hp_suffix) {
      if (key == "unphased") return(0L)
      return(as.integer(sub("^HP", "", key)))
    }
  }

  NULL
}
