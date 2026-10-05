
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
#' @param show_phaseset If TRUE, also read the PS (phase set) tag so
#'   grouping can separate same-HP reads from different phase blocks.
#' @param min_mapq Minimum MAPQ filter (0 = no filter).
#' @return A list with \code{chunk} (scanBam result) and \code{hp_map}
#'   (named integer vector: read_id -> HP value), plus \code{ps_map}
#'   (read_id -> PS phase-set id, NA when the read carries no PS).
#' @keywords internal
scan_phased_bam <- function(bam_path, chrom, start, end,
                            show_phaseset = FALSE, min_mapq = 0L) {
  what_fields <- c("qname", "flag", "pos", "cigar", "seq")
  tag_fields <- c(mod_tag_fields(), "HP")
  if (show_phaseset) tag_fields <- c(tag_fields, "PS")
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

  ps_map <- NULL
  if (show_phaseset) {
    ps_vals <- chunk$tag$PS
    if (is.null(ps_vals)) ps_vals <- rep(NA_character_, length(chunk$qname))
    ps_vals[is.na(ps_vals)] <- NA_character_
    ps_map <- setNames(as.character(ps_vals), chunk$qname)
  }

  list(chunk = chunk, hp_map = hp_map, ps_map = ps_map)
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
#' @param show_unphased If TRUE, include HP=0 reads as "unphased" group.
#' @param phase_labels Custom HP labels, in either accepted form: a named
#'   vector (\code{c(HP1 = "Maternal", HP2 = "Paternal")}) or
#'   -style "hp:name" strings
#'   (\code{c("1:Father", "2:Mother")} — also accepted as one
#'   comma-separated string).
#' @param ps_by_read Named list of PS maps from \code{scan_phased_bam()}
#'   (one per BAM; \code{NULL} entries mean phase sets were not read).
#'   When non-NULL, grouping keys on the (PS, HP) pair: reads from different
#'   phase sets never share a virtual sample even when their HP matches.
#'   Groups missing PS keep the plain HP behaviour.
#' @return A list with \code{bam_paths}, \code{labels}, \code{colors}
#'   (all character vectors for the expanded virtual samples),
#'   \code{orig_index} (source sample index per virtual sample, so per-BAM
#'   metadata like \code{is_ct} can follow the expansion),
#'   \code{hp_by_read} (the input, passed through),
#'   \code{ps_by_read} (passed through; NULL when absent),
#'   \code{group_keys} (per virtual sample, the PS-scoped grouping key:
#'   \code{"HP<n>"} or \code{"PS<ps>|HP<n>"} — the PS-scoped form only when
#'   \code{ps_by_read} was given), and \code{hp_label_map} (resolved label
#'   lookup).
#' @keywords internal
build_haplotype_groups <- function(hp_by_read, labels, colors, bam_paths,
                                   show_unphased = FALSE,
                                   phase_labels = NULL,
                                   ps_by_read = NULL) {
  # Parse custom phase labels
  hp_label_map <- parse_phase_labels(phase_labels)

  phased_bams   <- character(0)
  phased_labels <- character(0)
  phased_colors <- character(0)
  orig_index    <- integer(0)   # source sample per emitted group
  group_keys    <- character(0) # HP<n> or PS<ps>|HP<n> per virtual sample
  use_ps <- !is.null(ps_by_read)

  for (s in seq_along(bam_paths)) {
    hp_map <- hp_by_read[[bam_paths[s]]]
    ps_map <- if (use_ps) ps_by_read[[bam_paths[s]]] else NULL
    # (PS, HP) combos keep HP order first, then phase set, so plain-HP
    # callers see the same order as before. A missing/empty map (BAM not
    # scanned) keys as a single unphased row so the unsplit branch below
    # fires, matching the old all-zero behaviour.
    combos <- if (use_ps && !is.null(ps_map)) {
      # NA ps (read carries no PS) collapses to the plain HP group
      df <- data.frame(hp = as.integer(hp_map),
                       ps = as.character(ps_map),
                       stringsAsFactors = FALSE)
      df$ps[is.na(df$ps) | !nzchar(df$ps)] <- NA
      u <- unique(df)
      u <- u[order(u$hp, is.na(u$ps), u$ps), , drop = FALSE]
      as.data.frame(u, stringsAsFactors = FALSE)
    } else {
      hps <- sort(unique(as.integer(hp_map)))
      if (length(hps) == 0L) hps <- 0L
      data.frame(hp = hps, ps = NA_character_,
                 stringsAsFactors = FALSE)
    }

    # An unphased BAM (no HP tags at all) must not silently contribute zero
    # virtual samples - keep it unsplit instead
    if (nrow(combos) == 1L && combos$hp[1] == 0L && is.na(combos$ps[1])) {
      message(labels[s], ": no HP tags found (unphased) - keeping sample unsplit")
      phased_bams   <- c(phased_bams, bam_paths[s])
      phased_labels <- c(phased_labels, labels[s])
      phased_colors <- c(phased_colors, colors[s])
      orig_index    <- c(orig_index, s)
      group_keys    <- c(group_keys, NA_character_)
      next
    }

    for (i in seq_len(nrow(combos))) {
      hp <- combos$hp[i]
      ps <- combos$ps[i]
      if (hp == 0 && !show_unphased) next
      hp_key <- if (hp == 0) "unphased" else paste0("HP", hp)
      hp_name <- hp_label_map[[hp_key]] %||% hp_key
      # The PS segment keeps labels unique across phase blocks (reads pack
      # per label; the phasediff pairing keys on the label suffix) - without
      # it two same-HP groups would collide into one block.
      hp_name <- if (!is.na(ps)) paste0("PS", ps, "_", hp_name) else hp_name
      gkey <- if (!is.na(ps)) sprintf("PS%s|%s", ps, hp_key) else hp_key
      phased_bams   <- c(phased_bams, bam_paths[s])
      phased_labels <- c(phased_labels,
                         paste(labels[s], hp_name, sep = "_"))
      phased_colors <- c(phased_colors, colors[s])
      orig_index    <- c(orig_index, s)
      group_keys    <- c(group_keys, gkey)
    }
  }

  list(
    bam_paths     = phased_bams,
    labels        = phased_labels,
    colors        = phased_colors,
    orig_index    = orig_index,
    hp_by_read    = hp_by_read,
    ps_by_read    = ps_by_read,
    group_keys    = group_keys,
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


#' Resolve the grouping key of a phased virtual sample
#'
#' Given a label like \code{"sample_HP1"}, \code{"sample_Maternal"} or
#' (phase-set mode) \code{"sample_PS123_HP1"}, returns the grouping key:
#' \code{"HP<n>"} (plain HP mode) or \code{"PS<ps>|HP<n>"} (phase-set
#' mode), or NULL if unresolvable.
#'
#' @param label A sample label possibly suffixed with \code{_HP<N>},
#'   \code{_PS<ps>_HP<N>}, \code{_unphased}, or a custom phase label.
#' @param hp_label_map Resolved label map from \code{build_haplotype_groups()}.
#' @return Grouping key string or NULL.
#' @keywords internal
resolve_hp_filter <- function(label, hp_label_map) {
  toks <- strsplit(label, "_")[[1]]
  hp_suffix <- toks[length(toks)]

  if (grepl("^HP", hp_suffix)) {
    hp_num <- suppressWarnings(as.integer(sub("^HP", "", hp_suffix)))
    if (is.na(hp_num)) return(0L)
    # Phase-set mode: the token before the HP suffix carries the PS id
    if (length(toks) >= 2L && grepl("^PS", toks[length(toks) - 1L]))
      return(sprintf("%s|%s", toks[length(toks) - 1L], hp_suffix))
    return(hp_suffix)
  }

  if (hp_suffix == "unphased") {
    return("unphased")
  }

  # Custom label: look up original HP key. With a PS segment the key is
  # PS-scoped ("PS<ps>|HP<n>"); the custom name only names the HP part.
  ps_seg <- if (length(toks) >= 2L && grepl("^PS", toks[length(toks) - 1L]))
    toks[length(toks) - 1L] else NULL
  for (key in names(hp_label_map)) {
    if (hp_label_map[[key]] == hp_suffix) {
      if (!is.null(ps_seg)) return(sprintf("%s|%s", ps_seg, key))
      return(key)
    }
  }

  NULL
}

#' Per-read grouping key from a chunk's HP/PS tags
#'
#' Computes the key each read is matched against when a phased virtual
#' sample filters its chunk: `"HP<n>"` / `"unphased"` (plain HP mode) or
#' `"PS<ps>|HP<n>"` (phase-set mode, `show_phaseset = TRUE`). Reads without
#' a PS tag in phase-set mode collapse to the plain `"HP<n>"` key so
#' PS-less groups keep working.
#'
#' @param chunk scanBam chunk with a `tag` list (HP, optionally PS).
#' @param use_ps TRUE when grouping is phase-set aware.
#' @return Character vector of per-read keys (NA where the read matches no
#'   plain key; in phase-set mode every read gets a key).
#' @keywords internal
chunk_read_group_keys <- function(chunk, use_ps = FALSE) {
  N <- length(chunk$qname)
  hp_vals <- chunk$tag$HP
  if (is.null(hp_vals)) hp_vals <- rep(0L, N)
  hp_vals[is.na(hp_vals)] <- 0L
  hp_keys <- ifelse(hp_vals == 0L, "unphased", paste0("HP", hp_vals))
  if (!use_ps) return(hp_keys)
  ps_vals <- chunk$tag$PS
  if (is.null(ps_vals)) ps_vals <- rep(NA_character_, N)
  ps_vals <- as.character(ps_vals)
  ps_vals[!is.na(ps_vals) & !nzchar(ps_vals)] <- NA_character_
  ifelse(is.na(ps_vals), hp_keys, sprintf("PS%s|%s", ps_vals, hp_keys))
}
