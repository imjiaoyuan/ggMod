#' Shared BAM I/O utilities - used by both DNA and RNA modification pipelines.
#'
#' Core functions for MM/ML tag parsing, chunk processing, and coverage
#' calculation.  DNA-specific logic lives in \code{io-dna-bam.R}; RNA-specific
#' logic lives in \code{io-rna-bam.R}.
#'
#' @keywords internal

#' Assert that a BAM index (.bai) exists, with Windows path fallback
#'
#' @param bam_path Path to BAM file
#' @return The resolved .bai path (invisible)
#' @keywords internal
assert_bam_index <- function(bam_path) {
  bai_path <- paste0(bam_path, ".bai")
  if (file.exists(bai_path)) return(invisible(bai_path))
  alt_bai <- sub("\\.bam$", ".bai", bam_path)
  if (file.exists(alt_bai)) return(invisible(alt_bai))
  # CSI indexes cover large genomes whose BAI cannot (dorado #1465)
  csi_path <- paste0(bam_path, ".csi")
  if (file.exists(csi_path)) return(invisible(csi_path))
  alt_csi <- sub("\\.bam$", ".csi", bam_path)
  if (file.exists(alt_csi)) return(invisible(alt_csi))
  stop(
    "BAM index not found: ", bai_path, " (or .csi).\n",
    "Run: samtools index ", shQuote(bam_path)
  )
}

#' Empty modification calls data.frame
#'
#' Returns a zero-row data.frame with the standard mod-data column schema.
#' @return A zero-row data.frame
#' @keywords internal
empty_mod_data <- function() {
  data.frame(
    read_id = character(0), chr = character(0), pos = integer(0),
    strand = character(0), mod_code = character(0), mod_name = character(0),
    probability = numeric(0), read_pos = integer(0), call = character(0),
    stringsAsFactors = FALSE
  )
}

#' Modification tag names to request from scanBam
#'
#' SAM mod tags are case-sensitive: uppercase \code{MM}/\code{ML} (2021 spec
#' draft, dorado/guppy default) and lowercase \code{Mm}/\code{Ml} (current SAM
#' spec, samtools >= 1.13 rewrite output) are DISTINCT tags. Request both so
#' either flavour parses; \code{\link{coalesce_mod_tags}} merges them.
#' @return Character vector of tag names
#' @keywords internal
mod_tag_fields <- function() c("MM", "Mm", "ML", "Ml")

#' Coalesce lowercase Mm/Ml tags into MM/ML
#'
#' scanBam tag matching is case-sensitive, so a BAM whose reads carry
#' \code{Mm}/\code{Ml} (current SAM spec) yields an all-NA \code{MM} and the
#' C parsers silently find no modifications. After requesting both variants
#' (see \code{\link{mod_tag_fields}}), fold the lowercase flavour into the
#' uppercase names when the uppercase one is entirely absent.
#'
#' @param tag The \code{$tag} list from a scanBam chunk
#' @return The tag list with \code{MM}/\code{ML} populated and the lowercase
#'   entries removed
#' @keywords internal
coalesce_mod_tags <- function(tag) {
  if (is.null(tag)) return(tag)
  for (pair in list(c("MM", "Mm"), c("ML", "Ml"))) {
    up <- pair[1]; lo <- pair[2]
    if (!is.null(tag[[lo]])) {
      # Per-read merge: a chunk can mix flavours (merged BAMs), so filling
      # only where the uppercase entry is missing keeps every read's calls
      up_vec <- tag[[up]]
      miss <- if (is.null(up_vec)) rep(TRUE, length(tag[[lo]])) else
        vapply(up_vec, function(e) length(e) == 0L || is.na(e), logical(1))
      if (is.null(up_vec)) {
        tag[[up]] <- tag[[lo]]
      } else {
        tag[[up]][miss] <- tag[[lo]][miss]
      }
      tag[[lo]] <- NULL
    }
  }
  tag
}

#' Fail with a readable error when a chunk carries no MM/ML tags
#'
#' The MM/ML C parsers index the per-read tag vectors, so a chunk whose reads
#' have no MM tag at all (a plain or bisulfite/EM-seq BAM passed as a nanopore
#' modification BAM) dies deep in C with an unreadable "attempt access index
#' 0/0 in STRING_ELT". This chunk-level check turns that into an actionable
#' message naming the file. Read-level holes are fine: when some reads carry
#' the tag and others do not, scanBam returns a full-length vector with
#' \code{NA} at the untagged reads, which the C loop skips.
#'
#' @param chunk scanBam chunk
#' @param bam_path BAM path to name in the message (optional)
#' @param region Region string to name in the message (optional)
#' @return \code{NULL} invisibly; stops when the tag is missing for the whole
#'   chunk
#' @keywords internal
assert_mod_tags <- function(chunk, bam_path = NULL, region = NULL) {
  n <- length(chunk$qname)
  if (n == 0L) return(invisible(NULL))
  missing_tags <- c(
    if (length(chunk$tag$MM) == 0L) "MM",
    if (length(chunk$tag$ML) == 0L) "ML"
  )
  if (length(missing_tags) == 0L) return(invisible(NULL))
  where <- paste(c(bam_path, region), collapse = " ")
  stop(
    "BAM has no ", paste(missing_tags, collapse = "/"), " tag",
    if (nzchar(where)) paste0(" (", where, ")") else "",
    ": ", n, " read(s) here carry no nanopore modification calls.\n",
    "  MM/ML hold the per-read modification calls; they cannot be reconstructed ",
    "from the sequence.\n",
    "  Check that this is a nanopore modification BAM; for bisulfite/EM-seq ",
    "(C/T substitution) data pass the file as a C/T BAM instead ",
    "(ctbam_files = / --ctbams).",
    call. = FALSE
  )
}

#' Subset a scanBam chunk to a set of reads
#'
#' Keeps the \code{what} fields (qname, flag, pos, cigar, seq, qual, mapq,
#' rname, ...) and every \code{tag} entry aligned. List-valued tags (e.g. ML)
#' are subset with \code{lapply(x, `[`, keep)}. Used for strand-split and
#' tag-based read filtering before the C batch calls.
#'
#' @param chunk scanBam result list (one element per \code{what}/\code{tag})
#' @param keep Logical vector, one entry per read in the chunk
#' @return The chunk with all fields subset
#' @keywords internal
subset_scanbam_chunk <- function(chunk, keep) {
  if (all(keep)) return(chunk)
  for (f in names(chunk)) {
    if (identical(f, "tag")) next
    if (!is.null(chunk[[f]])) chunk[[f]] <- chunk[[f]][keep]
  }
  if (!is.null(chunk$tag)) {
    for (tn in names(chunk$tag)) {
      # [keep] drops elements for both atomic fields (MM/HP) and list-valued
      # tags (ML carries one integer vector per read)
      chunk$tag[[tn]] <- chunk$tag[[tn]][keep]
    }
  }
  chunk
}

#' Parse region strings into per-region intervals
#'
#' Accepts one or more "chr:start-end" strings (comma-separated in a single
#' string or as a character vector; thousands separators like
#' "chr17:43,042,295-43,127,364" are tolerated). Disjoint regions stay
#' separate - the index is queried once per window, so calls between two
#' windows on one chromosome are not pulled in. Overlapping windows collapse
#' in \code{build_which_granges()} so the index does not return a read twice.
#'
#' @param region Character vector of region strings (NULL = no restriction)
#' @return data.frame with columns \code{chr}, \code{start}, \code{end} (one
#'   row per region token), or NULL for empty input
#' @keywords internal
parse_region_bounds <- function(region) {
  if (is.null(region) || length(region) == 0L) return(NULL)
  # Strip thousands separators ("chr17:43,042,295-43,127,364"): a comma
  # flanked by digits on both sides, followed by exactly 3 digits, is a
  # separator - a region-split comma is always followed by a chromosome
  # token (letters or a colon within the next 3 characters).
  txt <- gsub("(?<=[0-9]),([0-9]{3})(?![0-9])", "\\1", as.character(region), perl = TRUE)
  tokens <- trimws(unlist(strsplit(txt, ",", fixed = TRUE)))
  tokens <- tokens[nzchar(tokens)]
  if (length(tokens) == 0L) return(NULL)
  chrom <- character(length(tokens))
  start <- integer(length(tokens))
  end <- integer(length(tokens))
  for (i in seq_along(tokens)) {
    tk <- tokens[i]
    parts <- strsplit(tk, ":", fixed = TRUE)[[1]]
    if (length(parts) != 2L) {
      stop("Invalid region '", tokens[i], "'. Use: chr:start-end", call. = FALSE)
    }
    coords <- strsplit(parts[2], "-", fixed = TRUE)[[1]]
    if (length(coords) != 2L || anyNA(suppressWarnings(as.numeric(coords)))) {
      stop("Invalid region '", tokens[i], "'. Use: chr:start-end", call. = FALSE)
    }
    chrom[i] <- parts[1]
    start[i] <- as.integer(coords[1])
    end[i] <- as.integer(coords[2])
    if (start[i] > end[i]) {
      stop("Region start > end: '", tokens[i], "'", call. = FALSE)
    }
  }
  data.frame(chr = chrom, start = start, end = end, stringsAsFactors = FALSE)
}

#' Build the bamWhich GRanges from chroms + parsed region bounds
#'
#' \code{region} overrides \code{chroms} for a chromosome listed in both -
#' the whole-chromosome \code{chroms} entry would otherwise widen the indexed
#' scan back out.
#'
#' @param chroms Character vector of chromosome names (NULL = all)
#' @param region_parsed Output of \code{parse_region_bounds()} (NULL = none)
#' @return GRanges, or NULL when neither restricts the scan
#' @keywords internal
build_which_granges <- function(chroms, region_parsed) {
  if (is.null(region_parsed)) {
    if (is.null(chroms)) return(NULL)
    return(GenomicRanges::GRanges(
      seqnames = chroms,
      ranges   = IRanges::IRanges(start = 1, end = 3e8)
    ))
  }
  # Keep disjoint windows disjoint: a bounding interval over two windows on
  # one chromosome pulls in every call in the gap between them (a per-chrom
  # min/max window used to return ~76M calls for two 100 kb windows 150 Mb
  # apart). Overlapping windows still collapse, since a read overlapping both
  # is returned by both index queries.
  reg <- GenomicRanges::reduce(GenomicRanges::GRanges(
    seqnames = region_parsed$chr,
    ranges   = IRanges::IRanges(start = region_parsed$start,
                                end = region_parsed$end)
  ))
  reg_chr <- as.character(GenomicRanges::seqnames(reg))
  full_chroms <- setdiff(chroms %||% character(0), reg_chr)
  GenomicRanges::GRanges(
    seqnames = c(reg_chr, full_chroms),
    ranges   = IRanges::IRanges(
      start = c(IRanges::start(reg), rep(1, length(full_chroms))),
      end   = c(IRanges::end(reg), rep(3e8, length(full_chroms)))
    )
  )
}

#' Duplex read-selection mask from the dorado dx tag
#'
#' dx == 1 marks duplex reads; dx == -1/0 or a missing tag marks simplex (or
#' non-duplex) reads.
#'
#' @param chunk scanBam result list whose tag list carries \code{dx}
#' @param mode "all" (no filtering), "duplex" (dx == 1) or "simplex"
#'   (everything else)
#' @return Logical vector, one entry per read
#' @keywords internal
duplex_keep <- function(chunk, mode = c("all", "duplex", "simplex")) {
  mode <- match.arg(mode)
  n <- length(chunk$qname)
  if (mode == "all") return(rep(TRUE, n))
  dx <- chunk$tag$dx
  # Non-duplex BAM: the tag is absent (NULL, or length 0 when Rsamtools
  # drops an all-missing tag) - nothing to filter on
  if (is.null(dx) || length(dx) == 0) return(rep(TRUE, n))
  if (mode == "duplex") return(!is.na(dx) & dx == 1)
  is.na(dx) | dx != 1
}

#' Read several BAM files into one stacked per-call data.frame
#'
#' Dispatches a single-file reader (read_mod_bam()/read_rna_bam()/
#' read_ct_bam()) over a vector of paths and stacks the frames with a
#' \code{sample} factor column - the same convention combine_mod_data()
#' established, so every multi-sample QC plot splits on it unchanged.
#' Sample names come from the paths' names, falling back to the file
#' basename (sans extension), de-duplicated via make.unique(). An explicit
#' \code{sample_labels} vector overrides the name resolution entirely (named
#' paths still win per-slot: naming a path is the most local statement).
#'
#' @param bam_paths Character vector of BAM paths (length >= 2)
#' @param reader Single-file reader function, e.g. read_mod_bam
#' @param ... Forwarded to \code{reader} on every file
#' @param sample_labels Optional character vector of sample display names, one
#'   per path (recycled by make.unique() on collision); overrides the basename
#'   fallback for the slots it covers
#' @param verbose Print per-file progress
#' @return One data.frame carrying a \code{sample} factor column
#' @keywords internal
read_bams_stacked <- function(bam_paths, reader, ...,
                              sample_labels = NULL, verbose = TRUE) {
  if (length(bam_paths) == 0L) stop("no BAM files given")
  nm <- names(bam_paths)
  # as.character() strips names - capture them first
  bam_paths <- as.character(bam_paths)

  if (is.null(nm)) nm <- rep("", length(bam_paths))
  blank <- !nzchar(nm)
  # explicit sample_labels only fill the slots the named-vector pass left
  # blank - a per-path name is the most local statement and wins
  if (!is.null(sample_labels)) {
    if (anyNA(sample_labels)) stop("sample_labels contains NA")
    sample_labels <- as.character(sample_labels)
    if (length(sample_labels) != length(bam_paths)) {
      stop("sample_labels length (", length(sample_labels),
           ") differs from the number of BAM files (", length(bam_paths), ")")
    }
    fill <- blank & nzchar(sample_labels)
    nm[fill] <- sample_labels[fill]
    blank <- !nzchar(nm)
  }
  if (any(blank)) {
    nm[blank] <- tools::file_path_sans_ext(basename(bam_paths[blank]))
  }
  # explicit duplicate names are ambiguous - error (combine_mod_data rule);
  # basename collisions among unnamed paths just get make.unique() suffixes
  dup <- duplicated(nm) | duplicated(nm, fromLast = TRUE)
  if (any(dup & !blank)) {
    stop("duplicate sample names: ",
         paste(unique(nm[dup & !blank]), collapse = ", "),
         " - pass named paths or distinct files")
  }
  if (anyDuplicated(nm)) nm <- make.unique(nm, sep = ".")

  frames <- vector("list", length(bam_paths))
  for (i in seq_along(bam_paths)) {
    if (verbose) {
      message(sprintf("[sample %d/%d] %s", i, length(bam_paths), nm[i]))
    }
    frames[[i]] <- as.data.frame(
      reader(bam_paths[i], ..., verbose = verbose))
    frames[[i]]$sample <- nm[i]
  }

  # readers may return different column sets (e.g. ct vs dna) - union them so
  # rbind() cannot silently drop or reorder anything (combine_mod_data rule)
  cols <- unique(unlist(lapply(frames, names)))
  frames <- lapply(frames, function(d) {
    for (m in setdiff(cols, names(d))) d[[m]] <- NA
    d[cols]
  })
  combined <- do.call(rbind, frames)
  combined$sample <- factor(combined$sample, levels = nm)
  rownames(combined) <- NULL
  combined
}

#' Drive a chunked BAM scan + rbind loop
#'
#' Shared skeleton for read_mod_bam / read_rna_bam / read_ct_bam: opens the BAM
#' with a yield size, repeatedly scanBam-chunks it, applies \code{process_chunk}
#' to each chunk, and rbinds the non-empty results. \code{process_chunk(chunk)}
#' must return a data.frame (possibly 0-row) or NULL; NULL/0-row chunks are
#' skipped. \code{total_reads} counts every scanned chunk's reads (DNA/RNA
#' semantics) and the \code{max_reads} cap bounds every chunk, so a
#' region-restricted scan (\code{which} in \code{sbp}) is capped too.
#'
#' When \code{sbp} carries a multi-range \code{which}, Rsamtools returns one
#' list element per range; \code{scanBam(bf)[[1]]} used to read only the FIRST
#' range (chroms = c("chr19","chr1") silently dropped chr1), so every element
#' is now processed. Ranges are queried one by one, so disjoint windows on a
#' chromosome never pull in the gap between them; overlapping windows would
#' return a read from both queries, which the loop deduplicates by read
#' identity. A \code{which} param also makes Rsamtools ignore yieldSize (one
#' call hands back the whole range), so the loop's per-call chunk trimming is
#' what bounds memory on large regions - the same mechanism the max_reads cap
#' already uses.
#'
#' @param bam_path BAM file path (index already asserted by caller)
#' @param sbp ScanBamParam to use
#' @param max_reads Hard cap on reads scanned (NULL = all)
#' @param process_chunk function(chunk) -> data.frame | NULL
#' @param empty_result Value returned when no chunk produced data
#' @param empty_warn_msg Warning text emitted in that case
#' @param verbose Print progress messages
#' @param scan_msg Prefix for the "scanning" message
#' @return Combined data.frame, or \code{empty_result}
#' @keywords internal
read_bam_chunked <- function(bam_path, sbp, max_reads, process_chunk,
                             empty_result, empty_warn_msg, verbose = TRUE,
                             scan_msg = "Scanning BAM file: ") {
  # Pass the resolved index explicitly: BamFile's default lookup only finds
  # .bai, while assert_bam_index also resolves .csi (large genomes)
  bf <- Rsamtools::BamFile(bam_path, index = assert_bam_index(bam_path))
  Rsamtools::yieldSize(bf) <-
    if (!is.null(max_reads)) min(max_reads, 10000L) else 50000L
  open(bf)
  on.exit(close(bf), add = TRUE)

  all_data <- list()
  chunk_idx <- 0L
  total_reads <- 0L
  # A same-chromosome multi-window `which` queries the index once per window,
  # so a read overlapping two windows comes back from both; drop the repeat by
  # read identity before it reaches the caller (or spends the max_reads
  # budget). Multi-chromosome scans cannot duplicate a read, so they skip it.
  which_ranges <- Rsamtools::bamWhich(sbp)
  dedupe <- length(which_ranges) > 0L && any(lengths(which_ranges) > 1L)
  seen_keys <- character(0)
  if (verbose) message(scan_msg, bam_path)

  repeat {
    # A which-param hands back one list element per range in a single call,
    # so EVERY non-empty element must feed the per-chunk path - keeping only
    # the first non-empty range silently dropped every later region and
    # multi-region scans came back with a single region's reads. Without
    # which, scanBam yields one yield-sized chunk per call and the same loop
    # handles it.
    ranges_res <- Rsamtools::scanBam(bf, param = sbp)
    n_taken <- 0L
    for (rg in ranges_res) {
      if (length(rg$qname) == 0) next
      if (dedupe) {
        key <- paste(rg$qname, rg$flag, rg$rname, rg$pos, sep = "\r")
        dup <- if (length(seen_keys)) {
          duplicated(c(seen_keys, key))[length(seen_keys) + seq_along(key)]
        } else {
          duplicated(key)
        }
        seen_keys <- c(seen_keys, key[!dup])
        if (any(dup)) {
          rg <- subset_scanbam_chunk(rg, !dup)
          if (length(rg$qname) == 0L) next
        }
      }
      rg$tag <- coalesce_mod_tags(rg$tag)
      # A param carrying `which` (region-restricted scan) makes Rsamtools
      # ignore yieldSize and return the whole range as ONE chunk, so
      # max_reads has to trim each chunk itself instead of only bounding the
      # loop - the cap used to be silently ignored (max_reads = 5 scanned
      # all of chr19).
      if (!is.null(max_reads) && total_reads + length(rg$qname) > max_reads) {
        rg <- subset_scanbam_chunk(
          rg, seq_along(rg$qname) <= max_reads - total_reads)
      }
      if (length(rg$qname) == 0L) next
      if (verbose) message("  Processing ", length(rg$qname), " reads...")

      dat <- process_chunk(rg)
      total_reads <- total_reads + length(rg$qname)
      n_taken <- n_taken + length(rg$qname)
      if (!is.null(dat) && nrow(dat) > 0) {
        chunk_idx <- chunk_idx + 1L
        all_data[[chunk_idx]] <- dat
      }
      if (!is.null(max_reads) && total_reads >= max_reads) break
    }
    # budget spent, or the scan returned nothing left to read
    if (n_taken == 0L || (!is.null(max_reads) && total_reads >= max_reads)) break
  }

  if (chunk_idx == 0L) {
    warning(empty_warn_msg)
    return(empty_result)
  }

  result <- do.call(rbind, all_data)
  rownames(result) <- NULL
  if (verbose) {
    message("Done. Extracted ", nrow(result),
            " modification calls from ", total_reads, " reads.")
  }
  result
}

#' Process a single chunk of BAM data
#'
#' @param chunk List from scanBam
#' @param meth_thresh Modified base probability threshold (prob >= this -> "modified")
#' @param can_thresh Canonical base probability threshold (prob <= 1-this -> "canonical")
#' @param ct_bam If TRUE, parse as C/T substitution data (no MM/ML tags)
#' @param mods Optional character vector of modification types to keep (NULL = all)
#' @param keep_ambiguous If TRUE, also keep ambiguous calls
#' @param bam_path BAM path, only used to name the file when the chunk turns
#'   out to carry no MM/ML tags
#' @return data.frame or NULL
#' @keywords internal
process_bam_chunk <- function(chunk, meth_thresh = 0.8, can_thresh = 0.8,
                              ct_bam = FALSE, mods = NULL,
                              keep_ambiguous = FALSE,
                              duplex = c("all", "duplex", "simplex"),
                              bam_path = NULL) {
  duplex <- match.arg(duplex)
  chunk <- subset_scanbam_chunk(chunk, duplex_keep(chunk, duplex))
  n <- length(chunk$qname)

  # C/T substitution path: use parse_ct_bam_chunk()
  if (ct_bam) {
    ct_data <- parse_ct_bam_chunk(chunk,
      meth_thresh = meth_thresh,
      can_thresh = can_thresh
    )
    if (nrow(ct_data) == 0) {
      return(empty_mod_data())
    }

    # Filter ambiguous calls unless keep_ambiguous is TRUE
    if (!keep_ambiguous) {
      ct_data <- ct_data[ct_data$call != "ambiguous", , drop = FALSE]
      if (nrow(ct_data) == 0) {
        return(empty_mod_data())
      }
    }

    # Add chromosome column (from chunk)
    if (!is.null(chunk$rname) && length(chunk$rname) > 0) {
      # Map each call's qname back to its chromosome via read index.
      # NB: match() returns first occurrence - paired-end reads with the same
      # qname on different chromosomes will get the first mate's chromosome.
      # This is correct for single-end data and the vast majority of paired-end
      # data where both mates map to the same chromosome.
      read_idx <- match(as.character(ct_data$id), as.character(chunk$qname))
      if (anyNA(read_idx)) {
        stop("CT BAM: some read IDs in CT data not found in chunk qnames")
      }
      ct_data$chr <- as.character(chunk$rname[read_idx])
    } else {
      ct_data$chr <- "unknown"
    }

    # Reorder columns to match expected output
    result <- data.frame(
      read_id = ct_data$id,
      chr = ct_data$chr,
      pos = ct_data$pos,
      strand = ct_data$strand,
      mod_code = ct_data$mod_code,
      mod_name = ct_data$mod_name,
      probability = ct_data$probability,
      read_pos = ct_data$read_pos,
      call = ct_data$call,
      stringsAsFactors = FALSE
    )
    # Filter by mods if specified (CT BAMs always return 5mC)
    if (!is.null(mods)) {
      result <- result[result$mod_name %in% mods, , drop = FALSE]
    }
    return(result)
  }

  # Standard MM/ML-based path - batch C processing with CIGAR→genomic
  # mapping so `pos` is a reference coordinate, not a read-relative one.
  assert_mod_tags(chunk, bam_path)
  result <- process_locus_chunk_full(
    qnames      = as.character(chunk$qname),
    seqs        = as.character(chunk$seq),
    flags       = chunk$flag,
    mm_tags     = chunk$tag$MM,
    ml_tags     = chunk$tag$ML,
    cigars      = as.character(chunk$cigar),
    ref_starts  = chunk$pos,
    mods        = mods,
    meth_thresh = meth_thresh,
    can_thresh  = can_thresh,
    keep_ambiguous = keep_ambiguous
  )

  if (is.null(result) || nrow(result) == 0) {
    return(empty_mod_data())
  }

  # Add chromosome column (from chunk)
  # NB: match() returns first occurrence - paired-end reads with the same
  # qname on different chromosomes will get the first mate's chromosome.
  read_idx <- match(as.character(result$id), as.character(chunk$qname))
  result$chr <- as.character(chunk$rname[read_idx])

  # Rename id→read_id and reorder columns by reference (no data copy).
  # C_process_locus_chunk_full returns: id, pos, call, mod_name, probability,
  # mod_code, read_pos, strand - we add chr and reorder.
  names(result)[names(result) == "id"] <- "read_id"
  keep_cols <- c("read_id", "chr", "pos", "strand", "mod_code",
                 "mod_name", "probability", "read_pos", "call")
  return(result[, keep_cols, drop = FALSE])
}


#' Parse ML tag into probability values
#'
#' @param ml_values Raw integer vector from ML:B:C tag
#' @return Numeric vector of probabilities in [0, 1]
#' @keywords internal
parse_ml_tag <- function(ml_values) {
  if (is.null(ml_values) || length(ml_values) == 0) {
    return(numeric(0))
  }
  # Convert to probability: midpoint of the interval
  (ml_values + 0.5) / 256
}


#' Convert delta values to read-position indices for a given base type
#'
#' @param seq Read sequence (character string, 5'->3')
#' @param base Target canonical base (e.g., "A", "C")
#' @param deltas Integer vector of delta (skip count) values
#' @param from_three_prime If TRUE, count bases from 3' end (for reverse strand MM)
#' @return Integer vector of 1-based positions in the sequence
#' @keywords internal
deltas_to_positions <- function(seq, base, deltas, from_three_prime = FALSE) {
  if (length(deltas) == 0) {
    return(integer(0))
  }
  deltas_to_positions_cpp(as.character(seq), as.character(base),
                          as.integer(deltas), isTRUE(from_three_prime))
}


#' Parse all modifications from a single BAM record
#'
#' @param seq Read sequence (from SEQ field)
#' @param flag SAM flag (for strand determination)
#' @param mm_string MM tag value
#' @param ml_values ML tag values (raw integer vector)
#' @return data.frame with columns: read_pos, mod_code, mod_name, probability,
#' @keywords internal
parse_read_mods <- function(seq, flag, mm_string, ml_values) {
  result <- parse_read_mods_cpp(
    as.character(seq), as.integer(flag),
    as.character(mm_string), as.integer(ml_values)
  )

  if (is.null(result) || nrow(result) == 0) {
    return(NULL)
  }

  # Map mod codes to full names (e.g., "m" -> "5mC")
  result$mod_name <- mod_name(result$mod_code)
  result$mod_name[is.na(result$mod_name)] <- result$mod_code[is.na(result$mod_name)]

  # Remove NA positions (beyond sequence length)
  result <- result[!is.na(result$read_pos), , drop = FALSE]
  if (nrow(result) == 0) {
    return(NULL)
  }
  rownames(result) <- NULL
  result
}


#' Calculate read coverage from a BAM file over a genomic region
#'
#' Pileup depth from the CIGAR-aligned blocks of the reads overlapping a region
#' (browser-style coverage): every aligned reference block contributes, spliced gaps
#' (CIGAR `N`) and query-only operations (`I`/`S`/`H`) do not, so an RNA read
#' reports depth over each of its exons instead of one span at its start.
#'
#' @param bam_path Path to indexed BAM file.
#' @param chrom Chromosome name.
#' @param start Region start (1-based).
#' @param end Region end (1-based).
#' @param n_bins Number of bins for coverage profile (default: 500).
#' @param log Logical; if TRUE, log2-transform coverage (default: FALSE).
#' @param positions Positions to report the read depth at instead of the binned
#'   profile (`NULL` bins the region). The coverage panel uses them so the track
#'   sits on the sites the methylation curve is drawn on.
#' @param read_flags Which alignment classes contribute depth - the same
#'   vocabulary as [plot_locus()]'s `read_flags` (`"primary"`, `"duplicate"`,
#'   `"secondary"`, `"supplementary"`). Default `"primary"` matches the reads
#'   panel and `samtools depth`: secondary alignments and duplicates would
#'   otherwise inflate the pileup far beyond the reads drawn above it.
#' @return A data.frame with columns \code{pos} and \code{count} (depth at the
#'   bin centre / position), or NULL if no reads found.
#' @export
calculate_bam_coverage <- function(bam_path, chrom, start, end,
                                   n_bins = 500L, log = FALSE,
                                   positions = NULL,
                                   read_flags = "primary") {
  if (length(bam_path) > 1) bam_path <- bam_path[1]
  start <- as.integer(start)
  end <- as.integer(end)
  # `cigar` (not `qwidth`) is what makes the depth correct: POS + query length
  # is not the aligned span, and only the CIGAR knows where the exons are.
  sbp <- Rsamtools::ScanBamParam(
    what = c("pos", "cigar", "flag"),
    which = GenomicRanges::GRanges(chrom, IRanges::IRanges(start, end))
  )
  chunk <- Rsamtools::scanBam(bam_path, param = sbp)[[1]]
  starts <- chunk$pos
  cigars <- chunk$cigar
  flags <- chunk$flag
  if (length(starts) == 0 || length(cigars) == 0) {
    return(NULL)
  }
  keep <- !is.na(starts) & !is.na(cigars) & cigars != "*"
  if (length(flags) == length(starts) && any(keep)) {
    # Same keep-list as the reads panel (read_flag_keep()): a secondary or
    # duplicate alignment stacks depth the figure never draws.
    flags[is.na(flags)] <- 0L
    keep <- keep & read_flag_keep(read_flags)[flags + 1L]
  }
  starts <- starts[keep]
  cigars <- cigars[keep]
  if (length(starts) == 0) {
    return(NULL)
  }

  if (!is.null(positions)) {
    pos <- as.numeric(positions)
    if (length(pos) == 0) return(NULL)
    win_lo <- min(start, as.integer(floor(min(pos, na.rm = TRUE))))
    win_hi <- max(end, as.integer(ceiling(max(pos, na.rm = TRUE))))
    count <- cigar_depth_at(cigars, starts, pos, win_lo, win_hi)
    out <- data.frame(pos = pos, count = as.numeric(count),
                      stringsAsFactors = FALSE)
    if (log) out$count <- log2(out$count + 1)
    return(out)
  }

  n_bins <- max(1L, as.integer(n_bins))
  bin_w <- (end - start + 1) / n_bins
  pos <- start + (seq_len(n_bins) - 0.5) * bin_w
  count <- cigar_depth_at(cigars, starts, pos, start, end)
  result <- data.frame(
    pos   = pos,
    count = as.numeric(count),
    stringsAsFactors = FALSE
  )
  if (log) result$count <- log2(result$count + 1)
  result
}
