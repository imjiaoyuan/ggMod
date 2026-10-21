
#' Parse genomic interval string
#'
#' @param interval Character string in format "chr:start-end" or "chr:start:end"
#' @return List with elements chrom (character), start (integer), end (integer)
#' @keywords internal
parse_interval <- function(interval) {
  # NULL / length-0 input (a missing `region`) parses to NULL so every caller
  # can report it in its own words — `grepl(":", NULL)` returns logical(0)
  # and used to abort with "argument is of length zero".
  if (length(interval) != 1L || is.na(interval)) return(NULL)
  # Try chr:start-end format first
  if (grepl(":", interval)) {
    parts <- strsplit(interval, ":")[[1]]
    if (length(parts) == 2) {
      coords <- strsplit(parts[2], "-")[[1]]
      if (length(coords) == 2) {
        start <- as.integer(coords[1])
        end <- as.integer(coords[2])
        if (!is.na(start) && !is.na(end) && start <= end) {
          return(list(chrom = parts[1], start = start, end = end))
        }
      }
    }
  }
  # If we get here, parsing failed
  return(NULL)
}

#' Detect BGZF (blocked gzip) via the "BC" extra subfield
#'
#' Rsamtools tabix/random access requires BGZF; plain-gzip files lack the BC
#' subfield and must be re-compressed before indexing.
#' @param path Path to a file
#' @return TRUE if the file is BGZF-compressed, FALSE otherwise
#' @keywords internal
is_bgzf <- function(path) {
  f <- base::file(path, "rb")
  on.exit(close(f), add = TRUE)
  h <- readBin(f, "raw", n = 18L)
  length(h) >= 18L &&
    h[4L] == as.raw(0x04) &&                   # FLG.FEXTRA set
    h[13L] == as.raw(0x42) && h[14L] == as.raw(0x43)  # "BC" subfield
}

#' Sort GTF lines by (chromosome, start) so tabix can index them
#'
#' Ensembl/UCSC GTFs are usually coordinate-sorted, but filtered/extracted
#' GTFs may not be. Tabix requires sorted positions.
#' @param lines Character vector of GTF lines
#' @return Lines sorted by chrom then start (header lines kept first)
#' @keywords internal
sort_gtf_lines <- function(lines) {
  .Call("C_sort_gtf_lines", as.character(lines), PACKAGE = "ggMod")
}

#' Ensure a GTF is BGZF-compressed, re-compressing plain gzip if needed
#'
#' @param gtf_file Path to a .gtf, .gtf.gz (BGZF or plain gzip)
#' @return Path to a BGZF .gz file (may differ from input for plain-gzip)
#' @keywords internal
ensure_bgzf_gtf <- function(gtf_file) {
  if (grepl("\\.gz$", gtf_file) && is_bgzf(gtf_file)) return(gtf_file)
  if (!grepl("\\.gz$", gtf_file)) {
    out <- paste0(gtf_file, ".gz")
    if (!file.exists(out)) {
      message("Compressing GTF (bgzip, sorted): ", gtf_file)
      tmp <- tempfile(fileext = ".gtf")
      writeLines(sort_gtf_lines(readLines(gtf_file)), tmp)
      on.exit(unlink(tmp), add = TRUE)
      Rsamtools::bgzip(tmp, out, overwrite = TRUE)
    }
    return(out)
  }
  # Plain-gzip GTF -> decompress, sort, re-compress as BGZF.
  out <- sub("\\.gz$", ".bgz.gz", gtf_file)
  if (!file.exists(out)) {
    message("Re-compressing GTF as BGZF (sorted): ", gtf_file)
    tmp <- tempfile(fileext = ".gtf")
    writeLines(sort_gtf_lines(readLines(gzfile(gtf_file))), tmp)
    on.exit(unlink(tmp), add = TRUE)
    Rsamtools::bgzip(tmp, out, overwrite = TRUE)
  }
  out
}

#' Auto-index a GTF file with bgzip + tabix
#'
#' @param gtf_file Path to a .gtf or .gtf.gz file (BGZF or plain gzip)
#' @return Path to the indexed BGZF .gtf.gz file
#' @keywords internal
gtf_auto_index <- function(gtf_file) {
  if (!file.exists(gtf_file)) stop("GTF file not found: ", gtf_file)
  gz_path <- ensure_bgzf_gtf(gtf_file)
  tbi_path <- paste0(gz_path, ".tbi")
  csi_path <- sub("\\.gz$", ".gz.csi", gz_path)
  if (!file.exists(tbi_path) && !file.exists(csi_path)) {
    message("Indexing GTF: ", gz_path)
    Rsamtools::indexTabix(gz_path, format = "gff")
  }
  gz_path
}

# Session-level memo for gene coordinate queries: the bigwig grid calls this
# once per gene, and each call otherwise re-scans chromosomes of the GTF
query_gene_coords_cache <- new.env(parent = emptyenv())

#' Query gene coordinates from GTF annotation using C-based batch parser
#'
#' @param gene_name Gene symbol or identifier
#' @param gtf_file Path to GTF/GFF file (auto-detects *.gtf.gz in working dir if NULL)
#' @param gtf_tag GTF attribute key to match against (default: \code{"gene_name"}).
#'   Use \code{"gene_id"} for Ensembl IDs, \code{"transcript_id"} for transcript-level
#'   queries, or any other attribute key present in the GTF file.
#' @return List with chrom, start, end, strand, or NULL if not found
#' @keywords internal
query_gene_coords <- function(gene_name, gtf_file = NULL,
                               gtf_tag = "gene_name") {
  # Auto-detect only when no path was given: silently substituting cwd GTFs
  # for a mistyped user path hides typos
  if (is.null(gtf_file)) {
    auto_gtf <- list.files(".",
      pattern = "\\.gtf(\\.gz)?$", recursive = FALSE,
      full.names = TRUE
    )
    if (length(auto_gtf) == 0) {
      warning("No GTF file found. Use --gtf to specify annotations.")
      return(NULL)
    }
    gtf_file <- auto_gtf[1]
    message("Auto-detected GTF: ", gtf_file)
  } else if (!file.exists(gtf_file)) {
    # The user typed this path — a mistyped one must surface, not silently
    # drop coordinates (the auto-detect path above keeps its warning).
    stop("GTF file not found: ", gtf_file)
  }

  cache_key <- paste(normalizePath(gtf_file), gtf_tag, gene_name, sep = "\r")
  if (exists(cache_key, envir = query_gene_coords_cache, inherits = FALSE))
    return(get(cache_key, envir = query_gene_coords_cache))

  gz_path <- gtf_auto_index(gtf_file)
  tbx <- Rsamtools::TabixFile(gz_path)
  open(tbx)
  on.exit(close(tbx), add = TRUE)

  chroms <- Rsamtools::seqnamesTabix(tbx)
  if (length(chroms) == 0) {
    chroms <- c(
      paste0("chr", c(1:22, "X", "Y", "M")),
      as.character(1:22), "X", "Y", "MT"
    )
  }

  for (chr in chroms) {
    gr <- GenomicRanges::GRanges(chr, IRanges::IRanges(1L, 3e8L))
    lines <- Rsamtools::scanTabix(tbx, param = gr)[[1]]
    if (length(lines) == 0) next

    # Use batch C parser instead of R-level line-by-line strsplit/grepl
    raw <- parse_gtf_lines_cpp(lines, chr, 1L, 3e8L, gene_name, gtf_tag)
    if (is.null(raw) || nrow(raw) == 0) next

    merged <- merge_gtf_exons_cpp(raw)
    if (is.null(merged) || nrow(merged) == 0) next

    res <- list(
      chrom  = chr,
      start  = min(merged$gene_start),
      end    = max(merged$gene_end),
      strand = merged$strand[1]
    )
    assign(cache_key, res, envir = query_gene_coords_cache)
    return(res)
  }

  warning("Gene not found in GTF: ", gene_name)
  assign(cache_key, NULL, envir = query_gene_coords_cache)  # memoise misses too
  NULL
}

# Extract one row's exon or CDS intervals from a C-grouped GTF data.frame.
# Both merge_gtf_exons_cpp (collapse) and group_gtf_transcripts_cpp (expand)
# share the same flat-array + offset layout (n_*, *_offset, *_starts, *_ends).
#' @keywords internal
extract_intervals_df <- function(df, i, cds = FALSE) {
  if (cds) {
    n <- df$n_cds[i]; off <- df$cds_offset[i] + 1L
    starts <- df$cds_starts; ends <- df$cds_ends
  } else {
    n <- df$n_exons[i]; off <- df$exon_offset[i] + 1L
    starts <- df$exon_starts; ends <- df$exon_ends
  }
  if (n == 0)
    return(data.frame(start = integer(0), end = integer(0),
                      stringsAsFactors = FALSE))
  idx <- seq.int(off, off + n - 1L)
  data.frame(start = starts[idx], end = ends[idx], stringsAsFactors = FALSE)
}

# Reduce/merge overlapping intervals in a 2-column (start, end) data.frame.
#' @keywords internal
reduce_interval_df <- function(df) {
  if (is.null(df) || nrow(df) == 0)
    return(data.frame(start = integer(0), end = integer(0),
                      stringsAsFactors = FALSE))
  r <- as.data.frame(IRanges::reduce(IRanges::IRanges(df$start, df$end)))
  data.frame(start = r$start, end = r$end, stringsAsFactors = FALSE)
}

#' Load genes from a GTF file for a genomic region
#'
#' @param gtf_file Path to a .gtf or .gtf.gz file
#' @param chrom Chromosome name
#' @param region_start Region start (1-based)
#' @param region_end Region end (1-based)
#' @param genes Optional character vector of gene names to keep
#' @param transcript_style \code{"collapse"} (one merged model per gene,
#'   default) or \code{"expand"} (preserve every transcript/isoform).
#' @param transcript_show Optional character vector of transcript names to keep
#'   in expand mode (\code{NULL} = all, longest first). Requested names are
#'   shown in the given order; if none match, all isoforms are kept with a
#'   warning.
#' @param gene_biotype Optional character vector of gene_biotypes to keep
#'   (e.g. \code{"protein_coding"}); NULL keeps all.
#' @param exclude_genes Optional regular expression(s) matched against
#'   gene_name and gene_id; matching genes are dropped entirely (e.g.
#'   \code{"^Gm[0-9]+$"} hides mouse predicted Gm genes). NULL keeps all.
#' @return List of gene entries: id, start, end, strand, exons, cds, and (in
#'   expand mode) a \code{transcripts} list.
#' @seealso [plot_metagene_genes()] for gene-body aggregation
#' @export
load_gtf_genes <- function(gtf_file, chrom, region_start, region_end,
                           genes = NULL,
                           transcript_style = "collapse",
                           transcript_show = NULL,
                           gene_biotype = NULL,
                           exclude_genes = NULL) {
  if (!file.exists(gtf_file)) {
    stop("GTF file not found: ", gtf_file)
  }

  # Auto-index
  gz_path <- gtf_auto_index(gtf_file)

  # Query region via TabixFile
  tbx <- Rsamtools::TabixFile(gz_path)
  open(tbx)
  on.exit(close(tbx), add = TRUE)

  # Resolve chromosome name (handle chr prefix mismatch between BAM and GTF)
  avail_chroms <- Rsamtools::seqnamesTabix(tbx)
  query_chrom <- chrom
  if (!query_chrom %in% avail_chroms) {
    alt_chrom <- if (grepl("^chr", chrom)) sub("^chr", "", chrom) else paste0("chr", chrom)
    if (alt_chrom %in% avail_chroms) query_chrom <- alt_chrom
  }
  # A GTF that simply does not cover this contig (a chrom-subset GTF, or a
  # scaffold named differently in UCSC vs Ensembl) has no genes here: report
  # "nothing found" and let the caller decide. scanTabix() would otherwise
  # abort the whole run (annotate_regions on genome-wide regions, a locus on
  # chrM against a GTF that calls it MT, ...).
  if (!query_chrom %in% avail_chroms) return(NULL)

  gr <- GenomicRanges::GRanges(
    query_chrom,
    IRanges::IRanges(region_start, region_end)
  )
  lines <- Rsamtools::scanTabix(tbx, param = gr)[[1]]
  if (length(lines) == 0) {
    return(NULL)
  }

  # Delegate per-line parsing + exon merge to C (single .Call)
  # Pass query_chrom (resolved name) so C filters match the actual GTF content
  raw <- parse_gtf_lines_cpp(lines, query_chrom, region_start, region_end, genes)
  if (is.null(raw) || nrow(raw) == 0) {
    return(NULL)
  }

  # Filter rows by gene_biotype (e.g. drop Gm* pseudogenes by keeping only
  # c("protein_coding","lncRNA")). Applied before merge/group so both
  # transcript styles see the same filtered rows. GTFs without the attribute
  # are left untouched (warn once) instead of silently rendering empty.
  if (!is.null(gene_biotype) && "gene_biotype" %in% names(raw)) {
    bt <- raw$gene_biotype
    if (all(!nzchar(bt))) {
      warning("GTF has no gene_biotype attributes; gene_biotype filter ignored")
    } else {
      keep <- nzchar(bt) & bt %in% gene_biotype
      raw <- raw[keep, , drop = FALSE]
      if (nrow(raw) == 0) return(NULL)
    }
  }

  # Drop genes by name/id pattern (e.g. exclude_genes = "^Gm[0-9]+$" for the
  # mouse predicted genes that protein_coding biotype filtering can't remove —
  # 1300+ Gm genes are themselves protein_coding). Same pre-merge position as
  # the biotype filter.
  if (!is.null(exclude_genes)) {
    drop <- rep(FALSE, nrow(raw))
    for (pat in exclude_genes) {
      hit_nm <- !is.na(raw$gene_name) & grepl(pat, raw$gene_name)
      hit_id <- !is.na(raw$gene_id) & grepl(pat, raw$gene_id)
      drop <- drop | hit_nm | hit_id
    }
    if (any(drop)) {
      raw <- raw[!drop, , drop = FALSE]
      if (nrow(raw) == 0) return(NULL)
    }
  }

  # True gene/transcript spans from the GTF gene/transcript records. Exon
  # rows are window-filtered in C, so exon-derived extents truncate genes
  # that continue past the view (a gene whose later CDS exons lie outside
  # the window would render as a short all-UTR model). Extend the span so
  # the backbone runs to the view edge, browser-style; exons stay windowed.
  gene_rec <- raw[raw$feature == "gene", c("gene_id", "start", "end")]
  tx_rec   <- raw[raw$feature == "transcript", c("transcript_id", "start", "end")]
  gene_min <- if (nrow(gene_rec)) tapply(gene_rec$start, gene_rec$gene_id, min)
  gene_max <- if (nrow(gene_rec)) tapply(gene_rec$end, gene_rec$gene_id, max)

  transcript_style <- match.arg(transcript_style, c("collapse", "expand"))

  if (identical(transcript_style, "collapse")) {
    # Collapse: union all transcripts per gene into one merged model (unchanged).
    merged <- merge_gtf_exons_cpp(raw)
    if (is.null(merged) || nrow(merged) == 0) {
      return(NULL)
    }
    if (nrow(gene_rec)) {
      m <- match(merged$gene_id, names(gene_min))
      hit <- !is.na(m)
      merged$gene_start[hit] <- pmin(merged$gene_start[hit], gene_min[m[hit]])
      merged$gene_end[hit]   <- pmax(merged$gene_end[hit],   gene_max[m[hit]])
    }
    gene_list <- vector("list", nrow(merged))
    for (i in seq_len(nrow(merged))) {
      gene_list[[i]] <- list(
        id              = merged$gene_name[i],
        gene_id         = merged$gene_id[i],
        gene_name       = merged$gene_name[i],
        start           = merged$gene_start[i],
        end             = merged$gene_end[i],
        strand          = merged$strand[i],
        exons           = extract_intervals_df(merged, i, cds = FALSE),
        cds             = extract_intervals_df(merged, i, cds = TRUE),
        transcript_name = merged$transcript_name[i]
      )
    }
    return(gene_list)
  }

  # Expand: preserve each transcript's exon/CDS structure (the genome browser "RefSeq All").
  grp <- group_gtf_transcripts_cpp(raw)
  if (is.null(grp) || nrow(grp) == 0) {
    return(NULL)
  }
  if (nrow(tx_rec)) {
    m <- match(grp$transcript_id, tx_rec$transcript_id)
    hit <- !is.na(m)
    grp$tx_start[hit] <- pmin(grp$tx_start[hit], tx_rec$start[m[hit]])
    grp$tx_end[hit]   <- pmax(grp$tx_end[hit],   tx_rec$end[m[hit]])
  }

  gene_ids <- grp$gene_id
  gene_order <- unique(gene_ids)
  gene_list <- vector("list", length(gene_order))

  for (k in seq_along(gene_order)) {
    rows <- which(gene_ids == gene_order[k])

    # UCSC RefSeq GTFs carry no transcript_name attribute (only
    # transcript_id "NM_..."); fall back to the id so labels and
    # transcript_show matching behave the same as with GENCODE.
    transcripts <- lapply(rows, function(i) {
      nm <- grp$transcript_name[i]
      # C_parse fills a missing transcript_name with the gene_id sentinel;
      # in that case the UCSC-style transcript_id is the useful label.
      if (is.na(nm) || !nzchar(nm) ||
          identical(nm, as.character(grp$gene_id[i])))
        nm <- grp$transcript_id[i]
      list(
        transcript_id   = grp$transcript_id[i],
        transcript_name = nm,
        strand          = grp$strand[i],
        start           = grp$tx_start[i],
        end             = grp$tx_end[i],
        exons           = extract_intervals_df(grp, i, cds = FALSE),
        cds             = extract_intervals_df(grp, i, cds = TRUE)
      )
    })

    # Longest/canonical transcripts first
    tx_len <- vapply(transcripts, function(t) {
      if (nrow(t$exons) > 0) sum(t$exons$end - t$exons$start + 1L) else 0L
    }, integer(1))
    transcripts <- transcripts[order(tx_len, decreasing = TRUE)]

    # transcript_show: keep only the requested isoform names, in caller order.
    # Fall back to all isoforms (with a warning) if nothing matches.
    if (!is.null(transcript_show)) {
      wanted <- unique(as.character(transcript_show))
      kept <- Filter(function(t) {
        nm <- t$transcript_name %||% ""
        !is.null(nm) && !is.na(nm) && as.character(nm) %in% wanted
      }, transcripts)
      if (length(kept) == 0) {
        warning("transcript_show matched no transcripts for gene ",
                grp$gene_name[rows[1]], "; showing all isoforms",
                call. = FALSE)
      } else {
        nm_order <- match(vapply(kept,
          function(t) as.character(t$transcript_name %||% ""), character(1)),
          wanted)
        transcripts <- kept[order(nm_order)]
      }
    }

    # Top-level exons/cds = union across kept transcripts. Keeps callers that
    # read gm$exons (e.g. pl-circular) and the collapse render path working.
    g_start <- min(grp$tx_start[rows])
    g_end   <- max(grp$tx_end[rows])
    if (nrow(gene_rec)) {
      gi <- gene_order[k]
      if (gi %in% names(gene_min)) {
        g_start <- min(g_start, gene_min[[gi]])
        g_end   <- max(g_end,   gene_max[[gi]])
      }
    }
    gene_list[[k]] <- list(
      id              = grp$gene_name[rows[1]],
      gene_id         = gene_order[k],
      gene_name       = grp$gene_name[rows[1]],
      start           = g_start,
      end             = g_end,
      strand          = grp$strand[rows[1]],
      exons           = reduce_interval_df(
        do.call(rbind, lapply(transcripts, `[[`, "exons"))),
      cds             = reduce_interval_df(
        do.call(rbind, lapply(transcripts, `[[`, "cds"))),
      transcript_name = transcripts[[1]]$transcript_name,
      transcripts     = transcripts
    )
  }
  gene_list
}
