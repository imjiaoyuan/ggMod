# DMR/region annotation -------------------------------------------------------

# Region annotation implemented natively on the existing GTF
# C parser (load_gtf_genes) and BED reader (read_bed_annotations): zero new
# dependencies. All coordinates are 1-based inclusive throughout, matching the
# conventions of those two readers.


#' Read a regions file (BED, headered TSV or modkit dmr output)
#'
#' BED files (plain or gzipped) stream through \code{read_bed_annotations()};
#' modkit dmr pair/multi outputs (by their "chrom\\tstart\\tend\\tname\\tscore"
#' header or the 14-column headerless schema) parse through
#' \code{read_modkit_dmr()}; anything else is read as a headered TSV and
#' validated later by \code{coerce_regions()} (segmeth/dmr_test exports,
#' chrom/start/end tables).
#'
#' @param path File path.
#' @return data.frame with at least chrom/start/end columns.
#' @keywords internal
read_regions_file <- function(path) {
  if (!file.exists(path)) stop("regions file not found: ", path)
  if (grepl("\\.bed(\\.gz)?$", path, ignore.case = TRUE)) {
    df <- read_bed_annotations(path)
    if (nrow(df) == 0L) stop("no intervals read from BED file: ", path)
    label <- ifelse(nzchar(df$label), df$label,
                    paste0(df$chrom, ":", df$start, "-", df$end))
    return(data.frame(region_id = label, chrom = df$chrom,
                      start = df$start, end = df$end,
                      stringsAsFactors = FALSE))
  }
  if (looks_like_modkit_dmr(path)) {
    # modkit dmr output: use the reader so region_id keeps the dmr `name`;
    # the tidy table has one row per (region, mod) -- annotation wants regions
    df <- read_modkit_dmr(path)
    df <- df[!duplicated(df$region_id), , drop = FALSE]
    return(df[, c("region_id", "chrom", "start", "end"), drop = FALSE])
  }
  utils::read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
}

# Sniff a (headered or headerless) modkit dmr table without parsing the whole
# file: score+strand columns at 5/6, per-sample counts columns after them.
# Segments files are NOT dmr tables (they route to read_modkit_segments()).
# @keywords internal
looks_like_modkit_dmr <- function(path) {
  con <- gzfile(path, "rt")
  on.exit(close(con), add = TRUE)
  lines <- readLines(con, n = 3L, warn = FALSE)
  lines <- lines[nzchar(trimws(lines))]
  if (length(lines) == 0L) return(FALSE)
  hdr <- lines[1L]
  if (startsWith(hdr, "#") || startsWith(hdr, "chrom")) {
    cols <- trimws(strsplit(sub("^#\\s*", "", hdr), "\t", fixed = TRUE)[[1]])
    # `(^|_)a_counts` covers both the documented bare `a_counts` header and
    # the sample-prefixed multi variant (`sampleA_a_counts`)
    return(length(cols) >= 14L &&
             all(c("chrom", "start", "end", "score", "strand") %in% cols) &&
             any(grepl("(^|_)a_counts$", cols)) &&
             any(grepl("(^|_)b_counts$", cols)))
  }
  f <- strsplit(hdr, "\t", fixed = TRUE)[[1]]
  length(f) >= 14L &&
    any(grepl("_a_counts$", f)) && any(grepl("_b_counts$", f))
}

#' Coerce region input into the canonical annotation table
#'
#' Accepts a \code{dmr_test()}/\code{run_segmeth()} result (seg_* columns, one
#' row per interval x modification), a data.frame with chrom/start/end (or
#' chr/start/end), or a file path. Long-format inputs are collapsed to unique
#' regions unless \code{dedupe = FALSE}.
#'
#' @param x data.frame or file path (BED or headered TSV).
#' @param dedupe Collapse duplicated chrom/start/end rows to the first one —
#'   the long dmr_test() output carries one row per modification.
#' @return data.frame(region_id, chrom, start, end), 1-based inclusive.
#' @keywords internal
coerce_regions <- function(x, dedupe = TRUE) {
  if (is.character(x) && length(x) == 1L) x <- read_regions_file(x)
  if (!is.data.frame(x)) stop("regions must be a data.frame or a file path")

  has_seg   <- all(c("seg_chrom", "seg_start", "seg_end") %in% names(x))
  has_plain <- all(c("chrom", "start", "end") %in% names(x))
  has_chr   <- all(c("chr", "start", "end") %in% names(x))
  if (!has_seg && !has_plain && !has_chr) {
    stop("regions needs chrom/start/end columns (or seg_chrom/seg_start/",
         "seg_end as in dmr_test()/run_segmeth() output, or a BED file)")
  }
  if (has_seg) {
    chrom <- x$seg_chrom; start <- x$seg_start; end <- x$seg_end
  } else if (has_plain) {
    chrom <- x$chrom; start <- x$start; end <- x$end
  } else {
    chrom <- x$chr; start <- x$start; end <- x$end
  }

  # Carry an identifier through when the input has one (dmr_test seg_id/seg_name,
  # BED name column); otherwise mint one from the coordinates.
  id_col <- intersect(c("region_id", "seg_id", "seg_name", "name", "label"),
                      names(x))
  region_id <- if (length(id_col) > 0L) {
    as.character(x[[id_col[1]]])
  } else {
    paste0(chrom, ":", start, "-", end)
  }

  start <- as.integer(start); end <- as.integer(end)
  if (anyNA(start) || anyNA(end) || any(start < 1L) || any(end < start)) {
    stop("invalid region coordinates: start must be >= 1 and <= end")
  }
  out <- data.frame(region_id = region_id, chrom = as.character(chrom),
                    start = start, end = end, stringsAsFactors = FALSE)
  if (dedupe) out <- out[!duplicated(out[c("chrom", "start", "end")]), , drop = FALSE]
  if (nrow(out) == 0L) stop("no regions to annotate")
  rownames(out) <- NULL
  out
}

# Session-scoped gene-model cache behind collect_gtf_genes(). The
# annotate/enrich workflow (annotate_regions, background annotation,
# assign_region_genes, plot_enrichment) re-parses the same chromosomes of the
# same GTF several times per analysis; each (file, chromosome, style,
# filters) combination is parsed once per session instead. Keys carry the
# file's numeric mtime/size so a regenerated GTF is never served stale, and
# LRU eviction caps memory in long-running sessions (webui). Every consumer
# of the cached gene entries is read-only (annotate_regions,
# flatten_transcript_entries, feature_intervals, .assign_genes_one), so the
# cache stores them directly without defensive copies.
.gtf_gene_cache <- new.env(parent = emptyenv())
.gtf_gene_cache_max <- 4L

gtf_cache_key <- function(gtf_file, chr, transcript_style,
                          gene_biotype, exclude_genes) {
  path <- suppressWarnings(normalizePath(gtf_file, winslash = "/",
                                         mustWork = NA))
  fi <- file.info(gtf_file)
  paste("v1", path, chr, transcript_style,
        if (is.null(gene_biotype)) "" else paste(sort(gene_biotype), collapse = ","),
        if (is.null(exclude_genes)) "" else paste(exclude_genes, collapse = ","),
        as.numeric(fi$mtime), fi$size, sep = "\r")
}

gtf_cache_get <- function(key) {
  entry <- .gtf_gene_cache[[key]]
  if (is.null(entry)) return(NULL)
  # LRU touch (copy-on-write: the entry must be stored back)
  entry$.stamp <- .gtf_gene_cache$.clock <-
    (.gtf_gene_cache$.clock %||% 0L) + 1L
  .gtf_gene_cache[[key]] <- entry
  entry$genes
}

gtf_cache_put <- function(key, genes) {
  .gtf_gene_cache$.clock <- (.gtf_gene_cache$.clock %||% 0L) + 1L
  .gtf_gene_cache[[key]] <- list(genes = genes,
                                 .stamp = .gtf_gene_cache$.clock)
  keys <- ls(.gtf_gene_cache)   # dotted .clock is hidden; entries never are
  if (length(keys) > .gtf_gene_cache_max) {
    stamps <- vapply(keys, function(k) .gtf_gene_cache[[k]]$.stamp, numeric(1))
    drop <- keys[order(stamps)][seq_len(length(keys) - .gtf_gene_cache_max)]
    for (k in drop) rm(list = k, envir = .gtf_gene_cache)
  }
  invisible(NULL)
}

gtf_cache_clear <- function() {
  rm(list = ls(.gtf_gene_cache, all.names = TRUE), envir = .gtf_gene_cache)
  invisible(NULL)
}

#' Collect GTF genes over scattered regions via per-chromosome queries
#'
#' \code{load_gtf_genes()} is window-scoped (one tabix query per call), so
#' loading a whole-genome GTF is never necessary: query once per chromosome
#' the regions touch. Thousands of scattered regions cost a handful of
#' queries instead of one per cluster, and Distal Intergenic stays correct
#' because the whole chromosome's genes are in hand. Chromosome-wide parses
#' are cached for the session (keys carry the file's mtime/size and the
#' style/filters, LRU-capped), so the repeated \code{annotate_regions()} /
#' \code{assign_region_genes()} calls of one analysis parse the GTF once.
#'
#' @param gtf_file GTF path (auto-indexed by \code{gtf_auto_index()}).
#' @param regions Canonical regions table from \code{coerce_regions()}.
#' @param gene_biotype,exclude_genes Passed to \code{load_gtf_genes()}.
#' @param transcript_style Passed to \code{load_gtf_genes()}
#'   ("collapse" gene models or "expand" per-transcript models).
#' @return List of gene entries (as \code{load_gtf_genes()}) with \code{$chrom}
#'   added, ordered by (chrom, start); attr "n_queries".
#' @keywords internal
collect_gtf_genes <- function(gtf_file, regions,
                              gene_biotype = NULL, exclude_genes = NULL,
                              transcript_style = "collapse",
                              verbose = TRUE) {
  chroms <- unique(as.character(regions$chrom))

  genes <- list()
  n_queries <- 0L
  for (chr in chroms) {
    key <- gtf_cache_key(gtf_file, chr, transcript_style,
                         gene_biotype, exclude_genes)
    glist <- gtf_cache_get(key)
    if (is.null(glist)) {
      # scanTabix caps the query end at 2^29; that covers any real chromosome
      glist <- load_gtf_genes(gtf_file, chr, 1L, 536870912L,
                              transcript_style = transcript_style,
                              gene_biotype = gene_biotype,
                              exclude_genes = exclude_genes)
      if (!is.null(glist)) {
        # The GTF may spell the chromosome differently from the query (8 vs
        # chr8); carry the query spelling so feature matching stays
        # consistent. Done BEFORE caching: the cache holds entries in their
        # final shape and hits need no mutation at all.
        for (j in seq_along(glist)) glist[[j]]$chrom <- chr
        gtf_cache_put(key, glist)
      }
    }
    n_queries <- n_queries + 1L
    if (is.null(glist)) next
    genes <- c(genes, glist)
  }
  if (length(genes) == 0L) {
    if (verbose) message("annotate: no genes found in GTF for the supplied regions")
    return(genes)
  }

  # Deterministic gene order (also the findOverlaps(select="first") tie-break:
  # lowest-coordinate gene wins) across the whole region set.
  gchrom <- vapply(genes, function(g) g$chrom, character(1))
  gstart <- vapply(genes, function(g) as.numeric(g$start), numeric(1))
  genes <- genes[order(gchrom, gstart)]

  if (verbose) {
    message(sprintf("annotate: %d chromosome(s) -> %d tabix quer%s -> %d gene model(s)",
                    length(chroms), n_queries,
                    if (n_queries == 1L) "y" else "ies", length(genes)))
  }
  attr(genes, "n_queries") <- n_queries
  genes
}


#' Flatten expand-mode gene entries to one entry per transcript
#'
#' Transcript-level annotation: every isoform's TSS opens its
#' own promoter window and exon/intron membership is judged per transcript.
#' This flattens \code{load_gtf_genes(transcript_style = "expand")} output
#' into feature_intervals-compatible entries that carry the parent gene
#' fields, so the per-transcript promoters feed the same annotation loop.
#'
#' @param gene_list Entries from \code{collect_gtf_genes()} built with
#'   \code{transcript_style = "expand"}.
#' @return A flat list of transcript entries (one per isoform; genes without
#'   transcript records fall back to the gene entry itself).
#' @keywords internal
flatten_transcript_entries <- function(gene_list) {
  out <- list()
  for (g in gene_list) {
    txs <- g$transcripts
    if (is.null(txs) || length(txs) == 0L) {
      out[[length(out) + 1L]] <- g
      next
    }
    for (t in txs) {
      out[[length(out) + 1L]] <- list(
        gene_id         = g$gene_id,
        gene_name       = g$gene_name,
        transcript_id   = t$transcript_id,
        transcript_name = t$transcript_name,
        chrom           = g$chrom,
        strand          = t$strand,
        start           = t$start,
        end             = t$end,
        exons           = t$exons,
        cds             = t$cds
      )
    }
  }
  out
}
#' UTR intervals per gene (exon \ CDS, split by side)
#'
#' Mirrors the UTR derivation used by the gene-model layer (setdiff of exons
#' vs CDS); the 5'/3' split compares each UTR piece against the CDS extent so
#' mixed exons (CDS + UTR in one exon) land on the right side. Non-coding
#' genes have no UTR rows and fall through to Exon/Intron.
#'
#' The subtraction runs as ONE GRanges::setdiff() with the gene index riding
#' in the seqnames slot, so it subtracts only within-gene pieces while
#' staying at C speed. The previous per-gene IRanges::setdiff() loop spent
#' ~5 s per side on a 3-chromosome human gene set purely on S4 dispatch -
#' the batch call is ~10x faster and bit-identical on the result.
#'
#' @param gene_list Gene entries from \code{collect_gtf_genes()}.
#' @param side \code{"5"} or \code{"3"}.
#' @return list(chrom, start, end, gene_idx) vectors.
#' @keywords internal
utr_intervals <- function(gene_list, side = c("5", "3")) {
  side <- match.arg(side)
  idxs <- list(); starts <- list(); ends <- list()
  c_idxs <- list(); c_starts <- list(); c_ends <- list()
  for (i in seq_along(gene_list)) {
    g <- gene_list[[i]]
    if (is.null(g$exons) || nrow(g$exons) == 0L) next
    if (is.null(g$cds)   || nrow(g$cds)   == 0L) next
    idxs[[i]]     <- rep(i, nrow(g$exons))
    starts[[i]]   <- g$exons$start; ends[[i]] <- g$exons$end
    c_idxs[[i]]   <- rep(i, nrow(g$cds))
    c_starts[[i]] <- g$cds$start;  c_ends[[i]] <- g$cds$end
  }
  if (length(starts) == 0L) return(.empty_intervals())
  # gene idx rides in the seqnames slot: setdiff subtracts within-gene only
  e_gr <- GenomicRanges::GRanges(
    factor(unlist(idxs), levels = seq_along(gene_list)),
    IRanges::IRanges(unlist(starts), unlist(ends)))
  c_gr <- GenomicRanges::GRanges(
    factor(unlist(c_idxs), levels = seq_along(gene_list)),
    IRanges::IRanges(unlist(c_starts), unlist(c_ends)))
  utr <- GenomicRanges::setdiff(e_gr, c_gr, ignore.strand = TRUE)
  u_start <- IRanges::start(utr); u_end <- IRanges::end(utr)
  gene_i <- as.integer(GenomicRanges::seqnames(utr))
  if (length(gene_i) == 0L) return(.empty_intervals())
  chrom <- vapply(gene_list[gene_i], function(g) as.character(g$chrom),
                  character(1))
  # CDS extent per piece's gene for the 5'/3' side split (mixed exons:
  # CDS + UTR in one exon land on the correct side)
  cds_min <- tapply(unlist(c_starts), unlist(c_idxs), min)
  cds_max <- tapply(unlist(c_ends), unlist(c_idxs), max)
  lo <- cds_min[as.character(gene_i)]; hi <- cds_max[as.character(gene_i)]
  neg <- vapply(gene_list[gene_i], function(g) g$strand == "-", logical(1))
  keep <- if (side == "5") {
    ifelse(neg, u_start > hi, u_end < lo)
  } else {
    ifelse(neg, u_end < lo, u_start > hi)
  }
  if (!any(keep)) return(.empty_intervals())
  list(chrom = chrom[keep], start = u_start[keep], end = u_end[keep],
       gene_idx = gene_i[keep])
}

#' Build the interval table for one feature class over all genes
#'
#' @return data.frame(chrom, start, end, gene_idx), ordered by gene index so
#'   \code{findOverlaps(select = "first")} breaks ties to the lowest-start gene.
#' @keywords internal
feature_intervals <- function(gene_list, class, tss_up, tss_down, downstream) {
  n <- length(gene_list)
  if (n == 0L) return(data.frame(chrom = character(0), start = integer(0),
                                 end = integer(0), gene_idx = integer(0)))
  st <- vapply(gene_list, function(g) as.numeric(g$start), numeric(1))
  en <- vapply(gene_list, function(g) as.numeric(g$end), numeric(1))
  neg <- vapply(gene_list, function(g) g$strand == "-", logical(1))
  chrom <- vapply(gene_list, function(g) g$chrom, character(1))

  if (class == "Promoter") {
    # Strand-aware [TSS - tss_up, TSS + tss_down]
    i_start <- pmax(1, ifelse(neg, en - tss_down, st - tss_up))
    i_end   <- ifelse(neg, en + tss_up, st + tss_down)
    return(data.frame(chrom = chrom, start = i_start, end = i_end,
                      gene_idx = seq_len(n)))
  }
  if (class %in% c("5'UTR", "3'UTR")) {
    u <- utr_intervals(gene_list, side = if (class == "5'UTR") "5" else "3")
    if (length(u$start) == 0L) return(.empty_intervals())
    return(data.frame(chrom = u$chrom, start = u$start, end = u$end,
                      gene_idx = u$gene_idx))
  }
  if (class == "Exon") {
    chroms <- list(); starts <- list(); ends <- list(); idxs <- list()
    for (i in seq_len(n)) {
      ex <- gene_list[[i]]$exons
      if (is.null(ex) || nrow(ex) == 0L) next
      chroms[[i]] <- rep(chrom[i], nrow(ex))
      starts[[i]] <- ex$start
      ends[[i]]   <- ex$end
      idxs[[i]]   <- rep(i, nrow(ex))
    }
    if (length(starts) == 0L) return(.empty_intervals())
    return(data.frame(chrom = unlist(chroms), start = unlist(starts),
                      end = unlist(ends), gene_idx = unlist(idxs)))
  }
  if (class == "Intron") {
    # Gene-body span: exon/UTR classes are checked first, so what reaches
    # this class inside the body is intronic by elimination.
    return(data.frame(chrom = chrom, start = st, end = en, gene_idx = seq_len(n)))
  }
  if (class == "Downstream") {
    i_start <- pmax(1, ifelse(neg, st - downstream, en + 1L))
    i_end   <- ifelse(neg, st - 1L, en + downstream)
    keep <- i_end >= i_start
    return(data.frame(chrom = chrom[keep], start = i_start[keep],
                      end = i_end[keep], gene_idx = which(keep)))
  }
  stop("unknown feature class: ", class)
}

.empty_intervals <- function() {
  data.frame(chrom = character(0), start = integer(0),
             end = integer(0), gene_idx = integer(0))
}

#' Classify regions against CpG island geometry
#'
#' Overlap-based precedence Island > Shore > Shelf, with the UCSC
#' convention of 2 kb shores flanking the island and 2 kb shelves flanking the
#' shores. Regions matching nothing are Open Sea and carry the distance to the
#' nearest island.
#'
#' @return list(context = character, dist = integer) over the region rows.
#' @keywords internal
cpg_contexts <- function(region_gr, cpg_file, shore = 2000L, shelf = 2000L) {
  n <- length(region_gr)
  context <- rep(NA_character_, n)
  dist <- rep(NA_integer_, n)

  isl <- read_bed_annotations(cpg_file)
  if (nrow(isl) == 0L) {
    warning("no CpG islands read from: ", cpg_file)
    return(list(context = context, dist = dist))
  }

  flank <- function(df, starts, ends) {
    ok <- ends >= starts & starts >= 1
    data.frame(chrom = df$chrom[ok], start = as.integer(starts[ok]),
               end = as.integer(ends[ok]))
  }
  i_st <- isl$start; i_en <- isl$end
  parts <- list(
    N_Shore = flank(isl, i_st - shore, i_st - 1L),
    S_Shore = flank(isl, i_en + 1L, i_en + shore),
    N_Shelf = flank(isl, i_st - 2L * shelf, i_st - shelf - 1L),
    S_Shelf = flank(isl, i_en + shelf + 1L, i_en + 2L * shelf)
  )

  todo <- seq_len(n)
  hit_isl <- GenomicRanges::findOverlaps(
    region_gr,
    GenomicRanges::GRanges(isl$chrom, IRanges::IRanges(isl$start, isl$end)),
    select = "first", ignore.strand = TRUE)
  won <- todo[!is.na(hit_isl)]
  context[won] <- "Island"
  todo <- todo[is.na(hit_isl)]
  for (cc in names(parts)) {
    if (length(todo) == 0L) break
    p <- parts[[cc]]
    if (nrow(p) == 0L) next
    hit <- GenomicRanges::findOverlaps(
      region_gr[todo],
      GenomicRanges::GRanges(p$chrom, IRanges::IRanges(p$start, p$end)),
      select = "first", ignore.strand = TRUE)
    won <- todo[!is.na(hit)]
    context[won] <- cc
    todo <- todo[is.na(hit)]
  }
  context[todo] <- "Open Sea"

  # Distance to the nearest island for every region (0 on overlap)
  isl_gr <- GenomicRanges::GRanges(isl$chrom, IRanges::IRanges(isl$start, isl$end))
  hn <- GenomicRanges::distanceToNearest(region_gr, isl_gr, ignore.strand = TRUE)
  if (length(hn) > 0L) dist[S4Vectors::queryHits(hn)] <- S4Vectors::mcols(hn)$distance

  list(context = context, dist = as.integer(dist))
}

#' Annotate genomic regions by gene feature and CpG context
#'
#' Assigns each region (DMR, peak, any BED interval) its nearest gene, signed
#' distance to that gene's TSS, genomic feature, and CpG-island context. The
#' annotation is computed natively from a GTF (the same file used for gene
#' tracks) and an optional UCSC CpG-island BED — no annotation database
#' required.
#'
#' Feature precedence: Promoter (strand-aware
#' \code{[TSS - tss_up, TSS + tss_down]}), 5'UTR, 3'UTR, Exon, Intron (gene
#' body), Downstream (\code{[TES + 1, TES + downstream]}) and finally Distal
#' Intergenic (nearest TSS gene). Ties inside a class resolve to the
#' lowest-coordinate gene. \code{distance_to_tss} is the strand-aware offset
#' of the region from the TSS in transcript orientation: negative = 5' of the
#' TSS. CpG contexts are Island, N/S_Shore (2 kb flanks), N/S_Shelf (next
#' 2 kb) and Open Sea, with \code{cpg_dist} holding the distance to the
#' nearest island.
#'
#' @param regions Regions to annotate: \code{dmr_test()} or
#'   \code{run_segmeth()} output, a data.frame with chrom/start/end, or a BED
#'   / TSV file path. Long-format inputs are deduplicated to unique regions
#'   (see \code{dedupe}).
#' @param gtf_file GTF path (plain or bgzipped; auto-indexed on first use).
#' @param cpg_file Optional UCSC CpG-island BED (e.g. cpgIslandExt); NULL
#'   leaves \code{cpg_context}/\code{cpg_dist} NA.
#' @param tss_up,tss_down Promoter window around the TSS (default the usual
#'   \code{[-2000, +1000]} promoter definition).
#' @param promoter_level \code{"gene"} opens one promoter window per gene
#'   (the merged model's TSS); \code{"transcript"} opens one per isoform, as
#'   transcript-level annotation does — alternative TSS isoforms
#'   widen promoter coverage and raise the promoter fraction accordingly. All
#'   other feature classes are judged per transcript in that mode too.
#' @param shore,shelf CpG shore/shelf widths flanking each island.
#' @param downstream Downstream window length past the TES.
#' @param gene_biotype,exclude_genes Gene filters, as in
#'   \code{\link{load_gtf_genes}}.
#' @param dedupe Collapse duplicated regions (one row per modification in
#'   \code{dmr_test()} output) to a single annotation row.
#' @param verbose Print query/gene counts.
#' @return data.frame with columns \code{region_id, chrom, start, end,
#'   gene_id, gene_name, gene_strand, gene_start, gene_end, distance_to_tss,
#'   feature, cpg_context, cpg_dist}.
#' @seealso \code{\link{summarize_region_features}},
#'   \code{\link[=enrich_features]{enrich_features}()}
#' @export
#' @examples
#' \dontrun{
#' # annotate DMRs from a dmr_test() result against the mm10 GTF
#' annot <- annotate_regions(dmr_res, gtf_file = "Mus_musculus.GRCm39.gtf.gz",
#'                           cpg_file = "cpgIslandExt.bed")
#' summarize_region_features(annot)
#' }
annotate_regions <- function(regions,
                             gtf_file,
                             cpg_file          = NULL,
                             tss_up            = 2000L,
                             tss_down          = 1000L,
                             promoter_level    = c("gene", "transcript"),
                             shore             = 2000L,
                             shelf             = 2000L,
                             downstream        = 2000L,
                             gene_biotype      = NULL,
                             exclude_genes     = NULL,
                             dedupe            = TRUE,
                             verbose           = TRUE) {
  promoter_level <- match.arg(promoter_level)
  regs <- coerce_regions(regions, dedupe = dedupe)
  gene_list <- collect_gtf_genes(gtf_file, regs,
                                 gene_biotype = gene_biotype,
                                 exclude_genes = exclude_genes,
                                 transcript_style = if (promoter_level == "transcript")
                                   "expand" else "collapse",
                                 verbose = verbose)
  if (promoter_level == "transcript") {
    gene_list <- flatten_transcript_entries(gene_list)
  }
  if (length(gene_list) == 0L) {
    stop("no genes found in the GTF for these regions; check chromosome ",
         "names (e.g. chr8 vs 8) and coordinates")
  }

  n <- nrow(regs)
  region_gr <- GenomicRanges::GRanges(regs$chrom,
                                      IRanges::IRanges(regs$start, regs$end))

  # Feature precedence: first class with an overlap wins and its hit gene
  # becomes the annotated gene for that region.
  feature <- rep(NA_character_, n)
  gene_hit <- rep(NA_integer_, n)
  for (cls in c("Promoter", "5'UTR", "3'UTR", "Exon", "Intron", "Downstream")) {
    todo <- which(is.na(feature))
    if (length(todo) == 0L) break
    fi <- feature_intervals(gene_list, cls, tss_up, tss_down, downstream)
    if (nrow(fi) == 0L) next
    hit <- GenomicRanges::findOverlaps(
      region_gr[todo],
      GenomicRanges::GRanges(fi$chrom, IRanges::IRanges(fi$start, fi$end)),
      select = "first", ignore.strand = TRUE)
    won <- todo[!is.na(hit)]
    feature[won] <- cls
    gene_hit[won] <- fi$gene_idx[hit[!is.na(hit)]]
  }

  # Distal Intergenic: nearest TSS gene. gene_list is ordered by (chrom, start)
  # so this is deterministic; "arbitrary" resolves distance ties to one hit.
  distal <- which(is.na(feature))
  if (length(distal) > 0L) {
    tss_pos <- vapply(gene_list, function(g) {
      if (g$strand == "-") as.numeric(g$end) else as.numeric(g$start)
    }, numeric(1))
    tss_chrom <- vapply(gene_list, function(g) g$chrom, character(1))
    tss_gr <- GenomicRanges::GRanges(tss_chrom, IRanges::IRanges(tss_pos, tss_pos))
    feature[distal] <- "Distal Intergenic"
    gene_hit[distal] <- GenomicRanges::nearest(region_gr[distal], tss_gr,
                                               select = "arbitrary",
                                               ignore.strand = TRUE)
  }
  # A region on a contig the GTF does not carry (a UCSC random scaffold such
  # as chr1_GL456210_random against an Ensembl GTF that calls it
  # GL456210.1, chrM vs MT, ...) has no nearest gene and no annotation. Keep
  # its row - callers join the result back to their regions by region_id -
  # but leave the gene fields and feature NA, and say so once, instead of
  # aborting the whole run because one contig was not covered.
  unmapped <- is.na(gene_hit)
  if (any(unmapped)) {
    feature[unmapped] <- NA_character_
    warning(sprintf(
      "%d region(s) on %d contig(s) absent from the GTF could not be annotated: %s",
      sum(unmapped), length(unique(regs$chrom[unmapped])),
      paste(utils::head(unique(regs$chrom[unmapped]), 5L), collapse = ", ")),
      call. = FALSE)
  }

  g <- gene_list[gene_hit]
  # gene_list[NA] is NULL, so every per-gene field must tolerate a hole
  gchr <- function(fn) vapply(g, function(x)
    if (is.null(x)) NA_character_ else as.character(fn(x)), character(1))
  gnum <- function(fn) vapply(g, function(x)
    if (is.null(x)) NA_real_ else as.numeric(fn(x)), numeric(1))
  out <- data.frame(
    region_id       = regs$region_id,
    chrom           = regs$chrom,
    start           = regs$start,
    end             = regs$end,
    gene_id         = gchr(function(x) x$gene_id),
    gene_name       = gchr(function(x) x$gene_name),
    gene_strand     = gchr(function(x) x$strand),
    gene_start      = as.integer(gnum(function(x) x$start)),
    gene_end        = as.integer(gnum(function(x) x$end)),
    feature         = feature,
    stringsAsFactors = FALSE
  )
  tss <- ifelse(out$gene_strand == "-", out$gene_end, out$gene_start)
  # Signed offset from the TSS in transcript orientation: negative = 5' of TSS
  out$distance_to_tss <- as.integer(ifelse(out$gene_strand == "-",
                                           tss - out$end, out$start - tss))

  if (!is.null(cpg_file)) {
    cc <- cpg_contexts(region_gr, cpg_file, shore = shore, shelf = shelf)
    out$cpg_context <- cc$context
    out$cpg_dist <- cc$dist
  } else {
    out$cpg_context <- NA_character_
    out$cpg_dist <- NA_integer_
  }
  out
}

#' Summarise the feature/CpG distribution of annotated regions
#'
#' @param annotated Output of \code{\link{annotate_regions}}.
#' @param categories Which annotation columns to tabulate.
#' @return data.frame(category, term, n, percent).
#' @export
summarize_region_features <- function(annotated,
                                      categories = c("feature", "cpg_context")) {
  if (!is.data.frame(annotated) || nrow(annotated) == 0L) {
    stop("annotated must be a non-empty annotate_regions() result")
  }
  cats <- intersect(categories, names(annotated))
  if (length(cats) == 0L) stop("none of the categories are present: ",
                               paste(categories, collapse = ", "))
  rows <- lapply(cats, function(cc) {
    tb <- table(annotated[[cc]], useNA = "ifany")
    data.frame(category = cc, term = names(tb), n = as.integer(tb),
               percent = round(100 * as.integer(tb) / nrow(annotated), 1),
               stringsAsFactors = FALSE, row.names = NULL)
  })
  do.call(rbind, rows)
}
