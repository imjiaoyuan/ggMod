# Discovery reads directory entries and annotation text, never sequencing bodies.
mcp_discovery_types <- function() {
  c("bam", "bam_index", "bigwig", "gtf", "bed", "vcf", "fasta", "bedmethyl",
    "modkit_extract", "text_table", "modcalls_dir", "modpos_dir", "tabix_index")
}

mcp_discovery_type <- function(path) {
  if (dir.exists(path)) {
    meta <- file.path(path, "META.json")
    if (!file.exists(meta) || !mcp_within_roots(meta)) return("unknown")
    fmt <- tryCatch(jsonlite::fromJSON(meta)$format, error = function(e) NULL)
    if (length(fmt) == 1L && fmt %in% c("modcalls", "modpos"))
      return(paste0(fmt, "_dir"))
    return("unknown")
  }
  name <- tolower(basename(path))
  if (grepl("\\.(bai|csi)$", name)) return("bam_index")
  if (grepl("\\.tbi$", name)) return("tabix_index")
  if (grepl("\\.gtf(\\.bgz)?(\\.gz)?$", name)) return("gtf")
  if (grepl("bedmethyl", name)) return("bedmethyl")
  if (grepl("(extract|modkit).*\\.(txt|tsv)(\\.gz)?$", name))
    return("modkit_extract")
  mcp_guess_input_type(path)
}

mcp_tool_find_inputs <- function() {
  list(
    name = "ggmod_find_inputs",
    description = paste0(
      "Find local sequencing inputs, annotations, indexes and .modcalls/.modpos ",
      "caches under a directory. Reads names and cache metadata only, never BAM ",
      "or signal bodies. query is a case-insensitive literal substring of the path. ",
      "Depth, entry and result limits bound traversal; hidden entries and directory ",
      "symlinks are skipped. Returned absolute paths feed ggmod_inspect_inputs ",
      "and plotting tools directly."),
    inputSchema = mcp_schema_required(list(
      directory = mcp_schema_str("directory to search (inside allowed roots)"),
      query = mcp_schema_str("literal path substring, e.g. barcode13"),
      types = mcp_schema_str_array("keep only these input types", mcp_discovery_types()),
      max_depth = mcp_schema_int("subdirectory depth; 0 means this directory only", 0, 10, 3),
      max_results = mcp_schema_int("maximum returned inputs", 1, 200, 50),
      max_entries = mcp_schema_int("maximum directory entries examined", 1, 100000, 10000)),
      list("directory")),
    handler = function(args, session) {
      root <- mcp_check_input_path(mcp_arg_str(args, "directory"), "search directory")
      if (!dir.exists(root)) mcp_bad("directory must be a directory")
      query <- mcp_arg_str_opt(args, "query")
      types <- mcp_arg_str_vec(args, "types")
      if (length(setdiff(types, mcp_discovery_types()))) mcp_bad("unknown input type in types")
      depth <- mcp_arg_int_opt(args, "max_depth", 0, 10) %||% 3L
      limit <- mcp_arg_int_opt(args, "max_results", 1, 200) %||% 50L
      budget <- mcp_arg_int_opt(args, "max_entries", 1, 100000) %||% 10000L
      queue <- list(list(path = root, depth = 0L))
      seen <- character()
      files <- list()
      examined <- 0L
      truncated <- FALSE
      depth_limited <- FALSE
      skipped <- 0L
      while (length(queue)) {
        node <- queue[[1]]
        queue <- queue[-1]
        paths <- list.files(node$path, full.names = TRUE, all.files = FALSE)
        for (path in paths) {
          if (examined >= budget || length(files) >= limit) {
            truncated <- TRUE
            break
          }
          examined <- examined + 1L
          if (!mcp_path_allowed_chars(path) || !file.exists(path)) next
          # Do not descend through links, including links back into this tree.
          link <- Sys.readlink(path)
          if (dir.exists(path) && !is.na(link) && nzchar(link)) {
            skipped <- skipped + 1L
            next
          }
          rp <- mcp_realpath(path)
          if (!mcp_within_roots(rp) || !mcp_path_allowed_chars(rp)) {
            skipped <- skipped + 1L
            next
          }
          if (rp %in% seen) next
          seen <- c(seen, rp)
          type <- mcp_discovery_type(rp)
          cache <- type %in% c("modcalls_dir", "modpos_dir")
          if (dir.exists(rp) && !cache) {
            if (node$depth < depth) {
              queue[[length(queue) + 1L]] <- list(path = rp, depth = node$depth + 1L)
            } else depth_limited <- TRUE
            next
          }
          match_query <- is.null(query) || grepl(tolower(query), tolower(path), fixed = TRUE)
          if (type == "unknown" || !match_query || (!is.null(types) && !type %in% types)) next
          files[[length(files) + 1L]] <- list(
            path = rp, type = type,
            size_bytes = if (cache) NULL else as.numeric(file.info(rp)$size),
            index = mcp_index_state(rp))
        }
        if (truncated) break
      }
      warnings <- if (truncated) "Search stopped at max_entries or max_results." else character()
      if (depth_limited) warnings <- c(warnings, "Subdirectories beyond max_depth were skipped.")
      m <- mcp_manifest("summary", paste0(length(files), " input(s) found"),
        warnings = warnings, metadata = list(directory = root, query = query,
          files = files, examined_entries = examined, truncated = truncated,
          depth_limited = depth_limited, skipped_paths = skipped))
      txt <- if (length(files)) paste(vapply(files, function(x)
        paste(x$type, x$path, sep = "  "), ""), collapse = "\n") else "No matching inputs found."
      mcp_result_ok(list(mcp_text_content(txt)), m)
    })
}

mcp_gtf_attribute <- function(attrs, key) {
  pattern <- paste0('(?:^|;)[[:space:]]*', key, '[[:space:]]+"([^"]*)"')
  matches <- regmatches(attrs, regexec(pattern, attrs, perl = TRUE))
  vapply(matches, function(x) if (length(x) >= 2L) x[2] else "", "")
}

mcp_gene_candidates <- function(gtf, gene, chrom = NULL) {
  # Streaming avoids creating indexes beside a user's read-only annotation.
  con <- gzfile(gtf, "rt")
  on.exit(close(con), add = TRUE)
  hits <- list()
  n_lines <- 0L
  repeat {
    lines <- readLines(con, n = 10000L, warn = FALSE)
    if (!length(lines)) break
    n_lines <- n_lines + length(lines)
    if (n_lines > 10000000L) mcp_bad("GTF exceeds the 10 million line scan limit")
    lines <- lines[!startsWith(lines, "#") & grepl(gene, lines, fixed = TRUE)]
    if (!length(lines)) next
    cols <- strsplit(lines, "\t", fixed = TRUE)
    cols <- cols[lengths(cols) == 9L]
    if (!length(cols)) next
    mat <- do.call(rbind, cols)
    ids <- mcp_gtf_attribute(mat[, 9], "gene_id")
    names <- mcp_gtf_attribute(mat[, 9], "gene_name")
    keep <- (ids == gene | names == gene)
    if (!is.null(chrom)) keep <- keep & mat[, 1] == chrom
    keep <- keep & mat[, 3] %in% c("gene", "transcript", "exon", "CDS", "UTR")
    if (!any(keep)) next
    hits[[length(hits) + 1L]] <- data.frame(
      chrom = mat[keep, 1], gene_id = ids[keep], gene_name = names[keep],
      start = suppressWarnings(as.numeric(mat[keep, 4])),
      end = suppressWarnings(as.numeric(mat[keep, 5])), strand = mat[keep, 7],
      stringsAsFactors = FALSE)
  }
  if (!length(hits)) return(list())
  tab <- do.call(rbind, hits)
  if (anyNA(tab$start) || anyNA(tab$end) || any(tab$start < 1 | tab$end < tab$start))
    mcp_bad("matching GTF records have invalid coordinates")
  identity <- ifelse(nzchar(tab$gene_id), tab$gene_id, tab$gene_name)
  keys <- paste(tab$chrom, identity, tab$strand, sep = "\r")
  groups <- split(seq_len(nrow(tab)), keys)
  if (length(groups) > 200L) mcp_bad("More than 200 matching genes; specify chrom or a gene ID")
  unname(lapply(groups, function(idx) list(
    gene_id = tab$gene_id[idx[1]],
    gene_name = if (any(nzchar(tab$gene_name[idx])))
      tab$gene_name[idx][which(nzchar(tab$gene_name[idx]))[1]] else "",
    chrom = tab$chrom[idx[1]], strand = tab$strand[idx[1]],
    gene_start = min(tab$start[idx]), gene_end = max(tab$end[idx]))))
}

mcp_tool_resolve_region <- function() {
  list(
    name = "ggmod_resolve_region",
    description = paste0(
      "Resolve an exact, case-sensitive gene symbol or gene ID to a 1-based inclusive ",
      "region using a custom GTF or an already-cached genome annotation (no downloads). ",
      "upstream/downstream extend the whole gene span relative to its strand. Multiple ",
      "matches return candidates and region=null; select a gene ID or chrom and retry. ",
      "A unique result's metadata.region feeds plotting and modification tools directly."),
    inputSchema = mcp_schema_required(list(
      gene = mcp_schema_str("exact gene symbol or gene_id, e.g. NF1 or ENSG00000196712"),
      genome = mcp_schema_str("cached genome annotation ID, e.g. hg38; used without gtf_file"),
      gtf_file = mcp_schema_str("custom GTF path; takes precedence over genome"),
      chrom = mcp_schema_str("optional exact GTF chromosome name to disambiguate"),
      upstream = mcp_schema_int("strand-aware upstream flank in bp", 0, 10000000, 5000),
      downstream = mcp_schema_int("strand-aware downstream flank in bp", 0, 10000000, 5000)),
      list("gene")),
    handler = function(args, session) {
      gene <- mcp_arg_str(args, "gene")
      genome <- mcp_arg_str_opt(args, "genome")
      gtf <- mcp_arg_str_opt(args, "gtf_file")
      if (is.null(gtf)) {
        if (is.null(genome)) mcp_bad("provide gtf_file or genome")
        if (grepl("[/\\\\]", genome)) mcp_bad("genome must be an annotation ID, not a path")
        gtf <- annotation_path(genome, install = FALSE)
        if (is.null(gtf)) mcp_missing(paste0("No cached annotation for ", genome,
          "; provide gtf_file or install it with ggMod::install_annotation() first"))
      }
      gtf <- mcp_check_input_path(gtf, "GTF")
      if (dir.exists(gtf)) mcp_bad("gtf_file must be a file")
      up <- mcp_arg_int_opt(args, "upstream", 0, 10000000) %||% 5000L
      down <- mcp_arg_int_opt(args, "downstream", 0, 10000000) %||% 5000L
      candidates <- mcp_gene_candidates(gtf, gene, mcp_arg_str_opt(args, "chrom"))
      candidates <- lapply(candidates, function(x) {
        reverse <- identical(x$strand, "-")
        x$start <- max(1, x$gene_start - if (reverse) down else up)
        x$end <- x$gene_end + if (reverse) up else down
        x$region <- sprintf("%s:%.0f-%.0f", x$chrom, x$start, x$end)
        mcp_arg_region(list(region = x$region), "region")
        x
      })
      n <- length(candidates)
      status <- if (n == 0L) "not_found" else if (n == 1L) "resolved" else "ambiguous"
      region <- if (n == 1L) candidates[[1]]$region else NULL
      warnings <- if (n > 1L) {
        "Multiple matches; select gene_id or chrom before plotting."
      } else if (n == 0L) {
        "No exact match; check gene spelling, case and annotation build."
      } else character()
      m <- mcp_manifest("summary", if (n == 1L) region else paste(n, "gene candidates"),
        warnings = warnings, metadata = list(status = status, gene = gene, genome = genome,
          gtf_file = gtf, region = region, coordinate_system = "1-based inclusive",
          upstream = up, downstream = down, candidates = candidates))
      text <- if (n == 1L) region else paste0(n,
        " candidates; inspect metadata.candidates. ", paste(warnings, collapse = " "))
      mcp_result_ok(list(mcp_text_content(text)), m)
    })
}
