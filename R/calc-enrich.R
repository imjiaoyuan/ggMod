# DMR enrichment ----------------------------------------------------------------

# Native enrichment statistics on top of annotate_regions()/GTF: hypergeometric
# feature-distribution tests (base R phyper) and GREAT-style region-to-gene
# assignment. No annotation database required - the universe comes from the
# user's own background regions or GTF.


#' Feature-distribution enrichment of annotated regions
#'
#' Tests whether each annotation term (feature class, CpG context) is
#' over-represented in a query set relative to an explicitly annotated
#' background, via the hypergeometric test with Benjamini-Hochberg correction.
#' This answers questions like "are my DMRs enriched in promoters / CpG
#' islands compared to the assayed background?".
#'
#' The background matters: annotate the same assayed space the query was
#' drawn from (e.g. all tested intervals, or all CpG-covered regions) with
#' \code{\link{annotate_regions}} using identical parameters - enriching a
#' DMR subset against an arbitrary universe is how false biology gets made.
#'
#' @param annotated \code{annotate_regions()} result for the QUERY regions.
#' @param background \code{annotate_regions()} result for the background
#'   regions (same annotation parameters). Required.
#' @param categories Annotation columns to test.
#' @param min_count Report only terms with at least this many query regions.
#' @param padj_method Multiple-testing correction, passed to
#'   \code{stats::p.adjust}.
#' @return data.frame(category, term, count_query, total_query, count_bg,
#'   total_bg, expected, fold_enrichment, log2_fold_enrichment, pvalue, padj).
#' @seealso \code{\link{annotate_regions}}
#' @export
#' @examples
#' \dontrun{
#' annot <- annotate_regions(dmr_res, gtf_file = gtf)
#' bg    <- annotate_regions(all_intervals, gtf_file = gtf)
#' enrich_features(annot, bg)
#' }
enrich_features <- function(annotated,
                            background,
                            categories  = c("feature", "cpg_context"),
                            min_count   = 1L,
                            padj_method = "BH") {
  if (!is.data.frame(annotated) || nrow(annotated) == 0L) {
    stop("annotated must be a non-empty annotate_regions() result")
  }
  if (!is.data.frame(background) || nrow(background) == 0L) {
    stop("background must be a non-empty annotate_regions() result - annotate ",
         "the assayed background regions with annotate_regions() using the ",
         "same parameters")
  }
  cats <- intersect(categories, names(annotated))
  cats <- cats[cats %in% names(background)]
  if (length(cats) == 0L) {
    stop("none of the requested categories are present in both tables")
  }

  n <- nrow(annotated)
  N <- nrow(background)
  if (n > N) {
    warning("query set (", n, " regions) is larger than its background (", N,
            ") - is the background really the assayed space?")
  }

  rows <- list()
  for (cc in cats) {
    q <- annotated[[cc]]
    b <- background[[cc]]
    # NA terms (e.g. cpg_context without a CpG file) carry no signal
    terms <- sort(unique(c(q, b)))
    terms <- terms[!is.na(terms)]
    for (tm in terms) {
      k <- sum(q == tm)
      if (k < min_count) next
      M <- sum(b == tm)
      if (M == 0L) next  # absent from the universe: untestable
      rows[[length(rows) + 1L]] <- data.frame(
        category = cc, term = tm,
        count_query = k, total_query = n,
        count_bg = M, total_bg = N,
        expected = n * M / N,
        stringsAsFactors = FALSE, row.names = NULL
      )
    }
  }
  if (length(rows) == 0L) {
    stop("no terms passed min_count/background filters")
  }
  out <- do.call(rbind, rows)

  # A term more frequent in the query than in the whole background means the
  # background is not a valid universe for it; dropping beats a NaN p-value.
  bad <- out$count_query > out$count_bg
  if (any(bad)) {
    warning("term(s) ", paste0(out$category[bad], ":", out$term[bad],
                               collapse = ", "),
            " occur more often in the query than in the background - dropped")
    out <- out[!bad, , drop = FALSE]
  }

  # Over-representation: P(X >= k) for X ~ Hypergeometric(M, N - M, n)
  out$pvalue <- stats::phyper(out$count_query - 1L, out$count_bg,
                              out$total_bg - out$count_bg,
                              out$total_query, lower.tail = FALSE)
  out$fold_enrichment <- (out$count_query / out$total_query) /
    (out$count_bg / out$total_bg)
  out$log2_fold_enrichment <- log2(out$fold_enrichment)
  out$padj <- stats::p.adjust(out$pvalue, method = padj_method)
  out[order(out$pvalue), , drop = FALSE]
}

#' Assign regions to genes by TSS proximity (GREAT-style)
#'
#' Each region is linked to every gene whose strand-aware window
#' \code{[TSS - upstream_kb, TES + downstream_kb]} (transcript orientation,
#' gene body included) contains it - one region can claim several genes, and
#' one gene aggregates its regions, matching GREAT's basal-plus-extension
#' semantics. The result is the gene list (targets) plus the background gene
#' list (universe) that gene-set enrichment needs.
#'
#' @param regions Regions: \code{dmr_test()}/\code{run_segmeth()} output, a
#'   chrom/start/end data.frame, or a BED/TSV file path.
#' @param gtf_file GTF path (auto-indexed on first use).
#' @param upstream_kb,downstream_kb Extension beyond the TSS/TES in kb
#'   (GREAT basalPlusExt defaults: 5 kb upstream, 1 kb downstream).
#' @param gene_biotype,exclude_genes Gene filters, as in
#'   \code{\link{load_gtf_genes}}.
#' @param background Optional background regions (same input forms) the gene
#'   universe is derived from; NULL sets universe = targets with a warning.
#' @param verbose Print query/gene counts.
#' @return list(targets, universe, params); each gene table has columns
#'   \code{gene_id, gene_name, chrom, n_regions, dist_min_tss, dist_mean_tss}
#'   (signed TSS distances, negative = region 5' of the TSS), sorted by
#'   region count then proximity.
#' @seealso \code{\link{annotate_regions}}
#' @export
#' @examples
#' \dontrun{
#' genes <- assign_region_genes(dmr_res, gtf_file = gtf, background = all_intervals)
#' head(genes$targets)
#' }
assign_region_genes <- function(regions,
                                gtf_file,
                                upstream_kb   = 5,
                                downstream_kb = 1,
                                gene_biotype  = NULL,
                                exclude_genes = NULL,
                                background    = NULL,
                                verbose       = TRUE) {
  targets <- .assign_genes_one(regions, gtf_file, upstream_kb, downstream_kb,
                               gene_biotype, exclude_genes, verbose)
  if (is.null(background)) {
    warning("assign_region_genes: no background supplied; universe = target ",
            "gene set - gene-set enrichment against it is uninformative")
    universe <- targets
  } else {
    universe <- .assign_genes_one(background, gtf_file, upstream_kb,
                                  downstream_kb, gene_biotype, exclude_genes,
                                  verbose)
  }
  list(targets = targets, universe = universe,
       params = list(upstream_kb = upstream_kb,
                     downstream_kb = downstream_kb))
}

#' Region-to-gene assignment for one region set
#' @keywords internal
.assign_genes_one <- function(regions, gtf_file, upstream_kb, downstream_kb,
                              gene_biotype, exclude_genes,
                              verbose) {
  regs <- coerce_regions(regions)
  genes <- collect_gtf_genes(gtf_file, regs,
                             gene_biotype = gene_biotype,
                             exclude_genes = exclude_genes,
                             verbose = verbose)
  if (length(genes) == 0L) {
    stop("no genes found in the GTF for these regions; check chromosome ",
         "names (e.g. chr8 vs 8) and coordinates")
  }

  # Strand-aware windows: gene body extended upstream_kb past the TSS and
  # downstream_kb past the TES in transcript orientation.
  g_start <- vapply(genes, function(g) as.numeric(g$start), numeric(1))
  g_end   <- vapply(genes, function(g) as.numeric(g$end), numeric(1))
  neg     <- vapply(genes, function(g) g$strand == "-", logical(1))
  up      <- upstream_kb * 1000
  down    <- downstream_kb * 1000
  w_start <- pmax(1, ifelse(neg, g_start - down, g_start - up))
  w_end   <- ifelse(neg, g_end + up, g_end + down)

  region_gr <- GenomicRanges::GRanges(
    regs$chrom, IRanges::IRanges(regs$start, regs$end))
  win_gr <- GenomicRanges::GRanges(
    vapply(genes, function(g) g$chrom, character(1)),
    IRanges::IRanges(w_start, w_end))

  # select = "all": GREAT semantics - one region claims every gene whose
  # window it falls in, not just the nearest.
  hits <- GenomicRanges::findOverlaps(region_gr, win_gr,
                                      ignore.strand = TRUE)
  if (length(hits) == 0L) {
    stop("no region-gene links within +-", upstream_kb, "/+", downstream_kb,
         " kb windows; try larger windows")
  }
  q <- S4Vectors::queryHits(hits)
  s <- S4Vectors::subjectHits(hits)

  # Signed TSS distances per (region, gene) pair, same convention as
  # annotate_regions: negative = region 5' of the TSS.
  tss <- ifelse(neg[s], g_end[s], g_start[s])
  dist <- ifelse(neg[s], tss - regs$end[q], regs$start[q] - tss)

  gene_id   <- vapply(genes, function(g) as.character(g$gene_id), character(1))
  gene_name <- vapply(genes, function(g) as.character(g$gene_name), character(1))
  gene_chrom <- vapply(genes, function(g) g$chrom, character(1))

  # Per gene: region count, plus min (by |d|) and mean signed TSS distance
  out <- data.frame(
    gene_id   = gene_id[s],
    gene_name = gene_name[s],
    chrom     = gene_chrom[s],
    dist      = dist,
    stringsAsFactors = FALSE
  )
  agg <- function(d) {
    d_min <- d[which.min(abs(d))]
    c(n_regions = length(d), dist_min_tss = d_min, dist_mean_tss = mean(d))
  }
  stats <- tapply(out$dist, out$gene_id, agg)
  summ <- data.frame(
    gene_id        = names(stats),
    gene_name      = gene_name[match(names(stats), gene_id)],
    chrom          = gene_chrom[match(names(stats), gene_id)],
    n_regions      = vapply(stats, function(x) unname(x["n_regions"]), numeric(1)),
    dist_min_tss   = vapply(stats, function(x) unname(x["dist_min_tss"]), numeric(1)),
    dist_mean_tss  = vapply(stats, function(x) unname(x["dist_mean_tss"]), numeric(1)),
    row.names      = NULL,
    stringsAsFactors = FALSE
  )
  summ[order(-summ$n_regions, abs(summ$dist_min_tss)), , drop = FALSE]
}


# Optional integrations ---------------------------------------------------------
# clusterProfiler / rGREAT are optional Suggests: not installed by default and
# never auto-installed. Each wrapper probes the system at runtime and stops
# with the exact manual install command when the package is absent - the
# "extension slot" pattern used by run_webui() for shiny/DT.

#' Require optional packages at runtime, with a manual install hint
#' @keywords internal
.need_packages <- function(pkgs) {
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) == 0L) return(invisible(NULL))
  install <- paste0(
    'if (!requireNamespace("BiocManager", quietly = TRUE)) ',
    'install.packages("BiocManager")\n',
    'BiocManager::install(c("', paste(missing, collapse = '", "'), '"))')
  stop("this feature needs: ", paste(missing, collapse = ", "),
       "\nthese are optional Suggests, not installed by default - install ",
       "them yourself with:\n  ", install, call. = FALSE)
}

#' Extract gene ids from the accepted target/universe inputs
#' @keywords internal
.gene_ids <- function(x) {
  if (is.character(x)) return(x)
  if (is.data.frame(x)) {
    if (!is.null(x$gene_id)) return(as.character(x$gene_id))
    if (!is.null(x$gene_name)) return(as.character(x$gene_name))
  }
  stop("gene ids must be a character vector or a table with gene_id/gene_name")
}

#' Detect Ensembl vs symbol ids (Ensembl first: symbols never match ^ENS)
#' @keywords internal
.auto_key_type <- function(ids) {
  ids <- ids[!is.na(ids)]
  if (length(ids) == 0L) return("SYMBOL")
  if (all(grepl("^ENS[A-Za-z]+[0-9]+", ids))) "ENSEMBL" else "SYMBOL"
}

#' Resolve the org.*.eg.db package name from species / direct argument
#' @keywords internal
.resolve_org_db <- function(species, org_db) {
  if (!is.null(org_db)) return(org_db)
  if (is.null(species)) {
    stop("pass species = (", paste(names(SPECIES_ORG_DB), collapse = ", "),
         ") or org_db = \"org.Xx.eg.db\"")
  }
  if (!species[1] %in% names(SPECIES_ORG_DB)) {
    stop("unknown species '", species, "' - known: ",
         paste(names(SPECIES_ORG_DB), collapse = ", "),
         "; or pass org_db = directly")
  }
  SPECIES_ORG_DB[[species[1]]]
}

#' Map ids to ENTREZID through clusterProfiler::bitr with loss accounting
#' @keywords internal
.map_to_entrez <- function(ids, key_type, org_db) {
  ids <- unique(ids[!is.na(ids) & nzchar(ids)])
  if (key_type == "ENSEMBL") ids <- sub("\\..*$", "", ids)  # strip versions
  mapped <- clusterProfiler::bitr(ids, fromType = key_type,
                                  toType = "ENTREZID",
                                  OrgDb = get(org_db, envir = asNamespace(org_db)))
  message("enrich: mapped ", nrow(mapped), "/", length(ids), " ",
          key_type, " ids to ENTREZID via ", org_db)
  if (nrow(mapped) < 0.5 * length(ids)) {
    warning("only ", round(100 * nrow(mapped) / length(ids)), "% of ids ",
            "mapped to ENTREZID - symbol aliases map worse than Ensembl ids; ",
            "prefer gene_id-based tables")
  }
  mapped
}

#' GO enrichment over region-associated genes (optional extension)
#'
#' Thin wrapper over \code{clusterProfiler::enrichGO()} for the gene lists
#' produced by \code{\link{assign_region_genes}} (or any character ids).
#' clusterProfiler and the species' org.*.eg.db package must already be
#' installed - they are optional Suggests, not hard dependencies, and are not
#' installed by default; when absent the call stops with the manual install
#' command.
#'
#' @param targets Character gene ids or a table with gene_id/gene_name (e.g.
#'   \code{assign_region_genes()$targets}).
#' @param universe Background gene ids (e.g.
#'   \code{assign_region_genes()$universe$gene_id}); NULL lets clusterProfiler
#'   use its default (all annotated genes).
#' @param species Species name (see \code{names(SPECIES_ORG_DB)}), or NULL
#'   with \code{org_db}.
#' @param org_db Direct org.*.eg.db package name (overrides species).
#' @param key_type \code{"auto"} detects Ensembl ids (version suffixes are
#'   stripped) vs symbols; explicit \code{"ENSEMBL"/"SYMBOL"/"ENTREZID"}
#'   also supported.
#' @param ont,qvalue_cutoff Passed to \code{enrichGO()}.
#' @param pvalue_cutoff Reported-row cutoff (clusterProfiler's own filter).
#' @param simplify Merge similar terms via \code{clusterProfiler::simplify()}
#'   when available.
#' @return The clusterProfiler result data.frame with \code{attr "org_db"}
#'   and \code{attr "key_type"}; BH adjustment is already inside.
#' @seealso \code{\link{assign_region_genes}}
#' @export
#' @examples
#' \dontrun{
#' ga <- assign_region_genes(dmr_res, gtf_file = gtf, background = bg)
#' ego <- enrich_go(ga$targets, universe = ga$universe, species = "mouse")
#' }
enrich_go <- function(targets,
                      universe      = NULL,
                      species       = NULL,
                      org_db        = NULL,
                      key_type      = c("auto", "ENSEMBL", "SYMBOL", "ENTREZID"),
                      ont           = "BP",
                      pvalue_cutoff = 0.05,
                      qvalue_cutoff = 0.2,
                      simplify      = TRUE) {
  key_type <- match.arg(key_type)
  org_db <- .resolve_org_db(species, org_db)
  .need_packages(c("clusterProfiler", org_db))

  ids <- .gene_ids(targets)
  if (key_type == "auto") key_type <- .auto_key_type(ids)
  mapped <- .map_to_entrez(ids, key_type, org_db)
  mapped_uni <- NULL
  if (!is.null(universe)) {
    uni <- .gene_ids(universe)
    kt_uni <- if (key_type == "auto") .auto_key_type(uni) else key_type
    mapped_uni <- .map_to_entrez(uni, kt_uni, org_db)$ENTREZID
  }

  res <- clusterProfiler::enrichGO(
    gene = mapped$ENTREZID, universe = mapped_uni,
    OrgDb = get(org_db, envir = asNamespace(org_db)),
    keyType = "ENTREZID", ont = ont,
    pvalueCutoff = pvalue_cutoff, qvalueCutoff = qvalue_cutoff)
  if (simplify && nrow(res) > 0L && "simplify" %in%
      getNamespaceExports("clusterProfiler")) {
    res <- tryCatch(clusterProfiler::simplify(res, cutoff = 0.7),
                    error = function(e) {
                      warning("simplify failed; returning unsimplified ",
                              "GO results: ", conditionMessage(e), call. = FALSE)
                      res
                    })
  }
  attr(res, "org_db") <- org_db
  attr(res, "key_type") <- key_type
  res
}

#' KEGG pathway enrichment over region-associated genes (optional extension)
#'
#' Same pattern as \code{\link{enrich_go}} but wrapping
#' \code{clusterProfiler::enrichKEGG()}; the KEGG organism code resolves
#' from \code{species} (e.g. mouse -> mmu) or can be passed directly.
#' Needs internet access for the first KEGG query (results are cached by
#' clusterProfiler).
#'
#' @inheritParams enrich_go
#' @param organism KEGG organism code (e.g. \code{"mmu"}), overriding
#'   \code{species}.
#' @return The clusterProfiler result data.frame with \code{attr "organism"}.
#' @seealso \code{\link{assign_region_genes}}
#' @export
enrich_kegg <- function(targets,
                        universe      = NULL,
                        species       = NULL,
                        org_db        = NULL,
                        organism      = NULL,
                        key_type      = c("auto", "ENSEMBL", "SYMBOL", "ENTREZID"),
                        pvalue_cutoff = 0.05) {
  key_type <- match.arg(key_type)
  if (is.null(organism)) {
    if (is.null(species) || !species[1] %in% names(SPECIES_KEGG_CODE)) {
      stop("pass species = (", paste(names(SPECIES_KEGG_CODE), collapse = ", "),
           ") or organism = \"mmu\" (KEGG code)")
    }
    organism <- SPECIES_KEGG_CODE[[species[1]]]
  }
  org_db <- .resolve_org_db(species, org_db)
  .need_packages(c("clusterProfiler", org_db))

  ids <- .gene_ids(targets)
  if (key_type == "auto") key_type <- .auto_key_type(ids)
  mapped <- .map_to_entrez(ids, key_type, org_db)
  mapped_uni <- NULL
  if (!is.null(universe)) {
    uni <- .gene_ids(universe)
    kt_uni <- if (key_type == "auto") .auto_key_type(uni) else key_type
    mapped_uni <- .map_to_entrez(uni, kt_uni, org_db)$ENTREZID
  }

  res <- clusterProfiler::enrichKEGG(
    gene = mapped$ENTREZID, universe = mapped_uni,
    organism = organism, pvalueCutoff = pvalue_cutoff)
  attr(res, "organism") <- organism
  attr(res, "key_type") <- key_type
  res
}

#' GREAT genomic-region enrichment, online (optional extension)
#'
#' Submits regions to the GREAT web service via \code{rGREAT::submitGreatJob}
#' and returns the per-ontology enrichment tables stacked with a
#' \code{source} column. GREAT applies its own basalPlusExt gene rules
#' (5 kb upstream / 1 kb downstream) - for custom windows use the native
#' \code{\link{assign_region_genes}} + \code{\link{enrich_go}} instead.
#' rGREAT must already be installed and needs internet access; submission
#' failures map to a friendly connectivity message.
#'
#' @param regions Regions: data.frame, \code{dmr_test()} output, or BED path.
#' @param species GREAT genome assembly name (e.g. \code{"mm10"},
#'   \code{"hg38"}).
#' @param rule GREAT association rule.
#' @param verbose Print rGREAT submission progress.
#' @return data.frame of stacked enrichment tables (columns normalised to
#'   ID/description/fold/pvalue/padj where recognisable), with
#'   \code{attr "tables_by_ontology"} holding the raw per-ontology list.
#' @seealso \code{\link{assign_region_genes}}
#' @export
enrich_great <- function(regions,
                         species = "mm10",
                         rule    = c("basalPlusExt", "twoNearest", "oneNearest"),
                         verbose = TRUE) {
  rule <- match.arg(rule)
  .need_packages("rGREAT")
  regs <- coerce_regions(regions)
  gr <- GenomicRanges::GRanges(regs$chrom,
                               IRanges::IRanges(regs$start, regs$end))

  job <- tryCatch(
    # base_url forces https: the default http:// URL 301-redirects to https
    # and the POST result (the 301 page) parses as an empty job
    rGREAT::submitGreatJob(gr, species = species, rule = rule,
                           base_url = "https://great.stanford.edu/public/cgi-bin",
                           verbose = verbose),
    error = function(e) {
      stop("GREAT submission failed - rGREAT needs internet access to the ",
           "GREAT server (great.wehi.edu.au): ", conditionMessage(e),
           call. = FALSE)
    })
  # A dead/redirected server returns the HTML error page as the "job id"
  # (rGREAT does not check) - fail loudly instead of confusing
  # "Only categories in availableCategories() are allowed" downstream.
  job_id <- tryCatch(job@job_env$id, error = function(e) "")
  if (!is.character(job_id) || length(job_id) != 1L ||
      !nzchar(job_id) || grepl("<", job_id)) {
    stop("GREAT web service unreachable (job submission returned an error ",
         "page) - check https://great.stanford.edu and internet access")
  }
  tables <- rGREAT::getEnrichmentTables(job)

  # Column names drift between rGREAT/GREAT versions: match softly and keep
  # whatever else the table carries.
  soft_col <- function(df, patterns) {
    for (pat in patterns) {
      hit <- grep(pat, names(df), value = TRUE)
      if (length(hit) > 0L) return(df[[hit[1]]])
    }
    rep(NA_real_, nrow(df))
  }
  stacked <- do.call(rbind, unname(lapply(names(tables), function(nm) {
    df <- tables[[nm]]
    if (nrow(df) == 0L) return(NULL)
    data.frame(
      source = nm,
      ID = if (!is.null(df$ID)) df$ID else NA_character_,
      description = soft_col(df, "^[Dd]escription$|^name$|term"),
      fold_enrichment = suppressWarnings(as.numeric(
        soft_col(df, "[Ff]old"))),
      pvalue = suppressWarnings(as.numeric(soft_col(df, "hyper.*[Pp][ .]?[Vv]"))),
      padj = suppressWarnings(as.numeric(
        soft_col(df, "hyper.*(FDR|fdr|adj|padj)"))),
      stringsAsFactors = FALSE, row.names = NULL
    )
  })))
  attr(stacked, "tables_by_ontology") <- tables
  stacked
}


# One-shot enrichment plot -----------------------------------------------------

#' One-shot region enrichment plot (assign → GO/KEGG/GREAT → native dotplot)
#'
#' The whole enrichment chain in one call: assign query regions to genes via
#' \code{\link{assign_region_genes}} (GREAT-style TSS windows), run
#' \code{\link{enrich_go}} / \code{\link{enrich_kegg}} / \code{\link{enrich_great}},
#' and draw the standard dotplot + barplot panel pair. Returns a patchwork
#' figure with \code{width}/\code{height} attributes (pass to
#' \code{\link{save_plot}}); the raw result object rides along as
#' \code{attr(p, "enrichment")} and the gene assignment as
#' \code{attr(p, "gene_assignment")}, so every enrichplot visualisation stays
#' reachable (\code{enrichplot::cnetplot(attr(p, "enrichment")$go)} …).
#'
#' clusterProfiler + the species' org.*.eg.db (GO/KEGG) or rGREAT (online
#' GREAT) must be installed - they are optional Suggests; absent packages
#' stop with the manual install command.
#'
#' @param regions Query regions: data.frame (chrom/start/end), dmr_test()
#'   output, or a BED/TSV path - anything \code{\link{assign_region_genes}}
#'   accepts.
#' @param background Background regions, same input forms. Strongly
#'   recommended: without it the universe equals the target gene set and the
#'   test is uninformative (a warning is emitted).
#' @param gtf_file GTF path for the region-to-gene assignment (GO/KEGG
#'   routes); unused by \code{method = "great"} (GREAT applies its own
#'   basalPlusExt rules online).
#' @param method \code{"go"} (default), \code{"kegg"} or \code{"great"}.
#' @param species Species name (see \code{names(SPECIES_ORG_DB)}), resolved
#'   to the org.*.eg.db / KEGG code internally; \code{method = "great"}
#'   passes it on as the GREAT assembly name (e.g. \code{"mm10"}).
#' @param show_category Terms in each panel.
#' @param terms Character: draw ONLY these terms (matched against both ID and
#'   description, case-insensitive, regex allowed) - the师弟 requirement:
#'   show the default top-N, or exactly the GO terms the story needs. Named
#'   entries not present in the result stop with the valid top terms listed.
#'   Only honoured on the native plot path (see `style`).
#' @param style \code{"dotplot"} (default) or \code{"barplot"}/
#'   \code{"lollipop"} - which native \code{plot_enrich_*()} figure the
#'   one-shot call draws. \code{"enrichplot"} keeps the old
#'   enrichplot::dotplot + graphics::barplot pair for direct comparison
#'   (needs the enrichplot package installed).
#' @param ont GO ontology (\code{"BP"}/\code{"CC"}/\code{"MF"}), GO/KEGG only.
#' @param pvalue_cutoff Reported-row cutoff: passed to enrichGO()/enrichKEGG(),
#'   applied to the returned table for GREAT (whose API has no cutoff). NOTE:
#'   clusterProfiler filters on the BH-**adjusted** p, not the raw one, so a
#'   term with a tiny raw p can still be dropped here (a single 6.6e-4 hit in a
#'   ~250-term test comes out at padj ~0.16); GREAT's table is filtered on the
#'   raw \code{pvalue} column.
#' @param plot Logical; \code{FALSE} skips drawing and returns NULL with the
#'   attributes attached - useful to reuse the result objects directly.
#' @param colors Palette name or explicit colour vector for the value
#'   gradient (native styles only; the enrichplot legacy path keeps its own
#'   palette).
#' @param theme Theme name resolved by [resolve_theme_choice()] (default
#'   \code{"bw"} = framed panels; native styles only).
#' @param ... Further arguments to the underlying enrich_*() call
#'   (\code{org_db}, \code{key_type}, \code{universe}, \code{rule}, …).
#' @return patchwork figure (enrichplot path) or a single ggplot figure
#'   (native styles) with \code{width}/\code{height}
#'   and \code{enrichment}/\code{gene_assignment} attributes; the enrichment
#'   object itself when \code{plot = FALSE}. When nothing passes the cutoff a
#'   message is emitted and an EMPTY ggplot is returned (never the raw
#'   enrichment object - \code{save_plot()} and the webui both assume a plot),
#'   with the result still reachable via \code{attr(p, "enrichment")} and the
#'   gene lists via \code{attr(p, "gene_assignment")}.
#' @seealso \code{\link{assign_region_genes}}, \code{\link{enrich_go}}
#' @export
#' @examples
#' \dontrun{
#' p <- plot_enrichment("dmrs.bed", background = "all_tested.bed",
#'                      gtf_file = gtf, species = "mouse")
#' save_plot(p, "enrichment.pdf")
#' head(as.data.frame(attr(p, "enrichment")$go))
#' }
plot_enrichment <- function(regions,
                            background   = NULL,
                            gtf_file     = NULL,
                            method       = c("go", "kegg", "great"),
                            species      = NULL,
                            show_category = 10,
                            terms        = NULL,
                            style        = c("dotplot", "barplot",
                                             "lollipop", "enrichplot"),
                            ont          = "BP",
                            pvalue_cutoff = 0.05,
                            colors       = "viridis",
                            theme        = "bw",
                            plot         = TRUE,
                            ...) {
  method <- match.arg(method)
  style <- match.arg(style)
  regions <- as_regions(regions)

  ga <- NULL
  res <- NULL
  if (method == "great") {
    # enrich_great() has no cutoff argument - the web service returns full
    # tables, so pvalue_cutoff is applied here instead of forwarded via ...
    res <- enrich_great(regions, species = species %||% "mm10", ...)
    res <- res[!is.na(res$pvalue) & res$pvalue < pvalue_cutoff, , drop = FALSE]
  } else {
    if (is.null(gtf_file)) {
      stop("plot_enrichment(method = ", method, ") needs gtf_file for the ",
           "region-to-gene assignment")
    }
    ga <- assign_region_genes(regions, gtf_file = gtf_file,
                              background = background, verbose = FALSE)
    uni <- if (!is.null(background) &&
               identical(ga$universe$gene_id, ga$targets$gene_id)) NULL
           else ga$universe$gene_id
    targets <- ga$targets
    if (method == "go") {
      res <- enrich_go(targets, universe = uni, species = species, ont = ont,
                       pvalue_cutoff = pvalue_cutoff, ...)
    } else {
      res <- enrich_kegg(targets, universe = uni, species = species,
                         pvalue_cutoff = pvalue_cutoff, ...)
    }
  }

  if (!plot) {
    attr(res, "gene_assignment") <- ga
    return(res)
  }

  title <- switch(method, go = paste0("GO ", ont), kegg = "KEGG pathway",
                  great = "GREAT")

  if (nrow(as.data.frame(res)) == 0L) {
    message("plot_enrichment: no terms passed pvalue_cutoff = ",
            pvalue_cutoff, " - nothing to draw")
    # Keep the return type a plot even when there is nothing to draw: the old
    # `return(res)` handed callers an enrichment object, so save_plot() died in
    # grid.draw() with "no applicable method" and the webui's plot renderer
    # choked on the same thing. The table stays reachable through the attrs.
    p <- ggplot2::ggplot() +
      ggplot2::labs(title = title,
                    subtitle = paste0("no terms passed pvalue_cutoff = ",
                                      pvalue_cutoff)) +
      theme_nanopre(base_size = 11)
    attr(p, "width") <- 8
    attr(p, "height") <- 3
    attr(p, "enrichment") <- res
    attr(p, "gene_assignment") <- ga
    return(p)
  }

  if (style == "enrichplot") {
    # Legacy comparison path: the enrichplot dotplot + graphics::barplot pair.
    .need_packages(c("enrichplot", "clusterProfiler"))
    # barplot: newer enrichplot no longer exports the generic - its S3 methods
    # (barplot.enrichResult / barplot.compareClusterResult) are registered
    # against graphics::barplot instead; resolve the method directly so dispatch
    # works whether or not the packages are attached. The GREAT result is a
    # plain data.frame with no S3 method - ggplot2 bars on the stacked table.
    great_shape <- method == "great" ||
      !"GeneRatio" %in% names(as.data.frame(res))
    if (great_shape) {
      tab <- as.data.frame(res)
      tab <- tab[order(tab$pvalue), , drop = FALSE]
      tab <- head(tab, show_category)
      tab <- tab[rev(seq_len(nrow(tab))), , drop = FALSE]  # bars read bottom-up
      x <- if (any(!is.na(tab$fold_enrichment))) tab$fold_enrichment
           else -log10(pmax(tab$pvalue, .Machine$double.xmin))
      p1 <- ggplot2::ggplot(tab,
                            ggplot2::aes(x = x, y = reorder(description, x),
                                         fill = pvalue)) +
        ggplot2::geom_col(width = 0.7) +
        ggplot2::scale_fill_gradientn(
          colours = palette_colors("mako", 10)[10:1], name = "pvalue") +
        ggplot2::labs(x = if (any(!is.na(tab$fold_enrichment)))
                          "Fold enrichment" else expression(-log[10](p)),
                      y = NULL, title = title) +
        theme_nanopre(base_size = 11)
    } else {
      p1 <- enrichplot::dotplot(res, showCategory = show_category) +
        ggplot2::ggtitle(title)
    }
    p2 <- if (great_shape) {
      ggplot2::ggplot(tab,
                      ggplot2::aes(x = pvalue,
                                   y = reorder(description, -pvalue))) +
        ggplot2::geom_point(ggplot2::aes(size = -log10(pvalue)),
                            colour = palette_colors("mako", 10)[4]) +
        ggplot2::labs(x = "pvalue", y = NULL,
                      size = expression(-log[10](p)), title = title) +
        theme_nanopre(base_size = 11)
    } else tryCatch(
      get_s3_method("barplot", class(res)[1])(res,
                                              showCategory = show_category),
      error = function(e) {
        enrichplot::dotplot(res, showCategory = show_category, x = "count") +
          ggplot2::ggtitle(title)
      })
    p <- patchwork::wrap_plots(p1, p2, ncol = 2)
    attr(p, "width") <- 13
    attr(p, "height") <- 6
  } else {
    # Native path: the ggplot2 rewrites in pl-enrich.R (no enrichplot).
    draw_fn <- switch(style,
                      dotplot = plot_enrich_dotplot,
                      barplot = plot_enrich_barplot,
                      lollipop = plot_enrich_lollipop)
    p <- draw_fn(res, terms = terms, n_terms = show_category, title = title,
                 colors = colors, theme = theme)
  }
  attr(p, "enrichment") <- res
  attr(p, "gene_assignment") <- ga
  p
}

#' Locate an S3 method in the package namespaces that register it
#' @keywords internal
get_s3_method <- function(generic, class) {
  fun <- NULL
  for (ns in c("enrichplot", "clusterProfiler")) {
    fun <- get0(paste0(generic, ".", class), envir = asNamespace(ns),
                inherits = FALSE)
    if (is.function(fun)) return(fun)
  }
  stop("no ", generic, "() method for ", class,
       " - update enrichplot/clusterProfiler")
}
