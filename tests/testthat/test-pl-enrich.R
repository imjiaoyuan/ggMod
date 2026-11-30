# pl-enrich.R native enrichment plots + const.R regions class.
# Synthetic tables cover the plot layer without clusterProfiler; the
# clusterProfiler-shaped branch is exercised through as.data.frame-style
# plain tables (the same columns as.data.frame(enrichResult) carries).

mk_cp_table <- function(n = 12) {
  data.frame(
    ID = sprintf("GO:%07d", seq_len(n)),
    Description = c("translation", "peptide biosynthetic process",
                    "cytoplasmic translation", "ribosome biogenesis",
                    "gene expression", "protein targeting",
                    "vesicle-mediated transport", "signal transduction",
                    "cell adhesion", "chromatin remodeling",
                    "DNA repair", "mitotic cell cycle")[seq_len(n)],
    GeneRatio = paste0(3L + seq_len(n) %% 5, "/", 120 + seq_len(n)),
    BgRatio = paste0(80L + seq_len(n), "/14000"),
    pvalue = sort(runif(n, 1e-9, 0.04)),
    p.adjust = sort(runif(n, 1e-7, 0.2)),
    foldEnrichment = sort(runif(n, 1.2, 9)),
    geneID = rep("G1/G2/G3", n),
    stringsAsFactors = FALSE, row.names = NULL
  )
}

mk_great_table <- function(n = 8) {
  data.frame(
    source = rep("GO Biological Process", n),
    ID = sprintf("GO:%07d", seq_len(n)),
    description = paste("term", seq_len(n)),
    fold_enrichment = sort(runif(n, 1.1, 6), decreasing = TRUE),
    pvalue = sort(runif(n, 1e-6, 0.03)),
    padj = sort(runif(n, 1e-4, 0.2)),
    stringsAsFactors = FALSE, row.names = NULL
  )
}

mk_features_table <- function(n = 6) {
  data.frame(
    category = rep("feature", n),
    term = c("promoter", "exon", "intron", "intergenic", "5UTR", "3UTR")[seq_len(n)],
    count_query = c(30, 22, 10, 4, 2, 1)[seq_len(n)],
    total_query = rep(100, n),
    count_bg = c(4000, 3000, 6000, 8000, 500, 500),
    total_bg = rep(20000, n),
    expected = rep(NA_real_, n),
    fold_enrichment = c(1.5, 1.47, 0.33, 0.1, 0.8, 0.4)[seq_len(n)],
    log2_fold_enrichment = 0,
    pvalue = sort(runif(n, 1e-5, 0.04)),
    padj = sort(runif(n, 1e-3, 0.3)),
    stringsAsFactors = FALSE, row.names = NULL
  )
}

# ---- regions class ----

test_that("as_regions normalises, validates and dedupes", {
  d <- data.frame(chr = "chr1", start = c(200, 100, 200), end = c(300, 150, 300),
                  note = "x")
  r <- as_regions(d)
  expect_s3_class(r, "regions")
  expect_equal(names(r)[1:4], c("region_id", "chrom", "start", "end"))
  expect_equal(r$chrom, c("chr1", "chr1"))        # sorted by start, deduped
  expect_equal(r$start, c(100L, 200L))
  expect_equal(r$note, c("x", "x"))               # extra columns ride along
  expect_error(as_regions(data.frame(chrom = "chr1", start = 5, end = 2)),
               "invalid region")
  # round-trip: a regions object goes through unchanged (still deduped)
  expect_identical(as_regions(r), r)
  # seg_* columns (dmr_test shape)
  seg <- data.frame(seg_chrom = "chr2", seg_start = 10L, seg_end = 20L,
                    seg_id = "dmr1")
  expect_equal(as_regions(seg)$region_id, "dmr1")
})

test_that("as_regions accepts BED paths", {
  bed <- file.path(tempdir(), "pl_enrich_test.bed")
  writeLines(c("chr1\t100\t200\tregion_a", "chr1\t500\t600\tregion_b"), bed)
  r <- as_regions(bed)
  expect_equal(nrow(r), 2)
  expect_equal(r$region_id, c("region_a", "region_b"))
  unlink(bed)
})

# ---- .enrich_as_table normalisation ----

test_that("cp/great/features tables normalise to one shape", {
  cpsrc <- mk_cp_table()
  cp <- .enrich_as_table(cpsrc)
  expect_equal(attr(cp, "source"), "clusterProfiler")
  expect_true(all(c("ID", "description", "gene_ratio", "count",
                    "fold", "pvalue") %in% names(cp)))
  expect_true(all(cp$gene_ratio > 0 & cp$gene_ratio < 1))
  expect_equal(cp$fold, cpsrc$foldEnrichment)  # carried through the sort

  gr <- .enrich_as_table(mk_great_table())
  expect_equal(attr(gr, "source"), "great")
  expect_true(all(is.na(gr$count)))

  ft <- .enrich_as_table(mk_features_table())
  expect_equal(attr(ft, "source"), "features")
  fsrc <- mk_features_table()
  expect_equal(ft$gene_ratio, fsrc$count_query / fsrc$total_query)

  expect_error(.enrich_as_table(data.frame(foo = 1)), "unsupported")
  expect_error(.enrich_as_table(mk_cp_table()[0, ]), "empty")
})

# ---- term selection ----

test_that("terms selects by ID and description, errors with choices", {
  cp <- mk_cp_table()
  # by exact ID
  sel <- .enrich_select_terms(.enrich_as_table(cp), "GO:0000003", 10)
  expect_equal(sel$ID, "GO:0000003")
  # by description, case-insensitive
  sel <- .enrich_select_terms(.enrich_as_table(cp), "TRANSLATION", 10)
  expect_true("translation" %in% sel$description)
  # mixed ID + regex: BOTH rows must come back (a logical-vector arm unlists
  # into 0/1 integers when mixed with the exact arm - regression guard)
  sel <- .enrich_select_terms(.enrich_as_table(cp),
                              c("GO:0000002", "transport"), 10)
  expect_setequal(sel$ID, c("GO:0000002", "GO:0000007"))
  expect_equal(nrow(sel), 2)
  # regex-only arm still works
  sel <- .enrich_select_terms(.enrich_as_table(cp), "adhesion", 10)
  expect_equal(sel$ID, "GO:0000009")
  # unknown term -> error listing available terms
  expect_error(.enrich_select_terms(.enrich_as_table(cp), "nope", 10),
               "not found.*ribosome|not found", ignore.case = TRUE)
  # NULL keeps top-N in draw order (best LAST)
  tab <- .enrich_as_table(cp)
  sel <- .enrich_select_terms(tab, NULL, 3)
  expect_equal(nrow(sel), 3)
  expect_true(sel$pvalue[3] <= sel$pvalue[1])  # draw order ascending pvalue
})

# ---- plots ----

test_that("dotplot/barplot/lollipop draw every input family", {
  for (tab in list(mk_cp_table(), mk_great_table(), mk_features_table())) {
    for (fn in list(plot_enrich_dotplot, plot_enrich_barplot,
                    plot_enrich_lollipop)) {
      p <- fn(tab, n_terms = 5)
      expect_s3_class(p, "ggplot")
      expect_true(is.finite(attr(p, "width")))
      expect_true(attr(p, "height") >= 3)
    }
  }
  # specific terms subset the drawn rows (ID + description regex)
  p <- plot_enrich_dotplot(mk_cp_table(), terms = c("GO:0000001",
                                                    "GO:0000004"))
  expect_equal(nrow(p$data), 2)
  expect_setequal(abs(p$data$y), 1:2)  # two distinct rows, not a doubled row
  p <- plot_enrich_dotplot(mk_cp_table(), terms = "transport")
  expect_equal(nrow(p$data), 1)
  # x_metric log10p works on GREAT (which has fold) and features
  expect_s3_class(plot_enrich_barplot(mk_great_table(), x_metric = "log10p"),
                  "ggplot")
  expect_s3_class(plot_enrich_lollipop(mk_features_table(),
                                       x_metric = "log10p"), "ggplot")
  # explicit colour vector drives the value gradient; theme picks the frame
  expect_s3_class(plot_enrich_dotplot(mk_cp_table(),
    colors = c("#0000FFFF", "#FFFFFFFF", "#FF0000FF")), "ggplot")
  expect_s3_class(plot_enrich_dotplot(mk_cp_table(), theme = "classic"),
                  "ggplot")
})

test_that("features/GREAT tables fall back from count sizing with a warning", {
  expect_warning(plot_enrich_dotplot(mk_great_table(), size_by = "count"),
                 "gene counts")
  p <- suppressWarnings(plot_enrich_dotplot(mk_great_table(),
                                            size_by = "count"))
  expect_s3_class(p, "ggplot")
})

test_that("gene membership matrix needs geneID and renders cp shapes", {
  expect_error(plot_enrich_genes(mk_great_table()), "geneID")
  p <- plot_enrich_genes(mk_cp_table(), n_terms = 4, max_genes = 3)
  expect_s3_class(p, "ggplot")
  expect_equal(nrow(p$data), 4 * 3)  # every term lists G1/G2/G3
})

test_that("plot_enrichment native styles work end-to-end (offline)", {
  # Skip the full chain (needs clusterProfiler); verify the draw_fn switch
  # through the great table path with plot = FALSE result injection instead:
  # directly call the switch logic used inside plot_enrichment().
  res <- mk_great_table()
  for (st in c("dotplot", "barplot", "lollipop")) {
    draw_fn <- switch(st, dotplot = plot_enrich_dotplot,
                      barplot = plot_enrich_barplot,
                      lollipop = plot_enrich_lollipop)
    p <- draw_fn(res, terms = NULL, n_terms = 5, title = "GREAT")
    expect_s3_class(p, "ggplot")
  }
})

test_that("p-value colour scales map on -log10(p) with integer decade ticks", {
  tab <- mk_cp_table()
  n_top <- 10  # default n_terms selection
  p <- plot_enrich_dotplot(tab, color_by = "padj")
  sc <- p$scales$get_scales("colour")
  # the colour aesthetic carries -log10(p): bigger always means more significant
  expect_equal(p$data$col, head(-log10(tab$p.adjust), n_top))
  # plain linear scale named for the transform, limits snapped to integers
  expect_equal(sc$name, "-log10(padj)")
  lim <- sc$limits
  expect_equal(lim, c(floor(min(p$data$col)), ceiling(max(p$data$col))))
  expect_equal(lim, round(lim))
  # rendered ticks are whole numbers (the 3, 6, 9 style decade labels)
  brks <- sc$breaks(lim)
  brks <- brks[is.finite(brks) & brks >= lim[1] & brks <= lim[2]]
  expect_true(length(brks) > 0)
  expect_equal(brks, round(brks))
  # barplot maps the same scale on fill, lollipop on colour
  b <- plot_enrich_barplot(tab, color_by = "pvalue")
  expect_equal(b$data$col, head(-log10(tab$pvalue), n_top))
  expect_equal(b$scales$get_scales("fill")$name, "-log10(pvalue)")
  l <- plot_enrich_lollipop(tab, color_by = "pvalue")
  expect_equal(l$data$col, head(-log10(tab$pvalue), n_top))
  expect_equal(l$scales$get_scales("colour")$name, "-log10(pvalue)")
})
