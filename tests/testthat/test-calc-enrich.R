# enrich_features() hypergeometric enrichment and assign_region_genes()
# GREAT-style gene assignment. Synthetic fixtures in tempdir().

mk_enrich_gtf <- function(path) {
  g <- function(feat, s, e, strand, gid, gname, tid, bio) {
    paste0("chr1\tsrc\t", feat, "\t", s, "\t", e, "\t.\t", strand, "\t.\t",
           'gene_id "', gid, '"; transcript_id "', tid, '"; gene_name "',
           gname, '"; gene_biotype "', bio, '";')
  }
  lines <- c(
    # G1 + strand: exons 1000-2000/3000-4000, CDS 1500-2000/3000-3500
    g("gene", 1000, 4000, "+", "G1", "GeneA", "", "protein_coding"),
    g("transcript", 1000, 4000, "+", "G1", "GeneA", "T1", "protein_coding"),
    g("exon", 1000, 2000, "+", "G1", "GeneA", "T1", "protein_coding"),
    g("exon", 3000, 4000, "+", "G1", "GeneA", "T1", "protein_coding"),
    g("CDS", 1500, 2000, "+", "G1", "GeneA", "T1", "protein_coding"),
    g("CDS", 3000, 3500, "+", "G1", "GeneA", "T1", "protein_coding"),
    # G2 - strand, overlapping G1's flank: exons 4500-5500/7000-8000, CDS 4600-5500/7000-7500
    g("gene", 4500, 8000, "-", "G2", "GeneB", "", "protein_coding"),
    g("transcript", 4500, 8000, "-", "G2", "GeneB", "T2", "protein_coding"),
    g("exon", 4500, 5500, "-", "G2", "GeneB", "T2", "protein_coding"),
    g("exon", 7000, 8000, "-", "G2", "GeneB", "T2", "protein_coding"),
    g("CDS", 4600, 5500, "-", "G2", "GeneB", "T2", "protein_coding"),
    g("CDS", 7000, 7500, "-", "G2", "GeneB", "T2", "protein_coding")
  )
  writeLines(lines, path)
  path
}

enrich_gtf <- local({
  p <- NULL
  function() {
    if (is.null(p)) p <<- mk_enrich_gtf(file.path(tempdir(), "enrich_test.gtf"))
    p
  }
})

test_that("phyper over-representation matches fisher.test greater", {
  set.seed(42)
  for (i in 1:20) {
    N <- 1000L; M <- sample(50:300, 1L); n <- sample(50:400, 1L)
    k <- max(1L, min(n, M, round(n * M / N + rnorm(1, 0, 10))))
    ph <- stats::phyper(k - 1L, M, N - M, n, lower.tail = FALSE)
    ft <- stats::fisher.test(
      matrix(c(k, n - k, M - k, (N - M) - (n - k)), nrow = 2),
      alternative = "greater")$p.value
    expect_equal(ph, ft, tolerance = 1e-12)
  }
})

test_that("enrich_features computes known-count enrichment", {
  # 100 query regions: 40 promoter / 60 intergenic
  # 1000 background regions: 100 promoter / 900 intergenic
  mk <- function(n_promo, n_inter) {
    data.frame(
      feature = rep(c("Promoter", "Distal Intergenic"), c(n_promo, n_inter)),
      cpg_context = NA_character_,
      stringsAsFactors = FALSE
    )
  }
  q <- mk(40L, 60L)
  b <- mk(100L, 900L)
  res <- enrich_features(q, b)

  promo <- res[res$term == "Promoter", ]
  expect_equal(promo$count_query, 40L)
  expect_equal(promo$count_bg, 100L)
  expect_equal(promo$expected, 10)
  expect_equal(promo$fold_enrichment, 4)
  expect_equal(promo$log2_fold_enrichment, 2)
  expect_equal(promo$pvalue,
               stats::phyper(39L, 100L, 900L, 100L, lower.tail = FALSE))
  # BH across the reported terms matches p.adjust
  expect_equal(res$padj, stats::p.adjust(res$pvalue, method = "BH"))

  # background is mandatory and category presence is validated
  expect_error(enrich_features(q), "background")
  expect_error(enrich_features(q, b, categories = "nope"), "categories")
})

test_that("assign_region_genes windows are strand-aware and multi-gene", {
  gtf <- enrich_gtf()
  # G1 (+ strand, 1000-4000): window [1, 5000] with 5kb/1kb extension
  # G2 (- strand, 4500-8000): window [3500, 13000]
  # Region 4800-4850 falls in BOTH windows -> two gene links
  # Region 12500-12550 only in G2's downstream extension (TSS side)
  regs <- data.frame(chrom = "chr1",
                     start = c(4800L, 12500L, 20000L),
                     end   = c(4850L, 12550L, 20100L))
  res <- assign_region_genes(regs, gtf_file = gtf, verbose = FALSE)

  t <- res$targets
  expect_setequal(t$gene_name, c("GeneA", "GeneB"))
  gA <- t[t$gene_name == "GeneA", ]
  gB <- t[t$gene_name == "GeneB", ]
  expect_equal(gA$n_regions, 1L)                 # region 1 only
  expect_equal(gB$n_regions, 2L)                 # regions 1 and 2
  # + strand TSS 1000: d = 4800 - 1000
  expect_equal(gA$dist_min_tss, 3800)
  # - strand TSS 8000: region 1 d = 8000 - 4850 = 3150, region 2 (5' of TSS)
  # d = 8000 - 12550 = -4550; min-by-|d| picks region 1, mean keeps the sign
  expect_equal(gB$dist_min_tss, 3150)
  expect_equal(gB$dist_mean_tss, (3150 + (8000 - 12550)) / 2)
  # params echo
  expect_equal(res$params$upstream_kb, 5)

  # without background, universe = targets (with a warning)
  expect_warning(res2 <- assign_region_genes(regs, gtf_file = gtf,
                                             background = NULL, verbose = FALSE),
                 "background")
  expect_identical(nrow(res2$universe), nrow(res2$targets))

  # with background regions spanning both genes, universe covers the targets
  bg <- data.frame(chrom = "chr1", start = c(1000L, 4500L), end = c(4200L, 8000L))
  res3 <- assign_region_genes(regs, gtf_file = gtf, background = bg, verbose = FALSE)
  expect_true(setequal(res3$targets$gene_id, intersect(res3$targets$gene_id,
                                                       res3$universe$gene_id)))
  expect_true(all(res3$targets$gene_id %in% res3$universe$gene_id))
})

test_that("assign_region_genes errors on no gene links", {
  regs <- data.frame(chrom = "chr1", start = 900000L, end = 900100L)
  expect_error(assign_region_genes(regs, gtf_file = enrich_gtf(),
                                   verbose = FALSE), "no region-gene links")
})

# Integration: enrich real annotations over the mouse Agrp locus
test_that("enrich_features on mouse Agrp annotations", {
  gtf <- "../../test/mouse/gtf/mm10_ensembl_full.gtf.bgz.gz"
  skip_if_not(file.exists(gtf), "Test GTF not available")

  win_start <- 105535000L; win_end <- 105650000L
  step <- 5000L
  starts <- seq(win_start, win_end - step, by = step)
  regs <- data.frame(chrom = "chr8", start = starts, end = starts + step - 1L)
  annot <- annotate_regions(regs, gtf_file = gtf, verbose = FALSE)
  # query = the first half of windows as a stand-in "DMR" subset drawn FROM
  # the assayed space; background = all windows (a valid universe superset)
  res <- enrich_features(annot[seq_len(12L), , drop = FALSE], annot)
  expect_true(all(c("pvalue", "padj", "fold_enrichment") %in% names(res)))
  expect_true(all(is.finite(res$pvalue)))
  expect_true(all(res$pvalue >= 0 & res$pvalue <= 1))
})

test_that("gene id extraction handles characters and tables", {
  expect_identical(.gene_ids(c("Agrp", "Ctcf")), c("Agrp", "Ctcf"))
  df <- data.frame(gene_id = c("ENSMUSG1", "ENSMUSG2"), gene_name = c("Agrp", "Ctcf"))
  expect_identical(.gene_ids(df), c("ENSMUSG1", "ENSMUSG2"))
  nm <- data.frame(gene_name = c("Agrp"))
  expect_identical(.gene_ids(nm), "Agrp")
  expect_error(.gene_ids(42), "gene ids")
})

test_that("auto key type detects Ensembl ids and strips versions", {
  expect_identical(.auto_key_type(c("ENSMUSG00000042090", "ENSMUSG00000029816")), "ENSEMBL")
  expect_identical(.auto_key_type(c("Agrp", "Ctcf")), "SYMBOL")
  # mixed inputs fall back to SYMBOL (bitr reports the unmapped loss)
  expect_identical(.auto_key_type(c("Agrp", "ENSMUSG1")), "SYMBOL")
})

test_that("org db resolution errors are informative", {
  expect_error(.resolve_org_db(NULL, NULL), "species")
  expect_error(.resolve_org_db("unicorn", NULL), "unknown species")
  expect_identical(.resolve_org_db("mouse", NULL), "org.Mm.eg.db")
  expect_identical(.resolve_org_db(NULL, "org.Rn.eg.db"), "org.Rn.eg.db")
})

test_that("need_packages stops with a manual install hint", {
  expect_error(.need_packages("definitelyNotAPackage"),
               "optional Suggests")
  # nothing installed locally -> the real wrappers stop with the hint
  if (!requireNamespace("clusterProfiler", quietly = TRUE)) {
    expect_error(enrich_go(c("Agrp"), species = "mouse"),
                 "BiocManager")
    expect_error(enrich_kegg(c("Agrp"), species = "mouse"), "BiocManager")
  }
  if (!requireNamespace("rGREAT", quietly = TRUE)) {
    expect_error(enrich_great(data.frame(chrom = "chr1", start = 1, end = 100)),
                 "BiocManager")
  }
})

# Local computation test: runs only where the optional packages are installed
test_that("enrich_go runs when clusterProfiler is available", {
  skip_if_not_installed("clusterProfiler")
  skip_if_not_installed("org.Mm.eg.db")
  res <- enrich_go(c("Agrp", "Ctcf", "Pomc"), species = "mouse")
  # clusterProfiler >= 4.x returns a pure S4 enrichResult (the data.frame
  # view comes from as.data.frame(), which callers use at consumption time;
  # enrichit registers that S3 method, nothing else relies on data.frame
  # being in the class vector)
  expect_s4_class(res, "enrichResult")
  expect_gt(nrow(as.data.frame(res)), 0)
  expect_identical(attr(res, "org_db"), "org.Mm.eg.db")
})

# Live network smoke: opt-in only (GREAT submits the regions to a web service)
test_that("enrich_great runs when rGREAT is available", {
  skip_if_not(identical(Sys.getenv("GG_MOD_GREAT_TEST"), "1"))
  skip_if_not_installed("rGREAT")
  regs <- data.frame(chrom = "chr16", start = 23884573L, end = 23895958L)
  res <- enrich_great(regs, species = "mm10")
  expect_true(is.data.frame(res))
  expect_true("source" %in% names(res))
})
