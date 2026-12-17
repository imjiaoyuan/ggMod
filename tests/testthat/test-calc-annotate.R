# annotate_regions() on synthetic fixtures written to tempdir(): a + strand
# coding gene with 5'/3'UTRs, a - strand coding gene, a CDS-less lncRNA and a
# fourth isolated gene, plus a synthetic CpG island BED.
#
# Integration test needs test/ data and skips when absent (paths are relative
# to tests/testthat/, where test_file() sets the working directory).

MOUSE_GTF <- "../../test/mouse/gtf/mm10_ensembl_full.gtf.bgz.gz"
has_annot_fixtures <- file.exists(MOUSE_GTF)

mk_annot_gtf <- function(path) {
  g <- function(feat, s, e, strand, gid, gname, tid, bio) {
    paste0("chr1\tsrc\t", feat, "\t", s, "\t", e, "\t.\t", strand, "\t.\t",
           'gene_id "', gid, '"; transcript_id "', tid, '"; gene_name "',
           gname, '"; gene_biotype "', bio, '";')
  }
  lines <- c(
    # G1 GeneA + strand: exons 1000-2000/3000-4000/4800-5000, CDS 1500-2000/3000-3500
    g("gene", 1000, 5000, "+", "G1", "GeneA", "", "protein_coding"),
    g("transcript", 1000, 5000, "+", "G1", "GeneA", "T1", "protein_coding"),
    g("exon", 1000, 2000, "+", "G1", "GeneA", "T1", "protein_coding"),
    g("exon", 3000, 4000, "+", "G1", "GeneA", "T1", "protein_coding"),
    g("exon", 4800, 5000, "+", "G1", "GeneA", "T1", "protein_coding"),
    g("CDS", 1500, 2000, "+", "G1", "GeneA", "T1", "protein_coding"),
    g("CDS", 3000, 3500, "+", "G1", "GeneA", "T1", "protein_coding"),
    # G2 GeneB - strand: exons 20000-20500/23000-24000, CDS 20100-20500/23000-23500
    g("gene", 20000, 24000, "-", "G2", "GeneB", "", "protein_coding"),
    g("transcript", 20000, 24000, "-", "G2", "GeneB", "T2", "protein_coding"),
    g("exon", 20000, 20500, "-", "G2", "GeneB", "T2", "protein_coding"),
    g("exon", 23000, 24000, "-", "G2", "GeneB", "T2", "protein_coding"),
    g("CDS", 20100, 20500, "-", "G2", "GeneB", "T2", "protein_coding"),
    g("CDS", 23000, 23500, "-", "G2", "GeneB", "T2", "protein_coding"),
    # G4 GeneD + strand, isolated: exon 30200-30600, CDS 30300-30500
    g("gene", 30000, 31000, "+", "G4", "GeneD", "", "protein_coding"),
    g("transcript", 30000, 31000, "+", "G4", "GeneD", "T4", "protein_coding"),
    g("exon", 30200, 30600, "+", "G4", "GeneD", "T4", "protein_coding"),
    g("CDS", 30300, 30500, "+", "G4", "GeneD", "T4", "protein_coding"),
    # G3 GeneC + strand lncRNA (no CDS): exons 60500-60700/61000-61200
    g("gene", 60000, 61600, "+", "G3", "GeneC", "", "lncRNA"),
    g("transcript", 60000, 61600, "+", "G3", "GeneC", "T3", "lncRNA"),
    g("exon", 60500, 60700, "+", "G3", "GeneC", "T3", "lncRNA"),
    g("exon", 61000, 61200, "+", "G3", "GeneC", "T3", "lncRNA")
  )
  writeLines(lines, path)
  path
}

annot_gtf <- local({
  p <- NULL
  function() {
    if (is.null(p)) p <<- mk_annot_gtf(file.path(tempdir(), "annot_test.gtf"))
    p
  }
})

mk_cpg_bed <- function(path) {
  writeLines(c("chr1\t99999\t101000\tisland1"), path)
  path
}

test_that("coerce_regions accepts dmr_test-style long tables and dedupes", {
  dmr <- data.frame(
    seg_id    = c("r1", "r1", "r2"),
    seg_chrom = c("chr1", "chr1", "chr1"),
    seg_start = c(500L, 500L, 2100L),
    seg_end   = c(600L, 600L, 2150L),
    mod       = c("5mC", "5hmC", "5mC"),
    stringsAsFactors = FALSE
  )
  regs <- coerce_regions(dmr)
  expect_identical(nrow(regs), 2L)
  expect_identical(regs$region_id[1], "r1")
  expect_identical(regs$chrom, c("chr1", "chr1"))

  # dedupe = FALSE keeps per-mod rows
  expect_identical(nrow(coerce_regions(dmr, dedupe = FALSE)), 3L)

  # plain chrom/start/end and chr-named frames both work
  expect_silent(coerce_regions(data.frame(chrom = "chr1", start = 1L, end = 10L)))
  expect_silent(coerce_regions(data.frame(chr = "chr1", start = 1L, end = 10L)))
  expect_error(coerce_regions(data.frame(a = 1)), "chrom/start/end")
  expect_error(coerce_regions(data.frame(chrom = "chr1", start = 10L, end = 1L)),
               "invalid region")
})

test_that("read_regions_file reads BED with name column", {
  bed <- file.path(tempdir(), "regs.bed")
  writeLines(c("chr1\t499\t600\tpeak1", "chr1\t2099\t2150\tpeak2"), bed)
  regs <- read_regions_file(bed)
  expect_identical(regs$region_id, c("peak1", "peak2"))
  expect_identical(regs$start, c(500L, 2100L))  # 1-based conversion
})

test_that("collect_gtf_genes fetches once per chromosome", {
  regs <- data.frame(region_id = c("a", "b"), chrom = c("chr1", "chr1"),
                     start = c(2990L, 3490L), end = c(3010L, 3510L),
                     stringsAsFactors = FALSE)
  genes <- collect_gtf_genes(annot_gtf(), regs, verbose = FALSE)
  expect_identical(attr(genes, "n_queries"), 1L)
  ids <- vapply(genes, function(g) g$gene_id, character(1))
  expect_identical(anyDuplicated(ids), 0L)
  expect_true("G1" %in% ids)
  # genes carry their chromosome and are ordered by (chrom, start)
  expect_true(all(grepl("^chr1$", vapply(genes, function(g) g$chrom, character(1)))))
})

test_that("annotate_regions assigns features, genes and signed TSS distances", {
  gtf <- annot_gtf()
  cases <- data.frame(
    start = c(500L, 1250L, 3600L, 3100L, 2100L, 5200L,           # GeneA + strand
              25900L, 23600L, 20030L, 18500L,                    # GeneB - strand
              61050L,                                             # GeneC lncRNA
              55000L),                                            # distal
    end =   c(600L, 1300L, 3650L, 3150L, 2150L, 5250L,
              25950L, 23650L, 20060L, 18550L,
              61100L,
              55100L),
    # tss_down defaults to +1000, so 1250 (+ strand) and 23600 (- strand)
    # sit inside the promoter window rather than the UTR
    exp_feature = c("Promoter", "Promoter", "3'UTR", "Exon", "Intron", "Downstream",
                    "Promoter", "Promoter", "3'UTR", "Downstream",
                    "Exon",
                    "Distal Intergenic"),
    exp_gene = c("GeneA", "GeneA", "GeneA", "GeneA", "GeneA", "GeneA",
                 "GeneB", "GeneB", "GeneB", "GeneB",
                 "GeneC",
                 "GeneC"),
    exp_dist = c(-500L, 250L, 2600L, 2100L, 1100L, 4200L,
                 -1950L, 350L, 3940L, 5450L,
                 1050L,
                 -5000L)
  )
  annot <- annotate_regions(cbind(chrom = "chr1", cases[c("start", "end")]),
                            gtf_file = gtf, verbose = FALSE)
  expect_identical(annot$feature, cases$exp_feature)
  expect_identical(annot$gene_name, cases$exp_gene)
  expect_identical(annot$distance_to_tss, cases$exp_dist)
})

test_that("promoter beats 5'UTR when both overlap", {
  annot <- annotate_regions(data.frame(chrom = "chr1", start = 1050L, end = 1100L),
                            gtf_file = annot_gtf(), verbose = FALSE)
  expect_identical(annot$feature, "Promoter")
  expect_identical(annot$distance_to_tss, 50L)
})

test_that("promoter_level transcript opens windows per isoform", {
  # Two isoforms of GeneA with different TSS: a region downstream of isoform
  # T1's start but inside isoform T2's promoter still reads Promoter only in
  # transcript mode. The fixture has one transcript per gene, so build a
  # second isoform GTF whose T2 starts 2000 bp into the gene.
  base <- readLines(annot_gtf())
  tx2 <- gsub('"T1"', '"T9"', base[grepl("T1", base)])
  # shift every T9 record +2000 bp
  shifted <- vapply(strsplit(tx2, "\t"), function(f) {
    if (f[3] %in% c("exon", "CDS", "transcript")) {
      f[4] <- as.character(as.integer(f[4]) + 2000L)
      f[5] <- as.character(as.integer(f[5]) + 2000L)
    }
    paste(f, collapse = "\t")
  }, character(1))
  gtf2 <- file.path(tempdir(), "annot_tx2.gtf")
  writeLines(c(base, shifted), gtf2)

  # 3200-3300: gene-level TSS (1000) puts it past the -2000/+1000 promoter
  # window (last promoter base 2000) and outside T1's exons until 3000-4000
  # starts... it lands in T1 exon2 (3000-4000); transcript T9's promoter
  # [3200-2000 window? T9 TSS = 3000] covers 1000-4000 - the gene-level
  # promoter misses it, the transcript-level one catches it first.
  regs <- data.frame(chrom = "chr1", start = 2250L, end = 2350L)
  gene_mode <- annotate_regions(regs, gtf_file = gtf2, verbose = FALSE)
  tx_mode <- annotate_regions(regs, gtf_file = gtf2,
                              promoter_level = "transcript", verbose = FALSE)
  # gene mode: only the gene TSS promoter (1000-2000); 2250 falls outside
  # every promoter and inside exon/cds structures -> not a promoter
  expect_false(gene_mode$feature == "Promoter")
  # transcript mode: T9's TSS (3000) opens [-2000,+1000] = [1000,4000]
  expect_identical(tx_mode$feature, "Promoter")
  expect_identical(tx_mode$gene_name, "GeneA")
  unlink(gtf2)
})

test_that("regions on contigs the GTF does not cover stay as NA rows", {
  regs <- data.frame(chrom = c("chr1", "chrUn_GL456210_random"),
                     start = c(1250L, 1250L), end = c(1300L, 1300L),
                     stringsAsFactors = FALSE)
  # One row is really annotated, the other sits on a contig the GTF lacks (a
  # UCSC random scaffold vs an Ensembl-named one): keep the row - callers join
  # the result back by region_id - with NA gene/feature rather than aborting.
  expect_warning(
    annot <- annotate_regions(regs, gtf_file = annot_gtf(), verbose = FALSE),
    "absent from the GTF")
  expect_identical(nrow(annot), 2L)
  expect_identical(annot$feature[1], "Promoter")
  expect_true(is.na(annot$feature[2]))
  expect_true(is.na(annot$gene_name[2]))
  expect_true(is.na(annot$distance_to_tss[2]))
  # NA terms are dropped from the enrichment test rather than counted
  smry <- summarize_region_features(annot, categories = "feature")
  expect_false("NA" %in% smry$term)
})

test_that("gene_biotype filter excludes the lncRNA gene", {
  # Without the filter the distal region's nearest TSS is GeneC (4.9 kb away);
  # with protein_coding only, GeneC is gone and the nearest is GeneD (25 kb).
  regs <- data.frame(chrom = "chr1", start = 55000L, end = 55100L)
  annot <- annotate_regions(regs, gtf_file = annot_gtf(),
                            gene_biotype = "protein_coding", verbose = FALSE)
  expect_identical(annot$feature, "Distal Intergenic")
  expect_identical(annot$gene_name, "GeneD")
})

test_that("CpG contexts follow island/shore/shelf geometry", {
  bed <- mk_cpg_bed(file.path(tempdir(), "cpg.bed"))
  cases <- data.frame(
    start = c(100200L, 99500L, 101500L, 97000L, 103500L, 200000L),
    end   = c(100300L, 99600L, 101600L, 97100L, 103600L, 200100L),
    exp   = c("Island", "N_Shore", "S_Shore", "N_Shelf", "S_Shelf", "Open Sea")
  )
  annot <- annotate_regions(cbind(chrom = "chr1", cases[c("start", "end")]),
                            gtf_file = annot_gtf(), cpg_file = bed,
                            verbose = FALSE)
  expect_identical(annot$cpg_context, cases$exp)
  # IRanges gap semantics: adjacent = 0, so 200000-101000 flanks by 98999 bases
  expect_identical(annot$cpg_dist[6], 98999L)
  expect_identical(annot$cpg_dist[1], 0L)
})

test_that("annotate_regions accepts a BED file path input", {
  bed <- file.path(tempdir(), "dmr.bed")
  writeLines(c("chr1\t1249\t1350\tdmr1"), bed)
  annot <- annotate_regions(bed, gtf_file = annot_gtf(), verbose = FALSE)
  expect_identical(annot$region_id, "dmr1")
  expect_identical(annot$feature, "Promoter")  # inside the +1000 TSS window
})

test_that("summarize_region_features tabulates categories", {
  gtf <- annot_gtf()
  regs <- data.frame(chrom = c("chr1", "chr1", "chr1", "chr1"),
                     start = c(500L, 550L, 3600L, 3100L),
                     end   = c(600L, 650L, 3650L, 3150L))
  annot <- annotate_regions(regs, gtf_file = gtf, verbose = FALSE)
  smry <- summarize_region_features(annot)
  expect_true(all(c("category", "term", "n", "percent") %in% names(smry)))
  feats <- smry[smry$category == "feature", ]
  expect_identical(sum(feats$n), 4L)
  expect_equal(sum(feats$percent), 100)
  # cpg_context is all NA without cpg_file and still tabulated
  expect_true(any(is.na(smry$term) | smry$term == "NA"))
})

# Integration against the real mouse Agrp locus fixtures
test_that("annotate_regions on the mouse Agrp locus", {
  skip_if_not(has_annot_fixtures, "Test GTF not available")

  # Region set around Agrp (chr8:105535000-105650000): the gene itself plus
  # flanks; expect Agrp among the annotated genes
  regs <- data.frame(chrom = "chr8",
                     start = c(105535000L, 105570000L, 105640000L),
                     end   = c(105545000L, 105580000L, 105650000L))
  annot <- annotate_regions(regs, gtf_file = MOUSE_GTF, verbose = FALSE)
  expect_true("Agrp" %in% annot$gene_name)
  expect_true(all(annot$feature %in% c("Promoter", "5'UTR", "3'UTR", "Exon",
                                       "Intron", "Downstream", "Distal Intergenic")))
})

# Session cache: a second identical call is a cache hit and must return
# identical gene models; distinct style/filters get their own cache keys.
test_that("collect_gtf_genes caches per (file, chromosome, style, filters)", {
  gtf_cache_clear()
  regs <- data.frame(region_id = c("a", "b"), chrom = c("chr1", "chr1"),
                     start = c(2990L, 3490L), end = c(3010L, 3510L),
                     stringsAsFactors = FALSE)
  g1 <- collect_gtf_genes(annot_gtf(), regs, verbose = FALSE)
  expect_identical(length(ls(.gtf_gene_cache)), 1L) # .clock is hidden
  g2 <- collect_gtf_genes(annot_gtf(), regs, verbose = FALSE)
  expect_identical(attr(g2, "n_queries"), 1L) # query count unchanged on a hit
  expect_identical(vapply(g2, function(g) g$gene_id, character(1)),
                   vapply(g1, function(g) g$gene_id, character(1)))
  # expand mode opens per-transcript models: its own cache key, and entries
  # carry the per-isoform $transcripts the collapse entries lack
  g3 <- collect_gtf_genes(annot_gtf(), regs, verbose = FALSE,
                          transcript_style = "expand")
  expect_true(all(vapply(g3, function(g) !is.null(g$transcripts), logical(1))))
  # biotype filter is part of the key: the lncRNA gene drops out
  g4 <- collect_gtf_genes(annot_gtf(), regs, verbose = FALSE,
                          gene_biotype = "protein_coding")
  expect_false("G3" %in% vapply(g4, function(g) g$gene_id, character(1)))
  expect_identical(length(ls(.gtf_gene_cache)), 3L)
  gtf_cache_clear()
  expect_identical(ls(.gtf_gene_cache), character(0))
})

test_that("annotate_regions results are identical from a cache hit", {
  gtf_cache_clear()
  regs <- data.frame(chrom = "chr1", start = c(1500L, 30400L),
                     end = c(1600L, 30500L))
  a1 <- annotate_regions(regs, gtf_file = annot_gtf(), verbose = FALSE)
  a2 <- annotate_regions(regs, gtf_file = annot_gtf(), verbose = FALSE)
  expect_identical(a1, a2)
  gtf_cache_clear()
})
