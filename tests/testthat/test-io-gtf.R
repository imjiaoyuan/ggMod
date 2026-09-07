context("GTF I/O")

test_that("parse_interval handles chr:start-end format", {
  result <- parse_interval("chr8:105535000-105650000")
  expect_type(result, "list")
  expect_equal(result$chrom, "chr8")
  expect_equal(result$start, 105535000)
  expect_equal(result$end, 105650000)
})

test_that("parse_interval handles chr:start:end format (not supported, returns NULL)", {
  result <- parse_interval("chr8:105535000:105650000")
  expect_null(result)
})

test_that("parse_interval handles invalid input", {
  expect_null(parse_interval("chr8"))
  expect_null(parse_interval("chr8:105535000"))
  expect_warning(expect_null(parse_interval("chr8:abc-def")), "NAs introduced by coercion")
  expect_null(parse_interval(""))
  expect_null(parse_interval("chr8:100-50"))
})

test_that("parse_interval handles non-standard chromosomes", {
  result <- parse_interval("X:1000-2000")
  expect_equal(result$chrom, "X")
  expect_equal(result$start, 1000)
  expect_equal(result$end, 2000)

  result <- parse_interval("MT:500-1000")
  expect_equal(result$chrom, "MT")
})

test_that("query_gene_coords returns NULL for non-existent gene", {
  result <- suppressWarnings(
    query_gene_coords("NONEXISTENT_GENE_XYZ", gtf_file = "/nonexistent/path.gtf")
  )
  expect_null(result)
})

test_that("query_gene_coords extends gene boundaries", {
  gtf <- system.file("extdata", "genes.gtf.gz", package = "ggMod")
  if (file.exists(gtf)) {
    result <- query_gene_coords("TERT", gtf_file = gtf)
    expect_type(result, "list")
    expect_named(result, c("chrom", "start", "end", "strand"))
  } else {
    skip("Test GTF not available")
  }
})

test_that("load_gtf_genes returns empty data.frame for empty region", {
  gtf <- system.file("extdata", "genes.gtf.gz", package = "ggMod")
  if (file.exists(gtf)) {
    result <- load_gtf_genes(gtf_file = gtf, chrom = "chr1", region_start = 1, region_end = 100)
    expect_type(result, "list")
  } else {
    skip("Test GTF not available")
  }
})

test_that("load_gtf_genes filters by chromosome and region", {
  gtf <- system.file("extdata", "genes.gtf.gz", package = "ggMod")
  if (file.exists(gtf)) {
    result <- load_gtf_genes(gtf_file = gtf, chrom = "chr19", region_start = 56172000, region_end = 56188000)
    expect_type(result, "list")
    if (length(result) > 0) {
      first_gene <- result[[1]]
      expect_true(first_gene$start >= 56172000 && first_gene$end <= 56188000)
    }
  } else {
    skip("Test GTF not available")
  }
})

test_that("load_gtf_genes handles invalid GTF path", {
  result <- suppressWarnings(
    load_gtf_genes(gtf_file = "/nonexistent/file.gtf", chrom = "chr1", region_start = 1, region_end = 1000)
  )
  expect_null(result)
})

# ---- multi-transcript (expand) support ----
# Real multi-transcript Ensembl GTF (GAPDH has many isoforms). Skip if absent.
ma_human_gtf <- function() {
  root <- "."
  if (!file.exists(file.path(root, "test"))) root <- "../.."
  p <- file.path(root, "test/human/gtf/Homo_sapiens.GRCh38.97.chr.sorted.gtf.gz")
  if (file.exists(p)) p else NULL
}

test_that("load_gtf_genes expand preserves per-transcript structure", {
  gtf <- ma_human_gtf()
  skip_if(is.null(gtf), "multi-transcript GTF not available")
  gm <- load_gtf_genes(gtf, "chr12", 6534512L, 6538374L, "GAPDH",
                       transcript_style = "expand")
  expect_type(gm, "list")
  expect_length(gm, 1L)
  expect_true("transcripts" %in% names(gm[[1]]))
  expect_gte(length(gm[[1]]$transcripts), 2L)  # GAPDH has many isoforms
  tx <- gm[[1]]$transcripts[[1]]
  expect_true(all(c("exons", "cds", "transcript_name", "strand") %in% names(tx)))
  # top-level exons/cds are the union (backward compat for gm$exons readers)
  expect_true(nrow(gm[[1]]$exons) > 0)
  # transcripts sorted longest-first (total exon length desc => non-increasing)
  tx_len <- vapply(gm[[1]]$transcripts, function(t) sum(t$exons$end - t$exons$start + 1L), integer(1))
  expect_true(all(diff(tx_len) <= 0L))
})

test_that("load_gtf_genes collapse has no transcripts field", {
  gtf <- ma_human_gtf()
  skip_if(is.null(gtf), "multi-transcript GTF not available")
  gm <- load_gtf_genes(gtf, "chr12", 6534512L, 6538374L, "GAPDH",
                       transcript_style = "collapse")
  expect_false("transcripts" %in% names(gm[[1]]))
  expect_true(nrow(gm[[1]]$exons) > 0)
})

test_that("load_gtf_genes transcript_show keeps requested isoforms", {
  gtf <- ma_human_gtf()
  skip_if(is.null(gtf), "multi-transcript GTF not available")
  gm_all <- load_gtf_genes(gtf, "chr12", 6534512L, 6538374L, "GAPDH",
                           transcript_style = "expand")
  nm <- gm_all[[1]]$transcripts[[1]]$transcript_name
  gm_one <- load_gtf_genes(gtf, "chr12", 6534512L, 6538374L, "GAPDH",
                           transcript_style = "expand", transcript_show = nm)
  expect_length(gm_one[[1]]$transcripts, 1L)
  expect_identical(gm_one[[1]]$transcripts[[1]]$transcript_name, nm)
})

test_that("load_gtf_genes expand/collapse share union exons", {
  gtf <- ma_human_gtf()
  skip_if(is.null(gtf), "multi-transcript GTF not available")
  gm_e <- load_gtf_genes(gtf, "chr12", 6534512L, 6538374L, "GAPDH", transcript_style = "expand")
  gm_c <- load_gtf_genes(gtf, "chr12", 6534512L, 6538374L, "GAPDH", transcript_style = "collapse")
  # union of transcript exons (expand top-level) equals merged exons (collapse)
  expect_equal(sort(paste(gm_e[[1]]$exons$start, gm_e[[1]]$exons$end)),
               sort(paste(gm_c[[1]]$exons$start, gm_c[[1]]$exons$end)))
})

# ---- gene_biotype / exclude_genes filtering ----

test_that("load_gtf_genes gene_biotype keeps matching biotypes", {
  gtf <- ma_human_gtf()
  skip_if(is.null(gtf), "multi-transcript GTF not available")
  gm <- load_gtf_genes(gtf, "chr12", 6534512L, 6538374L, "GAPDH",
                       gene_biotype = "protein_coding")
  expect_length(gm, 1L)  # GAPDH is protein_coding
})

test_that("load_gtf_genes gene_biotype drops non-matching biotypes", {
  gtf <- ma_human_gtf()
  skip_if(is.null(gtf), "multi-transcript GTF not available")
  gm <- load_gtf_genes(gtf, "chr12", 6534512L, 6538374L, "GAPDH",
                       gene_biotype = "lncRNA")
  expect_null(gm)
})

test_that("load_gtf_genes exclude_genes drops regex-matched genes", {
  gtf <- ma_human_gtf()
  skip_if(is.null(gtf), "multi-transcript GTF not available")
  expect_null(load_gtf_genes(gtf, "chr12", 6534512L, 6538374L, "GAPDH",
                             exclude_genes = "^GAPDH$"))
  # non-matching pattern keeps the gene
  gm <- load_gtf_genes(gtf, "chr12", 6534512L, 6538374L, "GAPDH",
                       exclude_genes = "^ZZZ_NO_MATCH")
  expect_length(gm, 1L)
})

test_that("load_gtf_genes exclude_genes matches gene_id too", {
  gtf <- ma_human_gtf()
  skip_if(is.null(gtf), "multi-transcript GTF not available")
  expect_null(load_gtf_genes(gtf, "chr12", 6534512L, 6538374L, "GAPDH",
                             exclude_genes = "^ENSG"))
})

test_that("expand mode handles UCSC GTFs (no transcript_name attribute)", {
  # UCSC mm10.refGene.gtf carries only gene_id/transcript_id/exon_number/
  # exon_id/gene_name; transcript_show and isoform labels must fall back to
  # transcript_id (the 26-9-5 review: "matched no transcripts" warnings).
  gtf <- c(
    paste("chr17", "g", "exon", 50277703, 50278200, ".", "+", ".",
          'gene_id "Dazl"; transcript_id "NM_001277863"; gene_name "Dazl";',
          sep = "\t"),
    paste("chr17", "g", "exon", 50295000, 50295700, ".", "+", ".",
          'gene_id "Dazl"; transcript_id "NM_001277863"; gene_name "Dazl";',
          sep = "\t"),
    paste("chr17", "g", "exon", 50287000, 50287020, ".", "+", ".",
          'gene_id "Dazl"; transcript_id "NM_001277863"; gene_name "Dazl";',
          sep = "\t"),
    paste("chr17", "g", "exon", 50277703, 50278200, ".", "+", ".",
          'gene_id "Dazl"; transcript_id "NM_010021"; gene_name "Dazl";',
          sep = "\t"))
  tmp <- tempfile(fileext = ".gtf")
  writeLines(gtf, tmp)
  on.exit(unlink(c(tmp, paste0(tmp, ".tbi"), sub("\\.gtf$", ".gtf.gz", tmp),
                  paste0(sub("\\.gtf$", ".gtf.gz", tmp), ".tbi"))), add = TRUE)

  gm <- suppressMessages(load_gtf_genes(tmp, "chr17", 50277393, 50295620,
                                        transcript_style = "expand"))
  nms <- vapply(gm[[1]]$transcripts, function(t) t$transcript_name,
                character(1))
  expect_setequal(nms, c("NM_001277863", "NM_010021"))

  # selecting a transcript by id must not warn (no fallback to all isoforms)
  gm2 <- suppressMessages(load_gtf_genes(
    tmp, "chr17", 50277393, 50295620, transcript_style = "expand",
    transcript_show = "NM_010021"))
  txs <- gm2[[1]]$transcripts
  expect_length(txs, 1L)
  expect_equal(txs[[1]]$transcript_name, "NM_010021")
})
