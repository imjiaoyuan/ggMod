# Tests for gene-body methylation aggregation (metagene_bins_cpp /
# plot_metagene_genes). Synthetic tests use hand-computed bins; the
# integration test needs test/ data and skips when absent.

NC_BAM <- "../../test/mouse/dna_bam/Mouse_PTFE_NC_dorado_1.0.2_5mC_5hmC_6mA_model_align_mm10_sort_Agrp_gene.bam"
MOUSE_GTF <- "../../test/mouse/gtf/mm10_ensembl_full.gtf.bgz.gz"
has_test_data <- file.exists(NC_BAM) && file.exists(MOUSE_GTF)

# Gene [1000, 2000] on +, upstream = downstream = 500 bp,
# n_bins = 10, flank_bins = 5 -> bins 0-4 upstream, 5-14 body, 15-19 downstream
.mg_setup <- list(
  starts = 1000L, ends = 2000L, strands = "+",
  n_bins = 10L, flank_bins = 5L, up = 500L, down = 500L
)

test_that("metagene_bins_cpp maps body and flank positions (+ strand)", {
  pos <- c(1500L, 999L, 2001L, 2501L)
  call <- c("modified", "canonical", "modified", "modified")
  res <- metagene_bins_cpp(pos, call, rep(1L, 4),
    .mg_setup$starts, .mg_setup$ends, .mg_setup$strands,
    .mg_setup$n_bins, .mg_setup$flank_bins, .mg_setup$up, .mg_setup$down)
  expect_equal(nrow(res), 20L)  # 5 + 10 + 5 bins
  # body centre -> bin 10
  expect_equal(res$n_mod[res$bin == 10], 1L)
  expect_equal(res$n_total[res$bin == 10], 1L)
  # 1 bp upstream of TSS -> last upstream bin 4
  expect_equal(res$n_total[res$bin == 4], 1L)
  expect_equal(res$n_mod[res$bin == 4], 0L)
  # 1 bp downstream of TES -> first downstream bin 15
  expect_equal(res$n_mod[res$bin == 15], 1L)
  # 501 bp downstream exceeds the flank -> skipped
  expect_equal(sum(res$n_total), 3L)
})

test_that("metagene_bins_cpp flips coordinates on minus-strand genes", {
  pos <- c(1500L, 2500L, 500L)
  call <- rep("modified", 3)
  res <- metagene_bins_cpp(pos, call, rep(1L, 3),
    1000L, 2000L, "-", 10L, 5L, 500L, 500L)
  # body centre maps to bin 10 from either direction
  expect_equal(res$n_mod[res$bin == 10], 1L)
  # 500 bp past the end = 5' flank start (bin 0) on minus strand
  expect_equal(res$n_mod[res$bin == 0], 1L)
  # 500 bp before the start = last downstream bin (clamped to 19)
  expect_equal(res$n_mod[res$bin == 19], 1L)
})

test_that("metagene_bins_cpp skips unassigned and ambiguous calls", {
  pos <- c(1500L, 1500L, 1500L)
  call <- c("modified", "ambiguous", "modified")
  gene_idx <- c(1L, 1L, 0L)  # third call has no gene
  res <- metagene_bins_cpp(pos, call, gene_idx,
    1000L, 2000L, "+", 10L, 5L, 500L, 500L)
  b10 <- res[res$bin == 10, ]
  expect_equal(b10$n_mod, 1L)
  expect_equal(b10$n_total, 1L)  # ambiguous excluded from the denominator
})

.mk_metagene_data <- function() {
  set.seed(42)
  gene_start <- 1000L; gene_end <- 3000L
  pos <- as.integer(sample((gene_start - 400L):(gene_end + 400L), 300, replace = TRUE))
  data.frame(
    read_id = paste0("r", rep(seq_len(30), each = 10)),
    chr = "chr1", pos = pos, strand = "+",
    mod_code = "m", mod_name = "5mC",
    probability = runif(300),
    read_pos = 1L, call = sample(c("modified", "canonical"), 300, replace = TRUE),
    stringsAsFactors = FALSE
  )
}

test_that("plot_metagene_genes builds a profile from a gene data.frame", {
  md <- .mk_metagene_data()
  genes <- data.frame(chrom = "chr1", start = 1000L, end = 3000L,
                      strand = "+", name = "g1", stringsAsFactors = FALSE)
  p <- plot_metagene_genes(md, genes, upstream = 500, downstream = 500,
                           n_bins = 20, flank_bins = 10)
  expect_s3_class(p, "ggplot")
  expect_equal(attr(p, "width"), 8)
  # line layer carries the methylation profile
  ld <- ggplot2::layer_data(p)
  expect_true(all(is.na(ld$y) | (ld$y >= 0 & ld$y <= 1)))
})

test_that("plot_metagene_genes accepts load_gtf_genes-style lists", {
  md <- .mk_metagene_data()
  genes <- list(list(id = "g1", gene_name = "g1", start = 1000L, end = 3000L,
                     strand = "+"))
  p1 <- plot_metagene_genes(md, genes, upstream = 500, downstream = 500,
                            n_bins = 20, flank_bins = 10)
  expect_s3_class(p1, "ggplot")
})

test_that("plot_metagene_genes integration on mouse Agrp locus", {
  skip_if_not(has_test_data, "Test BAM/GTF files not available")
  md <- read_mod_bam(NC_BAM, chroms = "chr8", max_reads = 3000L,
                     mods = "5mC", verbose = FALSE)
  skip_if(is.null(md) || nrow(md) == 0, "No mod calls in region")
  genes <- load_gtf_genes(MOUSE_GTF, "chr8", 105535000L, 105650000L)
  skip_if(is.null(genes) || length(genes) == 0, "No genes in region")
  p <- plot_metagene_genes(md, genes, chrom = "chr8")
  expect_s3_class(p, "ggplot")
  ld <- ggplot2::layer_data(p)
  expect_true(any(!is.na(ld$y)))
})
