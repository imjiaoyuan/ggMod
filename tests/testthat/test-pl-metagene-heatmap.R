# C_metagene_bins_matrix vs the aggregate C_metagene_bins and a hand-written
# R reference; plot_metagene_heatmap() smoke tests. Pure synthetic data.

.mh_genes <- data.frame(
  chrom  = c("chr1", "chr1"),
  start  = c(1000L, 5000L),
  end    = c(2000L, 7000L),
  strand = c("+", "-"),
  label  = c("Gp", "Gm"),
  stringsAsFactors = FALSE
)

# Gene 1 (+): window [0, 3000]; gene 2 (-): window [4000, 8000]. One call sits
# on each flank edge or outside both windows; one ambiguous call is excluded.
.mh_calls <- data.frame(
  pos = c(1000L, 1300L, 1600L, 1900L,   # gene 1 body
          500L, 800L, 2500L, 3000L,     # gene 1 flanks (3000 = exact edge)
          7000L, 6500L, 5500L, 5000L,   # gene 2 body (- strand)
          7500L, 6800L, 4800L, 4200L,   # gene 2 flanks
          3500L, 9000L),                # inside neither window
  call = c("modified", "canonical", "modified", "modified",
           "modified", "canonical", "canonical", "canonical",
           "modified", "canonical", "modified", "canonical",
           "modified", "canonical", "modified", "canonical",
           "modified", "canonical"),
  stringsAsFactors = FALSE
)

.mh_gene_idx <- c(1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L,
                  2L, 2L, 2L, 2L, 2L, 2L, 2L, 2L, 0L, 0L)

# Independent R re-implementation of the binning rule
.mh_ref_bin <- function(pos, start, end, minus, n_bins, flank_bins,
                        up_bp, down_bp) {
  if (pos >= start && pos <= end) {
    t <- if (minus) (end - pos) / (end - start) else (pos - start) / (end - start)
    min(flank_bins + floor(t * n_bins), flank_bins + n_bins - 1L)
  } else if (pos < start) {
    d <- start - pos; bp <- if (minus) down_bp else up_bp
    if (d > bp) return(NA_integer_)
    if (minus) flank_bins + n_bins + floor(d / bp * flank_bins)
    else floor((bp - d) / bp * flank_bins)
  } else {
    d <- pos - end; bp <- if (minus) up_bp else down_bp
    if (d > bp) return(NA_integer_)
    if (minus) floor((bp - d) / bp * flank_bins)
    else flank_bins + n_bins + floor(d / bp * flank_bins)
  }
}

test_that("per-gene matrix sums equal the aggregate bin counts", {
  m <- metagene_bins_matrix_cpp(.mh_calls$pos, .mh_calls$call, .mh_gene_idx,
                                .mh_genes$start, .mh_genes$end, .mh_genes$strand,
                                4L, 2L, 1000L, 1000L)
  agg <- metagene_bins_cpp(.mh_calls$pos, .mh_calls$call, .mh_gene_idx,
                           .mh_genes$start, .mh_genes$end, .mh_genes$strand,
                           4L, 2L, 1000L, 1000L)
  expect_identical(dim(m$n_mod), c(2L, 8L))
  expect_identical(dim(m$n_total), c(2L, 8L))
  expect_identical(as.integer(colSums(m$n_mod)), as.integer(agg$n_mod))
  expect_identical(as.integer(colSums(m$n_total)), as.integer(agg$n_total))
})

test_that("matrix cells match an independent R reference", {
  nb <- 4L; fb <- 2L; up <- 1000L; dn <- 1000L
  total_bins <- 2 * fb + nb
  exp_mod <- matrix(0L, 2L, total_bins)
  exp_total <- matrix(0L, 2L, total_bins)
  for (i in seq_len(nrow(.mh_calls))) {
    gi <- .mh_gene_idx[i]
    if (gi == 0L) next
    if (!.mh_calls$call[i] %in% c("modified", "canonical")) next
    g <- .mh_genes[gi, ]
    b <- .mh_ref_bin(.mh_calls$pos[i], g$start, g$end, g$strand == "-",
                     nb, fb, up, dn)
    if (is.na(b)) next
    b <- min(b, total_bins - 1L)  # exact-flank clamp, as in C
    exp_total[gi, b + 1L] <- exp_total[gi, b + 1L] + 1L
    if (.mh_calls$call[i] == "modified") exp_mod[gi, b + 1L] <- exp_mod[gi, b + 1L] + 1L
  }
  m <- metagene_bins_matrix_cpp(.mh_calls$pos, .mh_calls$call, .mh_gene_idx,
                                .mh_genes$start, .mh_genes$end, .mh_genes$strand,
                                nb, fb, up, dn)
  expect_identical(m$n_mod, exp_mod)
  expect_identical(m$n_total, exp_total)
})

test_that("plot_metagene_heatmap renders with attrs and facet samples", {
  md <- cbind(chr = "chr1", mod_name = "5mC", .mh_calls,
              stringsAsFactors = FALSE)
  # drop the unassigned calls so the gene windows cover everything plotted
  md <- md[.mh_gene_idx > 0L, , drop = FALSE]

  p <- plot_metagene_heatmap(md, genes = .mh_genes, chrom = "chr1",
                             mod = "5mC", n_bins = 4, flank_bins = 2,
                             upstream = 1000, downstream = 1000,
                             cluster_rows = FALSE)
  expect_true(inherits(p, "ggplot"))
  expect_identical(attr(p, "width"), 9)
  expect_true(is.numeric(attr(p, "height")))

  # multi-sample list input renders side-by-side panels
  md2 <- md; md2$call <- ifelse(md2$call == "modified", "canonical", "modified")
  p2 <- plot_metagene_heatmap(list(A = md, B = md2), genes = .mh_genes,
                              chrom = "chr1", mod = "5mC",
                              n_bins = 4, flank_bins = 2,
                              upstream = 1000, downstream = 1000,
                              cluster_rows = FALSE)
  expect_true(inherits(p2, "ggplot"))

  # mean profile off still renders; max_rows cap warns
  p3 <- plot_metagene_heatmap(md, genes = .mh_genes, chrom = "chr1",
                              mod = "5mC", n_bins = 4, flank_bins = 2,
                              upstream = 1000, downstream = 1000,
                              cluster_rows = FALSE, show_mean_profile = FALSE)
  expect_true(inherits(p3, "ggplot"))
  expect_warning(
    p4 <- plot_metagene_heatmap(md, genes = .mh_genes, chrom = "chr1",
                                mod = "5mC", n_bins = 4, flank_bins = 2,
                                upstream = 1000, downstream = 1000,
                                cluster_rows = FALSE, max_rows = 1L),
    "max_rows")
  expect_true(inherits(p4, "ggplot"))
})

test_that("plot_metagene_heatmap accepts gene lists and errors cleanly", {
  md <- cbind(chr = "chr1", mod_name = "5mC", .mh_calls,
              stringsAsFactors = FALSE)
  md <- md[.mh_gene_idx > 0L, , drop = FALSE]
  glist <- list(
    list(chrom = "chr1", start = 1000, end = 2000, strand = "+",
         gene_name = "Gp"),
    list(chrom = "chr1", start = 5000, end = 7000, strand = "-",
         gene_name = "Gm")
  )
  p <- plot_metagene_heatmap(md, genes = glist, chrom = "chr1", mod = "5mC",
                             n_bins = 4, flank_bins = 2,
                             upstream = 1000, downstream = 1000,
                             cluster_rows = FALSE)
  expect_true(inherits(p, "ggplot"))

  expect_error(plot_metagene_heatmap(md, genes = NULL, gtf_file = NULL,
                                     chrom = "chr1"), "gtf_file")
  expect_error(plot_metagene_heatmap(data.frame(a = 1)), "mod_data")
})

# Integration: real Agrp BAM + chr8 GTF (skips without test/)
test_that("metagene heatmap on the mouse Agrp locus", {
  bam <- "../../test/mouse/dna_bam/Mouse_PTFE_NC_dorado_1.0.2_5mC_5hmC_6mA_model_align_mm10_sort_Agrp_gene.bam"
  gtf <- "../../test/mouse/gtf/mm10_ensembl_full.gtf.bgz.gz"
  skip_if_not(file.exists(bam) && file.exists(gtf), "Test data not available")

  md <- read_mod_bam(bam, chroms = "chr8", mods = "5mC", verbose = FALSE)
  genes <- load_gtf_genes(gtf, "chr8", 105535000, 105650000)
  genes <- lapply(genes, function(g) { g$chrom <- "chr8"; g })
  p <- plot_metagene_heatmap(md, genes = genes, chrom = "chr8", mod = "5mC")
  expect_true(inherits(p, "ggplot"))
  outfile <- file.path(tempdir(), "metagene_heatmap_test.pdf")
  ggplot2::ggsave(outfile, p, width = attr(p, "width"),
                  height = attr(p, "height"), limitsize = FALSE)
  expect_true(file.exists(outfile) && file.size(outfile) > 0)
})
