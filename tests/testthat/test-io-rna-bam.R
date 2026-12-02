context("RNA BAM I/O and RNA_mode")

# RNA BAM fixtures: no real RNA BAM ships with the repo, but the MM/ML tag
# format is identical to DNA, so the DNA caps_MM_ML BAM exercises the RNA code
# path (rename, exon filter, post-rename mod filter). Skip when data is absent.
rna_fixtures <- function() {
  root <- "."
  if (!file.exists(file.path(root, "test"))) root <- "../.."
  bam <- file.path(root, "test/human/dna_bam/MCF7_ATCC.modification_tags.caps_MM_ML.bam")
  gtf <- file.path(root, "test/human/gtf/Homo_sapiens.GRCh38.97.chr.sorted.gtf.gz")
  bed <- file.path(root, "test/human/bed/MCF7.example.segments.bed")
  if (!file.exists(bam) || !file.exists(gtf) || !file.exists(bed)) return(NULL)
  list(bam = bam, gtf = gtf, bed = bed, region = "chr19:56172382-56187168")
}

test_that("rna_mod_name maps SAM mod codes to RNA display names", {
  # DNA/RNA-ambiguous letter codes -> RNA names
  expect_equal(rna_mod_name(c("m", "a")), c("m5C", "m6A"))
  # Numeric ChEBI codes -> canonical RNA names (Inosine/pseU/2'Ome)
  expect_equal(rna_mod_name(c("17596", "17802", "19228")),
               c("Inosine", "pseU", "2OmeC"))
  # DNA-only codes resolve to their (DNA) name — no data loss in RNA mode
  expect_equal(rna_mod_name(c("h", "o")), c("5hmC", "8oxoG"))
  # Truly unknown codes -> NA
  expect_true(all(is.na(rna_mod_name(c("Z", "")))))
})

test_that("read_rna_bam renames mod codes to RNA names", {
  fx <- rna_fixtures()
  skip_if(is.null(fx), "RNA/DNA test BAM not available")
  md <- read_rna_bam(fx$bam, chroms = "chr19", max_reads = 100, verbose = FALSE)
  expect_s3_class(md, "data.frame")
  expect_true("mod_code" %in% names(md))
  expect_true("mod_name" %in% names(md))
  # mod_code 'm' (5mC in DNA) must surface as the RNA name 'm5C'
  if (any(md$mod_code == "m")) {
    expect_true(all(md$mod_name[md$mod_code == "m"] == "m5C"))
  }
})

test_that("read_rna_bam filters on RNA names AFTER rename", {
  fx <- rna_fixtures()
  skip_if(is.null(fx), "test BAM not available")
  # `mods = "m5C"` (RNA name) must return rows — proves the filter runs
  # post-rename (a pre-rename DNA filter on "m5C" would return nothing).
  md <- read_rna_bam(fx$bam, chroms = "chr19", mods = "m5C",
                     max_reads = 100, verbose = FALSE)
  expect_true(!is.null(md) && nrow(md) > 0)
  expect_true(all(md$mod_name == "m5C"))
})

test_that("filter_to_exons restricts calls to exon intervals", {
  fx <- rna_fixtures()
  skip_if(is.null(fx), "test BAM/GTF not available")
  exons <- load_exon_regions(fx$gtf)
  expect_s3_class(exons, "data.frame")
  expect_true(all(c("chrom", "start", "end") %in% names(exons)))
  md <- read_rna_bam(fx$bam, chroms = "chr19", max_reads = 100, verbose = FALSE)
  if (!is.null(md) && nrow(md) > 0) {
    md_chr19 <- md[md$chr == "chr19", , drop = FALSE]
    if (nrow(md_chr19) > 0) {
      filtered <- filter_to_exons(md_chr19, exons[exons$chrom == "chr19", ])
      expect_lte(nrow(filtered), nrow(md_chr19))  # never more than input
    }
  }
})

test_that("plot_locus renders in RNA_mode without crashing", {
  fx <- rna_fixtures()
  skip_if(is.null(fx), "test BAM not available")
  p <- plot_locus(fx$bam, region = fx$region, RNA_mode = TRUE, mods = "m5C")
  expect_s3_class(p, "ggplot")
  # DNA mode is unaffected (regression guard)
  p_dna <- plot_locus(fx$bam, region = fx$region, mods = "5mC")
  expect_s3_class(p_dna, "ggplot")
})

test_that("plot_locus RNA_mode + gtf renders (chr-column regression)", {
  fx <- rna_fixtures()
  skip_if(is.null(fx), "test BAM/GTF not available")
  # Regression: process_locus_chunk_full returns no `chr` column, so the exon
  # filter crashed with a GRanges seqnames-length error. Setting meth_df$chr
  # before filter_to_exons fixes it.
  p <- plot_locus(fx$bam, region = fx$region, RNA_mode = TRUE,
                  mods = "m5C", gtf_file = fx$gtf)
  expect_s3_class(p, "ggplot")
})

test_that("plot_locus Exon_filter = FALSE disables RNA mark filtering", {
  fx <- rna_fixtures()
  skip_if(is.null(fx), "test BAM/GTF not available")
  p_off <- plot_locus(fx$bam, region = fx$region, RNA_mode = TRUE,
                      mods = "m5C", gtf_file = fx$gtf, Exon_filter = FALSE)
  expect_s3_class(p_off, "ggplot")
  # exon filtering message only prints when the filter is active
  # (testthat intercepts message(); capture_messages is the test-aware way)
  msg <- capture_messages(
    p_on <- plot_locus(fx$bam, region = fx$region, RNA_mode = TRUE,
                       mods = "m5C", gtf_file = fx$gtf))
  expect_s3_class(p_on, "ggplot")
  expect_true(any(grepl("RNA exon filtering", msg)))
})

test_that("run_segmeth RNA_mode produces per-interval RNA-name columns", {
  fx <- rna_fixtures()
  skip_if(is.null(fx), "test BAM/BED not available")
  res <- run_segmeth(fx$bam, fx$bed, RNA_mode = TRUE, mods = "m5C", verbose = FALSE)
  expect_s3_class(res, "data.frame")
  expect_true(any(grepl("_m5C_methfrac$", names(res))))
  # Absolute counts are sane (position-based: no read-span inflation)
  meth_col <- grep("_m5C_meth_calls$", names(res), value = TRUE)[1]
  expect_true(all(res[[meth_col]] >= 0))
})

test_that("write_wgmeth RNA_mode emits RNA-named bedMethyl rows", {
  fx <- rna_fixtures()
  skip_if(is.null(fx), "test BAM not available")
  out <- write_wgmeth(fx$bam, chroms = "chr19", RNA_mode = TRUE, mods = "m5C")
  expect_s3_class(out, "data.frame")
  expect_true(all(out$mod_name == "m5C"))
  expect_true(all(c("chrom", "start", "end", "mod_name", "meth_frac") %in% names(out)))
})

test_that("canonical_mod_names resolves case-insensitive synonyms and codes", {
  expect_equal(canonical_mod_names(c("6ma", "5hmC", "m6A")), c("6mA", "5hmC", "6mA"))
  # raw SAM codes and numeric ChEBI tokens
  expect_equal(canonical_mod_names(c("m", "21839")), c("5mC", "4mC"))
  # RNA_mode flips ambiguous letter codes to RNA names
  # (the low-level plumbing helper keeps the rna_mode spelling)
  expect_equal(canonical_mod_names(c("m6A", "m"), rna_mode = TRUE), c("m6A", "m5C"))
  # unknown names warn and pass through unchanged
  expect_warning(out <- canonical_mod_names("brdU"), "Unknown modification")
  expect_equal(out, "brdU")
  expect_null(canonical_mod_names(NULL))
})

test_that("plot_locus RNA_mode defaults the smooth panel off", {
  fx <- rna_fixtures()
  skip_if(is.null(fx), "test BAM not available")
  p_rna <- plot_locus(fx$bam, region = fx$region, gtf_file = fx$gtf, RNA_mode = TRUE,
                      max_reads = 50)
  p_off <- plot_locus(fx$bam, region = fx$region, gtf_file = fx$gtf, RNA_mode = TRUE,
                      show_meth_smooth = FALSE, max_reads = 50)
  # default == explicitly off (the smooth panel is what changes figure height)
  expect_equal(attr(p_rna, "height"), attr(p_off, "height"))
  # RNA default keeps the smooth panel OFF: the mod-frequency panel takes its
  # place — show_meth_smooth = TRUE swaps the freq
  # band back for the smooth band (same height, different panel), so the
  # height no longer distinguishes them; .return_panels names the bands.
  bands_of <- function(p) {
    loc <- plot_locus(p$bam, region = fx$region, gtf_file = fx$gtf,
      RNA_mode = TRUE, max_reads = 50, show_meth_smooth = p$smooth,
      .return_panels = TRUE)
    names(loc$panels)
  }
  expect_false("smooth" %in% bands_of(list(bam = fx$bam, smooth = FALSE)))
  expect_true("freq" %in% bands_of(list(bam = fx$bam, smooth = FALSE)))
  expect_true("smooth" %in% bands_of(list(bam = fx$bam, smooth = TRUE)))
  expect_false("freq" %in% bands_of(list(bam = fx$bam, smooth = TRUE)))
})

test_that("canonical_mod_names resolves DNA spellings and codes to RNA names", {
  # The readers' `mods` filter compares against RNA display names, so every
  # accepted spelling must land on the same name.
  expect_equal(canonical_mod_names(c("6mA", "a", "m6A", "M6A"), rna_mode = TRUE),
               rep("m6A", 4))
  expect_equal(canonical_mod_names(c("m", "5mC"), rna_mode = TRUE),
               c("m5C", "m5C"))
  expect_equal(canonical_mod_names(c("17596", "Inosine"), rna_mode = TRUE),
               c("Inosine", "Inosine"))
  # DNA mode keeps the DNA names
  expect_equal(canonical_mod_names(c("6mA", "m"), rna_mode = FALSE),
               c("6mA", "5mC"))
})

ONT_RNA_BAM <- paste0("../../test/human/rna/",
  "HG002_barcode01_reads_ACTB_GAPDH_TUBA1A_sort.bam")

test_that("read_rna_bam accepts DNA spellings and raw codes in mods", {
  skip_if_not(file.exists(ONT_RNA_BAM), "ONT direct-RNA BAM not available")
  region <- "chr12:6536684-6537996"
  for (m in c("m6A", "6mA", "a")) {
    md <- read_rna_bam(ONT_RNA_BAM, region = region, mods = m, verbose = FALSE)
    expect_gt(nrow(md), 0)
    expect_equal(unique(md$mod_name), "m6A")
  }
})
