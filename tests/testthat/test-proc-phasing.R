context("Phasing processing")

test_that("scan_phased_bam throws error for non-existent BAM", {
  expect_error(
    scan_phased_bam(
      bam_path = "/nonexistent/file.bam",
      chrom = "chr1",
      start = 1000,
      end = 2000
    )
  )
})

test_that("scan_phased_bam returns list with chunk and hp_map", {
  bam <- system.file("extdata", "test.bam", package = "ggMod")
  if (file.exists(bam) && file.exists(paste0(bam, ".bai"))) {
    result <- scan_phased_bam(bam, "chr19", 56172000, 56188000)
    if (!is.null(result)) {
      expect_type(result, "list")
      expect_named(result, c("chunk", "hp_map", "ps_map"))
      expect_null(result$ps_map)
      # show_phaseset = TRUE also carries the PS map (NA without PS tags)
      res2 <- scan_phased_bam(bam, "chr19", 56172000, 56188000,
                              show_phaseset = TRUE)
      expect_type(res2$ps_map, "character")
    }
  } else {
    skip("Test BAM not available")
  }
})

test_that("build_haplotype_groups creates virtual samples", {
  hp_by_read <- list(
    sample1 = c("read1" = 1L, "read2" = 1L, "read3" = 2L),
    sample2 = c("read4" = 1L, "read5" = 2L)
  )

  result <- build_haplotype_groups(
    hp_by_read = hp_by_read,
    labels = c("HP1", "HP2"),
    colors = c("blue", "red"),
    bam_paths = c("bam1.bam", "bam2.bam")
  )

  expect_type(result, "list")
  expect_true(length(result) >= 2)
})

test_that("build_haplotype_groups handles empty hp_map", {
  result <- build_haplotype_groups(
    hp_by_read = list(),
    labels = c("HP1", "HP2"),
    colors = c("blue", "red"),
    bam_paths = character(0)
  )
  expect_type(result, "list")
})

test_that("build_haplotype_groups handles single haplotype", {
  hp_by_read <- list(
    sample1 = c("read1" = 1L, "read2" = 1L)
  )

  result <- build_haplotype_groups(
    hp_by_read = hp_by_read,
    labels = c("HP1"),
    colors = c("blue"),
    bam_paths = c("bam1.bam")
  )

  expect_type(result, "list")
})

test_that("resolve_hp_filter extracts HP key from label", {
  hp_label_map <- list(
    sample1 = c("HP1" = "sample1_HP1", "HP2" = "sample1_HP2")
  )

  result <- resolve_hp_filter("sample1_HP1", hp_label_map)
  expect_identical(result, "HP1")
})

test_that("resolve_hp_filter handles HP2", {
  hp_label_map <- list(
    sample1 = c("HP1" = "sample1_HP1", "HP2" = "sample1_HP2")
  )

  result <- resolve_hp_filter("sample1_HP2", hp_label_map)
  expect_identical(result, "HP2")
})

test_that("resolve_hp_filter returns unphased for HP=0", {
  result <- resolve_hp_filter("sample_unphased", list())
  expect_identical(result, "unphased")
})

test_that("resolve_hp_filter returns NULL for unknown label", {
  result <- resolve_hp_filter("unknown_label", list())
  expect_null(result)
})

test_that("build_haplotype_groups generates correct label format", {
  hp_by_read <- list(
    mysample = c("read1" = 1L, "read2" = 2L)
  )

  result <- build_haplotype_groups(
    hp_by_read = hp_by_read,
    labels = c("HapA", "HapB"),
    colors = c("#1f77b4", "#d62728"),
    bam_paths = c("mysample.bam")
  )

  if (length(result) > 0) {
    first_label <- names(result)[1]
    expect_true(grepl("_", first_label))
  }
})

test_that("show_phaseset groups on the (PS, HP) pair with unique labels", {
  hp_by_read <- list(
    "s.bam" = c(r1 = 1L, r2 = 1L, r3 = 2L, r4 = 1L, r5 = 1L, r6 = 0L)
  )
  ps_by_read <- list(
    "s.bam" = c(r1 = "111", r2 = "111", r3 = "111", r4 = "222",
                r5 = NA_character_, r6 = NA_character_)
  )

  g <- build_haplotype_groups(hp_by_read, "S", "blue", "s.bam",
                              show_unphased = TRUE,
                              ps_by_read = ps_by_read)
  # Same HP but different PS stay apart; the PS-less read collapses to the
  # plain HP1 key. HP=0 (unphased) sorts first, matching the old
  # sort(unique(hp_map)) plain-mode order.
  expect_identical(g$group_keys,
                   c("unphased", "PS111|HP1", "PS222|HP1", "HP1",
                     "PS111|HP2"))
  # Labels carry the PS segment so same-HP groups never collide
  expect_identical(g$labels,
                   c("S_unphased", "S_PS111_HP1", "S_PS222_HP1", "S_HP1",
                     "S_PS111_HP2"))
  # Filtering keys resolve back from the PS-scoped labels
  expect_identical(resolve_hp_filter("S_PS111_HP1", g$hp_label_map),
                   "PS111|HP1")
  expect_identical(resolve_hp_filter("S_PS222_HP1", g$hp_label_map),
                   "PS222|HP1")
  expect_identical(resolve_hp_filter("S_HP1", g$hp_label_map), "HP1")
  expect_identical(resolve_hp_filter("S_unphased", g$hp_label_map),
                   "unphased")
  # Without ps_by_read the plain HP behaviour is unchanged
  g2 <- build_haplotype_groups(hp_by_read, "S", "blue", "s.bam",
                               show_unphased = TRUE)
  expect_identical(g2$group_keys, c("unphased", "HP1", "HP2"))
  expect_identical(g2$labels, c("S_unphased", "S_HP1", "S_HP2"))
  # show_unphased = FALSE drops the HP=0 group in both modes
  g3 <- build_haplotype_groups(hp_by_read, "S", "blue", "s.bam",
                               ps_by_read = ps_by_read)
  expect_false(any(g3$group_keys == "unphased"))
})

test_that("chunk_read_group_keys keys reads by HP or PS|HP", {
  chunk <- list(
    qname = c("r1", "r2", "r3", "r4"),
    tag = list(HP = c(1L, 0L, 2L, 1L),
               PS = c("111", NA, "111", "222"))
  )
  expect_identical(chunk_read_group_keys(chunk, use_ps = FALSE),
                   c("HP1", "unphased", "HP2", "HP1"))
  expect_identical(chunk_read_group_keys(chunk, use_ps = TRUE),
                   c("PS111|HP1", "unphased", "PS111|HP2", "PS222|HP1"))
  # A chunk without tags keys everything unphased
  bare <- list(qname = c("r1", "r2"), tag = list())
  expect_identical(chunk_read_group_keys(bare, use_ps = FALSE),
                   c("unphased", "unphased"))
})

test_that("resolve_hp_filter keeps custom labels working", {
  m <- parse_phase_labels("1:Father,2:Mother")
  expect_identical(resolve_hp_filter("S_Father", m), "HP1")
  expect_identical(resolve_hp_filter("S_Mother", m), "HP2")
  # Custom label with a PS segment resolves to the PS-scoped key
  expect_identical(resolve_hp_filter("S_PS111_Father", m), "PS111|HP1")
})
