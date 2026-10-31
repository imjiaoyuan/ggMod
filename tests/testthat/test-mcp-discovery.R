discovery_session <- function() list(dir = tempdir(), counter = 0L)

test_that("discovery identifies compressed annotations and caches without valid metadata", {
  expect_equal(mcp_discovery_type("genes.gtf.bgz.gz"), "gtf")
  root <- tempfile(); dir.create(root)
  writeLines("{}", file.path(root, "META.json"))
  expect_equal(mcp_discovery_type(root), "unknown")
})

test_that("find_inputs filters names/types, respects depth and keeps caches atomic", {
  root <- tempfile()
  dir.create(file.path(root, "nested", "deep"), recursive = TRUE)
  file.create(file.path(root, "barcode13.bam"), file.path(root, "barcode13.bam.bai"),
              file.path(root, "nested", "signal.bigWig"),
              file.path(root, "nested", "deep", "genes.gtf"))
  cache <- file.path(root, "sample.modpos")
  dir.create(cache)
  writeLines('{"format":"modpos"}', file.path(cache, "META.json"))
  file.create(file.path(cache, "chr1.tsv.gz"))
  out <- mcp_call_tool("ggmod_find_inputs", list(directory = root, max_depth = 1),
                       discovery_session())
  expect_false(out$isError)
  files <- out$structuredContent$metadata$files
  expect_setequal(vapply(files, `[[`, "", "type"),
                   c("bam", "bam_index", "bigwig", "modpos_dir"))
  expect_true(out$structuredContent$metadata$depth_limited)
  expect_match(files[[1]]$index, "barcode13.bam.bai", fixed = TRUE)
  filtered <- mcp_call_tool("ggmod_find_inputs", list(directory = root,
    query = "BARCODE13", types = list("bam")), discovery_session())
  expect_length(filtered$structuredContent$metadata$files, 1L)
  expect_equal(filtered$structuredContent$metadata$files[[1]]$type, "bam")
  limited <- mcp_call_tool("ggmod_find_inputs", list(directory = root, max_results = 1),
                           discovery_session())
  expect_true(limited$structuredContent$metadata$truncated)
  bounded <- mcp_call_tool("ggmod_find_inputs", list(directory = root, max_entries = 1),
                           discovery_session())
  expect_equal(bounded$structuredContent$metadata$examined_entries, 1L)
  expect_true(bounded$structuredContent$metadata$truncated)
  none <- mcp_call_tool("ggmod_find_inputs", list(directory = root, query = "absent"),
                        discovery_session())
  expect_length(none$structuredContent$metadata$files, 0L)
})

test_that("discovery enforces roots, skips symlink escapes and does not follow cycles", {
  skip_on_os("windows")
  root <- tempfile(); dir.create(root)
  outside <- tempfile(); dir.create(outside)
  file.create(file.path(outside, "secret.bam"))
  file.symlink(outside, file.path(root, "escape"))
  file.symlink(file.path(outside, "secret.bam"), file.path(root, "secret.bam"))
  file.symlink(root, file.path(root, "cycle"))
  old_roots <- Sys.getenv("GG_MOD_MCP_ROOTS", unset = NA_character_)
  on.exit(if (is.na(old_roots)) Sys.unsetenv("GG_MOD_MCP_ROOTS") else
    Sys.setenv(GG_MOD_MCP_ROOTS = old_roots), add = TRUE)
  Sys.setenv(GG_MOD_MCP_ROOTS = root)
  out <- mcp_call_tool("ggmod_find_inputs", list(directory = root), discovery_session())
  expect_false(out$isError)
  expect_length(out$structuredContent$metadata$files, 0L)
  expect_equal(out$structuredContent$metadata$skipped_paths, 3L)
  denied <- mcp_call_tool("ggmod_find_inputs", list(directory = outside), discovery_session())
  expect_equal(denied$structuredContent$code, "ACCESS_DENIED")
})

discovery_gtf <- function(gz = FALSE) {
  f <- tempfile(fileext = if (gz) ".gtf.gz" else ".gtf")
  lines <- c(
    'chr1\tx\tgene\t100\t200\t.\t+\t.\tgene_id "G1"; gene_name "Test";',
    'chr1\tx\texon\t120\t150\t.\t+\t.\tgene_id "G1"; gene_name "Test";',
    'chr1\tx\tgene\t300\t500\t.\t-\t.\tgene_id "G2"; gene_name "Reverse";',
    'chr2\tx\tgene\t700\t800\t.\t+\t.\tgene_id "G3"; gene_name "Test";',
    'chr3\tx\tgene\t900\t999\t.\t+\t.\tgene_id "G4"; gene_name "TestExtra";')
  con <- if (gz) gzfile(f, "wt") else file(f, "wt")
  writeLines(lines, con); close(con)
  f
}

test_that("resolve_region returns exact candidates and strand-aware inclusive regions", {
  for (gz in c(FALSE, TRUE)) {
    gtf <- discovery_gtf(gz)
    call <- function(...) mcp_call_tool("ggmod_resolve_region",
      c(list(gtf_file = gtf), list(...)), discovery_session())
    out <- call(gene = "Test", upstream = 20, downstream = 30)
    expect_false(out$isError)
    expect_equal(out$structuredContent$metadata$status, "ambiguous")
    expect_null(out$structuredContent$metadata$region)
    expect_length(out$structuredContent$metadata$candidates, 2L)
    out <- call(gene = "G1", upstream = 200, downstream = 30)
    expect_equal(out$structuredContent$metadata$region, "chr1:1-230")
    out <- call(gene = "Test", chrom = "chr2", upstream = 20, downstream = 30)
    expect_equal(out$structuredContent$metadata$region, "chr2:680-830")
    out <- call(gene = "Reverse", upstream = 20, downstream = 30)
    expect_equal(out$structuredContent$metadata$region, "chr1:270-520")
    out <- call(gene = "test")
    expect_equal(out$structuredContent$metadata$status, "not_found")
    expect_length(out$structuredContent$metadata$candidates, 0L)
    expect_false(file.exists(paste0(gtf, ".tbi")))
    expect_false(file.exists(paste0(gtf, ".gz")))
  }
})

test_that("resolve_region uses cached annotations without downloading and respects roots", {
  gtf <- discovery_gtf()
  testthat::local_mocked_bindings(annotation_path = function(genome, install) {
    expect_equal(genome, "hg38")
    expect_false(install)
    gtf
  }, .package = "ggMod")
  out <- mcp_call_tool("ggmod_resolve_region", list(gene = "G1", genome = "hg38"),
                       discovery_session())
  expect_equal(out$structuredContent$metadata$region, "chr1:1-5200")
  root <- tempfile(); dir.create(root)
  old_roots <- Sys.getenv("GG_MOD_MCP_ROOTS", unset = NA_character_)
  on.exit(if (is.na(old_roots)) Sys.unsetenv("GG_MOD_MCP_ROOTS") else
    Sys.setenv(GG_MOD_MCP_ROOTS = old_roots), add = TRUE)
  Sys.setenv(GG_MOD_MCP_ROOTS = root)
  denied <- mcp_call_tool("ggmod_resolve_region", list(gene = "G1", gtf_file = gtf),
                          discovery_session())
  expect_equal(denied$structuredContent$code, "ACCESS_DENIED")
})

test_that("discovery tools report invalid requests in-band", {
  for (args in list(list(directory = tempdir(), types = "unknown"),
                    list(directory = tempdir(), max_depth = -1))) {
    out <- mcp_call_tool("ggmod_find_inputs", args, discovery_session())
    expect_equal(out$structuredContent$code, "INVALID_INPUT")
  }
  out <- mcp_call_tool("ggmod_resolve_region", list(gene = "Test"), discovery_session())
  expect_equal(out$structuredContent$code, "INVALID_INPUT")
})
