# P2 MCP tools: circos, bigwig grid, standalone tracks, statistics,
# GO/KEGG/GREAT and annotation catalogue. Argument-validation paths run
# offline; plot paths use test/ fixtures and skip when they are absent.

mcp_test_session <- function() {
  d <- file.path(tempdir(), paste0("mcp-test-p2-", Sys.getpid()))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  list(dir = d, initialized = FALSE, counter = 0L)
}

mcp_call <- function(name, args) {
  mcp_call_tool(name, args, mcp_test_session())
}

test_that("the registry exposes the P2 tools and valid schemas", {
  names <- vapply(mcp_registry(), function(t) t$name, character(1))
  for (n in c("ggmod_plot_bigwig_grid", "ggmod_plot_circos", "ggmod_plot_track",
              "ggmod_test_ks", "ggmod_test_dmr", "ggmod_enrich_ontology",
              "ggmod_enrich_great", "ggmod_plot_enrichment",
              "ggmod_list_annotations", "ggmod_install_annotation"))
    expect_true(n %in% names, info = n)
  json <- jsonlite::toJSON(mcp_registry_definitions(), auto_unbox = TRUE)
  expect_true(is.character(json))
})

test_that("ggmod_plot_track validates track type and required args", {
  r <- mcp_call("ggmod_plot_track",
                list(track_type = "karyotype", files = list("x.bed")))
  expect_true(r$isError)
  expect_equal(r$structuredContent$code, "INVALID_INPUT")
  tf <- file.path(tempdir(), "mcp-p2-link.bed")
  writeLines("chr1\t100\t200\tchr1\t500\t600", tf)
  r <- mcp_call("ggmod_plot_track",
                list(track_type = "link", files = list(tf)))
  expect_true(r$isError)
  expect_equal(r$structuredContent$code, "INVALID_INPUT")
})

test_that("ggmod_plot_circos requires mode-matching inputs", {
  r <- mcp_call("ggmod_plot_circos",
                list(mode = "bigwig", region = "chr1:1-1000"))
  expect_equal(r$structuredContent$code, "INVALID_INPUT")
  r <- mcp_call("ggmod_plot_circos",
                list(mode = "reads", region = "chr1:1-1000"))
  expect_equal(r$structuredContent$code, "INVALID_INPUT")
})

test_that("ggmod_plot_bigwig_grid needs regions or genes", {
  r <- mcp_call("ggmod_plot_bigwig_grid",
                list(bw_files = list("/nonexistent.bigWig")))
  expect_equal(r$structuredContent$code, "INVALID_INPUT")
})

test_that("ggmod_test_ks works on raw values and rejects empty args", {
  r <- mcp_call("ggmod_test_ks", list())
  expect_equal(r$structuredContent$code, "INVALID_INPUT")
  skip_if_not_installed("ggMod")
  r <- mcp_call("ggmod_test_ks",
                list(values1 = c(0.1, 0.2, 0.3, 0.4),
                     values2 = c(0.5, 0.6, 0.7, 0.8)))
  expect_false(r$isError)
  expect_equal(r$structuredContent$kind, "table")
  expect_equal(length(r$structuredContent$artifacts), 1L)
  expect_true(file.exists(r$structuredContent$artifacts[[1]]$path))
})

test_that("ggmod_test_dmr validates required columns", {
  r <- mcp_call("ggmod_test_dmr", list(segmeth_tsv = "/nonexistent.tsv",
                                       sample1 = "a", sample2 = "b"))
  expect_equal(r$structuredContent$code, "FILE_NOT_FOUND")
})

test_that("ggmod_enrich_ontology / great report UNSUPPORTED without deps", {
  r <- mcp_call("ggmod_enrich_ontology",
                list(method = "go", targets = c("Sox2", "Dazl")))
  if (!requireNamespace("clusterProfiler", quietly = TRUE))
    expect_equal(r$structuredContent$code, "UNSUPPORTED")
  else
    # installed: the call proceeds and fails later on species/org.* config
    expect_true(r$isError)
  r <- mcp_call("ggmod_enrich_great",
                list(regions_bed = "/nonexistent.bed", species = "mm10"))
  expect_equal(r$structuredContent$code, "FILE_NOT_FOUND")
})

test_that("ggmod_list_annotations returns the catalogue", {
  r <- mcp_call("ggmod_list_annotations", list())
  expect_false(r$isError)
  expect_equal(r$structuredContent$kind, "table")
  expect_gte(length(r$structuredContent$metadata$preview$rows), 1L)
})

test_that("ggmod_install_annotation validates the genome build", {
  r <- mcp_call("ggmod_install_annotation", list(genome = "not_a_genome"))
  expect_true(r$isError)
})
