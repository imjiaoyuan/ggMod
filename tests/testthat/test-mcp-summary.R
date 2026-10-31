test_that("MCP summaries support read, position and entropy tables from one cache", {
  root <- tempfile()
  dir.create(root)
  cache <- file.path(root, "sample.modcalls")
  md <- data.frame(chr = "chr1", read_id = rep(c("r1", "r2"), each = 4),
    pos = rep(101:104, 2), mod_name = "5mC",
    call = rep(c("modified", "canonical", "modified", "canonical"), 2),
    probability = rep(c(0.95, 0.05, 0.9, 0.1), 2), read_pos = rep(1:4, 2),
    strand = "+", stringsAsFactors = FALSE)
  write_modcalls(md, cache)
  session <- list(dir = root, counter = 0L)
  run <- function(level, ...) mcp_call_tool("ggmod_summarize_modifications",
    c(list(modcalls_dir = cache, region = "chr1:100-110", level = level), list(...)),
    session)
  reads <- run("read")
  expect_false(reads$isError)
  tab <- utils::read.delim(reads$structuredContent$artifacts[[1]]$path)
  expect_equal(tab$read_id, c("r1", "r2"))
  expect_equal(tab$n_modified, c(2L, 2L))
  expect_equal(tab$n_canonical, c(2L, 2L))
  expect_equal(tab$meth_frac, c(0.5, 0.5))
  expect_equal(reads$structuredContent$metadata$read_summary$n_reads, 2L)
  position <- run("position")
  expect_false(position$isError)
  expect_equal(position$structuredContent$metadata$n_rows, 4L)
  entropy <- run("entropy", k = 2, mod = "5mC")
  expect_false(entropy$isError)
  expect_true(entropy$structuredContent$metadata$n_rows > 0L)
  for (args in list(list(level = "invalid"), list(level = "entropy", k = 17))) {
    out <- do.call(run, args)
    expect_equal(out$structuredContent$code, "INVALID_INPUT")
  }
})

test_that("table previews report the actual displayed rows and full table size", {
  session <- list(dir = tempdir(), counter = 0L)
  out <- mcp_save_table_artifact(session, data.frame(value = 1:198), "preview")
  expect_equal(out$preview_rows, length(out$preview$rows))
  expect_equal(out$preview$n_rows_total, 198L)
  expect_equal(nrow(utils::read.delim(out$entry$path)), 198L)
})
