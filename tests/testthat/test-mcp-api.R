mcp_api_test_session <- function() {
  d <- tempfile("mcp-api-")
  dir.create(d)
  list(dir = d, counter = 0L)
}

test_that("every export is mapped and every public formal has a schema property", {
  expect_setequal(getNamespaceExports("ggMod"),
    c(mcp_api_names(), names(mcp_api_exclusions())))
  tools <- mcp_registry_definitions()
  expect_equal(anyDuplicated(vapply(tools, `[[`, "", "name")), 0L)
  for (n in mcp_api_names()) {
    f <- setdiff(names(formals(get(n, asNamespace("ggMod")))), c("...", ".return_panels"))
    expect_true(all(f %in% names(mcp_api_schema(n)$properties)), info = n)
  }
  expect_true(all(c("read_marker_size", "can_thresh", "rna_coverage") %in%
    names(mcp_api_schema("plot_locus")$properties)))
  expect_true("bw_files" %in% names(mcp_api_schema("plot_bigwig_grid")$properties))
  expect_true("mods" %in% names(mcp_api_schema("plot_multiomics")$properties))
})

test_that("full API objects chain through tables, summaries, plots and composition", {
  s <- mcp_api_test_session()
  call <- function(n, args = list()) {
    out <- mcp_call_tool(paste0("ggmod_api_", n), args, s)
    expect_false(out$isError, info = paste(n, out$structuredContent$message))
    out
  }
  md <- list(chr = rep("chr1", 8), read_id = rep(c("r1", "r2"), each = 4),
    pos = rep(101:104, 2), mod_name = rep("5mC", 8),
    call = rep(c("modified", "canonical"), 4), probability = rep(c(0.95, 0.05), 4),
    read_pos = rep(1:4, 2), strand = rep("+", 8))
  handle <- function(x) list(`$handle` = x$structuredContent$metadata$handle)
  tab <- list(`$table` = md)
  cache <- file.path(s$dir, "calls")
  wr <- call("write_modcalls", list(x = tab, path = cache))
  expect_true(dir.exists(wr$structuredContent$artifacts[[1]]$path))
  rd <- call("read_modcalls", list(path = cache, chrom = "chr1", start = 100, end = 110))
  expect_equal(rd$structuredContent$metadata$n_rows, 8L)
  sm <- call("summarize_read_mods", list(mod_data = handle(rd)))
  member <- mcp_call_tool("ggmod_object_info", list(
    handle = sm$structuredContent$metadata$handle, member = "reads"), s)
  expect_false(member$isError)
  expect_equal(member$structuredContent$metadata$n_rows, 2L)
  p <- call("plot_mod_composition", list(mod_data = handle(rd)))
  expect_gt(file.size(p$structuredContent$artifacts[[1]]$path), 1000)
  th <- call("theme_nanopre", list(base_size = 10))
  custom <- call("custom_mod_plot", list(mod_data = handle(rd), chrom = "chr1",
    start = 100, end = 110, mod_size = 2))
  expect_gt(file.size(custom$structuredContent$artifacts[[1]]$path), 1000)
  advanced <- call("theme_ggmod", list(elements = list(
    axis.text = list(`$element` = "text", size = 9), legend.position = "bottom")))
  expect_true("theme" %in% unlist(advanced$structuredContent$metadata$class))
  combined <- mcp_call_tool("ggmod_compose", list(
    plot = p$structuredContent$metadata$handle,
    components = list(th$structuredContent$metadata$handle)), s)
  expect_false(combined$isError, info = combined$structuredContent$message)
  dest <- file.path(s$dir, "resized.pdf")
  call("save_plot", list(plot = handle(combined), output = dest, width = 5, height = 4))
  expect_gt(file.size(dest), 1000)
  foreign <- mcp_call_tool("ggmod_object_info", list(
    handle = rd$structuredContent$metadata$handle), mcp_api_test_session())
  expect_equal(foreign$structuredContent$code, "ACCESS_DENIED")
  released <- mcp_call_tool("ggmod_object_info", list(
    handle = rd$structuredContent$metadata$handle, release = TRUE), s)
  expect_false(released$isError)
  expect_error(mcp_decode_value(handle(rd), s), "unknown object handle")
})

test_that("table and vector APIs use JSON data without evaluating strings", {
  s <- mcp_api_test_session()
  out <- mcp_call_tool("ggmod_api_smooth_np", list(x = as.list(seq_len(10)),
    window_len = 3, window = "flat"), s)
  expect_false(out$isError)
  expect_equal(length(out$structuredContent$metadata$value), 10)
  marker <- file.path(s$dir, "must-not-exist")
  bad <- mcp_call_tool("ggmod_api_smooth_np", list(
    x = paste0('system("touch ', marker, '")')), s)
  expect_true(bad$isError)
  expect_false(file.exists(marker))
  expect_error(mcp_decode_value(list(`$handle` = "/tmp/untrusted.rds"), s), "unknown object")
  expect_error(mcp_decode_value(list(`$table` = list(a = 1:3, b = 1:2)), s), "equal lengths")
})

test_that("path guards reject traversal, prefix collisions, symlinks and default root escape", {
  root <- tempfile("mcp-roots-")
  dir.create(root)
  inside <- file.path(root, "inside")
  dir.create(inside)
  outside <- file.path(root, "outside.png")
  writeLines("fixture", outside)
  s <- list(dir = inside, counter = 0L)
  for (src in c("../outside.png", outside)) {
    out <- mcp_call_tool("ggmod_save_plot", list(artifact_path = src,
      output_path = file.path(inside, "copy.png")), s)
    expect_true(out$isError)
    expect_false(file.exists(file.path(inside, "copy.png")))
  }
  sibling <- paste0(inside, "-other")
  dir.create(sibling)
  f <- file.path(sibling, "x.png")
  writeLines("fixture", f)
  expect_true(mcp_call_tool("ggmod_save_plot", list(artifact_path = f,
    output_path = file.path(inside, "copy.png")), s)$isError)
  withr::with_envvar(c(GG_MOD_MCP_ROOTS = inside, GG_MOD_MCP_ARTIFACT_DIR = ""), {
    session <- mcp_new_session()
    expect_true(mcp_within_roots(session$dir))
    expect_error(mcp_check_output_dir(file.path(root, "forbidden"), create = TRUE),
      "outside")
    expect_false(dir.exists(file.path(root, "forbidden")))
    link <- file.path(inside, "outside.png")
    if (file.symlink(outside, link)) expect_error(mcp_check_input_path(link), "outside")
  })
})

test_that("schemas reject silent coercion and full table artifacts do not lose rows", {
  s <- mcp_api_test_session()
  expect_error(mcp_arg_int_opt(list(k = 2.9), "k"), "integer")
  out <- mcp_call_tool("ggmod_plot_locus", list(region = "chr1:1-100",
    max_reads = 2.9), s)
  expect_equal(out$structuredContent$code, "INVALID_INPUT")
  out <- mcp_call_tool("ggmod_plot_locus", list(region = "chr1:1-100",
    show_coverage = "false"), s)
  expect_equal(out$structuredContent$code, "INVALID_INPUT")
  expect_equal(mcp_tool_write_wgmeth()$inputSchema$properties$meth_thresh$type, "number")
  tab <- data.frame(a = seq_len(25001), b = "x")
  art <- mcp_save_table_artifact(s, tab, "full")
  expect_equal(nrow(read.delim(art$entry$path)), nrow(tab))
  expect_lte(length(art$preview$rows), 200L)
})

test_that("invalid JSON-RPC envelopes produce standard errors", {
  s <- mcp_api_test_session()
  for (msg in list(list(jsonrpc = "1.0", id = 1, method = "ping"),
                   list(jsonrpc = "2.0", id = NULL, method = "ping"),
                   list(jsonrpc = "2.0", id = list(1), method = "ping"))) {
    expect_equal(mcp_handle_message(msg, s)$error$code, -32600L)
  }
  expect_equal(mcp_handle_message(list(jsonrpc = "2.0", id = 2,
    method = "ping"), s)$result, setNames(list(), character()))
})

test_that("API path aliases and nested browser configs obey roots", {
  s <- mcp_api_test_session()
  outside <- tempfile(fileext = ".bed")
  writeLines("chr1\t100\t200", outside)
  withr::with_envvar(c(GG_MOD_MCP_ROOTS = s$dir), {
    for (args in list(list(x = outside), list(x = list(`$named` = list(p = outside))))) {
      out <- mcp_call_tool("ggmod_api_as_regions", args, s)
      expect_equal(out$structuredContent$code, "ACCESS_DENIED")
    }
    out <- mcp_call_tool("ggmod_api_plot_multiomics", list(region = "chr1:1-1000",
      bw_args = list(bed_files = outside)), s)
    expect_equal(out$structuredContent$code, "ACCESS_DENIED")
    out <- mcp_call_tool("ggmod_api_install_annotation", list(genome = "mm10"), s)
    expect_equal(out$structuredContent$code, "ACCESS_DENIED")
  })
})

test_that("wire validation distinguishes JSON scalars, arrays and objects", {
  array <- list(type = "array", items = list(type = "number"))
  expect_error(mcp_validate_schema(1, array, wire = TRUE), "array")
  expect_silent(mcp_validate_schema(list(1), array, wire = TRUE))
  expect_error(mcp_validate_schema(list(), list(type = "object"), wire = TRUE), "object")
  expect_silent(mcp_validate_schema(setNames(list(), character()), list(type = "object"), wire = TRUE))
  expect_error(mcp_arg_region(list(region = "chr1:1.5-10")), "integers")
  secret <- "test-secret-not-a-real-key"
  out <- mcp_redact_result(list(error = paste("bad key", secret)), secret)
  expect_false(grepl(secret, out$error, fixed = TRUE))
})

test_that("nonexistent dot segments and cache member links cannot escape roots", {
  s <- mcp_api_test_session()
  outside <- tempfile(fileext = ".tsv")
  writeLines("fixture", outside)
  withr::with_envvar(c(GG_MOD_MCP_ROOTS = s$dir), {
    p <- file.path(s$dir, "missing", "..", "..", "escape.png")
    expect_error(mcp_check_output_path(p), "outside")
    cache <- file.path(s$dir, "cache")
    dir.create(cache)
    writeLines('{"format":"modcalls"}', file.path(cache, "META.json"))
    if (file.symlink(outside, file.path(cache, "chr1.tsv.gz")))
      expect_error(mcp_check_input_path(cache), "outside")
  })
})

test_that("large vector results remain downloadable and unnamed elements can be selected", {
  s <- mcp_api_test_session()
  out <- mcp_api_result(seq_len(250), "vector", s)
  expect_equal(nrow(read.delim(out$structuredContent$artifacts[[1]]$path)), 250L)
  element <- mcp_call_tool("ggmod_object_info", list(
    handle = out$structuredContent$metadata$handle, index = 200L), s)
  expect_false(element$isError)
  expect_equal(element$structuredContent$metadata$value, list(200L))
})

test_that("full API schemas include help, match.arg choices and per-modification thresholds", {
  schema <- mcp_api_schema("plot_locus")
  expect_match(schema$properties$meth_thresh$description, "Probability threshold")
  expect_setequal(unlist(mcp_api_schema("smooth_np")$properties$window$enum),
    c("hanning", "hamming", "bartlett", "blackman", "flat"))
  expect_silent(mcp_validate_schema(list(`$named` = list(`5mC` = 0.8, `6mA` = 0.2)),
    schema$properties$meth_thresh))
  expect_error(mcp_validate_schema(list(`$named` = list(`5mC` = 1.5)),
    schema$properties$meth_thresh), "schema")
})

test_that("annotation_path preserves checked local-path passthrough inside roots", {
  s <- mcp_api_test_session()
  path <- file.path(s$dir, "local.gtf")
  writeLines("# fixture", path)
  withr::with_envvar(c(GG_MOD_MCP_ROOTS = s$dir), {
    out <- mcp_call_tool("ggmod_api_annotation_path", list(genome = path), s)
    expect_false(out$isError, info = out$structuredContent$message)
    expect_equal(out$structuredContent$metadata$value, list(mcp_realpath(path)))
  })
})
