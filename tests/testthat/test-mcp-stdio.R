mcp_stdio_receive_line <- function(server, timeout = 15) {
  deadline <- Sys.time() + timeout
  logs <- character()
  repeat {
    ready <- server$poll_io(500)
    if (identical(unname(ready["error"]), "ready"))
      logs <- c(logs, server$read_error_lines())
    if (identical(unname(ready["output"]), "ready")) {
      # A readable pipe can contain only part of a JSON line. processx buffers
      # that fragment and returns zero lines until the newline arrives.
      lines <- server$read_output_lines(n = 1)
      if (length(lines) == 1L) return(lines)
    }
    if (Sys.time() > deadline || (!server$is_alive() && !server$is_incomplete_output()))
      stop("server did not respond with a complete line: ", paste(logs, collapse = "\n"))
  }
}

test_that("stdio client waits for the newline after a fragmented response", {
  skip_if_not_installed("processx")
  expr <- paste0('cat(\'{"ok":true}\'); flush(stdout()); ',
                  'Sys.sleep(0.3); cat("\\n"); flush(stdout())')
  server <- processx::process$new(file.path(R.home("bin"), "Rscript"),
    c("-e", expr), stdout = "|", stderr = "|")
  on.exit(server$kill(), add = TRUE)
  expect_identical(mcp_stdio_receive_line(server), '{"ok":true}')
})

test_that("standard stdio reads UTF-8 JSON lines and remembers the transport", {
  tmp <- tempfile()
  body <- jsonlite::toJSON(list(jsonrpc = "2.0", id = "中文", method = "ping"),
                           auto_unbox = TRUE)
  writeBin(charToRaw(paste0(body, "\r\n", body, "\n")), tmp)
  con <- file(tmp, "rb")
  on.exit(close(con), add = TRUE)
  transport <- new.env(parent = emptyenv())
  expect_equal(mcp_read_frame(con, transport)$id, "中文")
  expect_equal(transport$mode, "newline")
  expect_equal(mcp_read_frame(con, transport)$method, "ping")
  expect_null(mcp_read_frame(con, transport))
})

test_that("standard stdio writes one JSON line and empty objects remain objects", {
  tmp <- tempfile()
  response <- mcp_dispatch_request(list(jsonrpc = "2.0", id = 1, method = "ping"),
                                   list())
  mcp_write_frame_to(response, tmp, "newline")
  txt <- readChar(tmp, file.size(tmp), useBytes = TRUE)
  expect_identical(txt, '{"jsonrpc":"2.0","id":1,"result":{}}\n')
  schema <- mcp_tool_capabilities()$inputSchema
  expect_match(as.character(jsonlite::toJSON(schema, auto_unbox = TRUE)),
               '"properties":\\{\\}')
})

test_that("standard MCP client exchanges requests without closing stdin", {
  skip_on_cran()
  skip_if_not_installed("processx")
  server <- processx::process$new(
    file.path(R.home("bin"), "Rscript"), c("--vanilla", "-e", "ggMod::run_mcp_server()"),
    stdin = "|", stdout = "|", stderr = "|",
    env = c("current", R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep),
      GG_MOD_MCP_ROOTS = "", GG_MOD_MCP_ARTIFACT_DIR = tempfile()))
  on.exit(server$kill(), add = TRUE)
  send <- function(msg) {
    server$write_input(paste0(jsonlite::toJSON(msg, auto_unbox = TRUE), "\n"))
  }
  receive <- function() {
    lines <- mcp_stdio_receive_line(server)
    expect_length(lines, 1L)
    expect_false(startsWith(lines, "Content-Length:"))
    jsonlite::fromJSON(lines, simplifyVector = FALSE)
  }
  send(list(jsonrpc = "2.0", id = 1, method = "initialize", params = list(
    protocolVersion = "2025-06-18", capabilities = setNames(list(), character()),
    clientInfo = list(name = "stdio-test", version = "1"))))
  expect_equal(receive()$result$serverInfo$name, "ggMod")
  send(list(jsonrpc = "2.0", method = "notifications/initialized"))
  send(list(jsonrpc = "2.0", id = 2, method = "ping"))
  expect_equal(receive()$id, 2)
  send(list(jsonrpc = "2.0", id = 3, method = "tools/list"))
  defs <- receive()$result$tools
  expect_gte(length(defs), 17L)
  expect_true(all(c("ggmod_find_inputs", "ggmod_resolve_region") %in%
                    vapply(defs, `[[`, "", "name")))
  expect_true("ggmod_capabilities" %in% vapply(defs, `[[`, "", "name"))
  send(list(jsonrpc = "2.0", id = 4, method = "tools/call", params = list(
    name = "ggmod_capabilities", arguments = setNames(list(), character()))))
  expect_false(receive()$result$isError)
  send(list(jsonrpc = "2.0", id = 5, method = "tools/call", params = list(
    name = "ggmod_unknown", arguments = setNames(list(), character()))))
  expect_true(receive()$result$isError)
  send(list(jsonrpc = "2.0", id = 6, method = "ping"))
  expect_equal(receive()$id, 6)
  processx::processx_conn_close(server$get_input_connection())
  server$wait(10000)
  expect_equal(server$get_exit_status(), 0L)
})

test_that("malformed JSON and wrong envelopes do not poison a live stdio connection", {
  skip_on_cran()
  skip_if_not_installed("processx")
  server <- processx::process$new(file.path(R.home("bin"), "Rscript"),
    c("--vanilla", "-e", "ggMod::run_mcp_server()"), stdin = "|", stdout = "|", stderr = "|",
    env = c("current", R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep),
      GG_MOD_MCP_ROOTS = "", GG_MOD_MCP_ARTIFACT_DIR = tempfile()))
  on.exit(server$kill(), add = TRUE)
  server$write_input(paste0('{broken json}\n',
    '{"jsonrpc":"1.0","id":1,"method":"ping"}\n',
    'null\n', '{"jsonrpc":"2.0","id":2,"method":"ping"}\n'))
  replies <- lapply(seq_len(4), function(i)
    jsonlite::fromJSON(mcp_stdio_receive_line(server), simplifyVector = FALSE))
  expect_equal(replies[[1]]$error$code, -32700)
  expect_equal(replies[[2]]$error$code, -32600)
  expect_equal(replies[[3]]$error$code, -32600)
  expect_equal(replies[[4]]$id, 2)
  expect_true(server$is_alive())
})
