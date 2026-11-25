# MCP protocol layer: newline-delimited JSON-RPC 2.0 over stdio
#
# The MCP server speaks only framed JSON-RPC on stdout. Logs, progress and
# diagnostics go to stderr; printed tool output is captured separately.
# Every request is
# dispatched through tryCatch so one failing tool never kills the loop.

MCP_PROTOCOL_VERSION <- "2025-06-18"
# Versions this server can speak: the initialize reply echoes the CLIENT's
# version when we support it (spec: an unsupported echoed version is a client
# handshake failure), otherwise the server's latest.
MCP_SUPPORTED_VERSIONS <- c("2024-11-05", "2025-03-26", MCP_PROTOCOL_VERSION)

mcp_negotiate_version <- function(client) {
  if (is.character(client) && length(client) == 1L &&
      !is.na(client) && client %in% MCP_SUPPORTED_VERSIONS) client
  else MCP_PROTOCOL_VERSION
}
MCP_MAX_HEADER_BYTES <- 65536L   # malformed stream guard: header line budget
MCP_MAX_BODY_BYTES   <- 67108864L  # 64 MiB: largest sane tools/call payload

# MCP standard JSON-RPC error codes plus server-local business codes
MCP_ERRORS <- list(
  parse            = -32700L,
  invalid_request  = -32600L,
  method_not_found = -32601L,
  invalid_params   = -32602L,
  internal         = -32603L,
  # server-local codes (non-reserved range): input/business failures reported
  # through tools/call isError results rather than protocol errors
  mcp_denied       = -32001L,
  mcp_not_found    = -32002L,
  mcp_bad_input    = -32003L,
  mcp_unsupported  = -32004L
)

mcp_log <- function(...) {
  # everything diagnostic goes to stderr with a stable prefix
  cat(sprintf("[ggmod-mcp %s] %s\n", format(Sys.time(), "%H:%M:%S"),
              paste0(...)), file = stderr())
}

mcp_jsonrpc_error <- function(code, message, id = NULL, data = NULL) {
  err <- list(code = code, message = message)
  if (!is.null(data)) err$data <- data
  list(jsonrpc = "2.0", id = id, error = err)
}

mcp_jsonrpc_result <- function(id, result) {
  list(jsonrpc = "2.0", id = id, result = result)
}

mcp_write_frame <- function(msg, transport = "newline") {
  mcp_write_frame_to(msg, stdout(), transport)
}

mcp_write_frame_to <- function(msg, con = stdout(), transport = "content_length") {
  body <- jsonlite::toJSON(msg, auto_unbox = TRUE, null = "null",
                           na = "null", digits = NA)
  frame <- if (identical(transport, "newline")) {
    paste0(body, "\n")
  } else {
    sprintf("Content-Length: %d\r\n\r\n%s", nchar(body, type = "bytes"), body)
  }
  # A file path must go through a binary connection: Windows text mode turns
  # the frame's \n into \r\n and stdio frames end in exactly one \n
  write <- function(target) {
    tryCatch(cat(frame, sep = "", file = target),
             error = function(e) {
               # client closed the pipe (SIGPIPE surfaces as this error):
               # exit cleanly instead of spilling an R traceback to stderr
               mcp_log("stdout closed; exiting")
               mcp_stop_jobs()
               quit(save = "no", status = 0)
             })
  }
  if (is.character(con)) {
    f <- file(con, "wb")
    on.exit(close(f), add = TRUE)
    write(f)
  } else {
    write(con)
    if (inherits(con, "connection")) flush(con)
  }
  invisible(NULL)
}

mcp_read_frame <- function(con, transport = NULL) {
  first <- readLines(con, n = 1L, warn = FALSE)
  if (length(first) == 0L) return(NULL)
  mode <- if (!is.null(transport)) transport$mode else NULL
  if (is.null(mode)) {
    mode <- if (grepl("^[A-Za-z-]+:", first))
      "content_length" else "newline"
    if (!is.null(transport)) transport$mode <- mode
  }
  if (identical(mode, "newline")) {
    if (nchar(first, type = "bytes") > MCP_MAX_BODY_BYTES)
      stop("message body exceeds the ", MCP_MAX_BODY_BYTES, " byte limit", call. = FALSE)
    value <- jsonlite::fromJSON(first, simplifyVector = FALSE)
    return(if (is.null(value)) structure(list(), class = "mcp_json_null") else value)
  }
  # Read one Content-Length framed message. Returns the parsed JSON (a list)
  # or NULL on EOF. Header budget stops a headerless stream from looping
  # forever; body budget stops a hostile size declaration from allocating
  # gigabytes.
  headers <- character(0)
  total <- 0L
  line <- first
  repeat {
    if (length(line) == 0L) {
      if (length(headers) == 0L) return(NULL)  # clean EOF between messages
      stop("stream ended inside a message header", call. = FALSE)
    }
    total <- total + nchar(line, type = "bytes") + 2L
    if (total > MCP_MAX_HEADER_BYTES)
      stop("message header exceeds ", MCP_MAX_HEADER_BYTES, " bytes",
           call. = FALSE)
    if (line == "") break  # end of headers
    headers <- c(headers, line)
    line <- readLines(con, n = 1L, warn = FALSE)
  }
  len <- NA_integer_
  for (h in headers) {
    if (grepl("^Content-Length:", h, ignore.case = TRUE))
      len <- suppressWarnings(as.integer(trimws(sub("^Content-Length:", "", h,
                                                   ignore.case = TRUE))))
  }
  if (is.na(len)) stop("message is missing Content-Length", call. = FALSE)
  if (len > MCP_MAX_BODY_BYTES)
    stop("message body of ", len, " bytes exceeds the ", MCP_MAX_BODY_BYTES,
         " byte limit", call. = FALSE)
  if (len <= 0L) stop("message body is empty or has a negative length", call. = FALSE)
  body <- readChar(con, len, useBytes = TRUE)
  if (nchar(body, type = "bytes") != len)
    stop("stream ended inside a message body", call. = FALSE)
  jsonlite::fromJSON(body, simplifyVector = FALSE)
}

mcp_is_request <- function(msg) {
  # A request carries a non-null id; without one it is a notification (no
  # response allowed). jsonlite maps JSON null to NULL, absent to NULL, so
  # "id" %in% names() distinguishes present-null from missing.
  is.list(msg) && "method" %in% names(msg) &&
    ("id" %in% names(msg) && !is.null(msg$id))
}

mcp_handle_message <- function(msg, session) {
  if (is.list(msg) && length(msg) > 0L && is.null(names(msg)))
    return(mcp_jsonrpc_error(MCP_ERRORS$invalid_request, "batch requests are not supported"))
  if (!is.list(msg) || is.null(names(msg)) ||
      !identical(msg$jsonrpc, "2.0") ||
      !is.character(msg$method) || length(msg$method) != 1L ||
      ("id" %in% names(msg) &&
       !(is.character(msg$id) && length(msg$id) == 1L ||
         is.numeric(msg$id) && length(msg$id) == 1L && is.finite(msg$id) &&
           msg$id == floor(msg$id))) ||
      ("params" %in% names(msg) &&
       (!is.list(msg$params) || is.null(names(msg$params)))))
    return(mcp_jsonrpc_error(MCP_ERRORS$invalid_request, "invalid JSON-RPC 2.0 request"))
  if (mcp_is_request(msg)) {
    mcp_dispatch_request(msg, session)
  } else if (is.list(msg) && "method" %in% names(msg)) {
    mcp_handle_notification(msg, session)
    NULL  # notifications never answer
  } else {
    mcp_jsonrpc_error(MCP_ERRORS$invalid_request,
                      "not a valid JSON-RPC 2.0 request", id = NULL)
  }
}

mcp_dispatch_request <- function(msg, session) {
  id <- msg$id
  method <- msg$method
  params <- if ("params" %in% names(msg) && is.list(msg$params)) msg$params
            else list()
  t0 <- proc.time()[["elapsed"]]
  res <- tryCatch(
    mcp_route(method, params, id, session),
    error = function(e) {
      # mcp_tool_error() carries a structured payload; everything else is an
      # internal failure with the condition message surfaced for diagnosis
      if (inherits(e, "mcp_tool_error"))
        mcp_tool_error_response(e, id)
      else
        mcp_jsonrpc_error(MCP_ERRORS$internal,
                          paste("internal error:", conditionMessage(e)),
                          id = id)
    })
  mcp_log(sprintf("request id=%s method=%s took %.0fms",
                  mcp_id_label(id), method,
                  (proc.time()[["elapsed"]] - t0) * 1000))
  res
}

mcp_id_label <- function(id) {
  if (is.character(id)) paste0('"', id, '"') else paste(id)
}

mcp_route <- function(method, params, id, session) {
  switch(method,
    "initialize" = {
      mcp_jsonrpc_result(id, list(
        protocolVersion = mcp_negotiate_version(params$protocolVersion),
        capabilities = list(tools = list(listChanged = FALSE)),
        serverInfo = list(name = "ggMod", version =
                            as.character(utils::packageVersion("ggMod"))),
        instructions = mcp_server_instructions()))
    },
    "ping" = mcp_jsonrpc_result(id, setNames(list(), character())),
    "tools/list" = mcp_jsonrpc_result(id,
                                      list(tools = mcp_registry_definitions())),
    "tools/call" = {
      if ("arguments" %in% names(params) &&
          (!is.list(params$arguments) ||
           is.null(names(params$arguments))))
        return(mcp_jsonrpc_error(MCP_ERRORS$invalid_params,
          "arguments must be an object", id))
      name <- params$name
      args <- if ("arguments" %in% names(params) && is.list(params$arguments))
        params$arguments else setNames(list(), character())
      out <- mcp_call_tool(name, args, session, wire = TRUE)
      mcp_jsonrpc_result(id, out)
    },
    mcp_jsonrpc_error(MCP_ERRORS$method_not_found,
                      paste0("unknown method: ", method), id = id))
}

mcp_handle_notification <- function(msg, session) {
  if (identical(msg$method, "notifications/initialized")) {
    session$initialized <- TRUE
    mcp_log("client completed initialization")
  } else if (identical(msg$method, "exit")) {
    mcp_log("exit notification received")
    mcp_stop_jobs()
    quit(save = "no", status = 0L)
  }
  # other notifications are ignored per spec
  invisible(NULL)
}

mcp_server_instructions <- function() {
  paste0(
    "ggMod MCP server: per-read nanopore modification and RNA-modification ",
    "analysis over local BAM/bigWig/GTF/BED files. Start with ",
    "ggmod_find_inputs to discover local data, ggmod_resolve_region to turn ",
    "a gene name or ID into coordinates, ggmod_inspect_inputs to validate files, ",
    "ggmod_plan_analysis (ai=false) ",
    "for an offline analysis plan, then ggmod_plot_locus / ggmod_plot_bigwig ",
    "for figures and ggmod_summarize_modifications for tables. All inputs ",
    "are local paths; outputs are written as artifacts under the session ",
    "directory and returned as absolute paths in a structured manifest.")
}

#' Run the ggMod MCP server over stdio
#'
#' Starts a Model Context Protocol server speaking JSON-RPC 2.0 with
#' newline-delimited messages on stdin/stdout, exposing a curated allow-list of
#' ggMod analysis tools (input inspection, analysis planning, plotting,
#' summarisation, annotation and enrichment). Diagnostics go to stderr; the
#' protocol stream on stdout stays clean. The server stops outstanding background
#' workers and exits at EOF. Signals use R's normal interrupt/termination behavior.
#' Legacy Content-Length framing is detected from the first request and
#' responses use the same transport for the lifetime of the connection.
#'
#' Configuration via environment variables:
#' \itemize{
#'   \item \code{GG_MOD_MCP_ROOTS} optional colon-separated allow-list of
#'     directory roots; when set, every input and output path must resolve
#'     inside one of them
#'   \item \code{GG_MOD_MCP_API_TOOLS} trim the flat \code{ggmod_api_*} tool
#'     layer for clients that only need the curated tools: \code{none} drops
#'     every api tool, otherwise a comma-separated name allow-list exposes
#'     just those; unset or \code{all} keeps the full reviewed list
#'   \item \code{GG_MOD_MCP_ARTIFACT_DIR} override the default
#'     \code{output/mcp/<timestamp>-<pid>} artifact session directory
#'   \item \code{GG_MOD_ANNOTATION_DIR} annotation cache location; must be inside
#'     an allowed root for annotation installation/removal when roots are set
#' }
#'
#' Workflow tools are complemented by \code{ggmod_api_<function>} tools using
#' public R argument names, including data readers, statistics, plots, layers,
#' panels and themes. Complex values use server-created object handles or inline
#' JSON tables/matrices, never R expressions. \code{ggmod_capabilities} reports
#' the coverage map and limits. \code{ggmod_compose} combines plot/layer/theme
#' handles and \code{ggmod_object_info} selects list members or releases handles.
#'
#' With optional \pkg{processx}, \code{ggmod_submit_job}, \code{ggmod_job_status}
#' and \code{ggmod_cancel_job} run analyses in isolated workers while the server
#' remains responsive. Polling enforces worker wall-clock deadlines. Synchronous
#' R time limits cannot interrupt all native operations. Artifacts are retained;
#' object handles and job IDs last only for the running server session.
#'
#' The server only executes the registered ggMod tools - it never evaluates
#' arbitrary R code or function names from the client.
#'
#' @param ... Reserved for future options; currently ignored
#' @return Called for its side effect; returns invisibly on EOF
#' @export
run_mcp_server <- function(...) {
  if (!requireNamespace("jsonlite", quietly = TRUE))
    stop("run_mcp_server() needs the 'jsonlite' package")
  # Text measurement (`strwidth()`/`convertWidth()` for the locus gutter and
  # band names) opens R's default device when none is active, which in a
  # non-interactive Rscript means a stray `Rplots.pdf` in the CLIENT's working
  # directory - the server must not litter there. A null pdf device measures
  # text exactly the same without writing a file; explicit png()/ggsave()
  # devices in save_plot() are unaffected.
  options(device = function(...) grDevices::pdf(file = NULL))
  mcp_serve_loop(mcp_new_session())
  invisible(NULL)
}

mcp_serve_loop <- function(session) {
  on.exit(mcp_stop_jobs(), add = TRUE)
  mcp_log("ggMod MCP server starting (pid ", Sys.getpid(), ")")
  # stdin() in a non-interactive Rscript is a *terminal* connection that
  # cannot readChar; file("stdin") is the file connection bound to fd 0
  # that the framed protocol needs
  con <- file("stdin", open = "rb")
  on.exit(close(con), add = TRUE)
  # Remember the client's transport so standard clients receive only JSON lines.
  transport <- new.env(parent = emptyenv())
  repeat {
    msg <- tryCatch(mcp_read_frame(con, transport),
                    error = function(e) {
                      mcp_log("read error: ", conditionMessage(e))
                      structure(list(message = conditionMessage(e)), class = "mcp_read_error")
                    })
    if (is.null(msg)) break
    if (inherits(msg, "mcp_read_error")) {
      mcp_write_frame(mcp_jsonrpc_error(MCP_ERRORS$parse, msg$message),
        transport$mode %||% "newline")
      if (!identical(transport$mode, "newline")) break
      next
    }
    out <- tryCatch(mcp_handle_message(msg, session),
                    error = function(e) {
                      # handler-level guard: the per-request tryCatch in
                      # mcp_dispatch_request covers routing; this catches
                      # framing/encoding failures so the loop survives
                      mcp_log("handler error: ", conditionMessage(e))
                      mcp_jsonrpc_error(MCP_ERRORS$internal,
                                        paste("internal error:",
                                              conditionMessage(e)), id = NULL)
                    })
    if (!is.null(out)) mcp_write_frame(out, transport$mode)
  }
  mcp_log("stdin closed; exiting")
}
