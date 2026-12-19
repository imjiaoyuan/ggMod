# Minimal ggMod agent -----------------------------------------------------------

# ggmod_agent() runs a plain R session tool loop against an OpenAI-compatible
# /chat/completions endpoint. The model never receives all 128 function
# schemas: four meta tools (catalog -> help -> call, plus a read-only file
# finder) reveal one function's arguments on demand, and ggmod_call executes
# through mcp_api_call(), so argument validation, object handles, path policy
# and artifact saving are the same code path the MCP server already uses.

.agent_meta_tools <- c("ggmod_catalog", "ggmod_help", "ggmod_call", "ggmod_find")

.agent_tool_defs <- function() {
  list(
    list(type = "function", `function` = list(
      name = "ggmod_catalog",
      description = paste0(
        "List the ggMod functions this session can run with ggmod_call, grouped by role ",
        "(read, plot, stats, qc, annotate, enrich, interpret, io, cache, aggregate). ",
        "Call this first when you do not know which ggMod function fits."),
      parameters = mcp_schema_required(list(
        role = mcp_schema_str("optional role filter, e.g. \"plot\" or \"read\"")),
        list()))),
    list(type = "function", `function` = list(
      name = "ggmod_help",
      description = paste0(
        "Read the exact argument list (names, defaults, descriptions) of one or more ggMod ",
        "functions before calling them; arguments not listed are rejected by ggmod_call."),
      parameters = mcp_schema_required(list(
        functions = list(type = "array", items = list(type = "string"),
          description = "ggMod function names, e.g. [\"plot_locus\"]")),
        list("functions")))),
    list(type = "function", `function` = list(
      name = "ggmod_call",
      description = paste0(
        "Execute one ggMod function. args is a JSON object of the function's R arguments. ",
        "Objects a call returns (e.g. parsed read data) stay on the server as a handle id; ",
        "pass one to a later call as {\"$handle\": \"<id>\"}. Plots are saved to PNG ",
        "automatically and the path is returned."),
      parameters = mcp_schema_required(list(
        `function` = mcp_schema_str("ggMod function name from ggmod_catalog"),
        args = list(type = "object", description = "arguments object; may be empty {}")),
        list("function")))),
    list(type = "function", `function` = list(
      name = "ggmod_find",
      description = paste0(
        "Find local input files (BAM, bigWig, bedMethyl, BED, GTF, VCF, .modcalls) under a ",
        "directory. Returns paths, types and sizes only, never file contents."),
      parameters = mcp_schema_required(list(
        directory = mcp_schema_str("directory to search; defaults to the working directory"),
        query = mcp_schema_str("optional case-insensitive path substring, e.g. barcode13"),
        types = list(type = "array", items = list(type = "string"),
          description = "optional input-type filter from the discovery types")),
        list()))))
}

.agent_tool_schema <- function(name) {
  for (tool in .agent_tool_defs())
    if (identical(tool$`function`$name, name)) return(tool$`function`$parameters)
  NULL
}

.agent_result <- function(text, artifacts = list(), error = FALSE, summary = NULL) {
  list(text = text, artifacts = artifacts, error = isTRUE(error),
       summary = summary %||% substr(text, 1L, 120L))
}

.agent_error_text <- function(text) {
  .agent_result(paste0("ERROR: ", text), error = TRUE, summary = text)
}

# Compact R-signature rendering from the real formals + Rd docs, so the model
# reads the same argument names the R function itself accepts.
.agent_help_text <- function(name, max_chars = 14000L) {
  f <- mcp_api_formals(name)
  help <- mcp_api_help(name)
  desc <- gsub("[[:space:]]+", " ", help$description %||% help$title %||% "")
  render <- function(desc_chars) {
    lines <- c(paste0("### ", name),
               if (nzchar(desc)) substr(desc, 1L, 500L) else NULL,
               "Arguments (JSON object keys):")
    for (n in names(f)) {
      # a missing formal must be tested before binding to a variable: assigning
      # the empty symbol forces it and raises "argument is missing"
      required <- identical(f[[n]], quote(expr = ))
      dflt <- if (required) ""
              else paste0(" = ", substr(paste(deparse(f[[n]]), collapse = " "), 1L, 40L))
      d <- help$parameters[[n]] %||% ""
      d <- gsub("[[:space:]]+", " ", d)
      if (desc_chars >= 0L) d <- substr(d, 1L, desc_chars) else d <- ""
      lines <- c(lines, paste0("- ", n, dflt, if (required) " (required)" else "",
                               if (nzchar(d)) paste0(": ", d) else ""))
    }
    paste(lines, collapse = "\n")
  }
  # long signatures (plot_locus has ~90 arguments) keep every argument name by
  # shortening descriptions first; the names are what the model must get right
  out <- render(180L)
  if (nchar(out) > max_chars) out <- render(60L)
  if (nchar(out) > max_chars) out <- render(-1L)
  if (nchar(out) > max_chars) out <- paste0(substr(out, 1L, max_chars), "\n... [truncated]")
  out
}

.agent_tool_catalog <- function(args, session) {
  role <- mcp_arg_str_opt(args, "role")
  allowed <- mcp_api_names()
  catalogue <- Filter(function(x) x$fun %in% allowed, mod_capability_catalogue())
  listed <- vapply(catalogue, function(x) x$fun, "")
  roles <- vapply(catalogue, function(x) x$role, "")
  keep <- if (is.null(role)) rep(TRUE, length(catalogue)) else
    tolower(roles) == tolower(role)
  lines <- character()
  if (!is.null(role) && !any(keep)) {
    return(.agent_error_text(paste0("unknown role '", role, "'; available roles: ",
                                    paste(sort(unique(roles)), collapse = ", "))))
  }
  for (r in unique(roles[keep])) {
    lines <- c(lines, paste0("## ", r))
    for (x in catalogue[keep & roles == r])
      lines <- c(lines, paste0("- ", x$fun, ": ", x$when, " [key args: ", x$args, "]"))
  }
  if (is.null(role)) {
    others <- setdiff(allowed, listed)
    if (length(others))
      lines <- c(lines, "",
                 "## other available functions (use ggmod_help for their arguments)",
                 paste(others, collapse = ", "))
  }
  .agent_result(paste(lines, collapse = "\n"),
                summary = paste0("catalog (", sum(keep), " functions)"))
}

.agent_tool_help <- function(args, session) {
  fns <- mcp_arg_str_vec(args, "functions")
  if (is.null(fns)) return(.agent_error_text("ggmod_help needs 'functions'"))
  allowed <- mcp_api_names()
  known <- fns %in% allowed
  blocks <- vapply(seq_along(fns), function(i) {
    if (!known[i])
      paste0("ERROR: '", fns[i], "' is not an available ggMod function; call ggmod_catalog")
    else .agent_help_text(fns[i])
  }, "")
  .agent_result(paste(blocks, collapse = "\n\n"),
                error = any(!known),
                summary = paste0("help for ", paste(fns, collapse = ", ")))
}

.agent_format_manifest <- function(manifest) {
  artifacts <- manifest$artifacts %||% list()
  md <- manifest$metadata %||% list()
  lines <- character()
  data_line <- manifest$data %||% ""
  if (nzchar(data_line)) lines <- c(lines, data_line)
  if (!is.null(md$handle))
    lines <- c(lines, paste0("reuse this object as {\"$handle\": \"", md$handle, "\"}"))
  prev <- md$preview
  if (!is.null(prev) && length(prev$columns)) {
    lines <- c(lines, paste0("table (", prev$n_rows_total %||% md$n_rows %||% 0L,
                             " rows, preview):"),
               paste0("  ", paste(prev$columns, collapse = " | ")))
    for (row in utils::head(prev$rows, 8L)) {
      cells <- vapply(prev$columns, function(col) {
        v <- row[[col]]
        if (is.null(v) || length(v) == 0L) "" else
          substr(paste(as.character(v), collapse = ","), 1L, 60L)
      }, "")
      lines <- c(lines, paste0("  ", paste(cells, collapse = " | ")))
    }
  }
  if (!is.null(md$value))
    lines <- c(lines, paste0("value: ", paste(unlist(md$value), collapse = ", ")))
  if (length(md$members))
    lines <- c(lines, paste0("members: ", paste(unlist(md$members), collapse = ", ")))
  for (a in artifacts)
    lines <- c(lines, paste0("artifact (", tools::file_ext(a$path %||% ""), "): ",
                             a$path %||% ""))
  w <- unlist(manifest$warnings)
  if (length(w)) lines <- c(lines, paste0("warnings: ", paste(w, collapse = "; ")))
  .agent_result(paste(lines, collapse = "\n"), artifacts = artifacts,
                summary = paste0(manifest$kind %||% "result", ": ", data_line))
}

.agent_tool_call <- function(args, session) {
  name <- args[["function"]] %||% args$name
  if (!is.character(name) || length(name) != 1L || is.na(name) || !nzchar(name))
    return(.agent_error_text("ggmod_call needs a 'function' name string"))
  if (!name %in% mcp_api_names())
    return(.agent_error_text(paste0("'", name, "' is not an available ggMod function; ",
                                    "call ggmod_catalog to list them")))
  cargs <- args$args
  if (is.null(cargs)) cargs <- list()
  if (is.character(cargs) && length(cargs) == 1L)
    cargs <- tryCatch(jsonlite::fromJSON(cargs, simplifyVector = FALSE),
                      error = function(e) NULL)
  if (!is.list(cargs) || (length(cargs) && is.null(names(cargs))))
    return(.agent_error_text("'args' must be a JSON object of named arguments"))
  # ggMod plot functions measure label text with graphics::strwidth(), which
  # opens the default device when none is open; a null pdf device keeps that
  # headless and is closed again afterwards, so no blank graphics window pops up
  own_device <- length(dev.list()) == 0L
  if (own_device) grDevices::pdf(file = NULL)
  res <- tryCatch(mcp_api_call(name, cargs, session), error = function(e) e)
  if (own_device) try(grDevices::dev.off(), silent = TRUE)
  if (inherits(res, "error")) return(.agent_error_text(paste0(name, ": ", conditionMessage(res))))
  .agent_format_manifest(res$structuredContent)
}

.agent_tool_find <- function(args, session) {
  find_args <- list(directory = mcp_arg_str_opt(args, "directory") %||% getwd(),
                    max_results = 60L)
  q <- mcp_arg_str_opt(args, "query")
  if (!is.null(q)) find_args$query <- q
  types <- mcp_arg_str_vec(args, "types")
  if (length(types)) find_args$types <- types
  res <- tryCatch(mcp_tool_find_inputs()$handler(find_args, session),
                  error = function(e) e)
  if (inherits(res, "error")) return(.agent_error_text(conditionMessage(res)))
  files <- res$structuredContent$metadata$files %||% list()
  if (!length(files)) return(.agent_result("No matching inputs found.",
                                           summary = "0 files"))
  lines <- vapply(files, function(x) {
    sz <- if (is.null(x$size_bytes)) ""
          else paste0(" (", format(x$size_bytes, big.mark = ","), " bytes)")
    paste0(x$type, "  ", x$path, sz)
  }, "")
  .agent_result(paste(c(paste0(length(files), " input(s) found:"), lines),
                      collapse = "\n"),
                summary = paste0(length(files), " files"))
}

.agent_run_meta_tool <- function(name, args, session) {
  if (!name %in% .agent_meta_tools)
    return(.agent_error_text(paste0("unknown tool '", name,
                                    "'; available: ", paste(.agent_meta_tools, collapse = ", "))))
  bad <- tryCatch({
    mcp_validate_schema(args, .agent_tool_schema(name))
    NULL
  }, error = function(e) conditionMessage(e))
  if (!is.null(bad)) return(.agent_error_text(paste0(name, ": ", bad)))
  switch(name,
    ggmod_catalog = .agent_tool_catalog(args, session),
    ggmod_help = .agent_tool_help(args, session),
    ggmod_call = .agent_tool_call(args, session),
    ggmod_find = .agent_tool_find(args, session))
}

# One /chat/completions round trip with the same transient-failure retry
# policy as ai_complete().
.agent_chat <- function(cfg, messages, tools, max_tokens, timeout_sec, max_retries = 3L) {
  client <- .need_ai_client()
  url <- paste0(cfg$base_url, "/chat/completions")
  headers <- c(Authorization = paste("Bearer", cfg$api_key),
               "content-type" = "application/json")
  body <- list(model = cfg$model, messages = messages, tools = tools,
               tool_choice = "auto", max_tokens = as.integer(max_tokens))
  backoff <- suppressWarnings(as.numeric(getOption("ggMod.ai_backoff", 0.5))[1])
  if (!is.finite(backoff) || backoff < 0) backoff <- 0
  attempt <- 0L
  repeat {
    res <- tryCatch(.ai_post_once(client, url, headers, body, timeout_sec),
                    error = function(e) structure(list(error = conditionMessage(e)),
                                                  class = "ai_network_error"))
    transient <- inherits(res, "ai_network_error") ||
      res$status %in% c(408L, 409L, 429L) || res$status >= 500L
    if (!transient || attempt >= max_retries) break
    wait <- min(backoff * 2^attempt, 8)
    if (wait > 0) Sys.sleep(wait)
    attempt <- attempt + 1L
  }
  if (inherits(res, "ai_network_error"))
    stop("AI request failed after ", attempt + 1L, " attempt(s): ", res$error, call. = FALSE)
  if (res$status >= 300L) {
    hint <- if (res$status %in% c(401L, 403L)) " - check the API key / base_url"
            else if (res$status == 404L)
              paste0(" - check model (", cfg$model, ") and base_url (", cfg$base_url, ")")
            else if (res$status == 429L) " - rate limited; retry later"
            else ""
    detail <- substr(res$raw, 1L, 300L)
    stop("AI request returned HTTP ", res$status, hint,
         if (nzchar(detail)) paste0(": ", detail) else "", call. = FALSE)
  }
  out <- jsonlite::fromJSON(res$raw, simplifyVector = FALSE)
  if (!is.null(out$error))
    stop("AI endpoint error: ",
         out$error$message %||% paste(unlist(out$error), collapse = " "), call. = FALSE)
  choice <- out$choices[[1]]
  if (is.null(choice) || is.null(choice$message))
    stop("AI response carried no message (model '", cfg$model, "')", call. = FALSE)
  list(message = choice$message, usage = out$usage %||% list(),
       finish_reason = choice$finish_reason %||% "")
}

.agent_new_session <- function(output_dir = NULL) {
  dir <- output_dir
  if (is.null(dir) || !nzchar(dir)) {
    dir <- file.path("output", "agent",
                     paste0(format(Sys.time(), "%Y%m%d-%H%M%S"), "-", Sys.getpid()))
  }
  dir <- mcp_check_output_path(dir, "output_dir", overwrite = TRUE)
  if (!dir.exists(dir) && !dir.create(dir, recursive = TRUE, showWarnings = FALSE))
    stop("cannot create output_dir: ", dir, call. = FALSE)
  list2env(list(dir = mcp_realpath(dir), counter = 0L), parent = emptyenv())
}

# Prompt-level inventory: names, types and sizes only - never file contents.
.agent_inventory <- function(files = NULL, session, max_files = 30L) {
  fmt <- function(type, path, size) {
    paste0(type, "  ", path,
           if (is.na(size)) "" else paste0(" (", format(size, big.mark = ","), " bytes)"))
  }
  if (!is.null(files)) {
    files <- as.character(files)
    return(vapply(files, function(p) {
      exists <- file.exists(p)
      if (!exists) return(fmt("missing", p, NA_real_))
      fmt(mcp_discovery_type(p), mcp_realpath(p),
          if (dir.exists(p)) NA_real_ else file.info(p)$size)
    }, "", USE.NAMES = FALSE))
  }
  res <- tryCatch(
    mcp_tool_find_inputs()$handler(
      list(directory = getwd(), max_depth = 3L, max_results = max_files,
           max_entries = 5000L), session),
    error = function(e) NULL)
  found <- res$structuredContent$metadata$files %||% list()
  if (!length(found)) return(character())
  vapply(found, function(x) fmt(x$type, x$path,
                                if (is.null(x$size_bytes)) NA_real_ else x$size_bytes),
         "", USE.NAMES = FALSE)
}

.agent_system_prompt <- function(inventory, output_dir) {
  paste(c(
    "You are a ggMod analysis agent running inside an R session.",
    "You act only through four tools: ggmod_catalog (list available ggMod functions by role),",
    "ggmod_help (exact argument list of a function), ggmod_call (run one ggMod function with a",
    "JSON argument object), ggmod_find (locate local files under a directory).",
    "Rules:",
    "- Call ggmod_help for a function before the first ggmod_call of it; never invent argument names.",
    "- Call ggmod_catalog first when you are unsure which function fits.",
    "- Objects returned by a call stay on the server as a handle id; pass one to a later call as",
    "  {\"$handle\": \"<id>\"}. File paths must be real local paths from the inventory, ggmod_find,",
    "  or the user's request.",
    "- Plot calls save a PNG into the output directory and return its path automatically.",
    "- Pass only the arguments the request actually needs; leave optional arguments unset so",
    "  the function's own defaults apply. In particular never pass max_reads (plots draw every",
    "  read in the window by default) and do not switch on optional panels such as",
    "  Show_mod_freq unless the user asks for them.",
    "- When done, answer briefly in the user's language and list the produced artifact paths.",
    paste0("Output directory: ", output_dir),
    "",
    "## Local input inventory",
    if (length(inventory)) inventory else
      "No inputs detected under the working directory; use ggmod_find to search."),
    collapse = "\n")
}

#' Run a minimal ggMod agent from one natural-language request
#'
#' Fills the gap between \code{\link{plan_analysis}} (which only writes a
#' script) and the MCP server (which needs an external client): one call sends
#' the request to an OpenAI-compatible chat endpoint and lets the model operate
#' ggMod through four meta tools - \code{ggmod_catalog}, \code{ggmod_help},
#' \code{ggmod_call} and \code{ggmod_find}. Schemas are loaded on demand, so
#' only the functions actually used enter the context; every execution goes
#' through the same allow-list, argument validation, object-handle and
#' artifact code the MCP server uses. There is no generic file read/write
#' tool: the model sees input paths, types and sizes only, and writes only
#' through ggMod functions into \code{output_dir}.
#'
#' Endpoint and key resolve through \code{\link{ai_config}} (explicit
#' arguments > \code{GG_MOD_AI_*} environment variables > the file written by
#' \code{\link{ggmod_ai_setup}}). Only the OpenAI-compatible protocol is
#' supported (OpenAI, DeepSeek, OpenRouter, vLLM, Ollama, ...), which is also
#' why the provider defaults to \code{"openai"} here.
#'
#' @param goal Natural-language request, e.g. \code{"plot 5mC at
#'   chr17:31278000-31338000 for the three BAMs under test/human/ont_dorado"}.
#' @param files Optional character vector of input paths to place in the
#'   prompt inventory. \code{NULL} (default) scans the working directory
#'   (3 levels deep, up to 30 files) with the same discovery rules the MCP
#'   tools use.
#' @param output_dir Directory for plots, tables and text artifacts
#'   (\code{NULL} creates \code{output/agent/<timestamp>-<pid>}).
#' @param api_key,base_url,model Overrides; environment/config fill the rest.
#' @param max_steps Maximum model turns (each may carry several tool calls).
#' @param max_tokens Completion token cap per turn.
#' @param timeout_sec Per-request timeout.
#' @param verbose Print one line per step.
#' @param resume A previous \code{ggMod_agent_result} to continue from: its chat
#'   history, output directory, object handles, transcript and artifacts are
#'   kept, \code{goal} is appended as the next user message. Handles live for
#'   the current R process, so resuming in a fresh session can revisit the
#'   saved artifacts but not the in-memory objects.
#' @return A \code{ggMod_agent_result} list with \code{answer} (final model
#'   text), \code{artifacts} (saved plot/table/text paths), \code{transcript}
#'   (per tool call: name, arguments, result text, artifacts), \code{output_dir},
#'   \code{messages} (full chat history), \code{steps}, \code{usage} and
#'   \code{ok}.
#' @examples
#' \dontrun{
#'   ggmod_ai_setup(api_key = "sk-...", base_url = "https://api.deepseek.com/v1",
#'                  model = "deepseek-chat")
#'   res <- ggmod_agent("plot 5mC at chr17:31278000-31338000 for the barcodes under test/human/ont_dorado")
#'   res$artifacts
#'   ggmod_agent("export the same figure as PDF", resume = res)
#' }
#' @export
ggmod_agent <- function(goal,
                        files        = NULL,
                        output_dir   = NULL,
                        api_key      = NULL,
                        base_url     = NULL,
                        model        = NULL,
                        max_steps    = 15L,
                        max_tokens   = 4096L,
                        timeout_sec  = 180,
                        verbose      = TRUE,
                        resume       = NULL) {
  if (!is.character(goal) || length(goal) != 1L || is.na(goal) || !nzchar(trimws(goal)))
    stop("goal is required: describe what to plot or analyse in one sentence", call. = FALSE)
  if (!is.null(resume) && !inherits(resume, "ggMod_agent_result"))
    stop("resume must be a ggMod_agent_result from an earlier ggmod_agent() call",
         call. = FALSE)
  cfg <- ai_config(provider = NULL, api_key = api_key, base_url = base_url,
                   model = model, provider_default = "openai")
  if (!identical(cfg$provider, "openai"))
    stop("ggmod_agent() needs an OpenAI-compatible endpoint: set provider \"openai\" ",
         "(ggmod_ai_setup(..., provider = \"openai\"))", call. = FALSE)
  max_steps <- suppressWarnings(as.integer(max_steps)[1])
  if (is.na(max_steps) || max_steps < 1L) max_steps <- 1L

  if (!is.null(resume) && is.null(output_dir)) output_dir <- resume$output_dir
  if (!is.null(resume) && !is.null(output_dir) &&
      !identical(mcp_realpath(output_dir), resume$output_dir))
    stop("output_dir cannot change when resuming (handles belong to the ",
         "previous output_dir): omit it or pass resume$output_dir", call. = FALSE)
  session <- .agent_new_session(output_dir)
  if (is.null(resume)) {
    inventory <- .agent_inventory(files, session)
    messages <- list(
      list(role = "system", content = .agent_system_prompt(inventory, session$dir)),
      list(role = "user", content = trimws(goal)))
    transcript <- list()
    artifacts <- list()
    usage <- list()
    prev_steps <- 0L
  } else {
    user_text <- trimws(goal)
    if (!is.null(files)) {
      lines <- .agent_inventory(files, session)
      if (length(lines))
        user_text <- paste0(user_text, "\n\nInput files:\n", paste(lines, collapse = "\n"))
    }
    messages <- c(resume$messages, list(list(role = "user", content = user_text)))
    transcript <- resume$transcript
    artifacts <- resume$artifacts
    usage <- resume$usage
    prev_steps <- resume$steps
  }
  tools <- .agent_tool_defs()
  answer <- ""
  ok <- FALSE
  step <- 0L

  for (step in seq_len(max_steps)) {
    resp <- .agent_chat(cfg, messages, tools, max_tokens, timeout_sec)
    usage <- c(usage, list(resp$usage))
    msg <- resp$message
    tcs <- msg$tool_calls %||% list()
    content <- as.character(msg$content %||% "")
    if (!length(content)) content <- ""
    asst <- list(role = "assistant", content = content)
    if (length(tcs)) {
      asst$tool_calls <- lapply(tcs, function(tc) {
        list(id = tc$id, type = "function",
             `function` = list(name = tc$`function`$name,
                               arguments = tc$`function`$arguments %||% "{}"))
      })
    }
    messages <- c(messages, list(asst))
    if (isTRUE(verbose) && nzchar(content))
      message("[ggmod_agent] step ", prev_steps + step, ": model: ",
              substr(gsub("\\s+", " ", content), 1L, 160L))
    if (!length(tcs)) {
      answer <- content
      ok <- TRUE
      break
    }
    for (tc in asst$tool_calls) {
      tname <- tc$`function`$name
      targs <- tryCatch(jsonlite::fromJSON(tc$`function`$arguments, simplifyVector = FALSE),
                        error = function(e) NULL)
      out <- if (is.null(targs))
        .agent_error_text("tool arguments must be a JSON object")
      else .agent_run_meta_tool(tname, targs, session)
      if (isTRUE(verbose))
        message("[ggmod_agent] step ", prev_steps + step, ": ", tname, " -> ", out$summary)
      transcript[[length(transcript) + 1L]] <- list(
        step = prev_steps + step, tool = tname, arguments = targs, ok = !out$error,
        text = out$text, artifacts = out$artifacts)
      for (a in out$artifacts) artifacts[[length(artifacts) + 1L]] <- a
      messages <- c(messages, list(list(role = "tool", tool_call_id = tc$id,
                                        content = substr(out$text, 1L, 30000L))))
    }
  }
  if (length(artifacts)) {
    paths <- vapply(artifacts, function(a) a$path %||% "", "")
    artifacts <- artifacts[!duplicated(paths)]
  }
  structure(list(goal = trimws(goal), answer = answer, artifacts = artifacts,
                 transcript = transcript, steps = prev_steps + step, ok = ok,
                 model = cfg$model, provider = cfg$provider,
                 output_dir = session$dir, messages = messages, usage = usage),
            class = c("ggMod_agent_result", "list"))
}

#' @export
print.ggMod_agent_result <- function(x, ...) {
  cat("ggMod agent result\n")
  cat("goal:  ", x$goal, "\n", sep = "")
  cat("model: ", x$model, " | steps: ", x$steps, " | ok: ", x$ok,
      " | output: ", x$output_dir, "\n", sep = "")
  if (length(x$artifacts)) {
    cat("artifacts:\n")
    for (a in x$artifacts)
      cat("  [", tools::file_ext(a$path %||% ""), "] ", a$path %||% "", "\n", sep = "")
  }
  if (nzchar(x$answer)) {
    cat("\nanswer:\n")
    cat(x$answer, "\n")
  }
  invisible(x)
}
