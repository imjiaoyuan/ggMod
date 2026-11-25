# MCP tool registry: the explicit allow-list. Each entry carries the tool
# name, description, JSON Schema and the handler. mcp_call_tool() only
# dispatches to names present here - the registry IS the permission boundary
# between the agent and the ggMod API. Handlers receive (args, session) and
# return an MCP tools/call result list (content + isError + structuredContent).

.mcp_registry_cache <- new.env(parent = emptyenv())

mcp_registry <- function() {
  # Building ~300 definitions (schemas, formals, body deparses) costs real
  # time on every tools/call; the list is session-invariant, so build once.
  if (!is.null(.mcp_registry_cache$defs)) return(.mcp_registry_cache$defs)
  # resolved lazily so handlers can reference helpers defined later in collate
  defs <- c(list(
    mcp_tool_capabilities(),
    mcp_tool_find_inputs(),
    mcp_tool_resolve_region(),
    mcp_tool_inspect_inputs(),
    mcp_tool_plan_analysis(),
    mcp_tool_plot_locus(),
    mcp_tool_plot_bigwig(),
    mcp_tool_plot_bigwig_grid(),
    mcp_tool_plot_circos(),
    mcp_tool_plot_track(),
    mcp_tool_read_modifications(),
    mcp_tool_summarize_modifications(),
    mcp_tool_annotate_regions(),
    mcp_tool_enrich_features(),
    mcp_tool_enrich_ontology(),
    mcp_tool_enrich_great(),
    mcp_tool_plot_enrichment(),
    mcp_tool_interpret_enrichment(),
    mcp_tool_run_segmeth(),
    mcp_tool_write_wgmeth(),
    mcp_tool_test_ks(),
    mcp_tool_test_dmr(),
    mcp_tool_plot_metagene(),
    mcp_tool_plot_qc(),
    mcp_tool_save_plot(),
    mcp_tool_list_annotations(),
    mcp_tool_install_annotation()
  ), mcp_api_tools(), mcp_job_tools())
  .mcp_registry_cache$defs <- defs
  defs
}

mcp_registry_definitions <- function() {
  lapply(mcp_registry(), function(t)
    list(name = t$name, description = t$description,
         inputSchema = t$inputSchema,
         outputSchema = mcp_output_schema(),
         annotations = t$annotations %||% list(readOnlyHint = FALSE,
           destructiveHint = t$name %in% c("ggmod_submit_job", "ggmod_object_info",
             "ggmod_install_annotation"), idempotentHint = FALSE,
           openWorldHint = t$name %in% c("ggmod_plan_analysis", "ggmod_interpret_enrichment",
             "ggmod_enrich_ontology", "ggmod_enrich_great", "ggmod_plot_enrichment",
             "ggmod_install_annotation", "ggmod_submit_job"))))
}

mcp_call_tool <- function(name, args, session, wire = FALSE) {
  if (!is.character(name) || length(name) != 1L || is.na(name) || !nzchar(name))
    return(mcp_result_error("INVALID_INPUT", "tool name is missing or empty"))
  tool <- Filter(function(t) identical(t$name, name), mcp_registry())
  if (length(tool) == 0L)
    return(mcp_result_error("UNKNOWN_TOOL",
      paste0("unknown tool: ", name, "; call tools/list for the available tools")))
  # the advertised inputSchema is the contract: an argument the schema does
  # not define is a client typo and must be named, never silently ignored
  known <- names(tool[[1]]$inputSchema$properties)
  unknown <- setdiff(names(args), known)
  if (length(unknown)) {
    hint <- vapply(unknown, function(a) {
      d <- utils::adist(a, known)
      if (min(d) <= 2) known[which.min(d)] else NA_character_
    }, character(1))
    msg <- paste0("unknown argument(s): ",
                  paste(unknown, collapse = ", "))
    cand <- hint[!is.na(hint)]
    if (length(cand)) {
      msg <- paste0(msg, " (did you mean ",
                    paste(cand, collapse = ", "), "?)")
    }
    return(mcp_result_error("INVALID_INPUT", msg))
  }
  t0 <- proc.time()[["elapsed"]]
  res <- tryCatch({
    mcp_validate_schema(args, tool[[1]]$inputSchema, wire = wire)
    mcp_validate_nested_regions(args)
    mcp_request_file_budget(args)
    if (startsWith(name, "ggmod_api_")) mcp_validate_request_paths(args,
      sub("^ggmod_api_", "", name))
    mcp_with_tool_output(function() tool[[1]]$handler(args, session))
  },
                  error = function(e) {
                    if (inherits(e, "mcp_tool_error"))
                      mcp_result_error(e$code, e$message, e$details)
                    else if (grepl("reached (elapsed|CPU) time limit", conditionMessage(e)))
                      mcp_result_error("TIMEOUT",
                        "synchronous time limit exceeded; use a background job")
                    else
                      mcp_result_error("INTERNAL",
                        paste0("tool failed: ", conditionMessage(e)))
                  })
  mcp_log(sprintf("tool %s took %.0fms", name,
                  (proc.time()[["elapsed"]] - t0) * 1000))
  mcp_redact_result(res, args$api_key)
}

mcp_redact_result <- function(value, explicit_key = NULL) {
  keys <- c(explicit_key, Sys.getenv(c("GG_MOD_AI_API_KEY", "ANTHROPIC_API_KEY", "OPENAI_API_KEY")))
  keys <- unique(keys[!is.na(keys) & nzchar(keys)])
  redact <- function(x) {
    if (is.character(x)) for (key in keys) x <- gsub(key, "[REDACTED]", x, fixed = TRUE)
    if (is.list(x)) x <- lapply(x, redact)
    x
  }
  redact(value)
}

# Result builders -----------------------------------------------------------

# Successful result: content blocks + structured manifest
mcp_result_ok <- function(content, manifest) {
  # Older clients do not expose structuredContent to their model.
  json <- jsonlite::toJSON(manifest, auto_unbox = TRUE, null = "null", na = "null")
  list(content = c(content, list(mcp_text_content(as.character(json)))),
       isError = FALSE, structuredContent = manifest)
}

# Failed tool execution (protocol-level success; the error travels in-band)
mcp_result_error <- function(code, message, details = NULL) {
  m <- list(kind = "error", code = code, message = message,
            artifacts = list(), warnings = list(), metadata = setNames(list(), character()))
  if (!is.null(details)) m$metadata$details <- details
  txt <- paste0("[", code, "] ", message)
  if (!is.null(details)) txt <- paste0(txt, "\n", paste(details, collapse = "\n"))
  list(content = list(list(type = "text", text = txt)),
       isError = TRUE, structuredContent = m)
}

mcp_text_content <- function(text) list(type = "text", text = text)
mcp_image_content <- function(path) {
  ext <- tolower(tools::file_ext(path))
  media <- switch(ext,
    png = "image/png", pdf = "application/pdf", svg = "image/svg+xml",
    jpg = "image/jpeg", jpeg = "image/jpeg", tsv = "text/tab-separated-values",
    csv = "text/csv", txt = "text/plain", md = "text/markdown",
    "application/octet-stream")
  # jsonlite ships its own base64 encoder (raw vector), avoiding an extra
  # dependency just for image embedding
  list(type = "image", data = jsonlite::base64_enc(readBin(path, "raw", file.size(path))),
       mimeType = media)
}

# JSON Schema shorthands ----------------------------------------------------

mcp_schema_str <- function(desc, enum = NULL) {
  s <- list(type = "string", description = desc)
  if (!is.null(enum)) s$enum <- enum
  s
}
mcp_schema_num <- function(desc, min = NULL, max = NULL, dflt = NULL) {
  s <- list(type = "number", description = desc)
  if (!is.null(min)) s$minimum <- min
  if (!is.null(max)) s$maximum <- max
  if (!is.null(dflt)) s$default <- dflt
  s
}
mcp_schema_int <- function(desc, min = NULL, max = NULL, dflt = NULL) {
  s <- list(type = "integer", description = desc)
  if (!is.null(min)) s$minimum <- min
  if (!is.null(max)) s$maximum <- max
  if (!is.null(dflt)) s$default <- dflt
  s
}
mcp_schema_bool <- function(desc, dflt = NULL) {
  s <- list(type = "boolean", description = desc)
  if (!is.null(dflt)) s$default <- dflt
  s
}
mcp_schema_str_array <- function(desc, items_enum = NULL) {
  it <- if (is.null(items_enum)) list(type = "string")
        else list(type = "string", enum = items_enum)
  list(anyOf = list(it, list(type = "array", items = it)), description = desc)
}
mcp_schema_num_array <- function(desc, min = NULL, max = NULL) {
  it <- list(type = "number")
  if (!is.null(min)) it$minimum <- min
  if (!is.null(max)) it$maximum <- max
  list(type = "array", items = it, description = desc)
}
mcp_schema_required <- function(props, required) {
  # jsonlite otherwise serializes an empty list as [], which is not a schema object.
  if (length(props) == 0L) props <- setNames(list(), character())
  list(type = "object", properties = props, required = required,
       additionalProperties = FALSE)
}

mcp_output_schema <- function() {
  list(type = "object", required = list("kind", "artifacts", "warnings", "metadata"),
    properties = list(kind = list(type = "string"), artifacts = list(type = "array"),
      warnings = list(type = "array"), metadata = list(type = "object"),
      data = list(type = "string"),
      code = list(type = "string"), message = list(type = "string")))
}
