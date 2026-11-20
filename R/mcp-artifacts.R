# MCP artifact layer: per-process session directory, plot/table/markdown
# artifacts and the uniform manifest every tool returns. Nothing large is
# inlined into JSON - tables carry a preview plus a TSV path, plots carry a
# PNG/PDF path (and the image bytes when small), text carries a bounded
# excerpt plus a file.

# Session state created once per server process
mcp_new_session <- function() {
  root <- Sys.getenv("GG_MOD_MCP_ARTIFACT_DIR", "")
  if (nzchar(root)) {
    dir <- mcp_check_output_dir(root, create = TRUE)
  } else {
    # The plan's default: output/mcp/<timestamp>-<pid>/ under the working
    # directory, so artifacts survive the R process and agents can reopen
    # them across restarts. Read-only or non-writable cwd falls back to
    # tempdir (with a warning) instead of refusing to start.
    roots <- mcp_roots()
    base <- if (is.null(roots)) file.path("output", "mcp") else
      file.path(roots[[1]], "output", "mcp")
    base <- mcp_check_output_path(base, overwrite = TRUE)
    if (dir.exists(base) || dir.create(base, recursive = TRUE,
                                       showWarnings = FALSE)) {
      cand <- file.path(base, paste0(format(Sys.time(), "%Y%m%d-%H%M%S"),
                                    "-", Sys.getpid()))
      if (dir.create(cand, showWarnings = FALSE)) dir <- mcp_realpath(cand)
    }
    if (!exists("dir", inherits = FALSE) || !dir.exists(dir)) {
      if (!is.null(roots)) mcp_bad("cannot create artifacts inside GG_MOD_MCP_ROOTS")
      dir <- file.path(tempdir(), "ggmod-mcp",
                       paste0(format(Sys.time(), "%Y%m%d-%H%M%S"), "-",
                              Sys.getpid()))
      dir.create(dir, recursive = TRUE, showWarnings = FALSE)
      dir <- mcp_realpath(dir)
      mcp_log("warning: cannot create output/mcp under the working ",
              "directory; artifacts go to a temp dir that may be cleaned ",
              "up: ", dir)
    }
  }
  mcp_log("artifact session dir: ", dir)
  list2env(list(dir = dir, initialized = FALSE, counter = 0L, t0 = Sys.time()),
    parent = emptyenv())
}

mcp_check_output_dir <- function(path, create = FALSE) {
  if (!mcp_path_allowed_chars(path))
    mcp_denied(paste0("artifact directory path contains rejected characters: ", path))
  rp <- mcp_check_output_path(path, overwrite = TRUE)
  if (!dir.exists(rp)) {
    if (!create) mcp_missing(paste0("artifact directory not found: ", path))
    if (!dir.create(rp, recursive = TRUE, showWarnings = FALSE))
      mcp_bad(paste0("cannot create artifact directory: ", path))
  }
  rp <- mcp_realpath(path)
  if (!mcp_within_roots(rp))
    mcp_denied(paste0("artifact directory is outside the allowed roots (GG_MOD_MCP_ROOTS): ", rp))
  rp
}

mcp_next_path <- function(session, stem, ext) {
  # Never reuse a name: an explicit GG_MOD_MCP_ARTIFACT_DIR shared by two
  # server processes (a client restart, the pipe tests) restarts the counter
  # at 1, and overwriting the previous run's plot/table/`.modcalls` dir would
  # silently invalidate a path the agent is still holding.
  stem <- gsub("[^[:alnum:]_.-]", "_", basename(stem))
  repeat {
    session$counter <- session$counter + 1L
    path <- file.path(session$dir, sprintf("%s-%02d.%s", stem, session$counter, ext))
    if (!file.exists(path) && !dir.exists(path)) break
  }
  mcp_check_output_path(path)
}

mcp_public_path <- function(session, path) {
  # artifacts already live in the session dir; keep absolute
  path
}

# Manifest skeleton: kind + data + artifacts + warnings + metadata
mcp_manifest <- function(kind, data = NULL, artifacts = list(),
                         warnings = character(0), metadata = NULL) {
  list(kind = kind,
       data = if (is.null(data)) "" else data,
       artifacts = artifacts,
       # as.list keeps JSON array semantics: auto_unbox would collapse a
       # length-1 atomic vector into a bare string
       warnings = as.list(as.character(warnings)),
       metadata = if (is.null(metadata)) setNames(list(), character()) else metadata)
}

mcp_artifact_entry <- function(path, label, media_type = NULL) {
  if (is.null(media_type)) {
    media_type <- switch(tolower(tools::file_ext(path)),
      png = "image/png", pdf = "application/pdf", svg = "image/svg+xml",
      tsv = "text/tab-separated-values", csv = "text/csv",
      md = "text/markdown", txt = "text/plain", "application/octet-stream")
  }
  size <- suppressWarnings(file.size(path))
  if (!is.na(size) && !dir.exists(path) && size > mcp_limits()$max_artifact_bytes)
    mcp_bad("artifact exceeds max_artifact_bytes")
  if (is.na(size)) {
    warning("cannot stat artifact ", path, call. = FALSE)
    size <- 0
  }
  list(path = path, mediaType = media_type, label = label, sizeBytes = size)
}

# Save a ggplot via save_plot() semantics (width/height attributes) and
# register it. Embeds the image inline when under the embed cap.
mcp_save_plot_artifact <- function(session, plot, stem, format = "png",
                                   label = NULL, embed = TRUE) {
  path <- mcp_next_path(session, stem, format)
  save_plot(plot, path)
  entry <- mcp_artifact_entry(path, label %||% stem)
  content <- list(mcp_text_content(paste0("plot saved: ", path)))
  if (embed && format == "png") {
    # PNGs under 5 MiB travel inline so the agent sees the figure without a
    # second round-trip; larger ones stay path-only
    sz <- suppressWarnings(file.size(path))
    if (is.na(sz)) {
      warning("cannot stat artifact ", path, call. = FALSE)
      sz <- 0
    }
    if (!is.na(sz) && sz > 0 && sz <= 5 * 1024 * 1024)
      content <- list(content[[1]], mcp_image_content(path))
  }
  list(entry = entry, content = content,
       dims = c(width = attr(plot, "width") %||% NA_real_,
                height = attr(plot, "height") %||% NA_real_))
}

# Write a data.frame as TSV artifact; returns entry + preview rows
mcp_save_table_artifact <- function(session, df, stem, label = NULL,
                                    max_rows = NULL) {
  lim <- mcp_limits()
  max_rows <- max_rows %||% lim$max_table_rows
  # Bound only the inline preview. The downloadable artifact is always complete.
  out_rows <- df
  truncated <- FALSE
  path <- mcp_next_path(session, stem, "tsv")
  utils::write.table(out_rows, path, sep = "\t", quote = FALSE, row.names = FALSE,
                     na = "")
  preview_df <- utils::head(df, min(max_rows, nrow(out_rows)))
  preview <- mcp_df_preview(preview_df, max_rows = max_rows)
  preview$n_rows_total <- nrow(df)
  list(entry = mcp_artifact_entry(path, label %||% stem),
       preview = preview,
       n_rows = nrow(df), n_cols = ncol(df),
       preview_rows = length(preview$rows), truncated = truncated)
}

# Compact data.frame preview for the manifest: columns + first rows as an
# array of row objects (JSON-friendly via jsonlite auto_unbox at encode time)
mcp_df_preview <- function(df, max_rows = 20L, max_cols = 40L) {
  if (nrow(df) == 0L || ncol(df) == 0L)
    return(list(columns = as.character(names(df)), rows = list(), n_rows_total = nrow(df)))
  df <- df[, seq_len(min(ncol(df), max_cols)), drop = FALSE]
  df <- utils::head(df, max_rows)
  rows <- lapply(seq_len(nrow(df)), function(i) lapply(as.list(df[i, ]), function(x) {
    if (is.character(x)) substr(x, 1L, 2000L) else x
  }))
  list(columns = as.character(names(df)), rows = rows, n_rows_total = nrow(df))
}

# Bounded text artifact (markdown plans, interpretations)
mcp_save_text_artifact <- function(session, text, stem, ext = "md",
                                   label = NULL) {
  path <- mcp_next_path(session, stem, ext)
  writeLines(enc2utf8(as.character(text)), path, useBytes = TRUE)
  lim <- mcp_limits()
  inline <- if (nchar(text) <= lim$max_text_chars) text
            else paste0(substr(text, 1L, lim$max_text_chars),
                        "\n... [truncated; full text in artifact]")
  list(entry = mcp_artifact_entry(path, label %||% stem), inline = inline)
}
