# Optional isolated workers keep the stdio loop responsive during native work.
.mcp_jobs <- new.env(parent = emptyenv())

mcp_job_tools <- function() {
  list(
    list(name = "ggmod_submit_job", description = paste0(
      "Run any analysis tool in an isolated background R worker (requires processx). ",
      "Use for long BAM scans, genome-wide output or enrichment. Returns a job ID; ",
      "poll ggmod_job_status for state/results or cancel with ggmod_cancel_job. ",
      "Existing object handles are accepted; new result handles become available on polling."),
      inputSchema = mcp_schema_required(list(tool = mcp_schema_str("registered analysis tool name"),
        arguments = list(type = "object", description = "arguments of that analysis tool"),
        timeout_seconds = mcp_schema_int("worker wall-clock deadline", 1, 86400, 300)),
        list("tool", "arguments")),
      handler = mcp_job_submit),
    list(name = "ggmod_job_status", description = paste0(
      "Poll an analysis job. Returns running/succeeded/failed/cancelled/timed_out, ",
      "elapsed time and the complete tool result when finished. Polling enforces the deadline."),
      inputSchema = mcp_schema_required(list(job_id = mcp_schema_str("job ID"),
        release = mcp_schema_bool("forget a finished job; keep its artifacts", FALSE)),
        list("job_id")),
      handler = function(args, session) {
        out <- mcp_job_status(args$job_id, session)
        if (isTRUE(args$release)) {
          if (mcp_job_get(args$job_id, session)$process$is_alive())
            mcp_bad("cancel the running job before releasing it")
          rm(list = args$job_id, envir = .mcp_jobs)
        }
        out
      }),
    list(name = "ggmod_cancel_job",
      description = "Terminate an analysis worker and its subprocesses.",
      inputSchema = mcp_schema_required(list(job_id = mcp_schema_str("job ID")), list("job_id")),
      handler = function(args, session) {
        job <- mcp_job_get(args$job_id, session)
        if (job$process$is_alive()) {
          mcp_kill_worker(job$process)
          unlink(file.path(job$dir, "request.rds"))
          job$state <- "cancelled"
          job$finished <- Sys.time()
        }
        mcp_job_status(args$job_id, session)
      })
  )
}

mcp_job_get <- function(id, session) {
  if (!is.character(id) || length(id) != 1L || !exists(id, .mcp_jobs, inherits = FALSE))
    mcp_bad("unknown job ID")
  job <- get(id, .mcp_jobs, inherits = FALSE)
  if (!identical(job$session, mcp_realpath(session$dir)))
    mcp_denied("job belongs to another session")
  job
}

mcp_job_submit <- function(args, session) {
  if (!requireNamespace("processx", quietly = TRUE))
    mcp_unsupported("background jobs require the optional processx package")
  forbidden <- c("ggmod_submit_job", "ggmod_job_status", "ggmod_cancel_job", "ggmod_object_info")
  if (args$tool %in% forbidden) mcp_bad("job management tools cannot run as background jobs")
  defs <- mcp_registry()
  selected <- Filter(function(t) identical(t$name, args$tool), defs)
  if (!length(selected)) mcp_bad("unknown analysis tool")
  mcp_validate_schema(args$arguments, selected[[1]]$inputSchema)
  active <- vapply(as.list(.mcp_jobs), function(j) j$process$is_alive(), logical(1))
  if (sum(active) >= mcp_limits()$max_jobs) mcp_bad("background worker limit reached")
  if (length(ls(.mcp_jobs)) >= 64L) mcp_bad("job history limit reached; release finished jobs")
  id <- basename(tempfile("job-"))
  dir <- mcp_check_output_dir(file.path(session$dir, id), create = TRUE)
  entries <- as.list(.mcp_object_registry)
  entries <- Filter(function(e) identical(e$session, mcp_realpath(session$dir)), entries)
  entries <- lapply(entries, function(e) { e$session <- mcp_realpath(dir); e })
  request <- file.path(dir, "request.rds")
  saveRDS(list(tool = args$tool, arguments = args$arguments, objects = entries,
    dir = dir), request)
  Sys.chmod(request, "0600")
  proc <- processx::process$new(file.path(R.home("bin"), "Rscript"),
    c("--vanilla", "-e", "ggMod:::mcp_job_worker(commandArgs(TRUE)[1])", request),
    stdout = file.path(dir, "stdout.log"), stderr = file.path(dir, "stderr.log"),
    env = c("current", R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep)),
    cleanup = TRUE, cleanup_tree = TRUE)
  job <- list2env(list(process = proc, session = mcp_realpath(session$dir), dir = dir,
    state = "running", started = Sys.time(), imported = FALSE,
    timeout = args$timeout_seconds %||% mcp_limits()$timeout_seconds), parent = emptyenv())
  assign(id, job, .mcp_jobs)
  mcp_job_status(id, session)
}

mcp_job_status <- function(id, session) {
  job <- mcp_job_get(id, session)
  elapsed <- as.numeric(difftime(Sys.time(), job$started, units = "secs"))
  if (job$process$is_alive() && elapsed > job$timeout) {
    mcp_kill_worker(job$process)
    unlink(file.path(job$dir, "request.rds"))
    job$state <- "timed_out"
    job$finished <- Sys.time()
  }
  result <- NULL
  if (!job$process$is_alive() && job$state %in% c("running", "succeeded", "failed")) {
    path <- file.path(job$dir, "result.rds")
    if (file.exists(path)) {
      payload <- readRDS(mcp_check_input_path(path, "job result"))
      result <- payload$result
      job$state <- if (isTRUE(result$isError)) "failed" else "succeeded"
      if (!job$imported) {
        for (handle in names(payload$objects)) {
          e <- payload$objects[[handle]]
          e$session <- job$session
          assign(handle, e, .mcp_object_registry)
        }
        job$imported <- TRUE
      }
    } else {
      job$state <- "failed"
      result <- mcp_result_error("WORKER_FAILED", paste0("worker exited with status ",
        job$process$get_exit_status(), "; diagnostics: ", file.path(job$dir, "stderr.log")))
    }
    if (is.null(job$finished)) job$finished <- Sys.time()
  }
  if (!is.null(job$finished))
    elapsed <- as.numeric(difftime(job$finished, job$started, units = "secs"))
  metadata <- list(job_id = id, state = job$state, elapsed_seconds = elapsed,
    timeout_seconds = job$timeout, result = result)
  mcp_result_ok(list(mcp_text_content(paste(id, job$state))),
    mcp_manifest("job", paste(id, job$state), metadata = metadata))
}

mcp_job_worker <- function(request) {
  # Entry point is private and invoked only with the server-created request file.
  payload <- readRDS(request)
  on.exit(unlink(request), add = TRUE)
  list2env(payload$objects, envir = .mcp_object_registry)
  session <- list2env(list(dir = payload$dir, counter = 0L), parent = emptyenv())
  options(device = function(...) grDevices::pdf(file = NULL))
  result <- mcp_call_tool(payload$tool, payload$arguments, session)
  original <- names(payload$objects)
  objects <- as.list(.mcp_object_registry)
  objects <- objects[setdiff(names(objects), original)]
  tmp <- file.path(payload$dir, "result.rds.part")
  saveRDS(list(result = result, objects = objects), tmp)
  Sys.chmod(tmp, "0600")
  if (!file.rename(tmp, file.path(payload$dir, "result.rds"))) stop("cannot publish job result")
  invisible(NULL)
}

mcp_stop_jobs <- function() {
  for (job in as.list(.mcp_jobs)) {
    if (job$process$is_alive()) mcp_kill_worker(job$process)
    unlink(file.path(job$dir, "request.rds"))
  }
  invisible(NULL)
}

mcp_kill_worker <- function(process) {
  # Children can exit between process-tree enumeration and signalling. That
  # race must not turn an already successful cancellation into a tool error.
  tryCatch(process$kill_tree(), error = function(e) {
    if (process$is_alive()) process$kill()
  })
  process$wait(5000)
  if (process$is_alive()) mcp_bad("worker did not terminate")
  invisible(NULL)
}
