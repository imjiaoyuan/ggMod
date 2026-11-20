test_that("background workers return reusable objects and can be cancelled", {
  skip_on_cran()
  skip_if_not_installed("processx")
  dir <- tempfile("mcp-job-test-")
  dir.create(dir)
  s <- list(dir = dir, counter = 0L)
  on.exit(mcp_stop_jobs(), add = TRUE)
  out <- mcp_call_tool("ggmod_submit_job", list(tool = "ggmod_api_smooth_np",
    arguments = list(x = as.list(1:10), window_len = 3, window = "flat")), s)
  expect_false(out$isError, info = out$structuredContent$message)
  id <- out$structuredContent$metadata$job_id
  deadline <- Sys.time() + 25
  repeat {
    status <- mcp_call_tool("ggmod_job_status", list(job_id = id), s)
    if (status$structuredContent$metadata$state != "running" || Sys.time() > deadline) break
    Sys.sleep(0.1)
  }
  md <- status$structuredContent$metadata
  expect_equal(md$state, "succeeded", info = paste(capture.output(str(md$result)), collapse = " "))
  expect_false(md$result$isError)
  handle <- md$result$structuredContent$metadata$handle
  expect_length(readRDS(mcp_object_entry(handle, s)$path), 10L)
  status2 <- mcp_call_tool("ggmod_job_status", list(job_id = id), s)
  expect_equal(status2$structuredContent$metadata$result, md$result)
  expect_true(mcp_call_tool("ggmod_job_status", list(job_id = id),
    list(dir = tempdir()))$isError)
  second <- mcp_call_tool("ggmod_submit_job", list(tool = "ggmod_capabilities",
    arguments = setNames(list(), character())), s)
  id2 <- second$structuredContent$metadata$job_id
  cancelled <- mcp_call_tool("ggmod_cancel_job", list(job_id = id2), s)
  expect_equal(cancelled$structuredContent$metadata$state, "cancelled",
    info = cancelled$structuredContent$message)
  expect_false(mcp_job_get(id2, s)$process$is_alive())
  expect_false(mcp_call_tool("ggmod_job_status", list(job_id = id2, release = TRUE), s)$isError)
  expect_error(mcp_job_get(id2, s), "unknown job")
})

test_that("job deadlines terminate workers and recursive jobs are rejected", {
  skip_on_cran()
  skip_if_not_installed("processx")
  dir <- tempfile("mcp-job-deadline-")
  dir.create(dir)
  s <- list(dir = dir)
  p <- processx::process$new(file.path(R.home("bin"), "Rscript"),
    c("-e", "Sys.sleep(60)"), stdout = "|", stderr = "|")
  on.exit(p$kill_tree(), add = TRUE)
  id <- basename(tempfile("job-test-"))
  job <- list2env(list(process = p, session = mcp_realpath(dir), dir = dir,
    started = Sys.time() - 10, timeout = 1, state = "running"), parent = emptyenv())
  assign(id, job, .mcp_jobs)
  out <- mcp_job_status(id, s)
  expect_equal(out$structuredContent$metadata$state, "timed_out")
  expect_false(p$is_alive())
  out <- mcp_call_tool("ggmod_submit_job", list(tool = "ggmod_submit_job",
    arguments = setNames(list(), character())), s)
  expect_equal(out$structuredContent$code, "INVALID_INPUT")
})
