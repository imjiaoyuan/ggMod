testthat::skip_if_not_installed("shiny")

# Evaluate the webui server body the way Shiny does when a session starts:
# OUTSIDE any reactive consumer, then run the onFlushed callbacks the way the
# client's first flush does.
#
# testServer() deliberately cannot stand in for this: it evaluates the body
# inside a reactive domain, which masks reads of a reactive value at server-init
# time. That masked precisely the bug this guards against — a bare state$s read
# in refresh_genome_choices() aborted every session at startup, so the app
# listened on the port but never came up. `runApp()` without a browser is no
# help either, since it never creates a session at all.
run_webui_server_body <- function() {
  # The app ships inside the package (inst/webui in a source checkout,
  # <lib>/ggMod/webui once installed — R CMD check strips inst/).
  # system.file() resolves both, whichever copy of the package is loaded
  # (load_all() points it at the source tree). Walking relative paths from
  # the test file instead hardcodes one layout and fails in the other.
  app_dir <- system.file("webui", package = "ggMod")
  if (!nzchar(app_dir))
    skip("installed ggMod has no webui directory")
  old_wd <- setwd(app_dir)
  old_root <- Sys.getenv("GG_MOD_WEBUI_WD", unset = NA_character_)
  # keep the app's output/ dirs out of the package source tree
  Sys.setenv(GG_MOD_WEBUI_WD = tempfile("ggmod_webui_wd_"))
  on.exit({
    setwd(old_wd)
    if (is.na(old_root)) Sys.unsetenv("GG_MOD_WEBUI_WD")
    else Sys.setenv(GG_MOD_WEBUI_WD = old_root)
  }, add = TRUE)

  local({
    source("global.R", local = TRUE)
    source("server.R", local = TRUE)
    session <- shiny::MockShinySession$new()
    server(session$input, session$output, session)
    session$flushReact()
  })
}

test_that("the webui server body starts outside a reactive consumer", {
  expect_no_error(run_webui_server_body())
})

test_that("locus genomic bin size survives defaults and code generation", {
  env <- new.env(parent = globalenv())
  sys.source(system.file("webui", "global.R", package = "ggMod"), envir = env)
  state <- env$default_state()$locus
  expect_equal(state$smooth_bin_size, 1L)
  state$region <- "chr1:1000-2000"
  state$bam_files <- "sample.bam"
  state$smooth_bin_size <- 200L
  code <- env$build_locus_code(state)
  expect_match(code, "smooth_bin_size = 200", fixed = TRUE)
  expect_error(parse(text = code), NA)
})
