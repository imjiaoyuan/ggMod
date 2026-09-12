#!/usr/bin/env Rscript
# =============================================================================
# ggMod WebUI — minimal engineering-console interface over the native ggMod API
#
#   Launch:  ggMod::run_webui()          (installed package; RStudio: Addins menu)
#   or:      Rscript inst/webui/app.R    (source checkout)
#   or from R: shiny::runApp("inst/webui", port = 8790)
#   or in RStudio: open ui.R / server.R and press Run App
#
# Fixed port 8790 by default; if it is already taken the next free port is used
# automatically. The app talks to the installed ggMod library in-process — no
# subprocesses, no CLI round-trips.
# =============================================================================

library(shiny)
library(DT)

# Locate the app directory across entry points:
#   Rscript app.R            -> commandArgs carries --file=
#   runApp()/RStudio Run App -> shiny sets the appDir option to the app dir
#   source()/RStudio Source  -> source() records the file in ofile
# getwd() is only a last resort (correct when the wd already is webui/).
run_by_runner <- FALSE
app_dir <- shiny::getShinyOption("appDir")
if (!is.null(app_dir)) {
  run_by_runner <- TRUE
} else {
  ofile <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(ofile)) {
    app_dir <- dirname(normalizePath(sub("^--file=", "", ofile[1])))
  } else {
    for (fr in sys.frames()) {
      if (!is.null(fr$ofile)) {
        app_dir <- dirname(normalizePath(fr$ofile))
        break
      }
    }
  }
}
if (is.null(app_dir)) app_dir <- getwd()
if (!file.exists(file.path(app_dir, "global.R")) ||
    !file.exists(file.path(app_dir, "server.R"))) {
  stop("Cannot locate the webui directory (looked in: ", app_dir,
       "). Run via Rscript webui/app.R or shiny::runApp('webui').")
}
app_dir <- normalizePath(app_dir)

# Note: shiny.maxRequestSize is set to Inf in global.R so the no-size-cap
# setting applies to every launch path - including run_webui()/shiny::runApp(),
# whose classic two-file loader never sources this file.

# Headless-safe: runApp() defaults to launching a browser in interactive
# sessions, and browseURL() aborts the whole app when the session has no
# browser configured (SSH console: options("browser") is "").
if (interactive() && is.null(getOption("shiny.launch.browser")) &&
    (is.null(getOption("browser")) || !nzchar(getOption("browser")))) {
  options(shiny.launch.browser = FALSE)
}

if (run_by_runner) {
  # An outer runner (RStudio Run App / a single-file-runApp) sourced this file
  # and is responsible for serving. Hand the app object back. Note: this branch
  # is only reached when the dir is served as a single-file app (no server.R);
  # the classic two-file path used by shiny::runApp("webui") ignores app.R and
  # serves www/ at the app root itself.
  source(file.path(app_dir, "global.R"), local = TRUE)
  source(file.path(app_dir, "ui.R"), local = TRUE)
  source(file.path(app_dir, "server.R"), local = TRUE)
  shiny::shinyApp(ui = ui, server = server)
} else {
  # Standalone launch (Rscript/source()): pick a free port and serve the app
  # through the standard directory loader (ui.R + server.R + global.R), which
  # is exactly how shiny::runApp("webui") dispatches it too.
  host <- Sys.getenv("GG_MOD_WEBUI_HOST", "127.0.0.1")
  port <- as.integer(Sys.getenv("GG_MOD_WEBUI_PORT", "8790"))

  port_free <- function(p) {
    con <- tryCatch({
      suppressWarnings(socketConnection("127.0.0.1", p, open = "r", timeout = 0.2))
      NULL
    }, error = function(e) TRUE)
    isTRUE(con)
  }

  try_port <- port
  if (!port_free(port)) {
    for (p in seq.int(port + 1L, port + 200L)) {
      if (port_free(p)) { try_port <- p; break }
    }
  }

  cat(sprintf(
    "\n  ggMod WebUI  ->  http://%s:%d\n  Using installed ggMod v%s (mode dispatch: %s)%s\n\n",
    if (host == "0.0.0.0") "localhost" else host, try_port,
    as.character(utils::packageVersion("ggMod")), "in-process native calls",
    if (try_port != port) sprintf("  (port %d in use - fell back to %d)", port, try_port) else ""
  ))

  shiny::runApp(app_dir, host = host, port = try_port, launch.browser = FALSE)
}
