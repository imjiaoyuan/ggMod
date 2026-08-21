#!/usr/bin/env Rscript
# =============================================================================
# ggMod WebUI — minimal engineering-console interface over the native ggMod API
#
#   Launch:  Rscript webui/app.R
#   or from R: shiny::runApp("webui", port = 8790)
#   or in RStudio: open this file (or ui.R/server.R) and press Run App
#
# Fixed port 8790 by default; if it is already taken, the next free port is
# used automatically. The app talks to the installed ggMod library in-process —
# no subprocesses, no CLI round-trips.
# =============================================================================

library(shiny)
library(DT)

# Locate the app directory across entry points:
#   Rscript app.R            -> commandArgs carries --file=
#   runApp()/RStudio Run App -> shiny sets the appDir option to the app dir
#   source()/RStudio Source  -> source() records the file in ofile
# getwd() is only a last resort (correct when the wd already is webui/).
# A non-NULL appDir also marks the "outer runner" mode: an enclosing
# runApp()/RStudio Run App is responsible for serving (it picks its own port
# and browser), so this file only hands back the app object.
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
if (!file.exists(file.path(app_dir, "global.R"))) {
  stop("Cannot locate the webui directory (looked in: ", app_dir,
       "). Run via Rscript webui/app.R, runApp('webui'), or open the file ",
       "in RStudio and press Run App.")
}
app_dir <- normalizePath(app_dir)

source(file.path(app_dir, "global.R"), local = TRUE)

# Serve the webui/www assets under /assets/ so the app works both from
# Rscript app.R and shiny::runApp("webui") without relying on app-dir detection.
shiny::addResourcePath("assets", file.path(app_dir, "www"))

source(file.path(app_dir, "ui.R"), local = TRUE)
source(file.path(app_dir, "server.R"), local = TRUE)

options(shiny.maxRequestSize = 200 * 1024^2)

# Headless-safe: runApp() defaults to launching a browser in interactive
# sessions, and browseURL() aborts the whole app when the session has no
# browser configured (SSH console: options("browser") is ""). Opt out only
# in that case — RStudio's viewer sets shiny.launch.browser and is untouched.
if (interactive() && !nzchar(getOption("browser") %||% "") &&
    is.null(getOption("shiny.launch.browser"))) {
  options(shiny.launch.browser = FALSE)
}

# Standalone launch (Rscript or source()): pick the port and serve. When an
# outer runner (runApp()/RStudio Run App) sourced this file, hand the app
# object back instead — the runner controls the port and the browser.
# (SHINY_PORT is still empty while app.R is being sourced, so the runner is
# detected via the appDir option, not the env var.)
if (!run_by_runner) {
  host <- Sys.getenv("GG_MOD_WEBUI_HOST", APP_HOST)
  port <- as.integer(Sys.getenv("GG_MOD_WEBUI_PORT", as.character(APP_PORT)))

  # If the preferred port is already taken, walk forward to the next free one
  # instead of crashing with "address already in use".
  port_free <- function(p) {
    # Probe with a raw socket: a refused connection means the port is free.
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

  shiny::runApp(list(ui = ui, server = server),
    host = host, port = try_port, launch.browser = FALSE)
} else {
  shiny::shinyApp(ui = ui, server = server)
}