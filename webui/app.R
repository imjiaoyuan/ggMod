#!/usr/bin/env Rscript
# =============================================================================
# ggMod WebUI — minimal engineering-console interface over the native ggMod API
#
#   Launch:  Rscript webui/app.R
#   or from R: shiny::runApp("webui", port = 8790)
#
# Fixed port 8790 by default; if it is already taken, the next free port is
# used automatically. The app talks to the installed ggMod library in-process —
# no subprocesses, no CLI round-trips.
# =============================================================================

library(shiny)
library(DT)

args <- commandArgs(FALSE)
file_flag <- grep("^--file=", args, value = TRUE)
app_dir <- if (length(file_flag)) {
  dirname(normalizePath(sub("^--file=", "", file_flag[1])))
} else {
  getwd()
}

source(file.path(app_dir, "global.R"), local = TRUE)

# Serve the webui/www assets under /assets/ so the app works both from
# Rscript app.R and shiny::runApp("webui") without relying on app-dir detection.
shiny::addResourcePath("assets", file.path(app_dir, "www"))

source(file.path(app_dir, "ui.R"), local = TRUE)
source(file.path(app_dir, "server.R"), local = TRUE)

options(shiny.maxRequestSize = 200 * 1024^2)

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