# =============================================================================
# ggMod WebUI — UI definition (utilitarian console style, no decorations)
# =============================================================================

theme_select <- function(id, label, choices, selected) {
  selectInput(id, label, choices = choices, selected = selected,
              width = "100%")
}

pill_button <- function(id, label, state) {
  actionButton(id, label,
    class = paste("pill", if (isTRUE(state)) "on" else "off"),
    style = "padding: 2px 8px;")
}

mode_button <- function(id, label, active) {
  actionButton(id, label, class = paste("mode-btn", if (active) "active" else ""))
}

ui <- shiny::fluidPage(
  shiny::tags$head(
    shiny::tags$link(rel = "stylesheet", type = "text/css", href = "/assets/style.css"),
    shiny::tags$script(src = "/assets/app.js"),
    shiny::tags$style(HTML("
      .mode-btn { border:1px solid #000; background:#fff; color:#000;
                  margin-right:2px; padding:3px 10px; cursor:pointer; font-family:monospace; }
      .mode-btn.active { background:#000; color:#fff; }
      .pill { border:1px solid #555; background:#fff; color:#222;
              margin-right:4px; cursor:pointer; font-family:monospace; font-size:12px; }
      .pill.on  { background:#1a1a1a; color:#fff; }
      .pill.off { background:#eee; color:#999; }
    "))
  ),

  shiny::div(class = "topbar",
    shiny::span(class = "brand", "ggMod Workbench"),
    shiny::span(class = "sep", "|"),
    shiny::span(class = "field-label", "Mode:"),
    shiny::uiOutput("mode_buttons"),

    shiny::span(class = "sep", "|"),
    shiny::span(class = "field-label", "Region:"),
    shiny::textInput("region", NULL, value = DEFAULT_REGION,
                     width = "300px", placeholder = "chr:start-end"),

    shiny::actionButton("btn_step_back", "< Step", class = "top-btn"),
    shiny::actionButton("btn_zoom_out", "Zoom -", class = "top-btn"),
    shiny::actionButton("btn_zoom_in", "Zoom +", class = "top-btn"),
    shiny::actionButton("btn_step_fwd", "Step >", class = "top-btn"),

    shiny::span(class = "sep", "|"),
    shiny::actionButton("btn_execute", "EXECUTE (Ctrl+Enter)",
                        class = "top-btn execute"),
    shiny::actionButton("btn_reset", "RESET", class = "top-btn"),
    shiny::actionButton("btn_panel", "PANEL", class = "top-btn"),

    shiny::span(class = "sep", "|"),
    shiny::selectInput("export_format", NULL,
      choices = c("png", "pdf", "svg"), selected = "png", width = "70px"),
    shiny::downloadButton("btn_download", "EXPORT", class = "top-btn", icon = NULL)
  ),

  shiny::div(class = "app-root",
    shiny::div(class = "layout",
      shiny::div(class = "canvas-wrap",
        shiny::div(class = "pills-row", id = "pills-row",
          shiny::uiOutput("pills")),
        shiny::div(class = "banner", id = "banner",
          shiny::uiOutput("status_banner")),
        shiny::div(class = "msglog", id = "msglog",
          shiny::textOutput("run_msgs")),
        shiny::div(class = "canvas", id = "canvas-container",
          shiny::uiOutput("canvas_area")),
        shiny::div(class = "canvas-footer", id = "canvas-footer",
          shiny::uiOutput("footer_info"))
      ),
      shiny::div(class = "inspector", id = "inspector",
        shiny::uiOutput("inspector"))
    ),

    shiny::div(class = "console",
      shiny::div(class = "console-head",
        shiny::span(class = "brand", "R FUNCTION CONSOLE (live-synced, native ggMod calls)"),
        shiny::actionButton("btn_copy", "COPY R CODE", class = "top-btn")
      ),
      shiny::uiOutput("code_block")
    )
  )
)