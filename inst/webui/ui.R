# =============================================================================
# ggMod WebUI — UI definition (genome-browser workbench layout)
# =============================================================================
# Theme select / fieldset / icon helpers live in global.R (shared by ui.R and
# server.R) — see the comment there for why they must not be defined here.
#
# Frame (one 100vh flex column, panels scroll internally):
#   navbar   : brand | mode tabs | Examples/Session/Settings | Export
#   toolbar  : View by Region/Gene | region + nav buttons | gene search + Go
#   layout   : left panel (DATA & TRACKS) | canvas + console | right column
#              (TRACK INSPECTOR card + FIGURE SETTINGS card); the console
#              (R Code / Logs / Data Summary) sits under the canvas, inside
#              the center column, and collapses to its tab strip

# Inline SVG icon helper (stroke icons, feather-style)
ic_svg <- function(..., size = 15, fill = "none") {
  shiny::tags$svg(viewbox = "0 0 24 24", width = size, height = size,
    fill = fill, stroke = "currentColor", `stroke-width` = "2",
    `stroke-linecap` = "round", `stroke-linejoin` = "round", ...)
}

ic_logo <- function() {
  shiny::tags$svg(viewbox = "0 0 24 24", width = 26, height = 26,
    fill = "none", stroke = "#2f7ce8", `stroke-width` = "2",
    `stroke-linecap` = "round",
    shiny::tags$path(d = "M8 2c0 5 8 7 8 12s-8 5-8 8"),
    shiny::tags$path(d = "M16 2c0 5-8 7-8 12s8 5 8 8"),
    shiny::tags$path(d = "M9.5 7h5"),
    shiny::tags$path(d = "M9.5 17h5"))
}

ic_skip_back <- function() shiny::tagList(
  shiny::tags$path(d = "M6 5h2v14H6z", fill = "currentColor", stroke = "none"),
  shiny::tags$path(d = "M20 5l-10 7 10 7z", fill = "currentColor", stroke = "none"))
ic_skip_fwd <- function() shiny::tagList(
  shiny::tags$path(d = "M16 5h2v14h-2z", fill = "currentColor", stroke = "none"),
  shiny::tags$path(d = "M4 5l10 7-10 7z", fill = "currentColor", stroke = "none"))
ic_chev_l <- function() shiny::tags$path(d = "M15 6l-6 6 6 6")
ic_chev_r <- function() shiny::tags$path(d = "M9 6l6 6-6 6")
ic_zoom_in <- function() shiny::tagList(
  shiny::tags$circle(cx = "11", cy = "11", r = "7"),
  shiny::tags$path(d = "M21 21l-4.3-4.3"), shiny::tags$path(d = "M8 11h6"),
  shiny::tags$path(d = "M11 8v6"))
ic_zoom_out <- function() shiny::tagList(
  shiny::tags$circle(cx = "11", cy = "11", r = "7"),
  shiny::tags$path(d = "M21 21l-4.3-4.3"), shiny::tags$path(d = "M8 11h6"))
ic_case <- function() shiny::tagList(
  shiny::tags$rect(x = "3", y = "7", width = "18", height = "13", rx = "2"),
  shiny::tags$path(d = "M8 7V5a2 2 0 0 1 2-2h4a2 2 0 0 1 2 2v2"))
ic_clock <- function() shiny::tagList(
  shiny::tags$circle(cx = "12", cy = "12", r = "9"),
  shiny::tags$path(d = "M12 7v5l3 3"))
ic_gear <- function() shiny::tagList(
  shiny::tags$circle(cx = "12", cy = "12", r = "3"),
  shiny::tags$path(d = "M19.4 15a1.65 1.65 0 0 0 .33 1.82l.06.06a2 2 0 0 1 0 2.83 2 2 0 0 1-2.83 0l-.06-.06a1.65 1.65 0 0 0-1.82-.33 1.65 1.65 0 0 0-1 1.51V21a2 2 0 0 1-2 2 2 2 0 0 1-2-2v-.09A1.65 1.65 0 0 0 9 19.4a1.65 1.65 0 0 0-1.82.33l-.06.06a2 2 0 0 1-2.83 0 2 2 0 0 1 0-2.83l.06-.06a1.65 1.65 0 0 0 .33-1.82 1.65 1.65 0 0 0-1.51-1H3a2 2 0 0 1-2-2 2 2 0 0 1 2-2h.09A1.65 1.65 0 0 0 4.6 9a1.65 1.65 0 0 0-.33-1.82l-.06-.06a2 2 0 0 1 0-2.83 2 2 0 0 1 2.83 0l.06.06a1.65 1.65 0 0 0 1.82.33H9a1.65 1.65 0 0 0 1-1.51V3a2 2 0 0 1 2-2 2 2 0 0 1 2 2v.09a1.65 1.65 0 0 0 1 1.51 1.65 1.65 0 0 0 1.82-.33l.06-.06a2 2 0 0 1 2.83 0 2 2 0 0 1 0 2.83l-.06.06a1.65 1.65 0 0 0-.33 1.82V9a1.65 1.65 0 0 0 1.51 1H21a2 2 0 0 1 2 2 2 2 0 0 1-2 2h-.09a1.65 1.65 0 0 0-1.51 1z"))
ic_dl <- function() shiny::tags$path(d = "M21 15v4a2 2 0 0 1-2 2H5a2 2 0 0 1-2-2v-4M7 10l5 5 5-5M12 15V3")
ic_copy <- function() shiny::tagList(
  shiny::tags$rect(x = "9", y = "9", width = "12", height = "12", rx = "2"),
  shiny::tags$path(d = "M5 15H4a2 2 0 0 1-2-2V4a2 2 0 0 1 2-2h9a2 2 0 0 1 2 2v1"))
ic_script <- function() shiny::tagList(
  shiny::tags$path(d = "M14 2H6a2 2 0 0 0-2 2v16a2 2 0 0 0 2 2h12a2 2 0 0 0 2-2V8z"),
  shiny::tags$path(d = "M14 2v6h6M9 13l-2 2 2 2M15 13l2 2-2 2"))

ui <- shiny::fluidPage(
  title = "ggMod WebUI",
  shiny::tags$head(
    shiny::tags$link(rel = "stylesheet", type = "text/css", href = "style.css?v=15"),
    shiny::tags$script(src = "app.js?v=14"),
    shiny::tags$link(rel = "icon",
      href = "data:image/svg+xml,%3Csvg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 24 24'%3E%3Ctext y='20' font-size='20'%3E%F0%9F%A7%AC%3C/text%3E%3C/svg%3E")
  ),

  shiny::div(class = "app-root",

    # ================= navbar =================
    shiny::div(class = "navbar",
      shiny::div(class = "brand",
        ic_logo(),
        shiny::div(class = "brand-text",
          shiny::div(class = "brand-name", "ggMod"),
          shiny::div(class = "brand-sub",
            shiny::tagList("Genome Visualization for Epigenomics",
              shiny::tags$span(class = "brand-ver",
                title = "Installed ggMod version",
                paste0("v", APP_VERSION)))))),
      shiny::div(class = "nav-tabs",
        shiny::uiOutput("nav_tabs")),
      shiny::div(class = "nav-actions",
        shiny::actionButton("btn_help", "Help",
                            class = "nav-ghost", title = "Quick guide"),
        shiny::actionButton("btn_examples", shiny::tagList(ic_svg(ic_case(), 14), "Examples"),
                            class = "nav-ghost", title = "Load an example configuration"),
        shiny::actionButton("btn_session", shiny::tagList(ic_svg(ic_clock(), 14), "Session"),
                            class = "nav-ghost", title = "Session info"),
        shiny::actionButton("btn_settings", shiny::tagList(ic_svg(ic_gear(), 14), "Settings"),
                            class = "nav-ghost", title = "Cache / reset settings"),
        shiny::div(class = "export-wrap",
          shiny::downloadButton("btn_download",
            shiny::tagList(ic_svg(ic_dl(), 14), "Export"), class = "btn-primary btn-export"),
          shiny::div(class = "export-dd",
            shiny::selectInput("export_format", NULL, c("png", "pdf", "svg"),
                               selected = "png", width = "66px"))))
    ),

    # ================= toolbar =================
    shiny::div(class = "toolbar",
      shiny::div(class = "tb-viewby",
        shiny::tags$span(class = "tb-label", "View by"),
        shiny::radioButtons("viewby", NULL, c("Region", "Gene"),
                            selected = "Region", inline = TRUE)),
      shiny::div(class = "tb-group tb-region",
        shiny::textInput("region", NULL, value = DEFAULT_REGION,
                         width = "220px", placeholder = "chr:start-end"),
        shiny::div(class = "tb-build", title = "Reference genome build",
          shiny::selectInput("genome_build", NULL, choices = NULL,
                             width = "128px"))),
      shiny::div(class = "tb-nav",
        shiny::actionButton("btn_step_back", ic_svg(ic_skip_back()), class = "icon-btn",
                            title = "Step back (half window)"),
        shiny::actionButton("btn_zoom_in", ic_svg(ic_chev_l()), class = "icon-btn",
                            title = "Zoom in"),
        shiny::actionButton("btn_zoom_out", ic_svg(ic_chev_r()), class = "icon-btn",
                            title = "Zoom out"),
        shiny::actionButton("btn_step_fwd", ic_svg(ic_skip_fwd()), class = "icon-btn",
                            title = "Step forward (half window)"),
        shiny::actionButton("btn_zoom_in2", ic_svg(ic_zoom_in()), class = "icon-btn",
                            title = "Zoom in (centered)"),
        shiny::actionButton("btn_zoom_out2", ic_svg(ic_zoom_out()), class = "icon-btn",
                            title = "Zoom out (centered)")),
      shiny::div(class = "tb-span",
        shiny::selectInput("zoom_span", NULL,
          c("5 kb", "10 kb", "20 kb", "50 kb", "100 kb", "500 kb", "1 Mb"),
          selected = "50 kb", width = "86px")),
      shiny::div(class = "tb-sep"),
      shiny::div(class = "tb-gene",
        shiny::tags$span(class = "tb-label", "Gene"),
        shiny::textInput("gene_search", NULL, value = "", width = "130px",
                         placeholder = "gene name"),
        shiny::div(class = "tb-kb",
          shiny::tags$span(class = "tb-mini", "Upstream"),
          shiny::selectInput("gene_up", NULL,
            c("1 kb", "2 kb", "5 kb", "10 kb", "20 kb"), selected = "2 kb", width = "78px")),
        shiny::div(class = "tb-kb",
          shiny::tags$span(class = "tb-mini", "Downstream"),
          shiny::selectInput("gene_dn", NULL,
            c("1 kb", "2 kb", "5 kb", "10 kb", "20 kb"), selected = "2 kb", width = "78px"))),
      shiny::actionButton("btn_go", "Go", class = "btn-primary btn-go",
                          title = "Jump / execute (Ctrl+Enter)"),
      shiny::tags$span(class = "tb-spacer"),
      shiny::actionButton("btn_reset", "Reset", class = "nav-ghost", title = "Reset current mode")
    ),

    # ================= main layout =================
    shiny::div(class = "layout",

      # ---- left panel: data & tracks ----
      shiny::div(class = "leftpanel",
        shiny::div(class = "panel-title", "Data & Tracks"),
        # "Add data" is a menu of what you can add (the mockups' ask) rather
        # than a row of always-present track groups: pick a type and only then
        # does that group appear in the list below.
        shiny::div(class = "adddata-wrap",
          shiny::tags$button(type = "button", id = "btn_adddata",
            class = "btn-adddata", `aria-haspopup` = "true",
            shiny::tagList("+ Add Data", shiny::tags$span(class = "caret"))),
          shiny::div(class = "adddata-menu", id = "adddata_menu",
            shiny::tags$button(type = "button", class = "adddata-item",
              `data-add` = "bw_files",
              shiny::tagList(shiny::tags$b("BigWig track"),
                             shiny::tags$span("signal / coverage .bw"))),
            shiny::tags$button(type = "button", class = "adddata-item",
              `data-add` = "bam_files",
              shiny::tagList(shiny::tags$b("BAM reads"),
                             shiny::tags$span("per-read methylation calls"))),
            shiny::tags$button(type = "button", class = "adddata-item",
              `data-add` = "annot",
              shiny::tagList(shiny::tags$b("Genome annotation"),
                             shiny::tags$span("built-in download or custom GTF"))),
            shiny::tags$button(type = "button", class = "adddata-item",
              `data-add` = "bw_bed_files",
              shiny::tagList(shiny::tags$b("BED regions"),
                             shiny::tags$span("enhancers, promoters, intervals"))),
            shiny::tags$button(type = "button", class = "adddata-item",
              `data-add` = "bw_link_files",
              shiny::tagList(shiny::tags$b("Links"),
                             shiny::tags$span("chromatin loops / arcs"))),
            shiny::tags$button(type = "button", class = "adddata-item",
              `data-add` = "motif",
              shiny::tagList(shiny::tags$b("Motif / reference"),
                             shiny::tags$span("FASTA + motif filter"))),
            shiny::tags$button(type = "button", class = "adddata-item",
              `data-add` = "bw_ht_matrix",
              shiny::tagList(shiny::tags$b("Heatmap matrix"),
                             shiny::tags$span("side expression / modification matrix"))),
            shiny::tags$button(type = "button", class = "adddata-item",
              `data-add` = "cytoband",
              shiny::tagList(shiny::tags$b("Chromosome ideogram"),
                             shiny::tags$span("cytoband axis strip"))))),
        shiny::uiOutput("tracks_panel"),
        shiny::div(class = "panel-title", "Track order"),
        shiny::tags$div(class = "order-hint", "drag to reorder (applies to file order)"),
        shiny::uiOutput("track_order")
      ),

      # ---- center column: canvas card + console card (mockup layout) ----
      shiny::div(class = "centercolumn",
        shiny::div(class = "center",
          shiny::div(class = "canvas-topbar",
            shiny::uiOutput("canvas_topbar")),
          shiny::div(class = "banner", id = "banner",
            shiny::uiOutput("status_banner")),
          shiny::div(class = "canvas", id = "canvas-container",
            shiny::uiOutput("canvas_area")),
          shiny::div(class = "canvas-footer", id = "canvas-footer",
            shiny::uiOutput("footer_info"))),
        # console sits under the canvas, canvas width (mockup); collapses to
        # its tab strip via #console_collapse
        shiny::div(class = "console", id = "console",
          shiny::div(class = "console-tabs",
            shiny::tags$button(class = "ctab active", `data-pane` = "code",
              shiny::tagList(ic_svg(ic_script(), 13), "R Code")),
            shiny::tags$button(class = "ctab", `data-pane` = "logs", "Logs"),
            shiny::tags$button(class = "ctab", `data-pane` = "summary", "Data Summary"),
            shiny::div(class = "console-actions",
              shiny::tags$button(id = "console_collapse", class = "icon-btn",
                                 title = "Collapse / expand console", "\u2304"),
              shiny::actionButton("btn_copy",
                                  shiny::tagList(ic_svg(ic_copy(), 13),
                                                 shiny::tags$span(class = "btn-label", "Copy")),
                                  class = "nav-ghost", title = "Copy R code to clipboard"),
              shiny::downloadButton("btn_dl_script",
                shiny::tagList(ic_svg(ic_script(), 13), "Download script"),
                class = "nav-ghost", title = "Save the R code as a .R script"))),
          shiny::div(class = "cpane active", id = "pane_code",
            shiny::uiOutput("code_block")),
          shiny::div(class = "cpane", id = "pane_logs",
            shiny::uiOutput("log_pane")),
          shiny::div(class = "cpane", id = "pane_summary",
            shiny::uiOutput("summary_pane"))
        )
      ),
      # ---- right column: inspector + figure settings ----
      shiny::div(class = "rightcol",
        shiny::div(class = "card inspector-card",
          shiny::div(class = "card-head",
            shiny::tags$span(class = "card-title", "Track Inspector"),
            shiny::tags$button(id = "inspector_close", class = "card-x",
              title = "Hide panel", "\u00d7")),
          # The tab strip is rendered with the panes: track modes raise one tab
          # per data file (Global + one tab per bigWig), so its length is not
          # known until the file list is.
          shiny::uiOutput("inspector")
        ),
        shiny::div(class = "card figset-card",
          shiny::div(class = "card-head",
            shiny::tags$span(class = "card-title", "Figure Settings"),
            shiny::tags$span(class = "card-note", "export & render")),
          shiny::div(class = "figset",
            shiny::div(class = "fs-row",
              shiny::tags$label("Width"),
              shiny::numericInput("fig_w", NULL, 12, min = 2, max = 60, step = 1,
                                  width = "76px"),
              shiny::tags$span(class = "unit", "inch")),
            shiny::div(class = "fs-row",
              shiny::tags$label("Height"),
              shiny::numericInput("fig_h", NULL, 6, min = 2, max = 60, step = 1,
                                  width = "76px"),
              shiny::tags$span(class = "unit", "inch")),
            shiny::div(class = "fs-row",
              shiny::tags$label("DPI"),
              shiny::numericInput("fig_dpi", NULL, 300, min = 72, max = 600, step = 36,
                                  width = "76px"),
              shiny::tags$span(class = "unit", "png")),
            shiny::div(class = "fs-row",
              shiny::tags$label("Background"),
              shiny::selectInput("fig_bg", NULL, c("white", "transparent"),
                                 selected = "white", width = "90px")))
        )
      )
    )
  )
)
