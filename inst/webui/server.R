# =============================================================================
# ggMod WebUI — server logic
#
# State model
# -----------
#   state$mode     : "locus" | "bigwig" | "circos" | "qc" | "enrich"
#   state$s        : per-mode config fallback (survives input element
#                    re-renders on mode switch; track toggles + off-lists and
#                    file order live here)
#   state$cfg      : fully merged config for the CURRENT execution
#   state$plot     : last run_mode() result (object kept in memory, never
#                    re-read from disk for aesthetic-only changes)
#   state$bump     : reactive counter — every execution trigger increments it
#   state$ui_token : bumped on mode switch / reset / reorder so the left panel
#                    re-renders with fresh checkbox values (deliberately NOT
#                    bumped by toggle clicks — that would fight the browser)
# ---------------------------------------------------------------------------

# Section heading inside an inspector pane (light style, no box border)
fieldset <- function(title, ...) {
  shiny::div(shiny::div(class = "isec-title", title), ...)
}

inp_label <- function(txt) shiny::tags$label(class = "inp-label", txt)

# One inspector tab pane. Returns a plain list (id / tab label / children) so
# build_inspector() can hand a variable number of panes to render_panes() — the
# per-file track tabs are raised from the file list, so the tab strip cannot be
# hard-coded in ui.R any more. `label` MUST be passed by name (it follows `...`)
# so the existing positional ipane("data", <tags>) calls keep working.
ipane <- function(id, ..., label = NULL) {
  list(id = id, label = label, children = list(...))
}

pane_hint <- function(txt) shiny::div(class = "pane-hint", txt)

# Tab label for the fixed panes; dynamic (per-file) panes carry their own.
PANE_LABELS <- c(data = "Data", global = "Global", scale = "Scale",
                 appearance = "Appearance", labels = "Labels")

# Render a list of ipane()s as the inspector card body: tab strip + panes, with
# `active` (default: the first pane) carrying the .active class the JS toggles.
render_panes <- function(panes, active = NULL) {
  if (!length(panes)) return(NULL)
  ids <- vapply(panes, function(p) p$id, character(1))
  labels <- vapply(seq_along(panes), function(i) {
    p <- panes[[i]]
    p$label %||% PANE_LABELS[[p$id]] %||% p$id
  }, character(1))
  if (is.null(active) || !active %in% ids) active <- ids[1]
  shiny::tagList(
    shiny::div(class = "itabs",
      lapply(seq_along(panes), function(i) shiny::tags$button(
        class = paste("itab", if (ids[i] == active) "active"),
        `data-pane` = ids[i], labels[i],
        title = labels[i]))),
    shiny::div(class = "inspector-body",
      lapply(seq_along(panes), function(i) shiny::div(
        class = paste("ipane", if (ids[i] == active) "active"),
        `data-pane` = ids[i], panes[[i]]$children))))
}

# One inspector tab per bigWig file: the settings that belong to that track
# rather than to the plot (sample name, fill colour, y window). Inputs are
# indexed by display slot; the server maps a slot back to whichever file it
# currently points at, so a left-panel reorder does not scramble the values.
bw_file_panes <- function(s, files) {
  if (!length(files)) {
    return(list(ipane("file0", label = "Tracks",
      pane_hint("Add a bigWig file on the Global tab to configure its own name, colour and y range."))))
  }
  off <- s$bw_off %||% character(0)
  lapply(seq_along(files), function(i) {
    f <- files[i]
    c1 <- track_cfg_one(s, f)
    label <- c1$label %||% ""
    ipane(paste0("file", i),
      label = if (nzchar(label)) label else bw_default_label(f),
      fieldset(sprintf("TRACK %d", i),
        shiny::tags$div(class = "annot-path", basename(f)),
        inp_label("Sample name (shown on the track)"),
        shiny::textInput(paste0("tcfg_label_", i), NULL, value = label,
          width = "100%", placeholder = bw_default_label(f)),
        inp_label("Fill colour (hex)"),
        shiny::textInput(paste0("tcfg_color_", i), NULL,
          value = c1$color %||% "", width = "100%",
          placeholder = BW_SET1[((i - 1L) %% length(BW_SET1)) + 1L]),
        inp_label("Y range (blank = free, data-driven scale)"),
        shiny::div(class = "dual",
          shiny::tags$span("min",
            shiny::textInput(paste0("tcfg_ymin_", i), NULL,
              value = c1$ymin %||% "", width = "90px")),
          shiny::tags$span("max",
            shiny::textInput(paste0("tcfg_ymax_", i), NULL,
              value = c1$ymax %||% "", width = "90px")))),
      pane_hint("Set a y range above to give this track its own window; the other tracks keep theirs. Show/hide lives in the left panel."),
      if (basename(f) %in% off)
        pane_hint("This track is currently excluded in the left panel."))
  })
}

#' Build the track inspector panes for the current mode.
#' Values come from state$s (fallbacks from per-mode defaults).# ---- genome annotation picker (shared by locus / bigwig / circos) -------------
# Mirrors the mockups: choose built-in (downloadable, cached) or point at a
# custom GTF. The genome build itself lives in the toolbar dropdown; this block
# picks the source/version and shows whether the file is ready.

annot_status_card <- function(genome) {
  st <- annotation_status_text(genome)
  if (isTRUE(st$installed)) {
    shiny::div(class = "annot-card ok",
      shiny::tags$span(class = "annot-dot"),
      shiny::tags$div(class = "annot-body",
        shiny::tags$b("Annotation available"),
        shiny::tags$div(class = "annot-path", st$path),
        shiny::tags$div(class = "annot-meta", st$text)))
  } else {
    shiny::div(class = "annot-card warn",
      shiny::tags$span(class = "annot-dot"),
      shiny::tags$div(class = "annot-body",
        shiny::tags$b("Annotation not installed"),
        shiny::tags$div(class = "annot-meta", st$text)))
  }
}

# The GTF/biotype block every gene-drawing mode shares. `text_id` keeps the
# per-mode custom-path input names (gtf_file / bw_gtf) that collect_cfg reads.
annot_fieldset <- function(s, text_id) {
  shiny::tagList(
    fieldset("GENOME ANNOTATION",
      shiny::radioButtons("annot_mode", NULL,
        c("Built-in annotation (recommended)" = "builtin",
          "Custom GTF file" = "custom"),
        selected = s$annot_mode %||% "builtin"),
      shiny::conditionalPanel("input.annot_mode == 'builtin'",
        inp_label("Annotation source"),
        shiny::uiOutput("annot_source_ui"),
        inp_label("Version"),
        shiny::uiOutput("annot_version_ui"),
        shiny::uiOutput("annot_status"),
        shiny::div(class = "annot-actions",
          shiny::actionButton("btn_annot_download",
            shiny::tagList(shiny::tags$span("Download")),
            class = "btn-primary btn-mini"),
          shiny::actionButton("btn_annot_browse", "Browse catalogue",
            class = "nav-ghost btn-mini"))),
      shiny::conditionalPanel("input.annot_mode == 'custom'",
        inp_label("GTF file"),
        shiny::textInput(text_id, NULL, value = s$gtf_file %||% "",
                         width = "100%"))))
}

# Gene filtering is its own block: bigwig already renders biotype/exclude in its
# gene section, so only the modes that lack them append this.
gene_filter_fieldset <- function(s) {
  fieldset("GENE FILTER",
    inp_label("GTF tag"),
    shiny::textInput("gtf_tag", NULL, value = s$gtf_tag %||% "gene_name",
                     width = "100%"),
    inp_label("Gene biotype"),
    shiny::textInput("gene_biotype", NULL, value = s$gene_biotype %||% "",
                     width = "100%", placeholder = "e.g. protein_coding"),
    inp_label("Exclude genes"),
    shiny::textInput("exclude_genes", NULL, value = s$exclude_genes %||% "",
                     width = "100%", placeholder = "e.g. ^Gm[0-9]+$"))
}

# Chromosome axis strip: the ideogram needs a UCSC cytoBand table, which the
# same genome dropdown can supply from the built-in catalogue.
chr_axis_fieldset <- function(s) {
  fieldset("CHROMOSOME AXIS",
    shiny::selectInput("chr_axis", NULL,
      c("none" = "default", "ideogram" = "ideogram"),
      selected = s$chr_axis %||% "default", width = "100%"),
    shiny::conditionalPanel("input.chr_axis == 'ideogram'",
      shiny::uiOutput("cytoband_status"),
      inp_label("Cytoband file (optional override)"),
      shiny::textInput("cytoband_file", NULL, value = s$cytoband_file %||% "",
                       width = "100%"))
  )
}

# Catalogue browser: popular genomes first, then every registered genome.
annotation_browser_modal <- function() {
  df <- annotation_catalog("gtf")
  if (nrow(df) == 0L) {
    return(shiny::modalDialog(title = "Select Genome Annotation",
                              easyClose = TRUE,
                              shiny::p("Annotation catalogue unavailable.")))
  }
  popular <- c("hg38", "hg19", "mm10", "mm39")
  pop <- df[df$genome %in% popular, , drop = FALSE]
  pop <- pop[order(match(pop$genome, popular), is.na(pop$path)), , drop = FALSE]
  mk_rows <- function(x) {
    lapply(seq_len(nrow(x)), function(i) {
      r <- x[i, , drop = FALSE]
      act <- if (is.na(r$path)) "Download" else "Use"
      shiny::tags$tr(
        shiny::tags$td(species_common(r$species)),
        shiny::tags$td(shiny::tags$b(r$genome), " ", r$assembly),
        shiny::tags$td(r$source, " ", r$version),
        shiny::tags$td(paste0(r$size_mb, " MB")),
        shiny::tags$td(class = if (is.na(r$path)) "annot-no" else "annot-yes",
          if (is.na(r$path)) "Not installed" else "Installed"),
        shiny::tags$td(shiny::tags$button(type = "button", class = "annot-link",
          onclick = sprintf(
            "Shiny.setInputValue('annot_browse_pick','%s',{priority:'event'})",
            r$genome), act)))
    })
  }
  table_for <- function(x) shiny::tags$table(class = "annot-table",
    shiny::tags$thead(shiny::tags$tr(
      shiny::tags$th("Species"), shiny::tags$th("Genome build"),
      shiny::tags$th("Annotation"), shiny::tags$th("Size"),
      shiny::tags$th("Status"), shiny::tags$th(""))),
    shiny::tags$tbody(mk_rows(x)))

  shiny::modalDialog(title = "Select Genome Annotation", easyClose = TRUE,
    size = "l",
    shiny::tags$h5(class = "annot-sec", "Popular"),
    table_for(pop),
    shiny::tags$h5(class = "annot-sec", "All annotations"),
    table_for(df),
    shiny::tags$p(class = "annot-hint",
      "Tip: use \"Custom GTF file\" in the inspector for any other species,",
      " custom assembly or edited annotation."))
}

build_inspector <- function(mode, s) {
  d <- default_state()[[mode]]
  if (mode == "locus") {
    list(
      ipane("data",
        fieldset("DATA SOURCES",
          inp_label("BAM (comma-separated for multi-sample)"),
          shiny::textInput("bam_files", NULL,
            value = paste(s$bam_files, collapse = ", "), width = "100%"),
          annot_fieldset(s, "gtf_file")
        ),
        fieldset("C/T SUBSTITUTION BAMs",
          inp_label("BAM path(s) that are bisulfite/EM-seq, not MM/ML"),
          shiny::textInput("ct_files", NULL, value = s$ct_files %||% "",
            width = "100%", placeholder = "must also appear above"),
          pane_hint(paste("Calls are read from the reference base (MD tag) instead of MM/ML tags: the files stay in the BAM list above and keep their order, label and colour — list which of them need the reference-based mapping here."))
        ),
        fieldset("A/G SUBSTITUTION BAMs",
          inp_label("BAM path(s) that are A-to-G conversion libraries (6mA)"),
          shiny::textInput("ag_files", NULL, value = s$ag_files %||% "",
            width = "100%", placeholder = "must also appear above"),
          pane_hint(paste("The 6mA mirror of C/T: no MM/ML tags — adenines come from the reference (MD tag) and the state is read off the query base (A/G forward, T/C reverse). Flag the files here; they stay in the BAM list above with their own order, label and colour."))
        ),
        pane_hint("Left-panel checkboxes include/exclude tracks; Go re-renders.")
      ),
      ipane("scale",
        fieldset("MODIFICATIONS & FILTER",
          inp_label("Modifications"),
          shiny::selectInput("mods", NULL,
            choices = if (isTRUE(s$rna_mode %||% d$rna_mode)) MOD_RNA else MOD_DNA,
            selected = s$mods %||% d$mods, multiple = TRUE, width = "100%"),
          shiny::checkboxInput("rna_mode", "RNA mode (m6A/m5C naming)",
            isTRUE(s$rna_mode %||% d$rna_mode)),
          shiny::checkboxInput("show_ambiguous",
            "Show ambiguous calls (gray dots; stats unaffected)",
            isTRUE(s$show_ambiguous %||% d$show_ambiguous)),
          shiny::checkboxInput("exon_filter", "RNA exon-only marks (needs GTF)",
            isTRUE(s$exon_filter %||% d$exon_filter)),
          inp_label("Probability thresholds"),
          shiny::div(class = "dual",
            shiny::tags$span("meth",
              shiny::numericInput("meth_thresh", NULL,
                value = s$meth_thresh %||% d$meth_thresh, min = 0, max = 1, step = 0.05,
                width = "90px")),
            shiny::tags$span("can",
              shiny::numericInput("can_thresh", NULL,
                value = s$can_thresh %||% d$can_thresh, min = 0, max = 1, step = 0.05,
                width = "90px"))),
          shiny::div(class = "dual",
            shiny::tags$span("min MAPQ",
              shiny::numericInput("min_mapq", NULL,
                value = s$min_mapq %||% d$min_mapq, min = 0, max = 255, step = 1,
                width = "90px")),
            shiny::tags$span("min mod calls/read",
              shiny::numericInput("min_mods_calls", NULL,
                value = s$min_mods_calls %||% d$min_mods_calls, min = 0, step = 1,
                width = "90px"))),
          shiny::div(class = "dual",
            shiny::tags$span("read rows",
              shiny::selectInput("read_flags", NULL,
                choices = list(
                  "primary only" = "primary",
                  "+ duplicates" = "primary,duplicate",
                  "+ secondary/supplementary" = "primary,secondary,supplementary",
                  "all alignment records" = "primary,duplicate,secondary,supplementary"
                ),
                selected = s$read_flags %||% d$read_flags, width = "170px")),
            shiny::tags$span("mates",
              shiny::selectInput("merge_mates", NULL,
                choices = c("merge to one row" = TRUE, "one row per record" = FALSE),
                selected = as.character(s$merge_mates %||% d$merge_mates),
                width = "160px"))),
          shiny::div(class = "dual",
            shiny::tags$span("smooth sites (blank = auto)",
              shiny::numericInput("smooth_window_size", NULL,
                value = s$smooth_window_size %||% d$smooth_window_size,
                min = 1, step = 50, width = "90px")),
            shiny::tags$span("pileup bin (bp)",
              shiny::numericInput("smooth_bin_size", NULL,
                value = s$smooth_bin_size %||% d$smooth_bin_size,
                min = 1, step = 1, width = "90px"))),
          shiny::div(class = "dual",
            shiny::tags$span("prob dot size (blank = 0.6)",
              shiny::numericInput("mod_prob_size", NULL,
                value = s$mod_prob_size %||% d$mod_prob_size,
                min = 0, step = 0.1, width = "90px")),
            shiny::tags$span("prob dot alpha (blank = map p)",
              shiny::numericInput("mod_prob_alpha", NULL,
                value = s$mod_prob_alpha %||% d$mod_prob_alpha,
                min = 0, max = 1, step = 0.05, width = "90px"))),
          shiny::div(class = "dual",
            shiny::tags$span("prob dot colour (blank = blue-white-red)",
              shiny::textInput("mod_prob_color", NULL,
                value = s$mod_prob_color %||% "", width = "120px")),
            shiny::tags$span("prob label (blank = LLR/Prob)",
              shiny::textInput("mod_prob_label", NULL,
                value = s$mod_prob_label %||% "", width = "120px"))),
          shiny::div(class = "dual",
            shiny::tags$span("freq min calls",
              shiny::numericInput("freq_mincalls", NULL,
                value = s$freq_mincalls %||% d$freq_mincalls,
                min = 0, step = 1, width = "90px")),
            shiny::tags$span("freq bar width (pt)",
              shiny::numericInput("freq_barwidth", NULL,
                value = s$freq_barwidth %||% d$freq_barwidth,
                min = 0, max = 40, step = 0.5, width = "90px"))),
          shiny::div(class = "dual",
            shiny::tags$span("freq line width",
              shiny::numericInput("freq_linewidth", NULL,
                value = s$freq_linewidth %||% d$freq_linewidth,
                min = 0, max = 10, step = 0.1, width = "90px")),
            shiny::tags$span("freq alpha",
              shiny::numericInput("freq_alpha", NULL,
                value = s$freq_alpha %||% d$freq_alpha,
                min = 0, max = 1, step = 0.05, width = "90px"))),
          shiny::div(class = "dual",
            shiny::tags$span("freq style",
              shiny::selectInput("freq_style", NULL,
                choices = c("auto" = "", "bar", "spike", "heatmap"),
                selected = s$freq_style %||% d$freq_style,
                width = "90px"))),
          shiny::div(class = "dual",
            shiny::tags$span("freq color by",
              shiny::selectInput("freq_color_by", NULL,
                choices = c("auto" = "", "sample", "mod"),
                selected = s$freq_color_by %||% d$freq_color_by,
                width = "90px")),
            shiny::tags$span("read splice",
              shiny::checkboxInput("read_splice", NULL,
                # NA (unset) displays the RESOLVED library default — RNA TRUE,
                # DNA FALSE — so the first interaction records the user's
                # actual choice instead of silently forcing FALSE in RNA.
                value = if (is.na(s$read_splice %||% NA))
                  isTRUE(s$rna_mode) else isTRUE(s$read_splice)))),
          shiny::checkboxInput("show_meth_heatmap",
            "Smoothed panel as heatmap (Meth% tiles)",
            isTRUE(s$show_meth_heatmap %||% d$show_meth_heatmap)),
          shiny::div(class = "dual",
            shiny::tags$span("ht colors (blank = ramp)",
              shiny::textInput("meth_ht_color", NULL,
                value = s$meth_ht_color %||% "", width = "120px",
                placeholder = "blue,white,red")),
            shiny::tags$span("ht range (blank = 0-1)",
              shiny::textInput("meth_ht_range", NULL,
                value = s$meth_ht_range %||% "", width = "120px",
                placeholder = "0,0.4"))),
        ),
        fieldset("MOTIF FILTER (optional)",
          inp_label("Reference FASTA (indexed; with motif)"),
          shiny::textInput("ref_fasta", NULL,
            value = s$ref_fasta %||% "", width = "100%"),
          shiny::div(class = "dual",
            shiny::tags$span("motif",
              shiny::textInput("motif", NULL, value = s$motif %||% "", width = "120px")),
            shiny::tags$span("motif size",
              shiny::numericInput("motif_size", NULL,
                value = suppressWarnings(as.numeric(s$motif_size %||% NA)),
                min = 1, max = 10, step = 1,
                width = "90px")))
        )
      ),
      ipane("appearance",
        fieldset("AESTHETICS",
          shiny::div(class = "dual",
            shiny::tags$span("kernel",
              theme_select("smooth_func", NULL, KERNELS, s$smooth_func %||% d$smooth_func)),
            shiny::tags$span("theme",
              theme_select("theme", NULL, THEMES_LOCUS, s$theme %||% d$theme))),
          shiny::div(class = "dual",
            shiny::tags$span("colors",
              theme_select("color_preset", NULL, COLOR_PRESETS,
                s$color_preset %||% d$color_preset)),
            shiny::tags$span("utr ratio",
              shiny::numericInput("utr_ratio", NULL,
                value = s$utr_height_ratio %||% d$utr_height_ratio,
                min = 0.1, max = 1, step = 0.1, width = "90px"))),
          pane_hint("Track on/off switches live in the left panel (Data & Tracks).")
        ),
        chr_axis_fieldset(s)
      ),
      ipane("labels",
        fieldset("GENE LABELS",
          inp_label("Gene biotype filter (comma-separated, e.g. protein_coding,lncRNA)"),
          shiny::textInput("gene_biotype", NULL, value = s$gene_biotype %||% "",
                           width = "100%"),
          inp_label("Exclude genes (regex, e.g. ^Gm[0-9]+$)"),
          shiny::textInput("exclude_genes", NULL, value = s$exclude_genes %||% "",
                           width = "100%")
        )
      )
    )
  } else if (mode == "multiomics") {
    # The composed figure owns one window and stacks two blocks; each block keeps
    # its own function's styling, so the inspector exposes what the composition
    # itself decides plus the reads block's call settings.
    list(
      ipane("data",
        fieldset("READS BLOCK",
          inp_label("BAM file(s) — per-read calls (bottom block)"),
          shiny::textInput("bam_files", NULL,
            value = paste(s$bam_files, collapse = ", "), width = "100%")),
        fieldset("SIGNAL BLOCK",
          inp_label("BigWig files — top to bottom (top block)"),
          shiny::textInput("bw_files", NULL,
            value = paste(s$bw_files, collapse = ", "), width = "100%")),
        annot_fieldset(s, "gtf_file")
      ),
      ipane("appearance", label = "Layout",
        fieldset("SHARED FRAME",
          shiny::div(class = "dual",
            shiny::tags$span("axis",
              theme_select("mx_xaxis", NULL, c("bottom", "top"),
                s$x_axis %||% "bottom")),
            shiny::tags$span("signal height",
              shiny::numericInput("mx_h_ratio", NULL,
                value = s$bw_height_ratio %||% 1, min = 0.1, max = 10,
                step = 0.1, width = "90px"))),
          chr_axis_fieldset(s)),
        # one theme per block: the signal tracks read best on "bw", the
        # reads block on "classic" — no unified theme any more (gxh 26-9-26)
        fieldset("THEME (SIGNAL BLOCK)",
          theme_select("mx_bw_theme", NULL, THEMES_BIGWIG,
            s$bw_theme %||% "bw")),
        fieldset("THEME (READS BLOCK)",
          theme_select("mx_locus_theme", NULL, THEMES_LOCUS,
            s$locus_theme %||% "classic"))
      ),
      ipane("scale", label = "Reads block",
        fieldset("CALLS",
          inp_label("Modifications (comma-separated)"),
          shiny::textInput("mx_mods", NULL, value = s$mods %||% "5mC",
                           width = "100%"),
          shiny::div(class = "dual",
            shiny::tags$span("meth thresh",
              shiny::numericInput("mx_meth_thresh", NULL,
                value = s$meth_thresh %||% d$meth_thresh, min = 0, max = 1,
                step = 0.05, width = "90px")),
            shiny::tags$span("canonical thresh",
              shiny::numericInput("mx_can_thresh", NULL,
                value = s$can_thresh %||% d$can_thresh, min = 0, max = 1,
                step = 0.05, width = "90px"))),
          shiny::div(class = "dual",
            shiny::tags$span("min MAPQ",
              shiny::numericInput("mx_min_mapq", NULL,
                value = s$min_mapq %||% 0, min = 0, step = 1, width = "90px")),
            shiny::tags$span("min mod calls/read",
              shiny::numericInput("min_mods_calls", NULL,
                value = s$min_mods_calls %||% 0L, min = 0, step = 1,
                width = "90px"))),
          shiny::div(class = "dual",
            shiny::tags$span("C/T BAMs",
              shiny::textInput("mx_ct_files", NULL,
                value = s$ct_files %||% "", width = "140px")),
            shiny::tags$span("A/G BAMs",
              shiny::textInput("mx_ag_files", NULL,
                value = s$ag_files %||% "", width = "140px"))),
          shiny::checkboxInput("mx_rna", "RNA mode", isTRUE(s$rna_mode))),
        fieldset("RENDERING",
          shiny::checkboxInput("mx_raster", "Rasterise the reads panel",
                               isTRUE(s$raster_reads))))
    )
  } else if (mode == "bigwig") {
    # Two levels, mirroring how the tracks are stacked: one "Global" tab for
    # everything the plot shares (region, highlight band, alpha, theme, bin
    # size, BED/link/heatmap layout) and one tab per bigWig for the settings
    # that belong to that file alone (name, colour, y window).
    bws <- split_csv(paste(s$bw_files %||% "", collapse = ", "))
    c(list(ipane("global", label = "Global",
      fieldset("BIGWIG TRACKS",
        inp_label("BigWig files (comma-separated; order = track order)"),
        shiny::textInput("bw_files", NULL,
          value = paste(s$bw_files, collapse = ", "), width = "100%")),
      annot_fieldset(s, "bw_gtf"),
      fieldset("BED TRACKS",
        inp_label("BED files (comma-separated, optional)"),
        shiny::textInput("bw_bed_files", NULL,
          value = paste(s$bed_files %||% "", collapse = ", "), width = "100%")),
      fieldset("LINK TRACKS",
        inp_label("Link files (comma-separated, optional; BED5 score = value)"),
        shiny::textInput("bw_link_files", NULL,
          value = paste(s$link_files %||% "", collapse = ", "), width = "100%")),
      fieldset("EXPRESSION HEATMAP",
        inp_label("Matrix file (tsv/csv; row/column names = track labels)"),
        shiny::textInput("bw_ht_matrix", NULL,
          value = paste(s$ht_matrix %||% "", collapse = ", "), width = "100%"))
    ),
    ipane("scale", label = "Axes",
      fieldset("AXES & BINS",
        inp_label("Bin size (bp, empty = auto)"),
        shiny::numericInput("bw_binsize", NULL,
          value = s$bin_size %||% NA, min = 1, step = 100, width = "120px"),
        shiny::div(class = "dual",
          shiny::tags$span("y scale",
            theme_select("bw_yscale", NULL, c("free", "fixed"),
              s$y_scale %||% d$y_scale)),
          shiny::tags$span("utr ratio",
            shiny::numericInput("bw_utr_ratio", NULL,
              value = s$utr_height_ratio %||% d$utr_height_ratio,
              min = 0.1, max = 1, step = 0.1, width = "90px"))),
        shiny::checkboxInput("bw_ylim", "Show Y axis limits",
          isTRUE(s$show_ylim %||% d$show_ylim)),
        pane_hint("A per-file y window is set on that file's own tab.")
      )
    ),
    ipane("appearance", label = "Shared look",
      fieldset("SIGNAL FILL",
        shiny::div(class = "dual",
          shiny::tags$span("alpha",
            shiny::numericInput("bw_alpha", NULL,
              value = s$bw_alpha %||% 0.7, min = 0, max = 1, step = 0.05,
              width = "90px")),
          shiny::tags$span("baseline width",
            shiny::numericInput("bw_baseline_width", NULL,
              value = s$baseline_width %||% 0.3, min = 0, max = 3, step = 0.1,
              width = "90px"))),
        shiny::checkboxInput("bw_back", "Alternating track background",
          isTRUE(s$back_color)),
        shiny::numericInput("bw_back_alpha", NULL,
          value = s$back_alpha %||% 0.15, min = 0, max = 1, step = 0.05,
          width = "90px")),
      fieldset("HIGHLIGHT REGION",
        inp_label("Interval(s) in genomic coordinates, e.g. 56173000-56174000"),
        shiny::textInput("bw_highlight", NULL,
          value = paste(s$highlight_region %||% "", collapse = ", "),
          width = "100%", placeholder = "start-end, comma-separated"),
        shiny::div(class = "dual",
          shiny::tags$span("colour",
            shiny::textInput("bw_hl_color", NULL,
              value = s$highlight_color %||% "#FFE066", width = "110px")),
          shiny::tags$span("alpha",
            shiny::numericInput("bw_hl_alpha", NULL,
              value = s$highlight_alpha %||% 0.25, min = 0, max = 1,
              step = 0.05, width = "90px")))),
      fieldset("THEME",
        theme_select("bw_theme", NULL, THEMES_BIGWIG, s$theme %||% d$theme)),
      fieldset("BED LAYOUT",
        shiny::div(class = "dual",
          shiny::tags$span("height",
            shiny::numericInput("bw_bed_height", NULL,
              value = s$bed_height %||% 0.1, min = 0.01, max = 1, step = 0.05,
              width = "90px")),
          shiny::tags$span("space",
            shiny::numericInput("bw_bed_space", NULL,
              value = s$bed_space %||% 0.2, min = 0, max = 2, step = 0.05,
              width = "90px")))),
      fieldset("LINK LAYOUT",
        shiny::div(class = "dual",
          shiny::tags$span("linewidth",
            shiny::numericInput("bw_link_linewidth", NULL,
              value = s$link_linewidth %||% 0.5, min = 0.1, max = 5, step = 0.1,
              width = "90px")),
          shiny::tags$span("arc height",
            shiny::numericInput("bw_link_arc_height", NULL,
              value = s$link_arc_height %||% 0.5, min = 0.05, max = 0.95,
              step = 0.05, width = "90px"))),
        shiny::div(class = "dual",
          shiny::tags$span("linetype",
            theme_select("bw_link_linetype", NULL,
              c("solid", "dashed", "dotted", "dotdash", "longdash", "twodash"),
              s$link_linetype %||% "solid")),
          shiny::tags$span("space",
            shiny::numericInput("bw_link_space", NULL,
              value = s$link_space %||% 0.2, min = 0, max = 2, step = 0.05,
              width = "90px")))),
      fieldset("HEATMAP LOOK",
        shiny::div(class = "dual",
          shiny::tags$span("scale",
            theme_select("bw_ht_scale", NULL, c("row", "none"),
              s$ht_scale %||% d$ht_scale)),
          shiny::tags$span("position",
            theme_select("bw_ht_pos", NULL, c("right", "left"),
              s$ht_pos %||% d$ht_pos)))),
      chr_axis_fieldset(s)
    ),
    ipane("labels", label = "Labels & colours",
      fieldset("BED / LINK / HEATMAP",
        inp_label("BED labels"),
        shiny::textInput("bw_bed_labels", NULL, value = s$bed_labels %||% "", width = "100%"),
        inp_label("BED fill colors (hex)"),
        shiny::textInput("bw_bed_colors", NULL, value = s$bed_colors %||% "", width = "100%"),
        inp_label("Link labels"),
        shiny::textInput("bw_link_labels", NULL, value = s$link_labels %||% "", width = "100%"),
        inp_label("Link colors (hex)"),
        shiny::textInput("bw_link_colors", NULL, value = s$link_colors %||% "", width = "100%"),
        inp_label("Heatmap colors (low,high hex)"),
        shiny::textInput("bw_ht_color", NULL, value = s$ht_color %||% "", width = "100%"),
        inp_label("Heatmap color range (e.g. -2,0,2)"),
        shiny::textInput("bw_ht_range", NULL, value = s$ht_range %||% "", width = "100%"),
        pane_hint("Labels/colors apply only when their count matches the file count. The per-file bigWig name and colour live on that file's tab.")
      ),
      fieldset("GENE LABELS",
        inp_label("Gene biotype filter (comma-separated)"),
        shiny::textInput("bw_biotype", NULL, value = s$gene_biotype %||% "", width = "100%"),
        inp_label("Exclude genes (regex)"),
        shiny::textInput("bw_exclude", NULL, value = s$exclude_genes %||% "", width = "100%")
      )
    )),
    bw_file_panes(s, bws))
  } else if (mode == "circos") {
    list(
      ipane("data",
        fieldset("DATA SOURCES",
          inp_label("bigWig files (one ring each)"),
          shiny::textInput("cir_bw_files", NULL,
            value = paste(s$cir_bw_files %||% "", collapse = ", "), width = "100%"),
          inp_label("Ring labels"),
          shiny::textInput("cir_labels", NULL, value = s$cir_labels %||% "",
                           width = "100%"),
          inp_label("Ring colours (comma-separated, optional)"),
          shiny::textInput("cir_colors", NULL, value = s$cir_colors %||% "",
                           width = "100%"),
          annot_fieldset(s, "gtf_file")
        ),
        fieldset("BED RING",
          shiny::textInput("cir_bed_files", NULL,
            value = paste(s$bed_files %||% "", collapse = ", "), width = "100%"),
          inp_label("BED labels / colours"),
          shiny::div(class = "dual",
            shiny::tags$span(shiny::textInput("cir_bed_labels", NULL,
              value = s$bed_labels %||% "", width = "100%")),
            shiny::tags$span(shiny::textInput("cir_bed_colors", NULL,
              value = s$bed_colors %||% "", width = "100%"))))
      ),
      ipane("scale",
        fieldset("RINGS",
          inp_label("Y scale"),
          shiny::selectInput("cir_yscale", NULL,
            c("free", "fixed"), selected = s$y_scale %||% "free", width = "100%"),
          shiny::div(class = "dual",
            shiny::tags$span("Y max (blank = auto)",
              shiny::numericInput("cir_ylim", NULL,
                value = suppressWarnings(as.numeric(s$ylim %||% NA)),
                min = 0, step = 1, width = "90px")),
            shiny::tags$span("bin size",
              shiny::numericInput("cir_binsize", NULL,
                value = suppressWarnings(as.numeric(s$bin_size %||% NA)),
                min = 1, step = 1, width = "90px"))),
          shiny::checkboxInput("cir_show_ylim", "Show y-axis range",
            isTRUE(s$show_ylim %||% TRUE))
        ),
        fieldset("GENE RING",
          shiny::checkboxInput("cir_gene_ring", "Show gene ring",
            isTRUE(s$gene_ring_show %||% TRUE)),
          inp_label("Highlight genes (comma-separated names)"),
          shiny::textInput("cir_gene_name", NULL, value = s$gene_name %||% "",
                           width = "100%"))
      ),
      ipane("appearance",
        fieldset("GEOMETRY",
          shiny::div(class = "dual",
            shiny::tags$span("ring type",
              shiny::selectInput("cir_ring_type", NULL,
                c("histogram", "line"), selected = s$ring_type %||% "histogram",
                width = "100%")),
            shiny::tags$span("theme",
              shiny::selectInput("cir_theme", NULL,
                c("void", "bw", "minimal"), selected = s$theme %||% "void",
                width = "100%"))),
          shiny::div(class = "dual",
            shiny::tags$span("ring gap",
              shiny::numericInput("cir_ring_gap", NULL,
                value = s$ring_gap %||% 0.4, min = 0, step = 0.05, width = "90px")),
            shiny::tags$span("ring width",
              shiny::numericInput("cir_ring_width", NULL,
                value = s$ring_width %||% 1.2, min = 0.1, step = 0.1, width = "90px"))),
          shiny::div(class = "dual",
            shiny::tags$span("alpha",
              shiny::numericInput("cir_ring_alpha", NULL,
                value = s$ring_alpha %||% 0.9, min = 0, max = 1, step = 0.05,
                width = "90px")),
            shiny::tags$span("line width",
              shiny::numericInput("cir_ring_linewidth", NULL,
                value = s$ring_linewidth %||% 0.5, min = 0, step = 0.1,
                width = "90px"))),
          shiny::div(class = "dual",
            shiny::tags$span("width [in]",
              shiny::numericInput("cir_width", NULL,
                value = s$width %||% 8, min = 2, step = 1, width = "90px")),
            shiny::tags$span("height [in]",
              shiny::numericInput("cir_height", NULL,
                value = s$height %||% 8, min = 2, step = 1, width = "90px")))
        )
      ),
      ipane("labels", gene_filter_fieldset(s))
    )
  } else if (mode == "qc") {
    list(
      ipane("data",
        fieldset("DATA SOURCES",
          inp_label("BAM file(s), comma-separated for multi-sample QC"),
          shiny::textInput("qc_bam", NULL,
            value = paste(s$qc_bam %||% "", collapse = ", "), width = "100%"),
          inp_label("Max reads to parse"),
          shiny::numericInput("qc_maxreads", NULL, value = s$max_reads %||% 20000,
                              min = 100, step = 1000, width = "150px"),
          shiny::checkboxInput("qc_rna", "RNA mode", isTRUE(s$rna_mode %||% d$rna_mode)),
          inp_label("Sample labels (comma-separated, optional — default: compacted file names)"),
          shiny::textInput("qc_labels", NULL, value = s$qc_labels %||% "", width = "100%"),
          inp_label("Sample colors (comma-separated, optional — name = value pairs pin a sample)"),
          shiny::textInput("qc_colors", NULL, value = s$qc_colors %||% "", width = "100%"),
          inp_label("Opacity / sample_alpha (0–1, default 1)"),
          shiny::numericInput("qc_alpha", NULL, value = s$qc_alpha %||% 1,
                              min = 0, max = 1, step = 0.05, width = "150px"),
          inp_label("Mod colors (composition donut; name = value pairs, e.g. 5mC = #ff7f0e)"),
          shiny::textInput("qc_mod_colors", NULL, value = s$qc_mod_colors %||% "", width = "100%")
        ),
        pane_hint("Pick the QC figure from the left panel.")
      ),
      ipane("scale",
        fieldset("SCAN REGION",
          inp_label("Regions to parse (chr:start-end, comma-separated; empty = whole BAM)"),
          shiny::textInput("qc_region", NULL,
            value = s$qc_region %||% "", width = "100%",
            placeholder = "chr17:43042295-43127364, chr2:..."),
          pane_hint("Indexed BAM scan — restricts parsing to gene-sized windows so large BAMs stay light on memory; empty scans the whole file.")
        ),
        fieldset("BINNING",
          inp_label("Bin width (bp, landscape/genomic)"),
          shiny::numericInput("qc_binwidth", NULL, value = s$bin_width %||% 1e5,
                              min = 1000, step = 10000, width = "150px"),
          inp_label("Chromosome (genomic mode, optional)"),
          shiny::textInput("qc_chrom", NULL, value = s$qc_chrom %||% "", width = "100%")
        )
      ),
      ipane("appearance", pane_hint("QC composites use their own fixed layout.")),
      ipane("labels", pane_hint("No label settings for this mode."))
    )
  } else if (mode == "enrich") {
    list(
      ipane("data",
        fieldset("DATA SOURCES",
          inp_label("Regions (BED / dmr TSV / annotate TSV)"),
          shiny::textInput("enr_regions", NULL, value = s$enr_regions %||% "", width = "100%"),
          inp_label("GTF"),
          shiny::textInput("enr_gtf", NULL, value = s$enr_gtf %||% d$enr_gtf, width = "100%"),
          inp_label("Background regions (assayed space; enables feature enrichment)"),
          shiny::textInput("enr_bg", NULL, value = s$enr_bg %||% "", width = "100%"),
          inp_label("CpG island BED (optional)"),
          shiny::textInput("enr_cpg", NULL, value = s$enr_cpg %||% "", width = "100%")
        )
      ),
      ipane("scale",
        fieldset("GENE WINDOWS",
          shiny::div(class = "dual",
            shiny::tagList(
              inp_label("Upstream [kb]"),
              shiny::numericInput("enr_upkb", NULL,
                value = s$enr_upkb %||% d$enr_upkb, min = 0, step = 1, width = "90px")),
            shiny::tagList(
              inp_label("Downstream [kb]"),
              shiny::numericInput("enr_downkb", NULL,
                value = s$enr_downkb %||% d$enr_downkb, min = 0, step = 1, width = "90px"))),
          inp_label("Top rows per table (also caps the AI prompt)"),
          shiny::numericInput("enr_topn", NULL,
            value = s$enr_topn %||% d$enr_topn, min = 1, max = 500, width = "90px"),
          inp_label("Plot terms (comma-separated IDs/name fragments; empty = top N)"),
          shiny::textInput("enr_terms", NULL, value = s$enr_terms %||% d$enr_terms,
                           width = "100%")
        )
      ),
      ipane("appearance",
        fieldset("OPTIONAL EXTENSIONS (packages must be installed)",
          shiny::checkboxInput("enr_go", "GO enrichment (clusterProfiler + org db)",
            isTRUE(s$enr_go %||% d$enr_go)),
          shiny::checkboxInput("enr_kegg", "KEGG enrichment (clusterProfiler + org db)",
            isTRUE(s$enr_kegg %||% d$enr_kegg)),
          inp_label("Species (GO/KEGG)"),
          shiny::selectInput("enr_species", NULL,
            choices = c("(none)" = "", mouse = "mouse", human = "human",
                        rat = "rat", zebrafish = "zebrafish", fly = "fly",
                        worm = "worm", chicken = "chicken"),
            selected = s$enr_species %||% d$enr_species, width = "100%"),
          shiny::checkboxInput("enr_great", "GREAT online (rGREAT + internet)",
            isTRUE(s$enr_great %||% d$enr_great)),
          inp_label("GREAT assembly"),
          shiny::textInput("enr_genome", NULL, value = s$enr_genome %||% d$enr_genome,
                           width = "100%")
        ),
        fieldset("AI INTERPRETATION",
          shiny::checkboxInput("enr_ai", "AI report (needs an HTTP client + API key)",
            isTRUE(s$enr_ai %||% d$enr_ai)),
          inp_label("Provider"),
          shiny::selectInput("enr_ai_provider", NULL,
            choices = c(anthropic = "anthropic", openai = "openai"),
            selected = s$enr_ai_provider %||% d$enr_ai_provider, width = "100%"),
          inp_label("Model (empty = provider default / GG_MOD_AI_MODEL)"),
          shiny::textInput("enr_ai_model", NULL, value = s$enr_ai_model %||% "",
                           width = "100%")
        ),
        fieldset("AI PLAN (orchestration)",
          inp_label("Goal - the biological question, one or two sentences"),
          shiny::textAreaInput("enr_goal", NULL,
            value = s$enr_goal %||% d$enr_goal, rows = 3,
            placeholder = "e.g. find DMRs between KO and WT hypothalamus samples",
            width = "100%"),
          inp_label("Data files for the plan (BAM/bigWig/GTF/BED, comma-separated;"),
          inp_label("or use the Plan data group in the left panel)"),
          shiny::textInput("enr_plan_files", NULL,
            value = paste(paths_of(s$enr_plan_files), collapse = ", "),
                           width = "100%")
        )
      ),
      ipane("labels", pane_hint("Choose the result view from the left panel."))
    )
  }
}

input_get <- function(session, id) {
  session$input[[id]]
}

server <- function(input, output, session) {

  # ---- state ----
  state <- shiny::reactiveValues(
    mode = "locus",
    s = default_state()$locus,
    cfg = NULL,
    plot = NULL,
    status = list(kind = "READY",
      msg = "[READY] Configure inputs, then press Go (Ctrl+Enter).", elapsed = 0),
    code = "",
    bump = 0L,
    ui_token = 0L,
    files_token = 0L,
    tracks_token = 0L,
    # "Add Data" entries clicked for the current mode: reveals the matching
    # left-panel group (with its upload control) before it holds any file.
    added = character(0),
    ipane = NULL,
    vw_w = 960L
  )

  cache <- create_cache_manager()
  shiny::onStop(function() cache$clear())
  run_seq <- 0L   # execution sequence guard for deferred runs (see bump observer)

  # ---- mode switching + nav tabs ----
  set_mode <- function(m) {
    if (state$mode == m) return()
    prev <- state$s
    state$mode <- m
    state$s <- default_state()[[m]]
    state$added <- character(0)
    # the genome build and annotation choice are session-wide, not per-mode:
    # keep them (and an explicit custom GTF) when switching tabs
    if (!is.null(prev)) {
      for (f in c("genome", "annot_mode", "annot_source", "annot_version",
                  "gtf_file", "cytoband_file", "chr_axis")) {
        if (!is.null(prev[[f]]) && f %in% names(state$s)) state$s[[f]] <- prev[[f]]
      }
    }
    state$plot <- NULL
    state$ui_token <- state$ui_token + 1L
    state$status <- list(kind = "READY",
      msg = sprintf("[READY] %s mode — configure inputs, then press Go (Ctrl+Enter).",
                    MODE_LABELS[[m]] %||% m),
      elapsed = 0)
    # refresh the R-code preview immediately (inputs for the new mode are not
    # rendered yet, so collect_cfg falls back to state$s defaults)
    state$code <- build_code(m, collect_cfg())
  }
  shiny::observeEvent(input$btn_nav_locus,   set_mode("locus"),   ignoreNULL = TRUE)
  shiny::observeEvent(input$btn_nav_multiomics, set_mode("multiomics"), ignoreNULL = TRUE)
  shiny::observeEvent(input$btn_nav_bigwig,  set_mode("bigwig"),  ignoreNULL = TRUE)
  shiny::observeEvent(input$btn_nav_circos,  set_mode("circos"),  ignoreNULL = TRUE)
  shiny::observeEvent(input$btn_nav_qc,      set_mode("qc"),      ignoreNULL = TRUE)
  shiny::observeEvent(input$btn_nav_enrich,  set_mode("enrich"),  ignoreNULL = TRUE)

  # ---- genome build selector (toolbar) ----
  # One dropdown drives both the gene annotation and the ideogram table, the
  # way the mockups switch build in a single place.
  refresh_genome_choices <- function(genome = NULL) {
    ch <- genome_choices()
    flat <- unlist(ch, use.names = FALSE)
    # isolate(): the initial call below runs while the server body is being
    # evaluated, which is not a reactive consumer, so a bare state$s read aborts
    # the session ("Can't access reactive value 's' outside of reactive
    # consumer") and the app never comes up — it listens on the port and then
    # every session dies before the UI is served.
    sel <- genome %||% shiny::isolate(state$s$genome) %||% ""
    if (!length(flat) || !sel %in% flat) sel <- if (length(flat)) flat[1] else ""
    shiny::updateSelectInput(session, "genome_build", choices = ch,
                             selected = sel)
  }
  # Deferred to the first flush: an updateSelectInput sent before the client is
  # connected is dropped, so the dropdown would otherwise come up empty.
  session$onFlushed(function() refresh_genome_choices(), once = TRUE)

  shiny::observeEvent(input$genome_build, {
    g <- input$genome_build
    if (is.null(g) || !nzchar(g) || identical(g, state$s$genome)) return()
    state$s$genome <- g
    # a previously *resolved* built-in path must not shadow the new genome, but
    # a user-typed / uploaded custom GTF is left alone
    if (is_builtin_annot_path(state$s$gtf_file)) state$s$gtf_file <- ""
    if (is_builtin_annot_path(state$s$cytoband_file)) state$s$cytoband_file <- ""
    state$ui_token <- state$ui_token + 1L
    state$code <- build_code(state$mode, collect_cfg())
  }, ignoreNULL = TRUE)

  # ---- annotation picker: source / version / status + download ----
  annot_sel <- shiny::reactive({
    g <- state$s$genome %||% input$genome_build %||% ""
    rows <- annotation_rows(g)
    src <- input$annot_source
    if (is.null(src) || !src %in% rows$source)
      src <- if (nrow(rows)) rows$source[1] else ""
    sub <- rows[rows$source == src, , drop = FALSE]
    ver <- input$annot_version
    if (is.null(ver) || !ver %in% sub$version)
      ver <- if (nrow(sub)) sub$version[1] else ""
    list(genome = g, source = src, version = ver, rows = rows, sub = sub)
  })

  output$annot_source_ui <- shiny::renderUI({
    rows <- annotation_rows(state$s$genome %||% input$genome_build)
    if (nrow(rows) == 0L) return(pane_hint("No built-in annotation for this build."))
    shiny::selectInput("annot_source", NULL, choices = unique(rows$source),
      selected = state$s$annot_source %||% unique(rows$source)[1], width = "100%")
  })
  output$annot_version_ui <- shiny::renderUI({
    sel <- annot_sel()
    if (nrow(sel$rows) == 0L) return(NULL)
    shiny::selectInput("annot_version", NULL, choices = unique(sel$sub$version),
      selected = sel$version, width = "100%")
  })
  output$annot_status <- shiny::renderUI({
    annot_status_card(state$s$genome %||% input$genome_build)
  })

  shiny::observeEvent(input$annot_source, {
    state$s$annot_source <- input$annot_source
  }, ignoreNULL = TRUE)
  shiny::observeEvent(input$annot_version, {
    state$s$annot_version <- input$annot_version
  }, ignoreNULL = TRUE)

  # chromosome axis strip (ideogram) state + cytoband availability
  shiny::observeEvent(input$chr_axis, {
    state$s$chr_axis <- input$chr_axis
    state$ui_token <- state$ui_token + 1L
  }, ignoreNULL = TRUE)

  shiny::observeEvent(input$cytoband_file, {
    state$s$cytoband_file <- input$cytoband_file %||% ""
  }, ignoreNULL = TRUE)

  output$cytoband_status <- shiny::renderUI({
    g <- state$s$genome %||% input$genome_build %||% ""
    p <- resolve_genome(g)$cytoband
    if (nzchar(p)) {
      pane_hint(paste0("Built-in cytoband available for ", g, "."))
    } else {
      pane_hint(paste0("No built-in cytoband for ", g,
                       " \u2014 point at a UCSC cytoBand file."))
    }
  })

  do_install_annotation <- function(genome, quiet = FALSE) {
    sel <- annot_sel()
    src <- if (identical(genome, sel$genome)) sel$source else NULL
    ver <- if (identical(genome, sel$genome)) sel$version else NULL
    ok <- TRUE
    tryCatch(
      shiny::withProgress(message = "Preparing annotation", value = 0.1,
                          detail = paste0(genome, " ", ver %||% ""), {
        ggMod::install_annotation(genome, src, ver, quiet = TRUE)
        shiny::incProgress(0.9, detail = "Decompressed, indexed and cached")
      }),
      error = function(e) {
        ok <<- FALSE
        state$status <- list(kind = "ERROR", msg = conditionMessage(e), elapsed = 0)
      })
    if (ok) {
      rescan_annotations()
      refresh_genome_choices(genome)
      state$ui_token <- state$ui_token + 1L
      state$code <- build_code(state$mode, collect_cfg())
      shiny::showNotification(paste0(genome, " annotation ready."), type = "message")
    }
    ok
  }

  shiny::observeEvent(input$btn_annot_download, {
    sel <- annot_sel()
    if (!nzchar(sel$genome)) return()
    st <- annotation_status_text(sel$genome)
    if (isTRUE(st$installed)) {
      do_install_annotation(sel$genome)
      return()
    }
    r <- st$row
    shiny::showModal(shiny::modalDialog(
      title = "Download annotation", easyClose = TRUE,
      shiny::tags$div(class = "annot-card warn",
        shiny::tags$div(class = "annot-body",
          shiny::tags$b(species_common(r$species), " \u2014 ", r$genome,
                        " (", r$assembly, ")"),
          shiny::tags$div(class = "annot-meta",
            paste0(r$source, " ", r$version, "  \u00b7  ~", r$size_mb, " MB")))),
      shiny::tags$p(class = "annot-hint",
        "The file is downloaded once into the local cache, then sorted,",
        " BGZF-compressed and indexed so later runs read it directly."),
      footer = shiny::tagList(
        shiny::modalButton("Cancel"),
        shiny::actionButton("btn_annot_confirm", "Download",
                            class = "btn-primary"))))
    state$annot_pending <- sel$genome
  })

  shiny::observeEvent(input$btn_annot_confirm, {
    shiny::removeModal()
    g <- state$annot_pending
    if (!is.null(g) && nzchar(g)) do_install_annotation(g)
  }, ignoreNULL = TRUE)

  shiny::observeEvent(input$btn_annot_browse, {
    shiny::showModal(annotation_browser_modal())
  })

  shiny::observeEvent(input$annot_browse_pick, {
    g <- input$annot_browse_pick
    shiny::removeModal()
    if (is.null(g) || !nzchar(g)) return()
    state$s$genome <- g
    if (is_builtin_annot_path(state$s$gtf_file)) state$s$gtf_file <- ""
    refresh_genome_choices(g)
    if (is.null(ggMod::annotation_path(g))) {
      do_install_annotation(g)
    } else {
      state$ui_token <- state$ui_token + 1L
    }
    state$code <- build_code(state$mode, collect_cfg())
  }, ignoreNULL = TRUE)

  # ---- "Add data" menu: jump to the right mode + inspector pane ----
  # The click also reveals the matching left-panel group, so the upload control
  # for that data source appears right where the track list lives.
  shiny::observeEvent(input$add_data_target, {
    target <- input$add_data_target
    if (is.null(target) || !nzchar(target)) return()
    want <- switch(target,
      bam_files     = if (identical(state$mode, "multiomics")) "multiomics" else "locus",
      motif         = "locus",
      cytoband      = if (identical(state$mode, "multiomics")) "multiomics" else "locus",
      annot         = if (state$mode %in% c("locus", "multiomics", "bigwig", "circos"))
                        state$mode else "locus",
      bw_files      = if (identical(state$mode, "multiomics")) "multiomics" else "bigwig",
      bw_bed_files  = "bigwig",
      bw_link_files = "bigwig",
      bw_ht_matrix  = "bigwig",
      state$mode)
    if (!identical(want, state$mode)) set_mode(want)
    state$added <- unique(c(state$added, target))
    state$ui_token <- state$ui_token + 1L
    # the group id is resolved server-side (single source of truth for the
    # title -> id mapping) and handed to app.js to scroll to and flash
    grp <- tryCatch({
      sp <- Filter(function(x) identical(x$key, target), LP_GROUPS[[want]] %||% list())
      if (length(sp)) lp_group_id(sp[[1]]$title) else NULL
    }, error = function(e) NULL)
    session$sendCustomMessage("ggmod_highlight",
      list(target = target, group = grp))
  }, ignoreNULL = TRUE)

  output$nav_tabs <- shiny::renderUI({
    m <- state$mode
    shiny::tagList(lapply(names(MODE_LABELS), function(id) {
      shiny::actionButton(paste0("btn_nav_", id), MODE_LABELS[[id]],
        class = paste("nav-tab", if (identical(m, id)) "active" else ""))
    }))
  })

  # ---- browser file uploads: copy to a session dir, auto-fill the path ----
  # The inspector pickers replace the field they serve (one file = the field).
  # The left-panel controls sit on an *add* row, so they append to whatever is
  # listed and create the track for the file they just stored.
  for (.up in names(ALL_UPLOAD_FIELDS)) {
    local({
      up_id <- .up
      shiny::observeEvent(input[[up_id]], {
        info <- input[[up_id]]
        if (is.null(info)) return()
        meta <- ALL_UPLOAD_FIELDS[[up_id]]
        paths <- store_uploaded(info, session$token, up_id)
        if (length(paths) == 0L) return()
        if (isTRUE(meta$append))
          paths <- c(files_or_empty(state$s[[meta$state]]), paths)
        shiny::updateTextInput(session, meta$text, value = paste(paths, collapse = ", "))
        state$s[[meta$state]] <- paths
        if (isTRUE(meta$append)) {
          # A GTF/cytoband upload only takes effect through the source switch
          # that selects it, so flip that too — otherwise the upload looks like
          # it did nothing (built-in annotation / no axis strip stays active).
          if (identical(meta$state, "gtf_file") && "annot_mode" %in% names(state$s)) {
            state$s$annot_mode <- "custom"
            shiny::updateRadioButtons(session, "annot_mode", selected = "custom")
          }
          if (identical(meta$state, "cytoband_file") && "chr_axis" %in% names(state$s)) {
            state$s$chr_axis <- "ideogram"
            shiny::updateSelectInput(session, "chr_axis", selected = "ideogram")
          }
        }
        # re-rendering adds a tab per uploaded bigWig; keep the typed values
        snapshot_inputs()
        state$files_token <- state$files_token + 1L
        state$ui_token <- state$ui_token + 1L
      }, ignoreNULL = TRUE)
    })
  }

  # ---- left panel: track groups (checkbox toggles + file include/exclude) ----
  # A left-panel group. Data groups (see LP_GROUPS in global.R) carry an upload
  # control at the bottom of their rows — that is what an "Add Data" click
  # reveals, so a file can be picked without a detour through the inspector. A
  # gated group renders nothing until it is asked for or already holds data.
  trk_group <- function(title, n, rows, open = TRUE) {
    if (!length(rows)) rows <- list()
    sp <- lp_group_spec(state$mode, title)
    if (!lp_group_visible(sp, state$s, state$added)) return(NULL)
    up <- if (is.null(sp)) NULL else lp_upload_field(sp$upload)
    shiny::tags$div(class = paste("trk-group", if (isTRUE(open)) "open"),
      id = lp_group_id(title),
      shiny::tags$div(class = "trk-head",
        shiny::tags$span(class = "chev", "\u25b8"),
        title,
        shiny::tags$span(class = "trk-count", paste0("(", n, ")"))),
      shiny::tags$div(class = "trk-rows", rows,
        if (!is.null(up)) shiny::tags$div(class = "trk-upload", up)))
  }
  trk_row <- function(id, label, value, color = NULL) {
    shiny::tags$div(class = "trk-row",
      shiny::checkboxInput(id, NULL, isTRUE(value)),
      shiny::tags$span(class = "trk-name", label),
      if (!is.null(color)) shiny::tags$span(class = "swatch",
        style = paste0("background:", color)))
  }
  files_or_empty <- function(x) {
    x <- as.character(x %||% character(0))
    x[nzchar(trimws(x))]
  }
  # Informational row for a group that holds a single file and has no
  # include/exclude toggle (reference FASTA, GTF, cytoband, matrix).
  file_info <- function(path, hint) {
    p <- trimws(as.character(path %||% ""))
    if (!nzchar(p) || !length(p)) return(pane_hint(hint))
    shiny::tags$div(class = "trk-row",
      shiny::tags$span(class = "trk-name", basename(p)))
  }

  output$tracks_panel <- shiny::renderUI({
    # Perf: depend only on tokens, never on state$s field writes — toggling a
    # track checkbox must NOT rebuild this panel (input re-binding is the main
    # source of UI jank). File-list edits arrive via files_token (path-field
    # sync observers) or ui_token (mode switch / reset / upload / reorder),
    # and per-file tab edits (name / colour) via tracks_token.
    state$mode; state$ui_token; state$files_token; state$tracks_token
    shiny::isolate({
      s <- state$s
      if (state$mode == "locus") {
      bams <- files_or_empty(s$bam_files)
      off <- s$bam_off %||% character(0)
      cts <- basename(ctbam_subset(s, bams))
      ags <- basename(agbam_subset(s, bams))
      rows <- lapply(seq_along(bams), function(i) trk_row(paste0("trk_bam_", i),
        if (basename(bams[i]) %in% cts)
          shiny::tagList(basename(bams[i]), shiny::tags$span(class = "trk-flag", "C/T"))
        else if (basename(bams[i]) %in% ags)
          shiny::tagList(basename(bams[i]), shiny::tags$span(class = "trk-flag", "A/G"))
        else basename(bams[i]),
        !basename(bams[i]) %in% off, DEFAULT_TRACK_COLORS[i]))
      shiny::tagList(
        trk_group("BAM samples", length(bams), rows),
        trk_group("Reference", length(files_or_empty(s$ref_fasta)),
          list(file_info(s$ref_fasta,
                         "No reference FASTA yet \u2014 upload one to filter by motif"))),
        trk_group("Ideogram", length(files_or_empty(s$cytoband_file)),
          list(file_info(s$cytoband_file,
                         "No cytoband file \u2014 the genome's built-in table is used"))),
        trk_group("Annotation", length(files_or_empty(s$gtf_file)),
          list(file_info(s$gtf_file,
                         "Using the built-in annotation \u2014 upload a custom GTF"))),
        trk_group("Tracks", 8,
          list(
            trk_row("trk_reads", "Reads (per-read dots)", s$show_read),
            trk_row("trk_smooth", "Smoothed methylation", s$show_smoothed),
            trk_row("trk_freq", "Mod frequency", mod_freq_on(s)),
            trk_row("trk_genes", "Genes (GTF)", s$show_gene),
            trk_row("trk_canonical", "Canonical contexts", s$show_canonical),
            trk_row("trk_cov", "Coverage", s$show_coverage),
            trk_row("trk_link", "Modification links", s$show_link),
            trk_row("trk_mod_prob", "Probability panel", s$show_mod_prob))))
    } else if (state$mode == "bigwig") {
      bws <- files_or_empty(s$bw_files)
      off <- s$bw_off %||% character(0)
      # name + colour come from the per-file tabs (bw_pill_meta), so renaming or
      # recolouring a track there is reflected in the panel too
      meta <- bw_pill_meta(s, bws)
      rows <- lapply(seq_along(bws), function(i) trk_row(paste0("trk_bw_", i),
        meta$labels[i], !basename(bws[i]) %in% off, meta$colors[i]))
      beds <- files_or_empty(split_csv(s$bed_files %||% ""))
      boff <- s$bed_off %||% character(0)
      brow_rows <- lapply(seq_along(beds), function(i) trk_row(paste0("trk_bed_", i),
        { lb <- split_csv(s$bed_labels %||% "");
          if (length(lb) == length(beds)) lb[i] else basename(beds[i]) },
        !basename(beds[i]) %in% boff, "#B07AA1"))
      links <- files_or_empty(split_csv(s$link_files %||% ""))
      loff <- s$link_off %||% character(0)
      link_rows <- lapply(seq_along(links), function(i) trk_row(paste0("trk_link_", i),
        { lb <- split_csv(s$link_labels %||% "");
          if (length(lb) == length(links)) lb[i] else basename(links[i]) },
        !basename(links[i]) %in% loff, "#E15759"))
      shiny::tagList(
        trk_group("BigWig", length(bws), rows),
        trk_group("Annotation", 1, list(trk_row("trk_genes", "Genes (GTF)", s$show_gene_track))),
        trk_group("BED", length(beds), brow_rows),
        trk_group("Links", length(links), link_rows),
        trk_group("Heatmap", 1,
          list(
            trk_row("trk_heatmap", "Show heatmap", isTRUE(s$heatmap)),
            if (!nzchar(s$ht_matrix %||% ""))
              pane_hint("Set the matrix file in Inspector \u25b8 Data"))))
    } else if (state$mode == "circos") {
      cbs <- files_or_empty(s$cir_bw_files)
      coff <- s$cir_bw_off %||% character(0)
      cols <- if (length(split_csv(s$cir_colors %||% "")) == length(cbs))
        split_csv(s$cir_colors) else DEFAULT_TRACK_COLORS
      rows <- lapply(seq_along(cbs), function(i) trk_row(paste0("trk_cir_bw_", i),
        { lb <- split_csv(s$cir_labels %||% "");
          if (length(lb) == length(cbs)) lb[i] else basename(cbs[i]) },
        !basename(cbs[i]) %in% coff, cols[i]))
      cbed <- files_or_empty(split_csv(s$bed_files %||% ""))
      cboff <- s$bed_off %||% character(0)
      bed_rows <- lapply(seq_along(cbed), function(i) trk_row(paste0("trk_bed_", i),
        basename(cbed[i]), !basename(cbed[i]) %in% cboff, "#B07AA1"))
      shiny::tagList(
        trk_group("Signal rings", length(cbs), rows),
        trk_group("Annotation", 1,
          list(trk_row("trk_cir_gene_ring", "Gene ring", isTRUE(s$gene_ring_show)))),
        trk_group("BED ring", length(cbed), bed_rows))
    } else if (state$mode == "qc") {
      shiny::tagList(
        trk_group("QC figure", 1,
          shiny::radioButtons("qc_plot", NULL,
            choices = c("composition (4-in-1)" = "composition",
                        "genomic (3-in-1)" = "genomic",
                        "per-chromosome frequency" = "frequency",
                        "probability density" = "density",
                        "genome landscape" = "landscape",
                        "metagene profile" = "metagene"),
            selected = s$qc_plot %||% "genomic", width = "100%")),
        trk_group("Frequency regions", 1,
          shiny::textInput("qc_groups", NULL,
            value = s$qc_groups %||% "", width = "100%",
            placeholder = "gapdh=chr7:73600000-73760000, tubulin=chr7:73900000-74200000"),
          pane_hint("Group the frequency bars by named region instead of chromosome — the only way two regions on one chromosome stay comparable (Name=chr:start-end, comma-separated; empty = per-chromosome).")),
        trk_group("Frequency call classes", 1,
          shiny::textInput("qc_calls_show", NULL,
            value = s$qc_calls_show %||% "", width = "100%",
            placeholder = "modified (default) | all | modified, canonical | ambiguous"),
          pane_hint("Which call classes the frequency figure counts — default modified; 'all' (or several, comma-separated) splits each chromosome into side-by-side bars per class. Ambiguous appears only if the BAM was read with keep_ambiguous = TRUE.")))
    } else if (state$mode == "enrich") {
      shiny::tagList(
        trk_group("Regions", length(files_or_empty(s$enr_regions)),
          list(file_info(s$enr_regions, "No regions file \u2014 upload a BED/TSV"))),
        trk_group("Annotation", length(files_or_empty(s$enr_gtf)),
          list(file_info(s$enr_gtf, "No GTF \u2014 upload one, or use the genome build"))),
        trk_group("Background", length(files_or_empty(s$enr_bg)),
          list(file_info(s$enr_bg, "No background set \u2014 optional"))),
        trk_group("CpG", length(files_or_empty(s$enr_cpg)),
          list(file_info(s$enr_cpg, "No CpG BED \u2014 optional"))),
        trk_group("Result view", 1,
          shiny::radioButtons("enr_display", NULL,
            choices = c("Feature enrichment" = "features", "Gene targets" = "genes",
                        "GO" = "go", "KEGG" = "kegg", "GREAT" = "great",
                        "Dotplot" = "dotplot", "Barplot" = "barplot",
                        "Lollipop" = "lollipop", "AI report" = "ai",
                        "AI plan" = "plan"),
            selected = s$enr_display %||% "features", width = "100%")))
    } else if (state$mode == "multiomics") {
      bams <- files_or_empty(s$bam_files)
      boff <- s$bam_off %||% character(0)
      brows <- lapply(seq_along(bams), function(i) trk_row(paste0("trk_bam_", i),
        basename(bams[i]), !basename(bams[i]) %in% boff, DEFAULT_TRACK_COLORS[i]))
      bws <- files_or_empty(s$bw_files)
      woff <- s$bw_off %||% character(0)
      wmeta <- bw_pill_meta(s, bws)
      wrows <- lapply(seq_along(bws), function(i) trk_row(paste0("trk_bw_", i),
        wmeta$labels[i], !basename(bws[i]) %in% woff, wmeta$colors[i]))
      shiny::tagList(
        trk_group("BAM samples", length(bams), brows),
        trk_group("BigWig", length(bws), wrows),
        trk_group("Annotation", length(files_or_empty(s$gtf_file)),
          list(file_info(s$gtf_file,
                         "Using the built-in annotation - upload a custom GTF"))),
        trk_group("Ideogram", length(files_or_empty(s$cytoband_file)),
          list(file_info(s$cytoband_file,
                         "No cytoband file - the genome's built-in table is used"))))
    }
    })
  })

  # track on/off toggles -> state$s fields (guarded compare avoids render loops;
  # mode guard keeps shared ids like trk_genes mode-specific)
  bind_toggle <- function(id, field, modes) {
    shiny::observeEvent(input[[id]], {
      if (!state$mode %in% modes) return()
      v <- isTRUE(input[[id]])
      if (!identical(v, isTRUE(state$s[[field]]))) {
        state$s[[field]] <- v
        state$bump <- state$bump + 1L
      }
    }, ignoreNULL = TRUE)
  }
  bind_toggle("trk_reads", "show_read", "locus")
  bind_toggle("trk_smooth", "show_smoothed", "locus")
  bind_toggle("trk_genes", "show_gene", "locus")
  bind_toggle("trk_canonical", "show_canonical", "locus")
  bind_toggle("trk_cov", "show_coverage", "locus")
  bind_toggle("trk_freq", "show_mod_freq", "locus")
  bind_toggle("trk_link", "show_link", "locus")
  bind_toggle("trk_mod_prob", "show_mod_prob", "locus")
  bind_toggle("trk_genes", "show_gene_track", "bigwig")
  bind_toggle("trk_heatmap", "heatmap", "bigwig")

  # per-file include/exclude (checked = rendered). One observer scans the
  # current group's checkbox ids; compare-and-set prevents feedback loops.
  bind_file_group <- function(prefix, files_expr, off_field, modes) {
    shiny::observe({
      if (!state$mode %in% modes) return()
      files <- files_expr()
      if (!length(files)) return()
      vals <- lapply(seq_along(files), function(i) input[[paste0(prefix, i)]])
      if (any(vapply(vals, is.null, logical(1)))) return()   # not rendered yet
      off <- basename(files)[!vapply(vals, isTRUE, logical(1))]
      if (!identical(off, state$s[[off_field]] %||% character(0))) {
        state$s[[off_field]] <- off
        state$bump <- state$bump + 1L
      }
    })
  }
  bind_file_group("trk_bam_", function() files_or_empty(state$s$bam_files), "bam_off", c("locus", "multiomics"))
  bind_file_group("trk_bw_",  function() files_or_empty(state$s$bw_files), "bw_off", c("bigwig", "multiomics"))
  bind_file_group("trk_bed_", function() files_or_empty(split_csv(state$s$bed_files %||% "")), "bed_off", "bigwig")
  bind_file_group("trk_link_", function() files_or_empty(split_csv(state$s$link_files %||% "")), "link_off", "bigwig")
  bind_file_group("trk_cir_bw_", function() files_or_empty(state$s$cir_bw_files), "cir_bw_off", "circos")

  # result-view radios re-run immediately
  shiny::observeEvent(input$qc_plot, ignoreInit = TRUE, {
    if (state$mode == "qc") state$bump <- state$bump + 1L
  })
  shiny::observeEvent(input$enr_display, ignoreInit = TRUE, {
    if (state$mode == "enrich") state$bump <- state$bump + 1L
  })

  # ---- left panel: track order (drag) --------------------------------------
  ord_row <- function(group, name, label, draggable = TRUE) {
    shiny::tags$div(class = paste("ord-row", if (!draggable) "fixed"),
      draggable = if (draggable) "true" else NULL,
      `data-group` = group, `data-name` = name,
      shiny::tags$span(class = "handle", if (draggable) "\u2261" else "\u00b7"),
      shiny::tags$span(label))
  }

  output$track_order <- shiny::renderUI({
    state$mode; state$ui_token; state$files_token; state$tracks_token
    shiny::isolate({
    s <- state$s
    if (state$mode == "locus") {
      bams <- files_or_empty(s$bam_files)
      rows <- lapply(bams, function(f) ord_row("bam", basename(f), basename(f)))
      fixed <- c(if (isTRUE(s$show_gene)) list(ord_row(NULL, NULL, "Genes (GTF)", FALSE)),
                 if (isTRUE(s$show_smoothed)) list(ord_row(NULL, NULL, "Smoothed", FALSE)),
                 if (isTRUE(s$show_coverage)) list(ord_row(NULL, NULL, "Coverage", FALSE)))
      shiny::tagList(rows, fixed)
    } else if (state$mode == "multiomics") {
      # one order list, two blocks: the reads rows keep the reads order and the
      # bigWig rows the signal order, both rewritten into their own file vector
      bams <- files_or_empty(s$bam_files)
      bws <- files_or_empty(s$bw_files)
      shiny::tagList(
        lapply(bams, function(f) ord_row("bam", basename(f), basename(f))),
        lapply(bws, function(f) ord_row("bw", basename(f), basename(f))))
    } else if (state$mode == "bigwig") {
      bws <- files_or_empty(s$bw_files)
      meta <- bw_pill_meta(s, bws)
      bw_rows <- lapply(seq_along(bws), function(i) ord_row("bw", basename(bws[i]),
        meta$labels[i]))
      beds <- files_or_empty(split_csv(s$bed_files %||% ""))
      bed_rows <- lapply(beds, function(f) ord_row("bed", basename(f), basename(f)))
      links <- files_or_empty(split_csv(s$link_files %||% ""))
      link_rows <- lapply(links, function(f) ord_row("link", basename(f), basename(f)))
      shiny::tagList(
        ord_row(NULL, NULL, "Genes (GTF)", FALSE),
        bw_rows, bed_rows, link_rows,
        if (nzchar(s$ht_matrix %||% "")) ord_row(NULL, NULL, "Modification matrix", FALSE))
    } else if (state$mode == "circos") {
      cbs <- files_or_empty(s$cir_bw_files)
      lb <- split_csv(s$cir_labels %||% "")
      rows <- lapply(seq_along(cbs), function(i) ord_row("bw", basename(cbs[i]),
        if (length(lb) == length(cbs)) lb[i] else basename(cbs[i])))
      cbed <- files_or_empty(split_csv(s$bed_files %||% ""))
      shiny::tagList(
        ord_row(NULL, NULL, "Gene ring", FALSE),
        rows,
        lapply(cbed, function(f) ord_row("bed", basename(f), basename(f))))
    } else {
      shiny::div(class = "pane-hint", "No reorderable tracks in this mode.")
    }
    })
  })

  # Inspector inputs are read live from `input`, so a re-render would drop
  # anything typed since the last state write. Copy the resolved config back
  # into state$s first; file lists / off-lists are managed by their own
  # observers and must not be overwritten with the filtered view.
  SNAPSHOT_SKIP <- c("bam_files", "bw_files", "cir_bw_files", "bed_files",
                     "link_files", "modcalls", "region",
                     "gtf_file", "cytoband_file", "ht_matrix", "ref_fasta")
  snapshot_inputs <- function() {
    cfg <- tryCatch(collect_cfg(), error = function(e) NULL)
    if (is.null(cfg)) return(invisible(NULL))
    for (f in setdiff(names(cfg), SNAPSHOT_SKIP)) state$s[[f]] <- cfg[[f]]
    invisible(NULL)
  }

  # Path-field sync: typing in an inspector path field updates the left-panel
  # file lists on blur WITHOUT rebuilding the inspector (files_token, not
  # ui_token), and prunes stale include/exclude entries. A changed file COUNT
  # does rebuild it, because the per-file track tabs follow the file list.
  sync_files <- function(input_id, field, off_field) {
    shiny::observeEvent(input[[input_id]], {
      v <- split_csv(input[[input_id]] %||% "")
      old <- files_or_empty(state$s[[field]])
      if (identical(v, old)) return()
      state$s[[field]] <- v
      state$s[[off_field]] <- intersect(state$s[[off_field]] %||% character(0),
                                        basename(v))
      state$files_token <- state$files_token + 1L
      if (length(v) != length(old)) {
        snapshot_inputs()
        state$ui_token <- state$ui_token + 1L
      }
    }, ignoreNULL = TRUE)
  }
  sync_files("bam_files", "bam_files", "bam_off")
  sync_files("bw_files", "bw_files", "bw_off")
  sync_files("bw_bed_files", "bed_files", "bed_off")
  sync_files("bw_link_files", "link_files", "link_off")

  # ---- per-file track settings (inspector file tabs) ----
  # One tab per bigWig writes name / colour / y window into state$s$track_cfg,
  # keyed by basename so the values follow the file through a reorder or a
  # re-render. Fixed index slots (TRACK_SLOTS) are registered once; a slot past
  # the end of the current file list is simply ignored.
  TRACK_SLOTS <- 32L
  TRACK_FIELDS <- c("label", "color", "ymin", "ymax")
  trk_files <- function() files_or_empty(state$s$bw_files)
  trk_write <- function(key, field, value) {
    tc <- state$s$track_cfg
    if (!is.list(tc)) tc <- list()
    e <- tc[[key]]
    if (!is.list(e)) e <- list()
    e[[field]] <- if (is.null(value)) "" else as.character(value)
    tc[[key]] <- e
    state$s$track_cfg <- tc
    # the left panel shows the track name + swatch, so refresh it (tracks_token)
    # without rebuilding the inspector (ui_token) — a re-render there would
    # steal focus out of the field being typed into
    state$tracks_token <- state$tracks_token + 1L
    state$code <- build_code(state$mode, collect_cfg())
  }
  for (i in seq_len(TRACK_SLOTS)) {
    for (field in TRACK_FIELDS) {
      local({
        id <- paste0("tcfg_", field, "_", i)
        slot <- i
        fld <- field
        shiny::observeEvent(input[[id]], {
          v <- input[[id]]
          if (is.null(v)) return()
          f <- trk_files()
          if (slot > length(f)) return()
          trk_write(basename(f[slot]), fld, v)
        }, ignoreNULL = TRUE)
      })
    }
  }

  # The inspector raises one tab per file; remember which one is open so a
  # re-render (file added, upload, reset) does not jump back to the first.
  shiny::observeEvent(input$inspector_pane, {
    state$ipane <- input$inspector_pane
  }, ignoreNULL = TRUE)

  # The R-code preview follows every edit, not just the structural ones, so the
  # call in the console is always the call Go would run. Cheap — it only builds
  # the string (~1 ms); Go is the expensive path (parse + pack + draw). Note
  # that this depends on every input (reactiveValuesToList), so it also fires on
  # canvas resize; that is harmless because assigning an identical string to
  # state$code does not invalidate the preview's own render.
  code_deps <- shiny::reactive(shiny::reactiveValuesToList(input))
  shiny::observeEvent(code_deps(), {
    state$code <- build_code(state$mode, collect_cfg())
  }, ignoreInit = TRUE)

  shiny::observeEvent(input$reorder, {
    r <- tryCatch(jsonlite::fromJSON(input$reorder, simplifyVector = TRUE),
                  error = function(e) NULL)
    if (is.null(r) || is.null(r$group) || is.null(r$files)) return()
    group <- r$group
    new_names <- as.character(r$files)
    spec <- switch(group,
      bam  = list("bam_files", "bam_files"),
      bw   = list("bw_files", "bw_files"),
      bed  = list("bed_files", "bw_bed_files"),
      link = list("link_files", "bw_link_files"),
      NULL)
    if (is.null(spec)) return()
    # canonical file list = the (possibly just-edited) path text input
    cur <- files_or_empty(split_csv(input[[spec[[2]]]] %||%
      paste(state$s[[spec[[1]]]], collapse = ", ")))
    if (!setequal(basename(cur), new_names)) return()
    newf <- cur[match(new_names, basename(cur))]
    state$s[[spec[[1]]]] <- newf
    shiny::updateTextInput(session, spec[[2]], value = paste(newf, collapse = ", "))
    # re-rendering reorders the per-file tabs, so keep what is already typed
    snapshot_inputs()
    state$ui_token <- state$ui_token + 1L
    state$bump <- state$bump + 1L
  })

  # ---- config collection (memory + input merge, off-lists applied) ----
  collect_cfg <- function() {
    mode <- state$mode
    s <- state$s
    d <- default_state()[[mode]]
    reg <- trimws(state$region %||% input$region %||% DEFAULT_REGION)
    pick <- function(id, fallback) { v <- input[[id]]; if (is.null(v)) fallback else v }
    num  <- function(id, fallback) { v <- input[[id]]; if (is.null(v) || is.na(v)) fallback else v }
    mods_of <- function(id, fb) {
      m <- pick(id, fb); if (length(m) > 1L) paste(m, collapse = ",") else m
    }
    # Built-in picks resolve through the genome (run_* call effective_gtf), so
    # only a custom text path is forwarded here.
    annot_mode <- pick("annot_mode", s$annot_mode %||% "builtin")
    genome_sel <- pick("genome_build", s$genome %||% "")
    annot_gtf <- function(id) {
      if (identical(annot_mode, "custom")) pick(id, s$gtf_file %||% "") else ""
    }
    if (mode == "locus") {
      bam_raw <- split_csv(pick("bam_files", paste(s$bam_files, collapse = ", ")))
      bam_eff <- apply_track_off(bam_raw, s$bam_off)
      list(region = reg,
        bam_files = bam_eff,
        gtf_file  = annot_gtf("gtf_file"),
        genome    = genome_sel,
        annot_mode = annot_mode,
        chr_axis  = s$chr_axis %||% "default",
        cytoband_file = s$cytoband_file %||% "",
        gene_biotype = pick("gene_biotype", s$gene_biotype %||% ""),
        exclude_genes = pick("exclude_genes", s$exclude_genes %||% ""),
        mods = mods_of("mods", s$mods %||% d$mods),
        RNA_mode = isTRUE(pick("rna_mode", isTRUE(s$rna_mode))),
        meth_thresh = num("meth_thresh", s$meth_thresh %||% d$meth_thresh),
        can_thresh  = num("can_thresh", s$can_thresh %||% d$can_thresh),
        min_mapq    = num("min_mapq", s$min_mapq %||% d$min_mapq),
        read_flags  = pick("read_flags", s$read_flags %||% d$read_flags),
        merge_mates = pick("merge_mates", as.character(s$merge_mates %||% d$merge_mates)),
        min_mods_calls = num("min_mods_calls", s$min_mods_calls %||% d$min_mods_calls),
        ref_fasta   = pick("ref_fasta", s$ref_fasta %||% ""),
        motif       = pick("motif", s$motif %||% ""),
        motif_size  = pick("motif_size", s$motif_size %||% NA),
        ct_files    = pick("ct_files", s$ct_files %||% ""),
        ag_files    = pick("ag_files", s$ag_files %||% ""),
        smooth_func = pick("smooth_func", s$smooth_func %||% d$smooth_func),
        smooth_window_size = num("smooth_window_size", s$smooth_window_size %||% d$smooth_window_size),
        smooth_bin_size = num("smooth_bin_size", s$smooth_bin_size %||% d$smooth_bin_size),
        utr_height_ratio = num("utr_ratio", s$utr_height_ratio %||% d$utr_height_ratio),
        theme = pick("theme", s$theme %||% d$theme),
        color_preset = pick("color_preset", s$color_preset %||% d$color_preset),
        show_gene_panel = isTRUE(s$show_gene), show_meth_smooth = isTRUE(s$show_smoothed),
        show_read = isTRUE(s$show_read), show_canonical = isTRUE(s$show_canonical),
        show_ambiguous = isTRUE(pick("show_ambiguous", isTRUE(s$show_ambiguous))),
        Exon_filter = isTRUE(pick("exon_filter", isTRUE(s$exon_filter))),
        show_link = isTRUE(s$show_link), show_coverage = isTRUE(s$show_coverage),
        Show_mod_freq = isTRUE(pick("trk_freq", mod_freq_on(s))),
        Freq_mincalls = as.integer(num("freq_mincalls", s$freq_mincalls %||% 5L)),
        Freq_style = pick("freq_style", s$freq_style %||% d$freq_style),
        Freq_color_by = pick("freq_color_by", s$freq_color_by %||% d$freq_color_by),
        Read_splice = pick("read_splice", s$read_splice %||% d$read_splice),
        Freq_linewidth = num("freq_linewidth", s$freq_linewidth %||% 0.4),
        Freq_barwidth = num("freq_barwidth", s$freq_barwidth %||% NA_real_),
        Freq_alpha = num("freq_alpha", s$freq_alpha %||% 0.85),
        show_mod_prob = isTRUE(s$show_mod_prob),
        mod_prob_size = num("mod_prob_size", s$mod_prob_size %||% NA_real_),
        mod_prob_color = pick("mod_prob_color", s$mod_prob_color %||% ""),
        mod_prob_alpha = num("mod_prob_alpha", s$mod_prob_alpha %||% NA_real_),
        mod_prob_label = pick("mod_prob_label", s$mod_prob_label %||% ""),
        show_meth_heatmap = isTRUE(pick("show_meth_heatmap",
          isTRUE(s$show_meth_heatmap))),
        meth_ht_color = pick("meth_ht_color", s$meth_ht_color %||% ""),
        meth_ht_range = pick("meth_ht_range", s$meth_ht_range %||% ""))
    } else if (mode == "multiomics") {
      bam_raw <- split_csv(pick("bam_files", paste(s$bam_files, collapse = ", ")))
      bw_raw <- split_csv(pick("bw_files", paste(s$bw_files, collapse = ", ")))
      list(region = reg,
        bam_files = apply_track_off(bam_raw, s$bam_off),
        bw_files = apply_track_off(bw_raw, s$bw_off),
        gtf_file = annot_gtf("gtf_file"),
        genome = genome_sel,
        annot_mode = annot_mode,
        cytoband_file = s$cytoband_file %||% "",
        chr_axis = s$chr_axis %||% "default",
        x_axis = pick("mx_xaxis", s$x_axis %||% d$x_axis),
        bw_height_ratio = num("mx_h_ratio", s$bw_height_ratio %||% d$bw_height_ratio),
        raster_reads = isTRUE(pick("mx_raster", isTRUE(s$raster_reads))),
        bw_theme = pick("mx_bw_theme", s$bw_theme %||% d$bw_theme),
        locus_theme = pick("mx_locus_theme", s$locus_theme %||% d$locus_theme),
        mods = mods_of("mx_mods", s$mods %||% d$mods),
        RNA_mode = isTRUE(pick("mx_rna", isTRUE(s$rna_mode))),
        meth_thresh = num("mx_meth_thresh", s$meth_thresh %||% d$meth_thresh),
        can_thresh = num("mx_can_thresh", s$can_thresh %||% d$can_thresh),
        min_mapq = num("mx_min_mapq", s$min_mapq %||% d$min_mapq),
        min_mods_calls = num("min_mods_calls", s$min_mods_calls %||% d$min_mods_calls),
        ct_files = pick("mx_ct_files", s$ct_files %||% ""),
        ag_files = pick("mx_ag_files", s$ag_files %||% ""),
        color_preset = s$color_preset %||% d$color_preset)
    } else if (mode == "bigwig") {
      bw_raw <- split_csv(pick("bw_files", paste(s$bw_files, collapse = ", ")))
      bw_eff <- apply_track_off(bw_raw, s$bw_off)
      bed_raw <- split_csv(pick("bw_bed_files", paste(s$bed_files %||% "", collapse = ", ")))
      bed_eff <- apply_track_off(bed_raw, s$bed_off)
      link_raw <- split_csv(pick("bw_link_files", paste(s$link_files %||% "", collapse = ", ")))
      link_eff <- apply_track_off(link_raw, s$link_off)
      # Per-file settings live on the file tabs, keyed by basename so a reorder
      # or a re-typed path keeps them. Labels default to the file name (what
      # plot_bigwig would use anyway), and the y windows are keyed by that same
      # effective label because normalize_ylim_windows() matches on bw_labels.
      bw_lbl_raw <- track_labels(s, bw_raw)
      bw_lbl_eff <- bw_lbl_raw[match(basename(bw_eff), basename(bw_raw))]
      bw_names <- any(vapply(bw_raw, function(f)
        nzchar(track_cfg_one(s, f)$label %||% ""), logical(1)))
      bw_col_raw <- track_parallel(s, bw_raw, "color", BW_SET1[seq_along(bw_raw)])
      ylim_raw <- track_ylim_arg(s, bw_raw, bw_lbl_raw)
      ylim_eff <- ylim_raw[intersect(names(ylim_raw), bw_lbl_eff)]
      list(region = reg,
        bw_files = bw_eff,
        bw_labels = if (bw_names && length(bw_lbl_eff))
          paste(bw_lbl_eff, collapse = ",") else "",
        bw_colors = if (nzchar(bw_col_raw))
          subset_parallel_csv(bw_col_raw, bw_raw, bw_eff) else "",
        ylim = if (length(ylim_eff)) ylim_eff else NULL,
        bw_alpha = num("bw_alpha", s$bw_alpha %||% 0.7),
        baseline_width = num("bw_baseline_width", s$baseline_width %||% 0.3),
        back_color = isTRUE(pick("bw_back", isTRUE(s$back_color))),
        back_alpha = num("bw_back_alpha", s$back_alpha %||% 0.15),
        highlight_region = pick("bw_highlight", s$highlight_region %||% ""),
        highlight_color = pick("bw_hl_color", s$highlight_color %||% "#FFE066"),
        highlight_alpha = num("bw_hl_alpha", s$highlight_alpha %||% 0.25),
        gtf_file = annot_gtf("bw_gtf"),
        genome    = genome_sel,
        annot_mode = annot_mode,
        chr_axis  = s$chr_axis %||% "default",
        cytoband_file = s$cytoband_file %||% "",
        gene_biotype = pick("bw_biotype", s$gene_biotype %||% ""),
        exclude_genes = pick("bw_exclude", s$exclude_genes %||% ""),
        theme = pick("bw_theme", s$theme %||% d$theme),
        heatmap = isTRUE(pick("bw_heatmap", isTRUE(s$heatmap))),
        y_scale = pick("bw_yscale", s$y_scale %||% d$y_scale),
        show_gene_track = isTRUE(pick("bw_gene_track", isTRUE(s$show_gene_track))),
        show_ylim = isTRUE(pick("bw_ylim", isTRUE(s$show_ylim))),
        utr_height_ratio = num("bw_utr_ratio", s$utr_height_ratio %||% d$utr_height_ratio),
        bin_size = num("bw_binsize", s$bin_size %||% d$bin_size),
        bed_files = paste(bed_eff, collapse = ","),
        bed_labels = subset_parallel_csv(pick("bw_bed_labels", s$bed_labels %||% ""), bed_raw, bed_eff),
        bed_colors = subset_parallel_csv(pick("bw_bed_colors", s$bed_colors %||% ""), bed_raw, bed_eff),
        bed_height = num("bw_bed_height", s$bed_height %||% d$bed_height),
        bed_space = num("bw_bed_space", s$bed_space %||% d$bed_space),
        link_files = paste(link_eff, collapse = ","),
        link_labels = subset_parallel_csv(pick("bw_link_labels", s$link_labels %||% ""), link_raw, link_eff),
        link_colors = subset_parallel_csv(pick("bw_link_colors", s$link_colors %||% ""), link_raw, link_eff),
        link_color_col = pick("bw_link_color_col", s$link_color_col %||% d$link_color_col),
        link_palette = subset_parallel_csv(pick("bw_link_palette", s$link_palette %||% ""), link_raw, link_eff),
        link_linewidth = num("bw_link_linewidth", s$link_linewidth %||% d$link_linewidth),
        link_linetype = pick("bw_link_linetype", s$link_linetype %||% d$link_linetype),
        link_arc_height = num("bw_link_arc_height", s$link_arc_height %||% d$link_arc_height),
        link_space = num("bw_link_space", s$link_space %||% d$link_space),
        ht_matrix = pick("bw_ht_matrix", s$ht_matrix %||% ""),
        ht_color = pick("bw_ht_color", s$ht_color %||% ""),
        ht_range = pick("bw_ht_range", s$ht_range %||% ""),
        ht_scale = pick("bw_ht_scale", s$ht_scale %||% d$ht_scale),
        ht_pos = pick("bw_ht_pos", s$ht_pos %||% d$ht_pos))
    } else if (mode == "circos") {
      cir_bw <- split_csv(pick("cir_bw_files",
                               paste(s$cir_bw_files %||% "", collapse = ", ")))
      list(region = reg,
        cir_bw_files = cir_bw,
        cir_labels = pick("cir_labels", s$cir_labels %||% ""),
        cir_colors = pick("cir_colors", s$cir_colors %||% ""),
        gtf_file = annot_gtf("gtf_file"),
        genome = genome_sel,
        annot_mode = annot_mode,
        y_scale = pick("cir_yscale", s$y_scale %||% "free"),
        ylim = num("cir_ylim", s$ylim %||% NA),
        bin_size = num("cir_binsize", s$bin_size %||% NA),
        ring_type = pick("cir_ring_type", s$ring_type %||% "histogram"),
        ring_gap = num("cir_ring_gap", s$ring_gap %||% 0.4),
        ring_width = num("cir_ring_width", s$ring_width %||% 1.2),
        ring_alpha = num("cir_ring_alpha", s$ring_alpha %||% 0.9),
        ring_linewidth = num("cir_ring_linewidth", s$ring_linewidth %||% 0.5),
        show_ylim = isTRUE(pick("cir_show_ylim", isTRUE(s$show_ylim))),
        gene_ring_show = isTRUE(pick("cir_gene_ring", isTRUE(s$gene_ring_show))),
        gene_name = pick("cir_gene_name", s$gene_name %||% ""),
        bed_files = pick("cir_bed_files", paste(s$bed_files %||% "", collapse = ", ")),
        bed_labels = pick("cir_bed_labels", s$bed_labels %||% ""),
        bed_colors = pick("cir_bed_colors", s$bed_colors %||% ""),
        theme = pick("cir_theme", s$theme %||% "void"),
        base_size = num("cir_base_size", s$base_size %||% 10),
        width = num("cir_width", s$width %||% 8),
        height = num("cir_height", s$height %||% 8))
    } else if (mode == "qc") {
      list(region = reg,
        qc_bam = pick("qc_bam", paste(s$qc_bam %||% d$qc_bam %||% "", collapse = ", ")),
        max_reads = num("qc_maxreads", s$max_reads %||% d$max_reads),
        qc_plot = pick("qc_plot", s$qc_plot %||% d$qc_plot),
        qc_chrom = pick("qc_chrom", s$qc_chrom %||% ""),
        qc_region = pick("qc_region", s$qc_region %||% ""),
        qc_calls_show = pick("qc_calls_show", s$qc_calls_show %||% ""),
        qc_groups = pick("qc_groups", s$qc_groups %||% ""),
        bin_width = num("qc_binwidth", s$bin_width %||% d$bin_width),
        RNA_mode = isTRUE(pick("qc_rna", isTRUE(s$rna_mode))),
        qc_labels = pick("qc_labels", s$qc_labels %||% ""),
        qc_colors = pick("qc_colors", s$qc_colors %||% ""),
        qc_alpha = num("qc_alpha", s$qc_alpha %||% d$qc_alpha),
        qc_mod_colors = pick("qc_mod_colors", s$qc_mod_colors %||% ""))
    } else if (mode == "enrich") {
      list(region = reg,
        enr_regions = pick("enr_regions", s$enr_regions %||% ""),
        enr_gtf = pick("enr_gtf", s$enr_gtf %||% d$enr_gtf),
        enr_bg = pick("enr_bg", s$enr_bg %||% ""),
        enr_cpg = pick("enr_cpg", s$enr_cpg %||% ""),
        enr_upkb = num("enr_upkb", s$enr_upkb %||% d$enr_upkb),
        enr_downkb = num("enr_downkb", s$enr_downkb %||% d$enr_downkb),
        enr_topn = num("enr_topn", s$enr_topn %||% d$enr_topn),
        enr_go = isTRUE(pick("enr_go", isTRUE(s$enr_go))),
        enr_kegg = isTRUE(pick("enr_kegg", isTRUE(s$enr_kegg))),
        enr_species = pick("enr_species", s$enr_species %||% d$enr_species),
        enr_great = isTRUE(pick("enr_great", isTRUE(s$enr_great))),
        enr_genome = pick("enr_genome", s$enr_genome %||% d$enr_genome),
        enr_ai = isTRUE(pick("enr_ai", isTRUE(s$enr_ai))),
        enr_ai_provider = pick("enr_ai_provider", s$enr_ai_provider %||% d$enr_ai_provider),
        enr_ai_model = pick("enr_ai_model", s$enr_ai_model %||% ""),
        enr_terms = pick("enr_terms", s$enr_terms %||% d$enr_terms),
        enr_goal = pick("enr_goal", s$enr_goal %||% d$enr_goal),
        enr_plan_files = pick("enr_plan_files",
          paste(paths_of(s$enr_plan_files), collapse = ", ")),
        enr_display = pick("enr_display", s$enr_display %||% d$enr_display))
    }
  }

  # ---- region sync: user edits flow into state$region; nav/reset set it directly
  shiny::observeEvent(input$region, ignoreNULL = TRUE, {
    if (nzchar(trimws(input$region))) state$region <- trimws(input$region)
  })

  # ---- Go = region execute / gene jump --------------------------------------
  shiny::observeEvent(input$btn_go, ignoreNULL = TRUE, {
    if (identical(input$viewby, "Gene")) {
      gene <- trimws(input$gene_search %||% "")
      if (!nzchar(gene)) {
        state$status <- list(kind = "WARN",
          msg = "[WARN] View by Gene — type a gene name first.", elapsed = 0)
        return()
      }
      cfg <- collect_cfg()
      gtf <- cfg$gtf_file %||% ""
      if (!nzchar(gtf) || !file.exists(gtf)) {
        state$status <- list(kind = "ERROR",
          msg = "[ERROR] Gene search needs a GTF file (Inspector \u25b8 Data).", elapsed = 0)
        return()
      }
      coords <- tryCatch(ggMod::query_gene_coords(gene, gtf),
                         error = function(e) e)
      if (inherits(coords, "condition")) {
        state$status <- list(kind = "ERROR",
          msg = paste0("[ERROR] ", conditionMessage(coords)), elapsed = 0)
        return()
      }
      if (is.null(coords)) {
        state$status <- list(kind = "ERROR",
          msg = paste0("[ERROR] Gene '", gene, "' not found in GTF."), elapsed = 0)
        return()
      }
      span_bp <- function(sel) {
        n <- suppressWarnings(as.numeric(regmatches(sel,
          regexec("^([0-9.]+)", sel))[[1]][2]))
        if (is.na(n)) n <- 2
        if (grepl("Mb", sel, fixed = TRUE)) n * 1e6 else n * 1e3
      }
      up <- as.integer(span_bp(input$gene_up %||% "2 kb"))
      dn <- as.integer(span_bp(input$gene_dn %||% "2 kb"))
      state$region <- sprintf("%s:%d-%d",
        coords$chrom, max(1L, coords$start - up), coords$end + dn)
      shiny::updateTextInput(session, "region", value = state$region)
    }
    state$bump <- state$bump + 1L
  })

  shiny::observeEvent(state$bump, ignoreInit = TRUE, {
    cfg <- collect_cfg()
    state$cfg <- cfg
    state$code <- build_code(state$mode, cfg)
    state$status <- list(kind = "RUNNING", msg = "[RUNNING] Executing...", elapsed = 0)
    # Defer the actual run by one tick so the RUNNING banner paints before the
    # R thread blocks (a first BAM parse takes seconds; running synchronously
    # froze the whole page with no feedback — the main perceived-jank source).
    # Stale runs (rapid toggle clicks) are skipped via the sequence counter.
    run_seq <<- run_seq + 1L
    seq_mine <- run_seq
    mode <- state$mode   # capture: the later() callback runs OUTSIDE any
                         # reactive consumer, so reading state$mode there throws
    later::later(function() {
      if (seq_mine != run_seq) return()   # a newer run superseded this one
      res <- tryCatch(
        # Offscreen device: plot CONSTRUCTION calls graphics::strwidth() to
        # measure label widths; without an open device RStudio pops its
        # graphics window on every run ("R Graphics: Device 2"). Building on
        # a file-less pdf device keeps everything headless.
        local({
          grDevices::pdf(NULL)
          on.exit(grDevices::dev.off(), add = TRUE)
          run_mode(mode, cfg, cache)
        }),
        error = function(e) list(status = "ERROR", msg = map_error(e, mode, cfg),
                                 elapsed_ms = 0))
      state$plot <- res
      kind <- switch(res$status,
        OK = "OK", WARN = "WARN", ERROR = "ERROR", NOTICE = "NOTICE",
        FILE_NOT_FOUND = "ERROR", MISSING_BAI = "ERROR", MISSING_TBI = "ERROR",
        INVALID_REGION = "ERROR", NO_INPUT = "ERROR", CONFLICT = "ERROR",
        if (is.null(res$status)) "ERROR" else "INFO")
      state$status <- list(kind = kind, msg = res$msg %||% "",
                           elapsed = res$elapsed_ms %||% 0,
                           msgs = c(res$msgs %||% character(0), res$warns %||% character(0)))
    }, 0.05)
  })

  # ---- region navigation ------------------------------------------------------
  nav <- function(fn) {
    parsed <- parse_region(trimws(input$region %||% state$region))
    if (!parsed$ok) return()
    r <- fn(parsed)
    state$region <- sprintf("%s:%d-%d", r$chrom, r$start, r$end)
    shiny::updateTextInput(session, "region", value = state$region)
    state$bump <- state$bump + 1L
  }
  span_of <- function(p) p$end - p$start + 1L
  shiny::observeEvent(input$btn_step_back, ignoreNULL = TRUE, {
    nav(function(p) {
      sp <- span_of(p)
      st <- max(1L, p$start - as.integer(sp / 2))
      list(chrom = p$chrom, start = st, end = st + sp - 1L)
    })
  })
  shiny::observeEvent(input$btn_step_fwd, ignoreNULL = TRUE, {
    nav(function(p) {
      sp <- span_of(p)
      st <- p$start + as.integer(sp / 2)
      list(chrom = p$chrom, start = st, end = st + sp - 1L)
    })
  })
  shiny::observeEvent(input$btn_zoom_in, ignoreNULL = TRUE, {
    nav(function(p) {
      sp <- max(2L, as.integer(span_of(p) / 2))
      ctr <- as.integer((p$start + p$end) / 2)
      st <- max(1L, ctr - as.integer(sp / 2))
      list(chrom = p$chrom, start = st, end = st + sp - 1L)
    })
  })
  shiny::observeEvent(input$btn_zoom_out, ignoreNULL = TRUE, {
    nav(function(p) {
      sp <- min(5e7, as.integer(span_of(p) * 2))
      ctr <- as.integer((p$start + p$end) / 2)
      st <- max(1L, ctr - as.integer(sp / 2))
      list(chrom = p$chrom, start = st, end = st + sp - 1L)
    })
  })
  # fine zoom (magnifier buttons): 1.5x in/out around center
  shiny::observeEvent(input$btn_zoom_in2, ignoreNULL = TRUE, {
    nav(function(p) {
      sp <- max(2L, as.integer(span_of(p) / 1.5))
      ctr <- as.integer((p$start + p$end) / 2)
      st <- max(1L, ctr - as.integer(sp / 2))
      list(chrom = p$chrom, start = st, end = st + sp - 1L)
    })
  })
  shiny::observeEvent(input$btn_zoom_out2, ignoreNULL = TRUE, {
    nav(function(p) {
      sp <- min(5e7, as.integer(span_of(p) * 1.5))
      ctr <- as.integer((p$start + p$end) / 2)
      st <- max(1L, ctr - as.integer(sp / 2))
      list(chrom = p$chrom, start = st, end = st + sp - 1L)
    })
  })
  # span dropdown: recentre the region to the chosen window size
  shiny::observeEvent(input$zoom_span, ignoreInit = TRUE, {
    nav(function(p) {
      sp <- max(2L, as.integer(parse_span_kb(input$zoom_span %||% "50 kb")))
      ctr <- as.integer((p$start + p$end) / 2)
      st <- max(1L, ctr - as.integer(sp / 2))
      list(chrom = p$chrom, start = st, end = st + sp - 1L)
    })
  })

  # RNA mods are discrete sites: flipping RNA mode on turns the smooth panel
  # off by default (the left-panel checkbox can still re-enable it). Sync the
  # left-panel checkbox directly instead of relying on a panel rebuild (which
  # would re-bind every input). The Coverage pill follows the opposite default:
  # the RNA figure draws the depth band by default (`rna_coverage`), DNA does
  # not, so the same pill has to start checked when RNA mode comes on.
  shiny::observeEvent(input$rna_mode, {
    if (state$mode != "locus") return()
    new_val <- !isTRUE(input$rna_mode)
    if (!identical(new_val, isTRUE(state$s$show_smoothed))) {
      state$s$show_smoothed <- new_val
      shiny::updateCheckboxInput(session, "trk_smooth", value = new_val)
      state$bump <- state$bump + 1L
    }
    if (!identical(isTRUE(input$rna_mode), isTRUE(state$s$show_coverage))) {
      state$s$show_coverage <- isTRUE(input$rna_mode)
      shiny::updateCheckboxInput(session, "trk_cov", value = isTRUE(input$rna_mode))
    }
  })

  # ---- reset (toolbar button + Settings modal) -------------------------------
  do_reset <- function() {
    d <- default_state()[[state$mode]]
    prev_mode <- state$mode
    state$s <- d
    state$added <- character(0)
    state$region <- DEFAULT_REGION
    state$plot <- NULL
    state$ui_token <- state$ui_token + 1L
    state$status <- list(kind = "READY",
      msg = "[READY] RESET — inputs restored to defaults. Press Go (Ctrl+Enter).",
      elapsed = 0)
    shiny::updateTextInput(session, "region", value = DEFAULT_REGION)
    if (prev_mode == "locus") {
      shiny::updateTextInput(session, "bam_files", value = paste(d$bam_files, collapse = ", "))
      shiny::updateTextInput(session, "gtf_file", value = d$gtf_file)
      shiny::updateRadioButtons(session, "annot_mode", selected = d$annot_mode)
      shiny::updateSelectInput(session, "mods", selected = d$mods)
      shiny::updateCheckboxInput(session, "rna_mode", value = FALSE)
      shiny::updateCheckboxInput(session, "show_ambiguous", value = FALSE)
      shiny::updateCheckboxInput(session, "exon_filter", value = TRUE)
      shiny::updateNumericInput(session, "meth_thresh", value = d$meth_thresh)
      shiny::updateNumericInput(session, "can_thresh", value = d$can_thresh)
      shiny::updateNumericInput(session, "min_mapq", value = d$min_mapq)
      shiny::updateSelectInput(session, "read_flags", selected = d$read_flags)
      shiny::updateSelectInput(session, "merge_mates", selected = as.character(d$merge_mates))
      shiny::updateNumericInput(session, "min_mods_calls", value = d$min_mods_calls)
      shiny::updateTextInput(session, "ref_fasta", value = "")
      shiny::updateTextInput(session, "ct_files", value = "")
      shiny::updateTextInput(session, "ag_files", value = "")
      shiny::updateTextInput(session, "motif", value = "")
      shiny::updateNumericInput(session, "motif_size", value = NA)
      shiny::updateSelectInput(session, "smooth_func", selected = d$smooth_func)
      shiny::updateNumericInput(session, "smooth_window_size", value = d$smooth_window_size)
      shiny::updateNumericInput(session, "smooth_bin_size", value = d$smooth_bin_size)
      shiny::updateNumericInput(session, "mod_prob_size", value = d$mod_prob_size)
      shiny::updateNumericInput(session, "mod_prob_alpha", value = d$mod_prob_alpha)
      shiny::updateTextInput(session, "mod_prob_color", value = "")
      shiny::updateTextInput(session, "mod_prob_label", value = "")
      shiny::updateCheckboxInput(session, "show_meth_heatmap", value = FALSE)
      shiny::updateTextInput(session, "meth_ht_color", value = "")
      shiny::updateTextInput(session, "meth_ht_range", value = "")
      shiny::updateSelectInput(session, "theme", selected = d$theme)
      shiny::updateSelectInput(session, "color_preset", selected = d$color_preset)
    } else if (prev_mode == "multiomics") {
      shiny::updateTextInput(session, "bam_files", value = "")
      shiny::updateTextInput(session, "bw_files", value = "")
      shiny::updateTextInput(session, "gtf_file", value = d$gtf_file)
      shiny::updateRadioButtons(session, "annot_mode", selected = d$annot_mode)
      shiny::updateTextInput(session, "mx_mods", value = d$mods)
      shiny::updateCheckboxInput(session, "mx_rna", value = FALSE)
      shiny::updateNumericInput(session, "mx_meth_thresh", value = d$meth_thresh)
      shiny::updateNumericInput(session, "mx_can_thresh", value = d$can_thresh)
      shiny::updateNumericInput(session, "mx_min_mapq", value = d$min_mapq)
      shiny::updateNumericInput(session, "min_mods_calls", value = d$min_mods_calls)
      shiny::updateCheckboxInput(session, "mx_raster", value = FALSE)
      shiny::updateSelectInput(session, "mx_xaxis", selected = d$x_axis)
      shiny::updateNumericInput(session, "mx_h_ratio", value = d$bw_height_ratio)
      shiny::updateSelectInput(session, "mx_bw_theme", selected = d$bw_theme)
      shiny::updateSelectInput(session, "mx_locus_theme", selected = d$locus_theme)
    } else if (prev_mode == "bigwig") {
      shiny::updateTextInput(session, "bw_files", value = paste(d$bw_files, collapse = ", "))
      shiny::updateTextInput(session, "bw_gtf", value = d$gtf_file)
      shiny::updateRadioButtons(session, "annot_mode", selected = d$annot_mode)
      shiny::updateSelectInput(session, "bw_theme", selected = d$theme)
      shiny::updateSelectInput(session, "bw_yscale", selected = d$y_scale)
      shiny::updateCheckboxInput(session, "bw_ylim", value = TRUE)
      shiny::updateNumericInput(session, "bw_binsize", value = NA)
      shiny::updateNumericInput(session, "bw_alpha", value = d$bw_alpha)
      shiny::updateNumericInput(session, "bw_baseline_width", value = d$baseline_width)
      shiny::updateCheckboxInput(session, "bw_back", value = FALSE)
      shiny::updateNumericInput(session, "bw_back_alpha", value = d$back_alpha)
      shiny::updateTextInput(session, "bw_highlight", value = "")
      shiny::updateTextInput(session, "bw_hl_color", value = d$highlight_color)
      shiny::updateNumericInput(session, "bw_hl_alpha", value = d$highlight_alpha)
      shiny::updateTextInput(session, "bw_bed_files", value = "")
      shiny::updateTextInput(session, "bw_bed_labels", value = "")
      shiny::updateTextInput(session, "bw_bed_colors", value = "")
      shiny::updateNumericInput(session, "bw_bed_height", value = d$bed_height)
      shiny::updateNumericInput(session, "bw_bed_space", value = d$bed_space)
      shiny::updateTextInput(session, "bw_link_files", value = "")
      shiny::updateTextInput(session, "bw_link_labels", value = "")
      shiny::updateTextInput(session, "bw_link_colors", value = "")
      shiny::updateTextInput(session, "bw_link_color_col", value = d$link_color_col)
      shiny::updateTextInput(session, "bw_link_palette", value = "")
      shiny::updateNumericInput(session, "bw_link_linewidth", value = d$link_linewidth)
      shiny::updateSelectInput(session, "bw_link_linetype", selected = d$link_linetype)
      shiny::updateNumericInput(session, "bw_link_arc_height", value = d$link_arc_height)
      shiny::updateNumericInput(session, "bw_link_space", value = d$link_space)
      shiny::updateTextInput(session, "bw_ht_matrix", value = "")
      shiny::updateTextInput(session, "bw_ht_color", value = "")
      shiny::updateTextInput(session, "bw_ht_range", value = "")
      shiny::updateSelectInput(session, "bw_ht_scale", selected = d$ht_scale)
      shiny::updateSelectInput(session, "bw_ht_pos", selected = d$ht_pos)
    } else if (prev_mode == "qc") {
      shiny::updateTextInput(session, "qc_bam", value = d$qc_bam)
      shiny::updateNumericInput(session, "qc_maxreads", value = d$max_reads)
      shiny::updateRadioButtons(session, "qc_plot", selected = d$qc_plot)
      shiny::updateTextInput(session, "qc_chrom", value = "")
      shiny::updateTextInput(session, "qc_region", value = "")
      shiny::updateTextInput(session, "qc_calls_show", value = "")
      shiny::updateTextInput(session, "qc_groups", value = "")
      shiny::updateNumericInput(session, "qc_binwidth", value = d$bin_width)
      shiny::updateCheckboxInput(session, "qc_rna", value = FALSE)
      shiny::updateTextInput(session, "qc_labels", value = "")
      shiny::updateTextInput(session, "qc_colors", value = "")
      shiny::updateNumericInput(session, "qc_alpha", value = d$qc_alpha)
      shiny::updateTextInput(session, "qc_mod_colors", value = "")
    } else if (prev_mode == "circos") {
      shiny::updateTextInput(session, "cir_bw_files", value = "")
      shiny::updateTextInput(session, "cir_labels", value = "")
      shiny::updateTextInput(session, "cir_colors", value = "")
      shiny::updateRadioButtons(session, "annot_mode", selected = d$annot_mode)
      shiny::updateTextInput(session, "cir_bed_files", value = "")
      shiny::updateSelectInput(session, "cir_yscale", selected = d$y_scale)
      shiny::updateNumericInput(session, "cir_ylim", value = NA)
      shiny::updateNumericInput(session, "cir_binsize", value = NA)
      shiny::updateCheckboxInput(session, "cir_show_ylim", value = TRUE)
      shiny::updateCheckboxInput(session, "cir_gene_ring", value = TRUE)
      shiny::updateTextInput(session, "cir_gene_name", value = "")
      shiny::updateSelectInput(session, "cir_ring_type", selected = d$ring_type)
      shiny::updateSelectInput(session, "cir_theme", selected = d$theme)
    } else if (prev_mode == "enrich") {
      shiny::updateTextInput(session, "enr_regions", value = "")
      shiny::updateTextInput(session, "enr_gtf", value = d$enr_gtf)
      shiny::updateTextInput(session, "enr_bg", value = "")
      shiny::updateTextInput(session, "enr_cpg", value = "")
      shiny::updateNumericInput(session, "enr_upkb", value = d$enr_upkb)
      shiny::updateNumericInput(session, "enr_downkb", value = d$enr_downkb)
      shiny::updateNumericInput(session, "enr_topn", value = d$enr_topn)
      shiny::updateCheckboxInput(session, "enr_go", value = FALSE)
      shiny::updateCheckboxInput(session, "enr_kegg", value = FALSE)
      shiny::updateSelectInput(session, "enr_species", selected = "")
      shiny::updateCheckboxInput(session, "enr_great", value = FALSE)
      shiny::updateTextInput(session, "enr_genome", value = d$enr_genome)
      shiny::updateCheckboxInput(session, "enr_ai", value = FALSE)
      shiny::updateSelectInput(session, "enr_ai_provider", selected = d$enr_ai_provider)
      shiny::updateTextInput(session, "enr_ai_model", value = "")
      shiny::updateTextInput(session, "enr_terms", value = "")
      shiny::updateRadioButtons(session, "enr_display", selected = d$enr_display)
    }
    state$bump <- state$bump + 1L
  }
  shiny::observeEvent(input$btn_reset, ignoreNULL = TRUE, do_reset())

  # ---- outputs ---------------------------------------------------------------
  output$inspector <- shiny::renderUI({
    # Perf: rebuild only on mode switch / ui_token (reset, upload, reorder) and
    # when the file list changes (the per-file track tabs come from it) — never
    # on state$s field writes (toggles), which used to destroy and re-bind
    # every inspector input (selectize, fileInput) on every click.
    state$mode; state$ui_token; state$files_token
    shiny::isolate(render_panes(build_inspector(state$mode, state$s),
                                active = state$ipane))
  })

  output$canvas_topbar <- shiny::renderUI({
    parsed <- parse_region(trimws(input$region %||% state$region))
    if (!parsed$ok) {
      return(shiny::tags$span(class = "ct-span", "invalid region"))
    }
    span <- parsed$end - parsed$start + 1L
    shiny::tagList(
      shiny::tags$span(class = "ct-region", sprintf("%s:%s-%s",
        parsed$chrom, fmt_num(parsed$start), fmt_num(parsed$end))),
      shiny::tags$span(class = "ct-span", paste0("(", fmt_span(span), ")")),
      shiny::div(class = "ct-right",
        shiny::tags$span(class = "build-badge", MODE_LABELS[[state$mode]] %||% "")))
  })

  output$status_banner <- shiny::renderUI({
    st <- state$status
    kind <- st$kind %||% "READY"
    label <- switch(kind,
      OK = "[OK]", WARN = "[WARN]", ERROR = "[ERROR]", RUNNING = "[RUNNING]",
      NOTICE = "[NOTICE]", "READY")
    pasted <- st$msg %||% ""
    elapsed <- if (!is.null(st$elapsed) && st$elapsed > 0)
      sprintf(" (%.2fs elapsed)", st$elapsed / 1000) else ""
    shiny::div(class = paste0("status-", tolower(kind)),
      sprintf("%s %s%s", label, sub("^\\[[A-Z]+\\] ?", "", pasted), elapsed))
  })

  output$footer_info <- shiny::renderUI({
    parsed <- parse_region(trimws(input$region %||% state$region))
    if (!parsed$ok) return(NULL)
    span <- parsed$end - parsed$start + 1L
    tick <- max(1L, round(span / 10))
    shiny::div(class = "footer-line",
      sprintf("Scale ~%s/tick \u00b7 %s:%s-%s \u00b7 span %s",
        fmt_span(tick), parsed$chrom, fmt_num(parsed$start), fmt_num(parsed$end),
        fmt_span(span)))
  })

  output$canvas_area <- shiny::renderUI({
    res <- state$plot
    if (is.null(res) || is.null(res$result)) {
      shiny::div(class = "placeholder",
        "No figure yet — configure inputs and press Go (Ctrl+Enter).")
    } else if (identical(res$result$kind, "table")) {
      DT::DTOutput("result_table")
    } else if (identical(res$result$kind, "md")) {
      shiny::verbatimTextOutput("md_out", placeholder = TRUE)
    } else {
      shiny::plotOutput("plot_canvas")
    }
  })

  dims <- shiny::reactive({
    res <- state$plot
    vw <- as.numeric(state$vw_w)
    if (is.null(res) || is.null(res$result) || identical(res$result$kind, "table")) {
      return(list(w = vw, h = 420))
    }
    aw <- res$result$attrs[["w"]] %||% 10
    ah <- res$result$attrs[["h"]] %||% 6
    h <- round(vw * ah / aw)
    vh <- as.numeric(input$vw_h %||% 900)
    h <- min(h, floor(0.92 * vh))
    h <- max(240, h)
    list(w = vw, h = h)
  })

  output$plot_canvas <- shiny::renderPlot({
    res <- state$plot
    if (!is.null(res) && !is.null(res$result) && !identical(res$result$kind, "table")) {
      draw_plot(res$result$object)
    }
  }, width = function() dims()$w, height = function() dims()$h)

  # result tables (Analysis mode views; the segmeth table left with the mode)
  output$result_table <- DT::renderDataTable({
    res <- state$plot
    if (is.null(res) || is.null(res$result)) return(data.frame())
    DT::datatable(res$result$object,
      options = list(pageLength = 25, scrollX = TRUE, dom = "ftip"),
      rownames = FALSE, class = "compact")
  })

  output$md_out <- shiny::renderText({
    res <- state$plot
    if (!is.null(res) && !is.null(res$result) &&
        identical(res$result$kind, "md")) {
      as.character(res$result$object)
    } else {
      "no AI report yet - run Go with the AI report view selected"
    }
  })

  # ---- console: R code / logs / data summary ----
  output$code_block <- shiny::renderUI({
    code <- state$code
    if (is.null(code) || !nzchar(code)) {
      code <- paste0(
        "# configure inputs and press Go (Ctrl+Enter)\n",
        "p <- ggMod::plot_locus(region = \"", state$region, "\")")
    }
    # raw text feeds app.js highlighting (#code_block gets the rendered lines)
    shiny::tagList(
      shiny::tags$div(id = "code_raw", style = "display:none", code))
  })

  output$log_pane <- shiny::renderUI({
    msgs <- state$status$msgs
    if (is.null(msgs) || length(msgs) == 0) {
      return(shiny::div(class = "log-empty",
        "No package messages for the last run."))
    }
    shiny::tags$div(class = "log-body", paste(unique(msgs), collapse = "\n"))
  })

  output$summary_pane <- shiny::renderUI({
    cfg <- state$cfg
    if (is.null(cfg)) {
      return(shiny::div(class = "log-empty", "Run once to populate the summary."))
    }
    file_paths <- switch(state$mode,
      locus      = c(bam_files = "bam_files", gtf = "gtf_file"),
      multiomics = c(bam = "bam_files", bigwig = "bw_files", gtf = "gtf_file"),
      bigwig  = c(bigwig = "bw_files", gtf = "gtf_file", bed = "bed_files",
                  links = "link_files", matrix = "ht_matrix"),
      qc      = c(bam = "qc_bam"),
      enrich  = c(regions = "enr_regions", gtf = "enr_gtf", background = "enr_bg",
                  cpg = "enr_cpg"),
      character(0))
    rows <- list()
    for (k in names(file_paths)) {
      v <- cfg[[file_paths[[k]]]]
      v <- if (is.character(v)) paths_of(paste(v, collapse = ",")) else character(0)
      for (p in v) {
        exists <- file.exists(p)
        rows[[length(rows) + 1L]] <- shiny::tags$tr(
          shiny::tags$th(k),
          shiny::tags$td(paste0(basename(p),
            if (exists) paste0(" (", fmt_num(file.info(p)$size), " B)")
            else " [missing]")))
      }
    }
    res <- state$plot
    st <- state$status
    meta_rows <- list(
      shiny::tags$tr(shiny::tags$th("mode"), shiny::tags$td(state$mode)),
      shiny::tags$tr(shiny::tags$th("region"), shiny::tags$td(cfg$region %||% "-")),
      shiny::tags$tr(shiny::tags$th("last run"),
        shiny::tags$td(paste0(st$kind %||% "-", (st$msg %||% ""),
          if (!is.null(st$elapsed) && st$elapsed > 0)
            paste0(" (", sprintf("%.2f", st$elapsed / 1000), "s)") else ""))))
    if (state$mode %in% c("locus", "multiomics")) {
      meta_rows <- c(meta_rows, list(
        shiny::tags$tr(shiny::tags$th("mods"), shiny::tags$td(cfg$mods %||% "-")),
        shiny::tags$tr(shiny::tags$th("thresholds"),
          shiny::tags$td(paste0("meth >= ", cfg$meth_thresh, ", canonical >= ", cfg$can_thresh))),
        # one theme per block for multiomics, a single one for locus
        if (state$mode == "multiomics") {
          shiny::tags$tr(shiny::tags$th("themes"), shiny::tags$td(paste0(
            "signal ", cfg$bw_theme %||% "-", " / reads ",
            cfg$locus_theme %||% "-")))
        } else {
          shiny::tags$tr(shiny::tags$th("theme"),
            shiny::tags$td(cfg$theme %||% "-"))
        }))
    }
    if (!is.null(res) && !is.null(res$meta)) {
      meta_rows <- c(meta_rows, list(
        shiny::tags$tr(shiny::tags$th("source"), shiny::tags$td(res$meta$source %||% "-")),
        shiny::tags$tr(shiny::tags$th("calls"), shiny::tags$td(
          if (!is.null(res$meta$span)) paste0(res$meta$mods, " \u00b7 span ",
                                              fmt_span(res$meta$span)) else "-"))))
    }
    shiny::tags$table(class = "sum-table",
      shiny::tags$tbody(shiny::tagList(meta_rows, rows)))
  })

  # ---- export (topbar) + script download --------------------------------------
  output$btn_download <- shiny::downloadHandler(
    filename = function() {
      fmt <- input$export_format %||% "png"
      sprintf("%s-%s.%s", state$mode,
        gsub("[:\\/ ]", "_", state$region %||% DEFAULT_REGION), fmt)
    },
    content = function(file) {
      res <- state$plot
      if (is.null(res) || is.null(res$result)) {
        stop("Nothing to export — run Go first.")
      }
      fmt <- input$export_format %||% "png"
      if (identical(res$result$kind, "md")) {
        writeLines(as.character(res$result$object), file)
        return(invisible(file))
      }
      if (identical(res$result$kind, "table")) {
        if (identical(fmt, "csv")) utils::write.csv(res$result$object, file, row.names = FALSE)
        else utils::write.table(res$result$object, file, sep = "\t",
                                row.names = FALSE, quote = FALSE)
        return(invisible(file))
      }
      export_plot_file(res$result, fmt, dirname(file),
                       tools::file_path_sans_ext(basename(file)),
                       width = input$fig_w, height = input$fig_h,
                       dpi = input$fig_dpi, bg = input$fig_bg)
    }
  )

  output$btn_dl_script <- shiny::downloadHandler(
    filename = function() sprintf("ggMod-%s.R", state$mode),
    content = function(file) {
      code <- state$code
      if (is.null(code) || !nzchar(code)) code <- "# nothing generated yet"
      writeLines(c(
        "# Generated by the ggMod WebUI",
        sprintf("# mode: %s \u00b7 %s", state$mode, Sys.time()),
        sprintf("# region: %s", state$region %||% "-"),
        "",
        code),
        file)
      invisible(file)
    }
  )

  # ---- modals: Help / Examples / Session / Settings ---------------------------
  shiny::observeEvent(input$btn_help, ignoreNULL = TRUE, {
    shiny::showModal(shiny::modalDialog(
      title = "ggMod WebUI — quick guide",
      easyClose = TRUE, size = "m",
      shiny::tagList(
        shiny::p(shiny::strong("Genome Viewer"), " — per-read methylation from BAM (plot_locus). ",
                 shiny::strong("BigWig"), " — signal tracks with BED/links/heatmap (plot_bigwig). ",
                 shiny::strong("Circos"), " — circular multi-track overview (plot_circos_bigwig). ",
                 shiny::strong("QC"), " — modification QC composites. ",
                 shiny::strong("Analysis"), " — region annotation & enrichment."),
        shiny::p(shiny::strong("Left panel"), ": tick tracks on/off; drag the order list to reorder file-based tracks."),
        shiny::p(shiny::strong("Toolbar"), ": View by Gene jumps to a gene (needs GTF); the span dropdown recentres the window; Ctrl+Enter runs Go."),
        shiny::p(shiny::strong("R Code tab"), ": live native ggMod calls — Copy or Download script to reproduce the figure in RStudio."),
        shiny::p(shiny::strong("Performance"), ": parses are cached per (BAM, mods, thresholds); aesthetic-only changes re-render in ~0.1–0.3 s."),
        shiny::p(shiny::strong("Export"), ": top-right button, format next to it; Width/Height/DPI in Figure Settings apply to the saved file.")
      )
    ))
  })

  shiny::observeEvent(input$btn_examples, ignoreNULL = TRUE, {
    shiny::showModal(shiny::modalDialog(
      title = "Load an example",
      easyClose = TRUE,
      shiny::p("Loads the built-in default configuration for a mode (uses the repo's test fixtures when present; otherwise fields start empty for you to fill)."),
      footer = shiny::tagList(
        shiny::actionButton("btn_ex_locus", "Genome Viewer", class = "nav-ghost"),
        shiny::actionButton("btn_ex_multiomics", "MultiOmics", class = "nav-ghost"),
        shiny::actionButton("btn_ex_bigwig", "BigWig", class = "nav-ghost"),
        shiny::actionButton("btn_ex_qc", "QC", class = "nav-ghost"),
        shiny::actionButton("btn_ex_enrich", "Analysis", class = "nav-ghost"),
        shiny::modalButton("Close"))
    ))
  })
  ex_load <- function(m) {
    state$mode <- m
    state$s <- example_state(m)
    state$plot <- NULL
    # Examples carry their own window: the final dataset spans mouse chr8/chrM
    # (bigWig/circos) and human chr17/chr19 (ONT/PacBio), so a single shared
    # default cannot serve them.
    reg <- state$s$region %||% DEFAULT_REGION
    state$region <- reg
    state$ui_token <- state$ui_token + 1L
    state$status <- list(kind = "READY",
      msg = sprintf("[READY] %s example loaded — press Go (Ctrl+Enter).", m), elapsed = 0)
    shiny::updateTextInput(session, "region", value = reg)
    state$code <- build_code(m, collect_cfg())
    shiny::removeModal()
    state$bump <- state$bump + 1L
  }
  shiny::observeEvent(input$btn_ex_locus,   ignoreNULL = TRUE, ex_load("locus"))
  shiny::observeEvent(input$btn_ex_multiomics, ignoreNULL = TRUE, ex_load("multiomics"))
  shiny::observeEvent(input$btn_ex_bigwig,  ignoreNULL = TRUE, ex_load("bigwig"))
  shiny::observeEvent(input$btn_ex_qc,      ignoreNULL = TRUE, ex_load("qc"))
  shiny::observeEvent(input$btn_ex_enrich,  ignoreNULL = TRUE, ex_load("enrich"))

  shiny::observeEvent(input$btn_session, ignoreNULL = TRUE, {
    n_entries <- length(list.files(CACHE_ROOT))
    shiny::showModal(shiny::modalDialog(
      title = "Session",
      easyClose = TRUE,
      shiny::tags$pre(paste(
        paste0("R        : ", R.version.string),
        paste0("ggMod    : ", utils::packageVersion("ggMod")),
        paste0("mode     : ", state$mode),
        paste0("region   : ", state$region %||% "-"),
        paste0("cache    : ", CACHE_ROOT),
        paste0("entries  : ", n_entries),
        paste0("uploads  : ", file.path(UPLOAD_DIR, session$token)),
        paste0("exports  : ", EXPORT_DIR),
        sep = "\n"))
    ))
  })

  shiny::observeEvent(input$btn_settings, ignoreNULL = TRUE, {
    g <- state$s$genome %||% ""
    shiny::showModal(shiny::modalDialog(
      title = "Settings",
      easyClose = TRUE,
      shiny::tags$h5(class = "annot-sec", "Version"),
      shiny::tags$div(class = "annot-card ok",
        shiny::tags$div(class = "annot-body",
          shiny::tags$b("ggMod ", APP_VERSION),
          shiny::tags$div(class = "annot-meta",
            "This WebUI ships inside the installed ggMod package, so it always",
            " matches the library it drives."),
          shiny::tags$div(class = "annot-meta",
            "To update: reinstall the package (R CMD INSTALL . or",
            " remotes::install_github(\"...\")) and restart the app \u2014 the",
            " cached annotations are kept."))),
      shiny::tags$h5(class = "annot-sec", "Cache"),
      shiny::p("The two-layer cache keeps parsed BAM data in memory and the",
               " current window as a tabix dir under output/webui_cache/.",
               " Clear it to force a full re-parse."),
      if (nzchar(g))
        shiny::p(class = "annot-meta",
          "Genome annotation cache: ",
          shiny::tags$code(tryCatch(ggMod:::annotation_cache_dir(),
                                    error = function(e) "(unavailable)"))),
      footer = shiny::tagList(
        shiny::actionButton("btn_annot_browse2", "Genome annotations",
                            class = "nav-ghost"),
        shiny::actionButton("btn_cache_clear", "Clear cache", class = "nav-ghost"),
        shiny::actionButton("btn_reset_session", "Reset session", class = "nav-ghost"),
        shiny::modalButton("Close"))
    ))
  })

  shiny::observeEvent(input$btn_annot_browse2, {
    shiny::showModal(annotation_browser_modal())
  })
  shiny::observeEvent(input$btn_cache_clear, ignoreNULL = TRUE, {
    cache$clear()
    shiny::showNotification("Cache cleared — next run re-parses from the BAMs.",
                            type = "message", duration = 4)
  })
  shiny::observeEvent(input$btn_reset_session, ignoreNULL = TRUE, {
    shiny::removeModal()
    do_reset()
  })
}
