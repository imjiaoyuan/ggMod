# =============================================================================
# ggMod WebUI — server logic
#
# State model
# -----------
#   state$mode   : "locus" | "bigwig" | "segmeth" | "qc" | "enrich"
#   state$s      : per-mode config fallback (survives input element
#                  re-renders on mode switch; track toggles live here)
#   state$cfg    : fully merged config for the CURRENT execution
#   state$plot   : last run_mode() result (object kept in memory, never
#                  re-read from disk for aesthetic-only changes)
#   state$bump   : reactive counter — every execution trigger increments it
# ---------------------------------------------------------------------------

fieldset <- function(title, ...) {
  shiny::div(class = "fs",
    shiny::div(class = "fs-title", title),
    ...
  )
}

inp_label <- function(txt) shiny::tags$label(class = "inp-label", txt)

build_inspector <- function(mode, s, session) {
  d <- default_state()[[mode]]
  pick <- function(id, field = id, def = d[[field]]) {
    v <- input_get(session, id)
    if (is.null(v)) s[[field]] %||% def else v
  }
  if (mode == "locus") {
    shiny::tagList(
      fieldset("DATA SOURCES",
        inp_label("BAM (comma-separated for multi-sample)"),
        upload_field("up_bam_files", "Upload BAM(s)", multiple = TRUE),
        shiny::textInput("bam_files", NULL,
          value = paste(s$bam_files, collapse = ", "), width = "100%"),
        inp_label("GTF (optional)"),
        upload_field("up_gtf_file", "Upload GTF", multiple = FALSE),
        shiny::textInput("gtf_file", NULL, value = s$gtf_file %||% "", width = "100%"),
        inp_label("Gene biotype filter (comma-separated, e.g. protein_coding,lncRNA)"),
        shiny::textInput("gene_biotype", NULL, value = s$gene_biotype %||% "", width = "100%"),
        inp_label("Exclude genes (regex, e.g. ^Gm[0-9]+$)"),
        shiny::textInput("exclude_genes", NULL, value = s$exclude_genes %||% "", width = "100%")
      ),
      fieldset("MODULATION & FILTER",
        inp_label("Modifications"),
        shiny::selectInput("mods", NULL,
          choices = if (isTRUE(s$rna_mode %||% d$rna_mode)) MOD_RNA else MOD_DNA,
          selected = s$mods %||% d$mods, multiple = TRUE, width = "100%"),
        shiny::checkboxInput("rna_mode", "RNA mode (m6A/m5C naming)", isTRUE(s$rna_mode %||% d$rna_mode)),
        shiny::checkboxInput("show_ambiguous", "Show ambiguous calls (gray dots; stats unaffected)",
          isTRUE(s$show_ambiguous %||% d$show_ambiguous)),
        shiny::checkboxInput("exon_filter", "RNA exon-only marks (needs GTF)",
          isTRUE(s$exon_filter %||% d$exon_filter)),
        inp_label("Prob thresholds"),
        shiny::div(class = "dual",
          shiny::tags$span("meth",
            shiny::numericInput("meth_thresh", NULL,
              value = s$meth_thresh %||% d$meth_thresh, min = 0, max = 1, step = 0.05, width = "90px")),
          shiny::tags$span("can",
            shiny::numericInput("can_thresh", NULL,
              value = s$can_thresh %||% d$can_thresh, min = 0, max = 1, step = 0.05, width = "90px"))
        ),
        shiny::div(class = "dual",
          shiny::tags$span("min MAPQ",
            shiny::numericInput("min_mapq", NULL,
              value = s$min_mapq %||% d$min_mapq, min = 0, max = 255, step = 1, width = "90px")),
          shiny::tags$span("motif",
            shiny::textInput("motif", NULL, value = s$motif %||% "", width = "120px"))
        )
      ),
      fieldset("AESTHETICS & LAYOUT",
        shiny::div(class = "dual",
          shiny::tags$span("kernel",
            theme_select("smooth_func", NULL, KERNELS, s$smooth_func %||% d$smooth_func)),
          shiny::tags$span("span",
            shiny::numericInput("smooth_window_size", NULL,
              value = s$smooth_window_size %||% d$smooth_window_size, min = 1, step = 50, width = "90px"))
        ),
        shiny::div(class = "dual",
          shiny::tags$span("theme",
            theme_select("theme", NULL, THEMES_LOCUS, s$theme %||% d$theme)),
          shiny::tags$span("colors",
            theme_select("color_preset", NULL, COLOR_PRESETS, s$color_preset %||% d$color_preset))
        ),
        shiny::div(class = "dual",
          shiny::tags$span("utr ratio",
            shiny::numericInput("utr_ratio", NULL,
              value = s$utr_height_ratio %||% d$utr_height_ratio,
              min = 0.1, max = 1, step = 0.1, width = "90px"))
        ),
        inp_label("Track toggles live on the canvas pills above the plot.")
      )
    )
  } else if (mode == "bigwig") {
    shiny::tagList(
      fieldset("DATA SOURCES",
        inp_label("BigWig files (comma-separated)"),
        upload_field("up_bw_files", "Upload bigWig(s)", multiple = TRUE),
        shiny::textInput("bw_files", NULL,
          value = paste(s$bw_files, collapse = ", "), width = "100%"),
        inp_label("Track labels (comma-separated, optional)"),
        shiny::textInput("bw_labels", NULL, value = s$bw_labels %||% "", width = "100%"),
        inp_label("Track colors (comma-separated hex, optional)"),
        shiny::textInput("bw_colors", NULL, value = s$bw_colors %||% "", width = "100%"),
        inp_label("GTF (gene track, optional)"),
        upload_field("up_bw_gtf", "Upload GTF (gene track)", multiple = FALSE),
        shiny::textInput("bw_gtf", NULL, value = s$gtf_file %||% "", width = "100%"),
        inp_label("Gene biotype filter (comma-separated, e.g. protein_coding,lncRNA)"),
        shiny::textInput("bw_biotype", NULL, value = s$gene_biotype %||% "", width = "100%"),
        inp_label("Exclude genes (regex, e.g. ^Gm[0-9]+$)"),
        shiny::textInput("bw_exclude", NULL, value = s$exclude_genes %||% "", width = "100%")
      ),
      fieldset("BED TRACKS",
        inp_label("BED files (comma-separated, optional)"),
        upload_field("up_bw_bed", "Upload BED(s)", multiple = TRUE),
        shiny::textInput("bw_bed_files", NULL,
          value = paste(s$bed_files %||% "", collapse = ", "), width = "100%"),
        inp_label("Track labels (optional)"),
        shiny::textInput("bw_bed_labels", NULL, value = s$bed_labels %||% "", width = "100%"),
        inp_label("Fill colors (comma-separated hex, optional)"),
        shiny::textInput("bw_bed_colors", NULL, value = s$bed_colors %||% "", width = "100%"),
        shiny::div(class = "dual",
          shiny::tags$span("height",
            shiny::numericInput("bw_bed_height", NULL,
              value = s$bed_height %||% 0.1, min = 0.01, max = 1, step = 0.05,
              width = "90px")),
          shiny::tags$span("space",
            shiny::numericInput("bw_bed_space", NULL,
              value = s$bed_space %||% 0.2, min = 0, max = 2, step = 0.05,
              width = "90px"))
        )
      ),
      fieldset("LINK TRACKS",
        inp_label("Link files (comma-separated, optional; BED5 score = value)"),
        upload_field("up_bw_links", "Upload link file(s)", multiple = TRUE),
        shiny::textInput("bw_link_files", NULL,
          value = paste(s$link_files %||% "", collapse = ", "), width = "100%"),
        inp_label("Track labels (optional)"),
        shiny::textInput("bw_link_labels", NULL, value = s$link_labels %||% "", width = "100%"),
        inp_label("Static colors (comma-separated hex, optional)"),
        shiny::textInput("bw_link_colors", NULL, value = s$link_colors %||% "", width = "100%"),
        shiny::div(class = "dual",
          shiny::tags$span("color col",
            shiny::textInput("bw_link_color_col", NULL,
              value = s$link_color_col %||% "value", width = "90px")),
          shiny::tags$span("palette",
            shiny::textInput("bw_link_palette", NULL,
              value = s$link_palette %||% "", width = "90px"))
        ),
        shiny::div(class = "dual",
          shiny::tags$span("linewidth",
            shiny::numericInput("bw_link_linewidth", NULL,
              value = s$link_linewidth %||% 0.5, min = 0.1, max = 5, step = 0.1,
              width = "90px")),
          shiny::tags$span("arc height",
            shiny::numericInput("bw_link_arc_height", NULL,
              value = s$link_arc_height %||% 0.5, min = 0.05, max = 0.95,
              step = 0.05, width = "90px"))
        ),
        shiny::div(class = "dual",
          shiny::tags$span("linetype",
            theme_select("bw_link_linetype", NULL,
              c("solid", "dashed", "dotted", "dotdash", "longdash", "twodash"),
              s$link_linetype %||% "solid")),
          shiny::tags$span("space",
            shiny::numericInput("bw_link_space", NULL,
              value = s$link_space %||% 0.2, min = 0, max = 2, step = 0.05,
              width = "90px"))
        )
      ),
      fieldset("EXPRESSION HEATMAP",
        inp_label("Matrix file (tsv/csv; row/column names = track labels)"),
        upload_field("up_bw_htmat", "Upload matrix", multiple = FALSE),
        shiny::textInput("bw_ht_matrix", NULL,
          value = paste(s$ht_matrix %||% "", collapse = ", "), width = "100%"),
        inp_label("Colors (low,high hex)"),
        shiny::textInput("bw_ht_color", NULL, value = s$ht_color %||% "", width = "100%"),
        inp_label("Color range (e.g. -2,0,2)"),
        shiny::textInput("bw_ht_range", NULL, value = s$ht_range %||% "", width = "100%"),
        shiny::div(class = "dual",
          shiny::tags$span("scale",
            theme_select("bw_ht_scale", NULL, c("row", "none"),
              s$ht_scale %||% d$ht_scale)),
          shiny::tags$span("position",
            theme_select("bw_ht_pos", NULL, c("right", "left"),
              s$ht_pos %||% d$ht_pos))
        )
      ),
      fieldset("RENDERING",
        shiny::div(class = "dual",
          shiny::tags$span("theme",
            theme_select("bw_theme", NULL, THEMES_BIGWIG, s$theme %||% d$theme)),
          shiny::tags$span("y scale",
            theme_select("bw_yscale", NULL, c("free", "fixed"), s$y_scale %||% d$y_scale))
        ),
        shiny::div(class = "dual",
          shiny::checkboxInput("bw_gene_track", "Gene track", isTRUE(s$show_gene_track %||% d$show_gene_track)),
          shiny::checkboxInput("bw_heatmap", "Heatmap mode", isTRUE(s$heatmap %||% d$heatmap))
        ),
        shiny::checkboxInput("bw_ylim", "Show Y axis limits", isTRUE(s$show_ylim %||% d$show_ylim)),
        shiny::div(class = "dual",
          shiny::tags$span("utr ratio",
            shiny::numericInput("bw_utr_ratio", NULL,
              value = s$utr_height_ratio %||% d$utr_height_ratio,
              min = 0.1, max = 1, step = 0.1, width = "90px"))
        ),
        inp_label("Bin size (bp, empty = auto)"),
        shiny::numericInput("bw_binsize", NULL,
          value = s$bin_size %||% NA, min = 1, step = 100, width = "120px")
      )
    )
  } else if (mode == "segmeth") {
    shiny::tagList(
      fieldset("DATA SOURCES",
        inp_label("BAM files (comma-separated)"),
        upload_field("up_seg_bams", "Upload BAM(s)", multiple = TRUE),
        shiny::textInput("seg_bams", NULL,
          value = paste(s$bam_files, collapse = ", "), width = "100%"),
        inp_label("Intervals BED (BED3+)"),
        upload_field("up_seg_bed", "Upload intervals BED", multiple = FALSE),
        shiny::textInput("seg_bed", NULL, value = s$intervals_bed %||% "", width = "100%")
      ),
      fieldset("MODULATION & FILTER",
        inp_label("Modifications"),
        shiny::selectInput("seg_mods", NULL,
          choices = if (isTRUE(s$rna_mode %||% d$rna_mode)) MOD_RNA else MOD_DNA,
          selected = s$mods %||% d$mods, multiple = TRUE, width = "100%"),
        shiny::checkboxInput("seg_rna", "RNA mode", isTRUE(s$rna_mode %||% d$rna_mode)),
        shiny::div(class = "dual",
          shiny::tags$span("meth",
            shiny::numericInput("seg_meth", NULL,
              value = s$meth_thresh %||% d$meth_thresh, min = 0, max = 1, step = 0.05, width = "90px")),
          shiny::tags$span("can",
            shiny::numericInput("seg_can", NULL,
              value = s$can_thresh %||% d$can_thresh, min = 0, max = 1, step = 0.05, width = "90px"))
        ),
        shiny::checkboxInput("seg_dmr", "Predict DMRs", isTRUE(s$predict_dmr %||% d$predict_dmr)),
        shiny::div(class = "dual", id = "dmr-params",
          shiny::tags$span("minreads",
            shiny::numericInput("seg_minreads", NULL,
              value = s$dmr_minreads %||% d$dmr_minreads, min = 1, step = 1, width = "90px")),
          shiny::tags$span("minratio",
            shiny::numericInput("seg_minratio", NULL,
              value = s$dmr_minratio %||% d$dmr_minratio, min = 0, max = 1, step = 0.01, width = "90px"))
        )
      )
    )
  } else if (mode == "qc") {
    shiny::tagList(
      fieldset("DATA SOURCES",
        inp_label("BAM file"),
        upload_field("up_qc_bam", "Upload BAM (QC)", multiple = FALSE),
        shiny::textInput("qc_bam", NULL, value = s$qc_bam %||% "", width = "100%"),
        inp_label("Max reads to parse"),
        shiny::numericInput("qc_maxreads", NULL, value = s$max_reads %||% 20000,
                            min = 100, step = 1000, width = "150px"),
        shiny::checkboxInput("qc_rna", "RNA mode", isTRUE(s$rna_mode %||% d$rna_mode))
      ),
      fieldset("REPORT",
        inp_label("QC figure"),
        theme_select("qc_plot", NULL,
          c("composition" = "composition (4-in-1)", "genomic" = "genomic (3-in-1)",
            "frequency" = "per-chromosome frequency",
            "density" = "probability density", "landscape" = "genome landscape",
            "metagene" = "metagene profile"),
          s$qc_plot %||% d$qc_plot),
        inp_label("Chromosome (genomic mode, optional)"),
        shiny::textInput("qc_chrom", NULL, value = s$qc_chrom %||% "", width = "100%"),
        inp_label("Bin width (bp, landscape/genomic)"),
        shiny::numericInput("qc_binwidth", NULL, value = s$bin_width %||% 1e5,
                            min = 1000, step = 10000, width = "150px")
      )
    )
  } else if (mode == "enrich") {
    shiny::tagList(
      fieldset("DATA SOURCES",
        inp_label("Regions (BED / dmr TSV / annotate TSV)"),
        upload_field("up_enr_regions", "Upload regions", multiple = FALSE),
        shiny::textInput("enr_regions", NULL, value = s$enr_regions %||% "", width = "100%"),
        inp_label("GTF"),
        upload_field("up_enr_gtf", "Upload GTF", multiple = FALSE),
        shiny::textInput("enr_gtf", NULL, value = s$enr_gtf %||% d$enr_gtf, width = "100%"),
        inp_label("Background regions (assayed space; enables feature enrichment)"),
        upload_field("up_enr_bg", "Upload background", multiple = FALSE),
        shiny::textInput("enr_bg", NULL, value = s$enr_bg %||% "", width = "100%"),
        inp_label("CpG island BED (optional)"),
        upload_field("up_enr_cpg", "Upload CpG BED", multiple = FALSE),
        shiny::textInput("enr_cpg", NULL, value = s$enr_cpg %||% "", width = "100%")
      ),
      fieldset("GENE WINDOWS",
        shiny::div(class = "dual",
          shiny::tagList(
            inp_label("Upstream [kb]"),
            shiny::numericInput("enr_upkb", NULL,
              value = s$enr_upkb %||% d$enr_upkb, min = 0, step = 1, width = "90px")),
          shiny::tagList(
            inp_label("Downstream [kb]"),
            shiny::numericInput("enr_downkb", NULL,
              value = s$enr_downkb %||% d$enr_downkb, min = 0, step = 1, width = "90px"))
        ),
        inp_label("Top rows per table (also caps the AI prompt)"),
        shiny::numericInput("enr_topn", NULL,
          value = s$enr_topn %||% d$enr_topn, min = 1, max = 500, width = "90px")
      ),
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
      fieldset("DISPLAY",
        inp_label("Result view"),
        shiny::radioButtons("enr_display", NULL,
          choices = c("Feature enrichment" = "features", "Gene targets" = "genes",
                      "GO" = "go", "KEGG" = "kegg", "GREAT" = "great",
                      "AI report" = "ai"),
          selected = s$enr_display %||% d$enr_display, width = "100%")
      )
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
    status = list(kind = "READY", msg = "[READY] Configure inputs, then EXECUTE (Ctrl+Enter).", elapsed = 0),
    code = "",
    bump = 0L,
    vw_w = 960L
  )

  cache <- create_cache_manager()
  shiny::onStop(function() cache$clear())

  # ---- mode switching ----
  set_mode <- function(m) {
    if (state$mode == m) return()
    state$mode <- m
    d <- default_state()[[m]]
    s_old <- state$s
    state$s <- d
    state$plot <- NULL
    state$status <- list(kind = "READY",
      msg = sprintf("[READY] %s mode — configure inputs, then EXECUTE (Ctrl+Enter).", m),
      elapsed = 0)
  }
  shiny::observeEvent(input$btn_mode_locus,   set_mode("locus"),   ignoreNULL = TRUE)
  shiny::observeEvent(input$btn_mode_bigwig,  set_mode("bigwig"),  ignoreNULL = TRUE)
  shiny::observeEvent(input$btn_mode_segmeth, set_mode("segmeth"), ignoreNULL = TRUE)
  shiny::observeEvent(input$btn_mode_qc,      set_mode("qc"),      ignoreNULL = TRUE)
  shiny::observeEvent(input$btn_mode_enrich, set_mode("enrich"), ignoreNULL = TRUE)

  # ---- browser file uploads: copy to a session dir, auto-fill the path ----
  for (.up in names(UPLOAD_FIELDS)) {
    local({
      up_id <- .up
      shiny::observeEvent(input[[up_id]], {
        info <- input[[up_id]]
        if (is.null(info)) return()
        meta <- UPLOAD_FIELDS[[up_id]]
        paths <- store_uploaded(info, session$token, up_id)
        if (length(paths) == 0L) return()
        shiny::updateTextInput(session, meta$text, value = paste(paths, collapse = ", "))
        state$s[[meta$state]] <- paths
      }, ignoreNULL = TRUE)
    })
  }

  # ---- config collection (memory + input merge) ----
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
    if (mode == "locus") {
      list(region = reg,
        bam_files = split_csv(pick("bam_files", paste(s$bam_files, collapse = ", "))),
        gtf_file  = pick("gtf_file", s$gtf_file %||% d$gtf_file),
        gene_biotype = pick("gene_biotype", s$gene_biotype %||% ""),
        exclude_genes = pick("exclude_genes", s$exclude_genes %||% ""),
        mods = mods_of("mods", s$mods %||% d$mods),
        rna_mode = isTRUE(pick("rna_mode", isTRUE(s$rna_mode))),
        meth_thresh = num("meth_thresh", s$meth_thresh %||% d$meth_thresh),
        can_thresh  = num("can_thresh", s$can_thresh %||% d$can_thresh),
        min_mapq    = num("min_mapq", s$min_mapq %||% d$min_mapq),
        motif = pick("motif", s$motif %||% ""),
        smooth_func = pick("smooth_func", s$smooth_func %||% d$smooth_func),
        smooth_window_size = num("smooth_window_size", s$smooth_window_size %||% d$smooth_window_size),
        utr_height_ratio = num("utr_ratio", s$utr_height_ratio %||% d$utr_height_ratio),
        theme = pick("theme", s$theme %||% d$theme),
        color_preset = pick("color_preset", s$color_preset %||% d$color_preset),
        show_gene = isTRUE(s$show_gene), show_smoothed = isTRUE(s$show_smoothed),
        show_read = isTRUE(s$show_read), show_canonical = isTRUE(s$show_canonical),
        show_ambiguous = isTRUE(pick("show_ambiguous", isTRUE(s$show_ambiguous))),
        exon_filter = isTRUE(pick("exon_filter", isTRUE(s$exon_filter))),
        show_link = isTRUE(s$show_link), show_coverage = isTRUE(s$show_coverage))
    } else if (mode == "bigwig") {
      list(region = reg,
        bw_files = split_csv(pick("bw_files", paste(s$bw_files, collapse = ", "))),
        bw_labels = pick("bw_labels", s$bw_labels %||% ""),
        bw_colors = pick("bw_colors", s$bw_colors %||% ""),
        gtf_file = pick("bw_gtf", s$gtf_file %||% d$gtf_file),
        gene_biotype = pick("bw_biotype", s$gene_biotype %||% ""),
        exclude_genes = pick("bw_exclude", s$exclude_genes %||% ""),
        theme = pick("bw_theme", s$theme %||% d$theme),
        heatmap = isTRUE(pick("bw_heatmap", isTRUE(s$heatmap))),
        y_scale = pick("bw_yscale", s$y_scale %||% d$y_scale),
        show_gene_track = isTRUE(pick("bw_gene_track", isTRUE(s$show_gene_track))),
        show_ylim = isTRUE(pick("bw_ylim", isTRUE(s$show_ylim))),
        utr_height_ratio = num("bw_utr_ratio", s$utr_height_ratio %||% d$utr_height_ratio),
        bin_size = num("bw_binsize", s$bin_size %||% d$bin_size),
        bed_files = pick("bw_bed_files", s$bed_files %||% ""),
        bed_labels = pick("bw_bed_labels", s$bed_labels %||% ""),
        bed_colors = pick("bw_bed_colors", s$bed_colors %||% ""),
        bed_height = num("bw_bed_height", s$bed_height %||% d$bed_height),
        bed_space = num("bw_bed_space", s$bed_space %||% d$bed_space),
        link_files = pick("bw_link_files", s$link_files %||% ""),
        link_labels = pick("bw_link_labels", s$link_labels %||% ""),
        link_colors = pick("bw_link_colors", s$link_colors %||% ""),
        link_color_col = pick("bw_link_color_col", s$link_color_col %||% d$link_color_col),
        link_palette = pick("bw_link_palette", s$link_palette %||% ""),
        link_linewidth = num("bw_link_linewidth", s$link_linewidth %||% d$link_linewidth),
        link_linetype = pick("bw_link_linetype", s$link_linetype %||% d$link_linetype),
        link_arc_height = num("bw_link_arc_height", s$link_arc_height %||% d$link_arc_height),
        link_space = num("bw_link_space", s$link_space %||% d$link_space),
        ht_matrix = pick("bw_ht_matrix", s$ht_matrix %||% ""),
        ht_color = pick("bw_ht_color", s$ht_color %||% ""),
        ht_range = pick("bw_ht_range", s$ht_range %||% ""),
        ht_scale = pick("bw_ht_scale", s$ht_scale %||% d$ht_scale),
        ht_pos = pick("bw_ht_pos", s$ht_pos %||% d$ht_pos))
    } else if (mode == "segmeth") {
      list(region = reg,
        bam_files = split_csv(pick("seg_bams", paste(s$bam_files, collapse = ", "))),
        intervals_bed = pick("seg_bed", s$intervals_bed %||% d$intervals_bed),
        mods = mods_of("seg_mods", s$mods %||% d$mods),
        rna_mode = isTRUE(pick("seg_rna", isTRUE(s$rna_mode))),
        meth_thresh = num("seg_meth", s$meth_thresh %||% d$meth_thresh),
        can_thresh  = num("seg_can", s$can_thresh %||% d$can_thresh),
        predict_dmr = isTRUE(pick("seg_dmr", isTRUE(s$predict_dmr))),
        dmr_minreads = num("seg_minreads", s$dmr_minreads %||% d$dmr_minreads),
        dmr_minratio = num("seg_minratio", s$dmr_minratio %||% d$dmr_minratio))
    } else if (mode == "qc") {
      list(region = reg,
        qc_bam = pick("qc_bam", s$qc_bam %||% d$qc_bam),
        max_reads = num("qc_maxreads", s$max_reads %||% d$max_reads),
        qc_plot = pick("qc_plot", s$qc_plot %||% d$qc_plot),
        qc_chrom = pick("qc_chrom", s$qc_chrom %||% ""),
        bin_width = num("qc_binwidth", s$bin_width %||% d$bin_width),
        rna_mode = isTRUE(pick("qc_rna", isTRUE(s$rna_mode))))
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
        enr_display = pick("enr_display", s$enr_display %||% d$enr_display))
    }
  }

  # ---- region sync: user edits flow into state$region; nav/reset set it directly
  shiny::observeEvent(input$region, ignoreNULL = TRUE, {
    if (nzchar(trimws(input$region))) state$region <- trimws(input$region)
  })

  # ---- execution trigger ----
  shiny::observeEvent(input$btn_execute, ignoreNULL = TRUE, {
    state$bump <- state$bump + 1L
  })

  shiny::observeEvent(state$bump, ignoreInit = TRUE, {
    cfg <- collect_cfg()
    state$cfg <- cfg
    state$code <- build_code(state$mode, cfg)
    state$status <- list(kind = "RUNNING", msg = "[RUNNING] Executing...", elapsed = 0)
    res <- tryCatch(run_mode(state$mode, cfg, cache),
      error = function(e) list(status = "ERROR", msg = map_error(e, state$mode, cfg),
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
  }, ignoreNULL = TRUE)

  # ---- pill toggles (locus tracks, immediate, no re-parse) ----
  toggle <- function(id, field) {
    shiny::observeEvent(input[[id]], {
      state$s[[field]] <- !isTRUE(state$s[[field]])
      state$bump <- state$bump + 1L
    }, ignoreNULL = TRUE)
  }
  toggle("pill_read", "show_read")
  toggle("pill_smooth", "show_smoothed")
  toggle("pill_genes", "show_gene")
  toggle("pill_cov", "show_coverage")
  toggle("pill_link", "show_link")
  toggle("pill_canonical", "show_canonical")

  # RNA mods are discrete sites: flipping RNA mode on turns the smooth panel
  # off by default (the pill can still re-enable it explicitly).
  shiny::observeEvent(input$rna_mode, {
    if (state$mode != "locus") return()
    state$s$show_smoothed <- !isTRUE(input$rna_mode)
    state$bump <- state$bump + 1L
  })

  # ---- region navigation ----
  nav <- function(fn) {
    parsed <- parse_region(trimws(input$region %||% state$region))
    if (!parsed$ok) return()
    r <- fn(parsed)
    state$region <- sprintf("%s:%d-%d", r$chrom, r$start, r$end)
    shiny::updateTextInput(session, "region", value = state$region)
    state$bump <- state$bump + 1L
  }
  shiny::observeEvent(input$btn_step_back, ignoreNULL = TRUE, {
    nav(function(p) {
      sp <- p$end - p$start + 1L
      st <- max(1L, p$start - as.integer(sp / 2))
      list(chrom = p$chrom, start = st, end = st + sp - 1L)
    })
  })
  shiny::observeEvent(input$btn_step_fwd, ignoreNULL = TRUE, {
    nav(function(p) {
      sp <- p$end - p$start + 1L
      st <- p$start + as.integer(sp / 2)
      list(chrom = p$chrom, start = st, end = st + sp - 1L)
    })
  })
  shiny::observeEvent(input$btn_zoom_in, ignoreNULL = TRUE, {
    nav(function(p) {
      sp <- max(2L, as.integer((p$end - p$start + 1L) / 2))
      ctr <- as.integer((p$start + p$end) / 2)
      st <- max(1L, ctr - as.integer(sp / 2))
      list(chrom = p$chrom, start = st, end = st + sp - 1L)
    })
  })
  shiny::observeEvent(input$btn_zoom_out, ignoreNULL = TRUE, {
    nav(function(p) {
      sp <- min(5e7, as.integer((p$end - p$start + 1L) * 2))
      ctr <- as.integer((p$start + p$end) / 2)
      st <- max(1L, ctr - as.integer(sp / 2))
      list(chrom = p$chrom, start = st, end = st + sp - 1L)
    })
  })

  # ---- reset ----
  shiny::observeEvent(input$btn_reset, ignoreNULL = TRUE, {
    d <- default_state()[[state$mode]]
    prev_mode <- state$mode
    state$s <- d
    state$region <- DEFAULT_REGION
    state$plot <- NULL
    state$status <- list(kind = "READY",
      msg = "[READY] RESET — inputs restored to defaults. Press EXECUTE (Ctrl+Enter).",
      elapsed = 0)
    shiny::updateTextInput(session, "region", value = DEFAULT_REGION)
    # push defaults back into the input widgets for the current mode
    reset_inputs <- function() {
      if (prev_mode == "locus") {
        shiny::updateTextInput(session, "bam_files", value = paste(d$bam_files, collapse = ", "))
        shiny::updateTextInput(session, "gtf_file", value = d$gtf_file)
        shiny::updateSelectInput(session, "mods", selected = d$mods)
        shiny::updateCheckboxInput(session, "rna_mode", value = FALSE)
        shiny::updateCheckboxInput(session, "show_ambiguous", value = TRUE)
        shiny::updateCheckboxInput(session, "exon_filter", value = TRUE)
        shiny::updateNumericInput(session, "meth_thresh", value = d$meth_thresh)
        shiny::updateNumericInput(session, "can_thresh", value = d$can_thresh)
        shiny::updateNumericInput(session, "min_mapq", value = d$min_mapq)
        shiny::updateTextInput(session, "motif", value = "")
        shiny::updateSelectInput(session, "smooth_func", selected = d$smooth_func)
        shiny::updateNumericInput(session, "smooth_window_size", value = d$smooth_window_size)
        shiny::updateSelectInput(session, "theme", selected = d$theme)
        shiny::updateSelectInput(session, "color_preset", selected = d$color_preset)
      } else if (prev_mode == "bigwig") {
        shiny::updateTextInput(session, "bw_files", value = paste(d$bw_files, collapse = ", "))
        shiny::updateTextInput(session, "bw_labels", value = "")
        shiny::updateTextInput(session, "bw_colors", value = "")
        shiny::updateTextInput(session, "bw_gtf", value = d$gtf_file)
        shiny::updateSelectInput(session, "bw_theme", selected = d$theme)
        shiny::updateSelectInput(session, "bw_yscale", selected = d$y_scale)
        shiny::updateCheckboxInput(session, "bw_gene_track", value = TRUE)
        shiny::updateCheckboxInput(session, "bw_heatmap", value = FALSE)
        shiny::updateCheckboxInput(session, "bw_ylim", value = TRUE)
        shiny::updateNumericInput(session, "bw_binsize", value = NA)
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
      } else if (prev_mode == "segmeth") {
        shiny::updateTextInput(session, "seg_bams", value = paste(d$bam_files, collapse = ", "))
        shiny::updateTextInput(session, "seg_bed", value = d$intervals_bed)
        shiny::updateSelectInput(session, "seg_mods", selected = d$mods)
        shiny::updateCheckboxInput(session, "seg_rna", value = FALSE)
        shiny::updateNumericInput(session, "seg_meth", value = d$meth_thresh)
        shiny::updateNumericInput(session, "seg_can", value = d$can_thresh)
        shiny::updateCheckboxInput(session, "seg_dmr", value = FALSE)
        shiny::updateNumericInput(session, "seg_minreads", value = d$dmr_minreads)
        shiny::updateNumericInput(session, "seg_minratio", value = d$dmr_minratio)
      } else if (prev_mode == "qc") {
        shiny::updateTextInput(session, "qc_bam", value = d$qc_bam)
        shiny::updateNumericInput(session, "qc_maxreads", value = d$max_reads)
        shiny::updateSelectInput(session, "qc_plot", selected = d$qc_plot)
        shiny::updateTextInput(session, "qc_chrom", value = "")
        shiny::updateNumericInput(session, "qc_binwidth", value = d$bin_width)
        shiny::updateCheckboxInput(session, "qc_rna", value = FALSE)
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
        shiny::updateRadioButtons(session, "enr_display", selected = d$enr_display)
      }
    }
    reset_inputs()
    state$bump <- state$bump + 1L   # refresh pills, banner, code
  })

  # ---- outputs ----
  output$mode_buttons <- shiny::renderUI({
    m <- state$mode
    shiny::tagList(
      mode_button("btn_mode_locus",   "Locus", identical(m, "locus")),
      mode_button("btn_mode_bigwig",  "BigWig", identical(m, "bigwig")),
      mode_button("btn_mode_segmeth", "SegMeth", identical(m, "segmeth")),
      mode_button("btn_mode_qc",      "QC", identical(m, "qc"))
    )
  })

  output$pills <- shiny::renderUI({
    if (state$mode != "locus") return(NULL)
    s <- state$s
    shiny::tagList(
      pill_button("pill_read",    paste0("[Track: Reads (", if (s$show_read) "ON" else "OFF", ")]"), s$show_read),
      pill_button("pill_smooth",  paste0("[Track: Smooth (", if (s$show_smoothed) "ON" else "OFF", ")]"), s$show_smoothed),
      pill_button("pill_genes",   paste0("[Track: Genes (", if (s$show_gene) "ON" else "OFF", ")]"), s$show_gene),
      pill_button("pill_cov",     paste0("[Track: Coverage (", if (s$show_coverage) "ON" else "OFF", ")]"), s$show_coverage),
      pill_button("pill_link",    paste0("[Track: Links (", if (s$show_link) "ON" else "OFF", ")]"), s$show_link),
      pill_button("pill_canonical", paste0("[Track: Canonical (", if (s$show_canonical) "ON" else "OFF", ")]"), s$show_canonical)
    )
  })

  output$inspector <- shiny::renderUI({
    build_inspector(state$mode, state$s, session)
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

  output$run_msgs <- shiny::renderText({
    msgs <- state$status$msgs
    if (is.null(msgs) || length(msgs) == 0) return("")
    paste(unique(msgs), collapse = "\n")
  })

  output$footer_info <- shiny::renderUI({
    parsed <- parse_region(trimws(input$region %||% state$region))
    if (!parsed$ok) return(NULL)
    span <- parsed$end - parsed$start + 1L
    tick <- max(1L, round(span / 10))
    shiny::div(class = "footer-line",
      sprintf("Scale: ~%s/tick | Coordinates: %s:%s - %s (Span: %s)",
        fmt_span(tick), parsed$chrom,
        fmt_num(parsed$start), fmt_num(parsed$end), fmt_span(span)))
  })

  output$canvas_area <- shiny::renderUI({
    res <- state$plot
    if (is.null(res) || is.null(res$result)) {
      shiny::div(class = "placeholder",
        "No figure yet — configure inputs and press EXECUTE (Ctrl+Enter).")
    } else if (identical(res$result$kind, "table")) {
      DT::DTOutput("seg_table")
    } else if (identical(res$result$kind, "md")) {
      # plain-text markdown view (v1): no markdown-to-HTML dependency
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

  output$seg_table <- DT::renderDataTable({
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
      "no AI report yet - run EXECUTE with the AI report view selected"
    }
  })

  output$code_block <- shiny::renderUI({
    code <- state$code
    if (is.null(code) || !nzchar(code)) {
      code <- paste0(
        "# configure inputs and press EXECUTE (Ctrl+Enter)\n",
        "p <- ggMod::plot_locus(region = \"", state$region, "\")")
    }
    shiny::tags$pre(id = "code_block", shiny::HTML(code))
  })

  output$btn_download <- shiny::downloadHandler(
    filename = function() {
      fmt <- input$export_format %||% "png"
      sprintf("%s-%s.%s", state$mode,
        gsub("[:\\/ ]", "_", state$region), fmt)
    },
    content = function(file) {
      res <- state$plot
      if (is.null(res) || is.null(res$result)) {
        stop("Nothing to export — run EXECUTE first.")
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
                       tools::file_path_sans_ext(basename(file)))
    }
  )
}
