# =============================================================================
# ggMod WebUI — server logic
#
# State model
# -----------
#   state$mode     : "locus" | "bigwig" | "segmeth" | "qc" | "enrich"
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

# One inspector tab pane; the first (data) starts active
ipane <- function(id, ...) {
  shiny::div(class = paste("ipane", if (identical(id, "data")) "active"),
             `data-pane` = id, ...)
}

pane_hint <- function(txt) shiny::div(class = "pane-hint", txt)

#' Build the 4-pane track inspector for the current mode.
#' Values come from state$s (fallbacks from per-mode defaults).
# ---- genome annotation picker (shared by locus / bigwig / circos) -------------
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
annot_fieldset <- function(s, text_id, upload_id) {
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
        upload_field(upload_id, "Upload GTF", multiple = FALSE),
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
    shiny::tagList(
      ipane("data",
        fieldset("DATA SOURCES",
          inp_label("BAM (comma-separated for multi-sample)"),
          upload_field("up_bam_files", "Upload BAM(s)", multiple = TRUE),
          shiny::textInput("bam_files", NULL,
            value = paste(s$bam_files, collapse = ", "), width = "100%"),
          annot_fieldset(s, "gtf_file", "up_gtf_file")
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
            shiny::tags$span("smooth span (blank = auto)",
              shiny::numericInput("smooth_window_size", NULL,
                value = s$smooth_window_size %||% d$smooth_window_size,
                min = 1, step = 50, width = "90px")))
        ),
        fieldset("MOTIF FILTER (optional)",
          inp_label("Reference FASTA (indexed; with motif)"),
          upload_field("up_ref_fasta", "Upload reference FASTA", multiple = FALSE),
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
  } else if (mode == "bigwig") {
    shiny::tagList(
      ipane("data",
        fieldset("BIGWIG TRACKS",
          inp_label("BigWig files (comma-separated; order = track order)"),
          upload_field("up_bw_files", "Upload bigWig(s)", multiple = TRUE),
          shiny::textInput("bw_files", NULL,
            value = paste(s$bw_files, collapse = ", "), width = "100%")),
        annot_fieldset(s, "bw_gtf", "up_bw_gtf"),
        fieldset("BED TRACKS",
          inp_label("BED files (comma-separated, optional)"),
          upload_field("up_bw_bed", "Upload BED(s)", multiple = TRUE),
          shiny::textInput("bw_bed_files", NULL,
            value = paste(s$bed_files %||% "", collapse = ", "), width = "100%")),
        fieldset("LINK TRACKS",
          inp_label("Link files (comma-separated, optional; BED5 score = value)"),
          upload_field("up_bw_links", "Upload link file(s)", multiple = TRUE),
          shiny::textInput("bw_link_files", NULL,
            value = paste(s$link_files %||% "", collapse = ", "), width = "100%")),
        fieldset("EXPRESSION HEATMAP",
          inp_label("Matrix file (tsv/csv; row/column names = track labels)"),
          upload_field("up_bw_htmat", "Upload matrix", multiple = FALSE),
          shiny::textInput("bw_ht_matrix", NULL,
            value = paste(s$ht_matrix %||% "", collapse = ", "), width = "100%"))
      ),
      ipane("scale",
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
            isTRUE(s$show_ylim %||% d$show_ylim))
        )
      ),
      ipane("appearance",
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
        pane_hint("BigWig / BED / Links on-off switches live in the left panel.")
        ,
        chr_axis_fieldset(s)
      ),
      ipane("labels",
        fieldset("TRACK LABELS & COLORS",
          inp_label("BigWig labels (comma-separated)"),
          shiny::textInput("bw_labels", NULL, value = s$bw_labels %||% "", width = "100%"),
          inp_label("BigWig colors (comma-separated hex)"),
          shiny::textInput("bw_colors", NULL, value = s$bw_colors %||% "", width = "100%"),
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
          pane_hint("Labels/colors apply only when their count matches the file count.")
        ),
        fieldset("GENE LABELS",
          inp_label("Gene biotype filter (comma-separated)"),
          shiny::textInput("bw_biotype", NULL, value = s$gene_biotype %||% "", width = "100%"),
          inp_label("Exclude genes (regex)"),
          shiny::textInput("bw_exclude", NULL, value = s$exclude_genes %||% "", width = "100%")
        )
      )
    )
  } else if (mode == "circos") {
    shiny::tagList(
      ipane("data",
        fieldset("DATA SOURCES",
          inp_label("bigWig files (one ring each)"),
          upload_field("up_cir_bw", "Upload bigWig(s)", multiple = TRUE),
          shiny::textInput("cir_bw_files", NULL,
            value = paste(s$cir_bw_files %||% "", collapse = ", "), width = "100%"),
          inp_label("Ring labels"),
          shiny::textInput("cir_labels", NULL, value = s$cir_labels %||% "",
                           width = "100%"),
          inp_label("Ring colours (comma-separated, optional)"),
          shiny::textInput("cir_colors", NULL, value = s$cir_colors %||% "",
                           width = "100%"),
          annot_fieldset(s, "gtf_file", "up_cir_gtf")
        ),
        fieldset("BED RING",
          upload_field("up_cir_bed", "Upload BED(s)", multiple = TRUE),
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
  } else if (mode == "segmeth") {
    shiny::tagList(
      ipane("data",
        fieldset("DATA SOURCES",
          inp_label("BAM files (comma-separated)"),
          upload_field("up_seg_bams", "Upload BAM(s)", multiple = TRUE),
          shiny::textInput("seg_bams", NULL,
            value = paste(s$bam_files, collapse = ", "), width = "100%"),
          inp_label("Intervals BED (BED3+)"),
          upload_field("up_seg_bed", "Upload intervals BED", multiple = FALSE),
          shiny::textInput("seg_bed", NULL, value = s$intervals_bed %||% "", width = "100%")
        )
      ),
      ipane("scale",
        fieldset("MODIFICATIONS & FILTER",
          inp_label("Modifications"),
          shiny::selectInput("seg_mods", NULL,
            choices = if (isTRUE(s$rna_mode %||% d$rna_mode)) MOD_RNA else MOD_DNA,
            selected = s$mods %||% d$mods, multiple = TRUE, width = "100%"),
          shiny::checkboxInput("seg_rna", "RNA mode", isTRUE(s$rna_mode %||% d$rna_mode)),
          shiny::div(class = "dual",
            shiny::tags$span("meth",
              shiny::numericInput("seg_meth", NULL,
                value = s$meth_thresh %||% d$meth_thresh, min = 0, max = 1, step = 0.05,
                width = "90px")),
            shiny::tags$span("can",
              shiny::numericInput("seg_can", NULL,
                value = s$can_thresh %||% d$can_thresh, min = 0, max = 1, step = 0.05,
                width = "90px")))
        ),
        fieldset("DMR DETECTION",
          inp_label("min reads / min ratio per interval"),
          shiny::div(class = "dual",
            shiny::tags$span("minreads",
              shiny::numericInput("seg_minreads", NULL,
                value = s$dmr_minreads %||% d$dmr_minreads, min = 1, step = 1,
                width = "90px")),
            shiny::tags$span("minratio",
              shiny::numericInput("seg_minratio", NULL,
                value = s$dmr_minratio %||% d$dmr_minratio, min = 0, max = 1, step = 0.01,
                width = "90px")))
        )
      ),
      ipane("appearance", pane_hint("Segmentation results are shown as an interactive table.")),
      ipane("labels", pane_hint("No label settings for this mode."))
    )
  } else if (mode == "qc") {
    shiny::tagList(
      ipane("data",
        fieldset("DATA SOURCES",
          inp_label("BAM file"),
          upload_field("up_qc_bam", "Upload BAM (QC)", multiple = FALSE),
          shiny::textInput("qc_bam", NULL, value = s$qc_bam %||% "", width = "100%"),
          inp_label("Max reads to parse"),
          shiny::numericInput("qc_maxreads", NULL, value = s$max_reads %||% 20000,
                              min = 100, step = 1000, width = "150px"),
          shiny::checkboxInput("qc_rna", "RNA mode", isTRUE(s$rna_mode %||% d$rna_mode))
        ),
        pane_hint("Pick the QC figure from the left panel.")
      ),
      ipane("scale",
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
    shiny::tagList(
      ipane("data",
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
            value = s$enr_topn %||% d$enr_topn, min = 1, max = 500, width = "90px")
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
  shiny::observeEvent(input$btn_nav_bigwig,  set_mode("bigwig"),  ignoreNULL = TRUE)
  shiny::observeEvent(input$btn_nav_circos,  set_mode("circos"),  ignoreNULL = TRUE)
  shiny::observeEvent(input$btn_nav_segmeth, set_mode("segmeth"), ignoreNULL = TRUE)
  shiny::observeEvent(input$btn_nav_qc,      set_mode("qc"),      ignoreNULL = TRUE)
  shiny::observeEvent(input$btn_nav_enrich,  set_mode("enrich"),  ignoreNULL = TRUE)

  # ---- genome build selector (toolbar) ----
  # One dropdown drives both the gene annotation and the ideogram table, the
  # way the mockups switch build in a single place.
  refresh_genome_choices <- function(genome = NULL) {
    ch <- genome_choices()
    flat <- unlist(ch, use.names = FALSE)
    sel <- genome %||% state$s$genome %||% ""
    if (!length(flat) || !sel %in% flat) sel <- if (length(flat)) flat[1] else ""
    shiny::updateSelectInput(session, "genome_build", choices = ch,
                             selected = sel)
  }
  refresh_genome_choices()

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
  shiny::observeEvent(input$add_data_target, {
    target <- input$add_data_target
    if (is.null(target) || !nzchar(target)) return()
    want <- switch(target,
      bam_files     = "locus",
      motif         = "locus",
      cytoband      = "locus",
      annot         = if (state$mode %in% c("locus", "bigwig", "circos")) state$mode else "locus",
      bw_files      = "bigwig",
      bw_bed_files  = "bigwig",
      bw_link_files = "bigwig",
      bw_ht_matrix  = "bigwig",
      state$mode)
    if (!identical(want, state$mode)) set_mode(want)
    session$sendCustomMessage("ggmod_highlight", target)
  }, ignoreNULL = TRUE)

  output$nav_tabs <- shiny::renderUI({
    m <- state$mode
    shiny::tagList(lapply(names(MODE_LABELS), function(id) {
      shiny::actionButton(paste0("btn_nav_", id), MODE_LABELS[[id]],
        class = paste("nav-tab", if (identical(m, id)) "active" else ""))
    }))
  })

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
        state$ui_token <- state$ui_token + 1L
      }, ignoreNULL = TRUE)
    })
  }

  # ---- left panel: track groups (checkbox toggles + file include/exclude) ----
  trk_group <- function(title, n, rows, open = TRUE) {
    if (!length(rows)) rows <- list()
    shiny::div(class = paste("trk-group", if (isTRUE(open)) "open"),
      shiny::div(class = "trk-head",
        shiny::tags$span(class = "chev", "\u25b8"),
        title,
        shiny::tags$span(class = "trk-count", paste0("(", n, ")"))),
      shiny::tags$div(class = "trk-rows", rows))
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

  output$tracks_panel <- shiny::renderUI({
    # Perf: depend only on tokens, never on state$s field writes — toggling a
    # track checkbox must NOT rebuild this panel (input re-binding is the main
    # source of UI jank). File-list edits arrive via files_token (path-field
    # sync observers) or ui_token (mode switch / reset / upload / reorder).
    state$mode; state$ui_token; state$files_token
    shiny::isolate({
      s <- state$s
      if (state$mode == "locus") {
      bams <- files_or_empty(s$bam_files)
      off <- s$bam_off %||% character(0)
      rows <- lapply(seq_along(bams), function(i) trk_row(paste0("trk_bam_", i),
        basename(bams[i]), !basename(bams[i]) %in% off, DEFAULT_TRACK_COLORS[i]))
      shiny::tagList(
        trk_group("BAM samples", length(bams), rows),
        trk_group("Tracks", 6,
          list(
            trk_row("trk_reads", "Reads (per-read dots)", s$show_read),
            trk_row("trk_smooth", "Smoothed methylation", s$show_smoothed),
            trk_row("trk_genes", "Genes (GTF)", s$show_gene),
            trk_row("trk_canonical", "Canonical contexts", s$show_canonical),
            trk_row("trk_cov", "Coverage", s$show_coverage),
            trk_row("trk_link", "Modification links", s$show_link))))
    } else if (state$mode == "bigwig") {
      bws <- files_or_empty(s$bw_files)
      off <- s$bw_off %||% character(0)
      cols <- if (length(split_csv(s$bw_colors %||% "")) == length(bws))
        split_csv(s$bw_colors) else DEFAULT_TRACK_COLORS
      rows <- lapply(seq_along(bws), function(i) trk_row(paste0("trk_bw_", i),
        { lb <- split_csv(s$bw_labels %||% "");
          if (length(lb) == length(bws)) lb[i] else basename(bws[i]) },
        !basename(bws[i]) %in% off, cols[i]))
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
    } else if (state$mode == "segmeth") {
      bams <- files_or_empty(s$bam_files)
      off <- s$bam_off %||% character(0)
      rows <- lapply(seq_along(bams), function(i) trk_row(paste0("trk_bam_", i),
        basename(bams[i]), !basename(bams[i]) %in% off, DEFAULT_TRACK_COLORS[i]))
      shiny::tagList(
        trk_group("BAM samples", length(bams), rows),
        trk_group("Options", 1, list(trk_row("trk_dmr", "Predict DMRs", s$predict_dmr))))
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
            selected = s$qc_plot %||% "composition", width = "100%")))
    } else if (state$mode == "enrich") {
      shiny::tagList(
        trk_group("Result view", 1,
          shiny::radioButtons("enr_display", NULL,
            choices = c("Feature enrichment" = "features", "Gene targets" = "genes",
                        "GO" = "go", "KEGG" = "kegg", "GREAT" = "great",
                        "AI report" = "ai"),
            selected = s$enr_display %||% "features", width = "100%")))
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
  bind_toggle("trk_link", "show_link", "locus")
  bind_toggle("trk_genes", "show_gene_track", "bigwig")
  bind_toggle("trk_heatmap", "heatmap", "bigwig")
  bind_toggle("trk_dmr", "predict_dmr", "segmeth")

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
  bind_file_group("trk_bam_", function() files_or_empty(state$s$bam_files), "bam_off", c("locus", "segmeth"))
  bind_file_group("trk_bw_",  function() files_or_empty(state$s$bw_files), "bw_off", "bigwig")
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
    state$mode; state$ui_token; state$files_token
    shiny::isolate({
    s <- state$s
    if (state$mode == "locus") {
      bams <- files_or_empty(s$bam_files)
      rows <- lapply(bams, function(f) ord_row("bam", basename(f), basename(f)))
      fixed <- c(if (isTRUE(s$show_gene)) list(ord_row(NULL, NULL, "Genes (GTF)", FALSE)),
                 if (isTRUE(s$show_smoothed)) list(ord_row(NULL, NULL, "Smoothed", FALSE)),
                 if (isTRUE(s$show_coverage)) list(ord_row(NULL, NULL, "Coverage", FALSE)))
      shiny::tagList(rows, fixed)
    } else if (state$mode == "bigwig") {
      bws <- files_or_empty(s$bw_files)
      lb <- split_csv(s$bw_labels %||% "")
      bw_rows <- lapply(bws, function(f) ord_row("bw", basename(f),
        if (length(lb) == length(bws)) lb[match(basename(f), basename(bws))] else basename(f)))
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
    } else if (state$mode == "segmeth") {
      lapply(files_or_empty(s$bam_files), function(f) ord_row("bam", basename(f), basename(f)))
    } else {
      shiny::div(class = "pane-hint", "No reorderable tracks in this mode.")
    }
    })
  })

  # Path-field sync: typing in an inspector path field updates the left-panel
  # file lists on blur WITHOUT rebuilding the inspector (files_token, not
  # ui_token), and prunes stale include/exclude entries.
  sync_files <- function(input_id, field, off_field) {
    shiny::observeEvent(input[[input_id]], {
      v <- split_csv(input[[input_id]] %||% "")
      if (identical(v, files_or_empty(state$s[[field]]))) return()
      state$s[[field]] <- v
      state$s[[off_field]] <- intersect(state$s[[off_field]] %||% character(0),
                                        basename(v))
      state$files_token <- state$files_token + 1L
    }, ignoreNULL = TRUE)
  }
  sync_files("bam_files", "bam_files", "bam_off")
  sync_files("bw_files", "bw_files", "bw_off")
  sync_files("bw_bed_files", "bed_files", "bed_off")
  sync_files("bw_link_files", "link_files", "link_off")
  sync_files("seg_bams", "bam_files", "bam_off")

  shiny::observeEvent(input$reorder, {
    r <- tryCatch(jsonlite::fromJSON(input$reorder, simplifyVector = TRUE),
                  error = function(e) NULL)
    if (is.null(r) || is.null(r$group) || is.null(r$files)) return()
    group <- r$group
    new_names <- as.character(r$files)
    spec <- switch(group,
      bam  = if (state$mode == "locus") list("bam_files", "bam_files")
             else list("bam_files", "seg_bams"),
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
        rna_mode = isTRUE(pick("rna_mode", isTRUE(s$rna_mode))),
        meth_thresh = num("meth_thresh", s$meth_thresh %||% d$meth_thresh),
        can_thresh  = num("can_thresh", s$can_thresh %||% d$can_thresh),
        min_mapq    = num("min_mapq", s$min_mapq %||% d$min_mapq),
        ref_fasta   = pick("ref_fasta", s$ref_fasta %||% ""),
        motif       = pick("motif", s$motif %||% ""),
        motif_size  = pick("motif_size", s$motif_size %||% NA),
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
      bw_raw <- split_csv(pick("bw_files", paste(s$bw_files, collapse = ", ")))
      bw_eff <- apply_track_off(bw_raw, s$bw_off)
      bed_raw <- split_csv(pick("bw_bed_files", paste(s$bed_files %||% "", collapse = ", ")))
      bed_eff <- apply_track_off(bed_raw, s$bed_off)
      link_raw <- split_csv(pick("bw_link_files", paste(s$link_files %||% "", collapse = ", ")))
      link_eff <- apply_track_off(link_raw, s$link_off)
      list(region = reg,
        bw_files = bw_eff,
        bw_labels = subset_parallel_csv(pick("bw_labels", s$bw_labels %||% ""), bw_raw, bw_eff),
        bw_colors = subset_parallel_csv(pick("bw_colors", s$bw_colors %||% ""), bw_raw, bw_eff),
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
    } else if (mode == "segmeth") {
      bam_raw <- split_csv(pick("seg_bams", paste(s$bam_files, collapse = ", ")))
      list(region = reg,
        bam_files = apply_track_off(bam_raw, s$bam_off),
        intervals_bed = pick("seg_bed", s$intervals_bed %||% d$intervals_bed),
        mods = mods_of("seg_mods", s$mods %||% d$mods),
        rna_mode = isTRUE(pick("seg_rna", isTRUE(s$rna_mode))),
        meth_thresh = num("seg_meth", s$meth_thresh %||% d$meth_thresh),
        can_thresh  = num("seg_can", s$can_thresh %||% d$can_thresh),
        predict_dmr = isTRUE(pick("trk_dmr", isTRUE(s$predict_dmr))),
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
  # would re-bind every input).
  shiny::observeEvent(input$rna_mode, {
    if (state$mode != "locus") return()
    new_val <- !isTRUE(input$rna_mode)
    if (!identical(new_val, isTRUE(state$s$show_smoothed))) {
      state$s$show_smoothed <- new_val
      shiny::updateCheckboxInput(session, "trk_smooth", value = new_val)
      state$bump <- state$bump + 1L
    }
  })

  # ---- reset (toolbar button + Settings modal) -------------------------------
  do_reset <- function() {
    d <- default_state()[[state$mode]]
    prev_mode <- state$mode
    state$s <- d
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
      shiny::updateTextInput(session, "ref_fasta", value = "")
      shiny::updateTextInput(session, "motif", value = "")
      shiny::updateNumericInput(session, "motif_size", value = NA)
      shiny::updateSelectInput(session, "smooth_func", selected = d$smooth_func)
      shiny::updateNumericInput(session, "smooth_window_size", value = d$smooth_window_size)
      shiny::updateSelectInput(session, "theme", selected = d$theme)
      shiny::updateSelectInput(session, "color_preset", selected = d$color_preset)
    } else if (prev_mode == "bigwig") {
      shiny::updateTextInput(session, "bw_files", value = paste(d$bw_files, collapse = ", "))
      shiny::updateTextInput(session, "bw_labels", value = "")
      shiny::updateTextInput(session, "bw_colors", value = "")
      shiny::updateTextInput(session, "bw_gtf", value = d$gtf_file)
      shiny::updateRadioButtons(session, "annot_mode", selected = d$annot_mode)
      shiny::updateSelectInput(session, "bw_theme", selected = d$theme)
      shiny::updateSelectInput(session, "bw_yscale", selected = d$y_scale)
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
      shiny::updateNumericInput(session, "seg_minreads", value = d$dmr_minreads)
      shiny::updateNumericInput(session, "seg_minratio", value = d$dmr_minratio)
    } else if (prev_mode == "qc") {
      shiny::updateTextInput(session, "qc_bam", value = d$qc_bam)
      shiny::updateNumericInput(session, "qc_maxreads", value = d$max_reads)
      shiny::updateRadioButtons(session, "qc_plot", selected = d$qc_plot)
      shiny::updateTextInput(session, "qc_chrom", value = "")
      shiny::updateNumericInput(session, "qc_binwidth", value = d$bin_width)
      shiny::updateCheckboxInput(session, "qc_rna", value = FALSE)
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
      shiny::updateRadioButtons(session, "enr_display", selected = d$enr_display)
    }
    state$bump <- state$bump + 1L
  }
  shiny::observeEvent(input$btn_reset, ignoreNULL = TRUE, do_reset())

  # ---- outputs ---------------------------------------------------------------
  output$inspector <- shiny::renderUI({
    # Perf: rebuild only on mode switch / ui_token (reset, upload, reorder) —
    # never on state$s field writes (toggles), which used to destroy and
    # re-bind every inspector input (selectize, fileInput) on every click.
    state$mode; state$ui_token
    shiny::isolate(shiny::div(class = "inspector-body",
      build_inspector(state$mode, state$s)))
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
      DT::DTOutput("seg_table")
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
      locus   = c(bam_files = "bam_files", gtf = "gtf_file"),
      bigwig  = c(bigwig = "bw_files", gtf = "gtf_file", bed = "bed_files",
                  links = "link_files", matrix = "ht_matrix"),
      segmeth = c(bam_files = "bam_files", intervals = "intervals_bed"),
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
    if (state$mode == "locus") {
      meta_rows <- c(meta_rows, list(
        shiny::tags$tr(shiny::tags$th("mods"), shiny::tags$td(cfg$mods %||% "-")),
        shiny::tags$tr(shiny::tags$th("thresholds"),
          shiny::tags$td(paste0("meth >= ", cfg$meth_thresh, ", canonical >= ", cfg$can_thresh))),
        shiny::tags$tr(shiny::tags$th("theme"), shiny::tags$td(cfg$theme %||% "-"))))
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
                 shiny::strong("Multi-region"), " — interval methylation segmentation (run_segmeth). ",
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
        shiny::actionButton("btn_ex_bigwig", "BigWig", class = "nav-ghost"),
        shiny::actionButton("btn_ex_segmeth", "Multi-region", class = "nav-ghost"),
        shiny::actionButton("btn_ex_qc", "QC", class = "nav-ghost"),
        shiny::actionButton("btn_ex_enrich", "Analysis", class = "nav-ghost"),
        shiny::modalButton("Close"))
    ))
  })
  ex_load <- function(m) {
    state$mode <- m
    state$s <- example_state(m)
    state$plot <- NULL
    state$region <- DEFAULT_REGION
    state$ui_token <- state$ui_token + 1L
    state$status <- list(kind = "READY",
      msg = sprintf("[READY] %s example loaded — press Go (Ctrl+Enter).", m), elapsed = 0)
    shiny::updateTextInput(session, "region", value = DEFAULT_REGION)
    state$code <- build_code(m, collect_cfg())
    shiny::removeModal()
    state$bump <- state$bump + 1L
  }
  shiny::observeEvent(input$btn_ex_locus,   ignoreNULL = TRUE, ex_load("locus"))
  shiny::observeEvent(input$btn_ex_bigwig,  ignoreNULL = TRUE, ex_load("bigwig"))
  shiny::observeEvent(input$btn_ex_segmeth, ignoreNULL = TRUE, ex_load("segmeth"))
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
