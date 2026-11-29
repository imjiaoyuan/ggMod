# Locus figures and prepared panels


Generated from source signatures and R help, with curated examples/caveats.
Run examples from the repository root after `source("docs/reference-data.R")`.
That setup reads a bounded local BAM window, creates interval/cache inputs under
`output/docs/reference/`, and defines the variables used below.
Example labels describe prerequisites, not a claim that optional services were tested.

## custom_mod_plot

Layer-composable ggplot2 API for building custom methylation plots. Unlike `plot_locus()`
(automatically composed locus layout), this returns a bare plot that you compose by
adding layer and panel functions with `+`.

Source: [R/pl-locus.R](../../R/pl-locus.R#L4392) · R help: `?custom_mod_plot` · [Rd source](../../man/custom_mod_plot.Rd)

```r
custom_mod_plot(mod_data, chrom, start, end, ...)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `mod_data` | `required` | Modification data from read_mod_bam() |
| `chrom` | `required` | Chromosome name |
| `start` | `required` | Region start |
| `end` | `required` | Region end |
| `...` | `forwarded arguments` | Additional parameters passed to layer functions (see Details). |

### Return value

A ggplot object.

### Use and limits

Returns a starting ggplot for + layer/panel composition, not a completed multi-panel locus figure.

Additional R help details:

## Basic example:
custom_mod_plot(data, "chr1", 1000, 5000) +
  layer_read_segments(reads) +
  layer_mod_marks(mods) +
  theme_nanopre()

### Additional behavior

Layer functions

Add these with + to build tracks:

   layer_read_segments() - read backbone lines
   layer_mod_marks() - modification mark points
   layer_frequency_track() - raw frequency line
   layer_smoothed_frequency() - smoothed methylation line
   layer_smoothed_heatmap() - smoothed methylation heatmap
   layer_raw_probability() - raw probability tile
   layer_coverage() - coverage bar
   layer_gene_model() - gene annotation
   layer_mod_link() - genomic-to-mod-space ticks
   layer_bed_annotations() - BED annotation track



Panel functions

Pre-built panels for standalone use or composition:

   panel_reads() - reads + modification marks
   panel_smooth() - smoothed methylation fraction
   panel_mod_link() - mod-space link
   panel_raw_prob() - raw probability
   panel_coverage() - coverage track
   panel_genes() - gene models



Data preparation


   prepare_per_read_data() - per-read data for layer_read_segments
   create_frequency_data() - binned frequency for layer_frequency_track

### Example (local)

```r
custom_mod_plot(md5, "chr17", 31278000, 31338000)
```

## panel_coverage

Coverage track panel

Source: [R/pl-locus.R](../../R/pl-locus.R#L5699) · R help: `?panel_coverage` · [Rd source](../../man/panel_coverage.Rd)

```r
panel_coverage(
  coverage_data,
  r_start,
  r_end,
  yb,
  yt,
  coverage_h,
  frame_xlim = NULL,
  hilites = NULL,
  highlight_alpha = 0.25,
  coverage_ylim = NULL,
  coverage_linetype = "solid",
  coverage_linewidth = 1,
  coverage_smooth = 3,
  coverage_nbins = 500,
  no_text = FALSE,
  panel_label_size = 3.5,
  cov_colors = NULL,
  gutter = NULL,
  x_col = "pos",
  split_tracks = FALSE,
  track_labels = NULL,
  coverage_style = c("bar", "line")
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `coverage_data` | `required` | data.frame with pos, count, and optionally sample columns (a sample column switches the panel to per-sample lines). |
| `r_start` | `required` | Region bounds. |
| `r_end` | `required` | Region bounds. |
| `yb` | `required` | Panel y bounds. |
| `yt` | `required` | Panel y bounds. |
| `coverage_h` | `required` | Panel height. |
| `frame_xlim` | `NULL` | Drawn x-range; `NULL` derives it from r_start/r_end. The fan's mod-space panels pass their own mapped limits here. |
| `hilites` | `NULL` | Highlight rectangles, one list per entry with start/end/color. |
| `highlight_alpha` | `0.25` | Alpha of the highlight rectangles. |
| `coverage_ylim` | `NULL` | Coverage y-axis range `c(min, max)`; `NULL`/`NA` leaves an end automatic. Numeric tick labels are drawn in the left gutter. |
| `coverage_linetype` | `"solid"` | Per-sample coverage line styling. |
| `coverage_linewidth` | `1` | Per-sample coverage line styling. |
| `coverage_smooth` | `3` | Smoothing window (in bins) for the per-bin track; 1 or below draws raw bins. |
| `coverage_nbins` | `500` | Number of bins used to resample the per-bin coverage track before drawing. |
| `no_text` | `FALSE` | If TRUE, suppress label. |
| `panel_label_size` | `3.5` | Size of the panel name text in the left gutter. |
| `cov_colors` | `NULL` | Named colour vector for per-sample coverage lines; unnamed samples fall back to the default palette. |
| `gutter` | `NULL` | Left-gutter offsets (tick marks, ladder labels, panel names) as fractions of the drawn span: `c(tick, text, name, name_ladder)`. `NULL` falls back to `.LOCUS_GUTTER_DEFAULT` - the constants a 10-inch-wide figure used to get. [plot_locus()] derives them from the plot width and the text it measures, so the gutter hugs the frame whatever the region size. |
| `x_col` | `"pos"` | Column holding the drawn x positions (`"x_mod"` when the panel sits below the mod-link fan, where the per-bin track has already been resampled onto the called sites); `"pos"` default. |
| `split_tracks` | `FALSE` | If TRUE, strand-split coverage tracks render as two rows (`+` above `-`). |
| `track_labels` | `NULL` | Labels for split coverage tracks; `NULL` keeps the sample labels. |
| `coverage_style` | `c("bar", "line")` | `"bar"` draws per-bin bars, `"line"` a stepped line. |

### Return value

A list of ggplot2 layers.

### Use and limits

Supply pos/count (+ optional sample). The panel draws depth and labels; it does not call the BAM reader.

### Example (local)

```r
base_plot + panel_coverage(coverage, 31278000, 31338000, 0, 1, coverage_h = 1)
```

## panel_genes

Gene model + BED annotation panel

Source: [R/pl-locus.R](../../R/pl-locus.R#L6134) · R help: `?panel_genes` · [Rd source](../../man/panel_genes.Rd)

```r
panel_genes(
  gene_model,
  bed_data = NULL,
  r_start,
  r_end,
  yb,
  yt,
  gene_h,
  frame_xlim = NULL,
  hilites = NULL,
  highlight_alpha = 0.25,
  gene_palette = "browser",
  gene_color = NULL,
  exon_color = NULL,
  fill_override = NULL,
  exon_height = 0.6,
  utr_height_ratio = 0.5,
  exon_color_by = NULL,
  exon_color_palette = NULL,
  intron_color = NULL,
  intron_width = 0.5,
  intron_linetype = "solid",
  arrow_color = NULL,
  arrow_size = 1,
  arrow_type = "open",
  arrow_height_ratio = 0.1,
  gene_label = "gene_name",
  hide_gene_labels = FALSE,
  gene_label_size = NULL,
  text_pos = "middle",
  rel_text_dist = 0.4,
  transcript_style = "collapse",
  transcript_show = NULL,
  label_headroom = 0,
  bed_label = TRUE,
  no_text = FALSE,
  panel_label_size = 3.5,
  panel_name = "Genes",
  gutter = NULL
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `gene_model` | `required` | List of gene model data from load_gtf_genes(). |
| `bed_data` | `NULL` | BED annotation data.frame (or NULL). |
| `r_start` | `required` | Region bounds. |
| `r_end` | `required` | Region bounds. |
| `yb` | `required` | Panel y bounds. |
| `yt` | `required` | Panel y bounds. |
| `gene_h` | `required` | Panel height in plot units. |
| `frame_xlim` | `NULL` | Drawn x-range; `NULL` derives it from r_start/r_end. The fan's mod-space panels pass their own mapped limits here. |
| `hilites` | `NULL` | Highlight rectangles, one list per entry with start/end/color. |
| `highlight_alpha` | `0.25` | Alpha of the highlight rectangles. |
| `gene_palette` | `"browser"` | Palette name for gene colors. |
| `gene_color` | `NULL` | Named vector of gene-to-color mapping. |
| `exon_color` | `NULL` | Exon fill colour (NULL = gene palette). |
| `fill_override` | `NULL` | Named vector overriding exon fills; names may be gene ids/names depending on `exon_color_by`. |
| `exon_height` | `0.6` | Exon rectangle height (as a fraction of the row height). |
| `utr_height_ratio` | `0.5` | UTR rect height as a fraction of the exon height; auto-rises toward 1 when rows fall below ~0.3 mm. |
| `exon_color_by` | `NULL` | Color exons by "gene_name", "gene_id", "transcript_name". |
| `exon_color_palette` | `NULL` | Palette for `exon_color_by`; `NULL` follows `gene_palette` (the locus default). |
| `intron_color` | `NULL` | Intron styling. |
| `intron_width` | `0.5` | Intron styling. |
| `intron_linetype` | `"solid"` | Intron styling. |
| `arrow_color` | `NULL` | Strand arrow styling. |
| `arrow_size` | `1` | Strand arrow styling. |
| `arrow_type` | `"open"` | Strand arrow styling. |
| `arrow_height_ratio` | `0.1` | Chevron/arrow height as a fraction of the row height (`arrow_size` sets the overall scale). |
| `gene_label` | `"gene_name"` | Label type: "gene_name", "gene_id", "transcript_name", "none". |
| `hide_gene_labels` | `FALSE` | If TRUE, draw no gene/isoform labels (same as `gene_label = "none"`). |
| `gene_label_size` | `NULL` | Label font size (mm); NULL uses 2.2 or the caller's auto-fit value for dense panels. |
| `text_pos` | `"middle"` | Label position along the feature: "middle", "start" or "end". |
| `rel_text_dist` | `0.4` | Label distance from the backbone as a fraction of the row height. |
| `transcript_style` | `"collapse"` | "collapse" or "expand". |
| `transcript_show` | `NULL` | Transcript names to keep in expand mode (NULL = all). |
| `label_headroom` | `0` | Headroom reserved above the top row for labels, as a fraction of the panel height; `NULL` auto-sizes. |
| `bed_label` | `TRUE` | If FALSE, suppress BED labels. |
| `no_text` | `FALSE` | If TRUE, suppress panel labels. |
| `panel_label_size` | `3.5` | Size of the panel name text in the left gutter. |
| `panel_name` | `"Genes"` | Panel name drawn in the left gutter; `NULL` keeps the default. |
| `gutter` | `NULL` | Left-gutter offsets (tick marks, ladder labels, panel names) as fractions of the drawn span: `c(tick, text, name, name_ladder)`. `NULL` falls back to `.LOCUS_GUTTER_DEFAULT` - the constants a 10-inch-wide figure used to get. [plot_locus()] derives them from the plot width and the text it measures, so the gutter hugs the frame whatever the region size. |

### Return value

A list of ggplot2 layers.

### Use and limits

Supply parsed gene models and band height; genomic clipping and annotation selection should precede packing.

Direct checks in this function (literal message parts; values may be appended):

- Warning: gene_color: none of ( ... ) match the genes drawn ( ... )

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
base_plot + panel_genes(genes, r_start = 31278000, r_end = 31338000,
                        yb = 0, yt = 1, gene_h = 1)
```

## panel_mod_freq

One coloured series per mod (per mod within each sample): at every mod-space site the
fraction of calls classified modified, drawn 0-1. Colours follow the reads panel's mod
registry (RNA mode uses RNA_MOD_COLORS); the bottom legend maps "Modification".

Source: [R/pl-locus.R](../../R/pl-locus.R#L4601) · R help: `?panel_mod_freq` · [Rd source](../../man/panel_mod_freq.Rd)

```r
panel_mod_freq(
  freq_rows,
  r_start,
  r_end,
  yb,
  yt,
  freq_h,
  frame_xlim = NULL,
  hilites = NULL,
  highlight_alpha = 0.25,
  x_col = "genomic_pos",
  mod_colors = MOD_COLORS,
  Freq_linewidth = 0.4,
  Freq_alpha = 0.85,
  bar_w = NULL,
  Freq_style = c("bar", "spike", "heatmap"),
  Freq_color_by = c("mod", "sample"),
  sample_colors = NULL,
  labels = NULL,
  Freq_ylim = NULL,
  Freq_ht_color = c("#FFF7EC", "#E8E8FF", "#1A1A6B"),
  Freq_ht_range = c(0, 1),
  line_breaks = NULL,
  min_tile = NULL,
  gutter = NULL,
  split_tracks = FALSE,
  track_labels = NULL,
  no_text = FALSE,
  panel_label_size = 3.5
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `freq_rows` | `required` | data.frame with genomic_pos, meth_frac, sample, mod_name, yplot columns (built by [plot_locus()]). |
| `r_start` | `required` | Region bounds for x-axis. |
| `r_end` | `required` | Region bounds for x-axis. |
| `yb` | `required` | Panel y bounds (bottom, top). |
| `yt` | `required` | Panel y bounds (bottom, top). |
| `freq_h` | `required` | Panel height in plot units. |
| `frame_xlim` | `NULL` | Drawn x-range; `NULL` derives it from r_start/r_end. |
| `hilites` | `NULL` | Highlight rectangles, one list per entry with start/end/color. |
| `highlight_alpha` | `0.25` | Alpha of the highlight rectangles. |
| `x_col` | `"genomic_pos"` | Column holding the drawn x positions (`"x_mod"` when the panel sits below the mod-link fan, i.e. in mod space); `"genomic_pos"` default. |
| `mod_colors` | `MOD_COLORS` | Mod-name-to-colour vector (the reads panel's own scale). |
| `Freq_linewidth` | `0.4` | Line/stem styling. |
| `Freq_alpha` | `0.85` | Line/stem styling. |
| `bar_w` | `NULL` | Bar thickness in x units (the drawn column's units) for `Freq_style = "bar"`; `NULL` derives it from the site pitch. Callers scaling a POINT width to the band must convert it themselves - the panel has no device geometry. |
| `Freq_style` | `c("bar", "spike", "heatmap")` | `"bar"` one narrow bar per site (default), `"spike"` vertical stems, `"heatmap"` a tile matrix over mod x site. The retired `"line"` style resolves to `"bar"` with a warning. |
| `Freq_color_by` | `c("mod", "sample")` | Colour lines by `"mod"` or `"sample"`. |
| `sample_colors` | `NULL` | Named per-sample colours for `Freq_color_by = "sample"`; `NULL` falls back to the default palette. |
| `labels` | `NULL` | Named panel labels overriding the sample/mod defaults. |
| `Freq_ylim` | `NULL` | Frequency y-axis range `c(min, max)`; `NULL` is automatic. |
| `Freq_ht_color` | `c("#FFF7EC", "#E8E8FF", "#1A1A6B")` | Heatmap-mode colour gradient and its value range. |
| `Freq_ht_range` | `c(0, 1)` | Heatmap-mode colour gradient and its value range. |
| `line_breaks` | `NULL` | Retired with the `"line"` style (kept so old callers still match the signature); ignored. |
| `min_tile` | `NULL` | Smallest worth-drawing heat-strip tile width in x units; lanes whose per-site tiles would fall below it (a dense RNA transcript has a call on every covered A) are downsampled into adjacent bins of this width, each drawn at the bin's mean fraction (the browser-standard quantitative downsample - a max would chase small-depth noise and saturate narrow `Freq_ht_range` ramps). `NULL` derives it from the drawn span (~1.3 pt of display width). |
| `gutter` | `NULL` | Left-gutter offsets (tick marks, ladder labels, panel names) - see [panel_smooth()]. |
| `split_tracks` | `FALSE` | If TRUE, strand-split tracks render as two rows (`+` above `-`). |
| `track_labels` | `NULL` | Labels for split tracks; `NULL` keeps the sample labels. |
| `no_text` | `FALSE` | If TRUE, suppress label. |
| `panel_label_size` | `3.5` | Size of the panel name text in the left gutter. |

### Return value

A list of ggplot2 layers.

### Use and limits

Synthetic per-site fractions demonstrate the panel schema. No interpolation is drawn between measured sites.

Direct checks in this function (literal message parts; values may be appended):

- Warning: Freq_style = "line" is retired - drawing per-site bars

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (synthetic)

```r
rows <- data.frame(genomic_pos = c(31280000, 31300000), meth_frac = c(0.2, 0.8),
                   mod_name = "5mC", sample = "sample")
base_plot + panel_mod_freq(rows, 31278000, 31338000, 0, 1, freq_h = 1)
```

## panel_mod_link

Draws diagonal gray connector lines between the reads panel (genomic coordinates, top)
and the smoothed-frequency panel (mod-space compressed coordinates, bottom). The top edge
of the link panel aligns with genomic positions while the bottom edge follows the
compressed mod-space rank positions, creating the characteristic diagonal "fan" pattern.

Source: [R/pl-locus.R](../../R/pl-locus.R#L5586) · R help: `?panel_mod_link` · [Rd source](../../man/panel_mod_link.Rd)

```r
panel_mod_link(
  link_data,
  r_start,
  r_end,
  yb,
  yt,
  hilites = NULL,
  highlight_alpha = 0.25,
  frame_xlim = NULL,
  gutter = NULL,
  panel_label_size = 2.2,
  no_text = FALSE
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `link_data` | `required` | data.frame with x_top, x_bot, yb, yt columns. |
| `r_start` | `required` | Region bounds. |
| `r_end` | `required` | Region bounds. |
| `yb` | `required` | Panel y bounds. |
| `yt` | `required` | Panel y bounds. |
| `hilites` | `NULL` | Highlight rectangles, one list per entry with start/end/color. |
| `highlight_alpha` | `0.25` | Alpha of the highlight rectangles. |
| `frame_xlim` | `NULL` | Drawn x range; the frame rect and gutter labels anchor on it (falls back to `r_start`/`r_end`). |
| `gutter` | `NULL` | Left-gutter offsets (tick/text/name fractions of the span); `NULL` falls back to `.LOCUS_GUTTER_DEFAULT`. |
| `panel_label_size` | `2.2` | Font size for the rotated panel name. |
| `no_text` | `FALSE` | If TRUE, suppress the panel name. |

### Return value

A list of ggplot2 layers.

### Use and limits

Requires x_top/x_bot/yt/yb columns (different from layer_mod_link x/xend/y/yend). The example explicitly maps bottom endpoints with mod_frame_x(); lower panels must use the same frame mapping.

Additional R help details:

The bottom edge is `mod_frame_x()` - the same map the panels below the fan are drawn with
- so a connector terminates on the point of the curve it refers to.

### Example (local)

```r
link_rows <- data.frame(
  x_top = mod_map$genomic_pos,
  x_bot = mod_frame_x(mod_map$mod_space_pos, max(mod_map$mod_space_pos), 31278000, 31338000),
  yt = 1, yb = 0
)
base_plot + panel_mod_link(link_rows, 31278000, 31338000, 0, 1)
```

## panel_raw_prob

Raw probability / LLR panel

Source: [R/pl-locus.R](../../R/pl-locus.R#L5466) · R help: `?panel_raw_prob` · [Rd source](../../man/panel_raw_prob.Rd)

```r
panel_raw_prob(
  meth_data,
  r_start,
  r_end,
  yb,
  yt,
  frame_xlim = NULL,
  hilites = NULL,
  highlight_alpha = 0.25,
  mod_prob_label = "LLR/Prob",
  size = 0.6,
  color = NULL,
  alpha = NULL,
  no_text = FALSE,
  raw_color = "gradient",
  gutter = NULL,
  panel_label_size = 2.8,
  x_col = "pos",
  track_labels = NULL
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `meth_data` | `required` | data.frame with pos, probability, y_rawstat columns. |
| `r_start` | `required` | Region bounds. |
| `r_end` | `required` | Region bounds. |
| `yb` | `required` | Panel y bounds. |
| `yt` | `required` | Panel y bounds. |
| `frame_xlim` | `NULL` | Drawn x limits of the frame; `NULL` = `c(r_start, r_end)`. |
| `hilites` | `NULL` | List of highlight regions (`start`, `end`, `color`) drawn behind the panel. |
| `highlight_alpha` | `0.25` | Fill transparency for `hilites`. |
| `mod_prob_label` | `"LLR/Prob"` | Y-axis label text. |
| `size` | `0.6` | Dot size and colour (ramp if length >= 2, else flat) for the probability dots. |
| `color` | `NULL` | Dot size and colour (ramp if length >= 2, else flat) for the probability dots. |
| `alpha` | `NULL` | Dot transparency; `NULL` maps the probability onto alpha. |
| `no_text` | `FALSE` | If TRUE, suppress label. |
| `raw_color` | `"gradient"` | Legacy colour argument, used only when `color` is `NULL` (`"gradient"` = the diverging blue (0) to red (1) ramp). |
| `gutter` | `NULL` | Left-gutter offsets (tick marks, ladder labels, panel names) as fractions of the drawn span: `c(tick, text, name, name_ladder)`. `NULL` falls back to `.LOCUS_GUTTER_DEFAULT` - the constants a 10-inch-wide figure used to get. [plot_locus()] derives them from the plot width and the text it measures, so the gutter hugs the frame whatever the region size. |
| `panel_label_size` | `2.8` | Panel label text size. |
| `x_col` | `"pos"` | Column holding the drawn x positions (`"x_mod"` when the panel sits below the mod-link fan); `"pos"` default. |
| `track_labels` | `NULL` | Named label vector drawn in the gutter beside the panel; `NULL` hides them. |

### Return value

A list of ggplot2 layers.

### Use and limits

Requires prepared per-call coordinates and y_rawstat mapped into the band. x_col must match the surrounding coordinate space.

### Example (local)

```r
base_plot + panel_raw_prob(transform(md5, y_rawstat = probability),
                           31278000, 31338000, 0, 1)
```

## panel_reads

Read alignment + modification marks panel

Source: [R/pl-locus.R](../../R/pl-locus.R#L6400) · R help: `?panel_reads` · [Rd source](../../man/panel_reads.Rd)

```r
panel_reads(
  all_data,
  sample_order,
  labels,
  colors,
  r_start,
  r_end,
  yb,
  yt,
  reads_h,
  frame_xlim = NULL,
  hilites = NULL,
  highlight_alpha = 0.25,
  read_linewidth = 0.6,
  read_line_alpha = 0.4,
  read_line_color = NULL,
  read_line_type = "solid",
  show_read_lines = TRUE,
  read_newstyle = FALSE,
  multi_mod = FALSE,
  mod_colors = MOD_COLORS,
  mod_shapes = MOD_SHAPES,
  xlim = NULL,
  newstyle_meth_fill = "#DC267F",
  newstyle_unmeth_fill = "#648FFF",
  newstyle_meth_shape = 19L,
  newstyle_unmeth_shape = 1L,
  newstyle_mark_size = NULL,
  newstyle_mark_alpha = 0.8,
  read_marker_size = NULL,
  read_marker_alpha = 1,
  shape_family = "circle",
  meth_shape = NULL,
  unmeth_shape = NULL,
  meth_color = "#000000",
  meth_fill = NULL,
  meth_size = NULL,
  meth_alpha = NULL,
  unmeth_fill = NA,
  unmeth_color = NULL,
  unmeth_alpha = 0.45,
  unmeth_size = NULL,
  show_canonical = TRUE,
  show_ambiguous = TRUE,
  ambig_shape = NULL,
  ambig_color = "#999999",
  ambig_size = NULL,
  ambig_alpha = 0.5,
  sample_label_size = 7,
  sample_label_family = "",
  sample_label_face = "plain",
  sample_label_angle = 0,
  sample_label_position = "none",
  sample_label_hjust = 1,
  sample_label_vjust = 0.5,
  track_labels = NULL,
  variants = NULL,
  variant_size = 4,
  no_text = FALSE,
  gutter = NULL,
  panel_label_size = 2.8,
  raster_reads = FALSE,
  raster_dpi = 300,
  Read_splice = FALSE
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `all_data` | `required` | List of per-sample data (each has $reads, $meth, $label, $color, $n_reads). |
| `sample_order` | `required` | Character vector of sample display order. |
| `labels` | `required` | Named character vector mapping sample IDs to display labels. |
| `colors` | `required` | Named character vector mapping sample IDs to display colors. |
| `r_start` | `required` | Region bounds. |
| `r_end` | `required` | Region bounds. |
| `yb` | `required` | Panel y bounds. |
| `yt` | `required` | Panel y bounds. |
| `reads_h` | `required` | Panel height in plot units. |
| `frame_xlim` | `NULL` | Drawn x limits of the frame; `NULL` = `c(r_start, r_end)`. |
| `hilites` | `NULL` | List of highlight regions (`start`, `end`, `color`) drawn behind the reads. |
| `highlight_alpha` | `0.25` | Fill transparency for `hilites`. |
| `read_linewidth` | `0.6` | Read backbone styling. |
| `read_line_alpha` | `0.4` | Read backbone styling. |
| `read_line_color` | `NULL` | Read backbone styling. |
| `read_line_type` | `"solid"` | Read backbone styling. |
| `show_read_lines` | `TRUE` | If FALSE, hide read backbones. |
| `read_newstyle` | `FALSE` | Logical; accessible-chromatin colouring mode - modified and canonical marks take the `newstyle_*` fills instead of the registry colours. |
| `multi_mod` | `FALSE` | If TRUE, marks are coloured by the mod registry (`mod_colors`/`mod_shapes`) instead of the sample colour. |
| `mod_colors` | `MOD_COLORS` | Mod-name-to-colour/shape vectors used when `multi_mod = TRUE`. |
| `mod_shapes` | `MOD_SHAPES` | Mod-name-to-colour/shape vectors used when `multi_mod = TRUE`. |
| `xlim` | `NULL` | Drawn x limits overriding `frame_xlim` (the caller's zoom); `NULL` derives it from `r_start`/`r_end`. |
| `newstyle_meth_fill` | `"#DC267F"` | Fill colour for modified marks in `read_newstyle` mode. |
| `newstyle_unmeth_fill` | `"#648FFF"` | Fill colour for canonical marks in `read_newstyle` mode. |
| `newstyle_meth_shape` | `19L` | Shape for modified marks in `read_newstyle` mode. |
| `newstyle_unmeth_shape` | `1L` | Shape for canonical marks in `read_newstyle` mode. |
| `newstyle_mark_size` | `NULL` | Mark size in `read_newstyle` mode; `NULL` scales from `read_marker_size`. |
| `newstyle_mark_alpha` | `0.8` | Mark transparency in `read_newstyle` mode. |
| `read_marker_size` | `NULL` | Mod marker size and alpha. |
| `read_marker_alpha` | `1` | Mod marker size and alpha. |
| `shape_family` | `"circle"` | Global marker shape family (see `plot_locus(read_marker_shape)`). |
| `meth_shape` | `NULL` | Exact pch override for modified / canonical marks: pch integer or name; `NULL` uses the shape family variant. |
| `unmeth_shape` | `NULL` | Exact pch override for modified / canonical marks: pch integer or name; `NULL` uses the shape family variant. |
| `meth_color` | `"#000000"` | Uniform color/fill overrides for modified marks. |
| `meth_fill` | `NULL` | Uniform color/fill overrides for modified marks. |
| `meth_size` | `NULL` | Modified mark size/alpha; `NULL` follows `read_marker_size` (scaled by 0.55) and `read_marker_alpha`. |
| `meth_alpha` | `NULL` | Modified mark size/alpha; `NULL` follows `read_marker_size` (scaled by 0.55) and `read_marker_alpha`. |
| `unmeth_fill` | `NA` | Canonical mark styling (`unmeth_color` overrides the per-sample edge colour). |
| `unmeth_color` | `NULL` | Canonical mark styling (`unmeth_color` overrides the per-sample edge colour). |
| `unmeth_alpha` | `0.45` | Canonical mark styling (`unmeth_color` overrides the per-sample edge colour). |
| `unmeth_size` | `NULL` | Canonical mark styling (`unmeth_color` overrides the per-sample edge colour). |
| `show_canonical` | `TRUE` | If FALSE, hide canonical marks. |
| `show_ambiguous` | `TRUE` | Show between-threshold ("ambiguous") marks. |
| `ambig_shape` | `NULL` | Ambiguous mark styling. |
| `ambig_color` | `"#999999"` | Ambiguous mark styling. |
| `ambig_size` | `NULL` | Ambiguous mark styling. |
| `ambig_alpha` | `0.5` | Ambiguous mark styling. |
| `sample_label_size` | `7` | Label styling. |
| `sample_label_family` | `""` | Label styling. |
| `sample_label_face` | `"plain"` | Label styling. |
| `sample_label_angle` | `0` | Label styling. |
| `sample_label_position` | `"none"` | "left" or "none". |
| `sample_label_hjust` | `1` | Label justification. |
| `sample_label_vjust` | `0.5` | Label justification. |
| `track_labels` | `NULL` | Right-aligned sample names drawn just left of the frame in the gutter; `NULL` hides them. |
| `variants` | `NULL` | Variant data.frame (or NULL); a list of per-sample data.frames (aligned with `labels`) draws sample-specific markers. |
| `variant_size` | `4` | Variant marker size. |
| `no_text` | `FALSE` | If TRUE, suppress panel labels. |
| `gutter` | `NULL` | Left-gutter offsets (tick marks, ladder labels, panel names) as fractions of the drawn span: `c(tick, text, name, name_ladder)`. `NULL` falls back to `.LOCUS_GUTTER_DEFAULT` - the constants a 10-inch-wide figure used to get. [plot_locus()] derives them from the plot width and the text it measures, so the gutter hugs the frame whatever the region size. |
| `panel_label_size` | `2.8` | Panel label text size. |
| `raster_reads` | `FALSE` | Rasterise the panel's data ink (backbones + marks) into a bitmap; see [plot_locus()]. |
| `raster_dpi` | `300` | Raster resolution in dots per inch. |
| `Read_splice` | `FALSE` | Draw spliced reads as thick exon blocks joined by thin intron lines. |

### Return value

A list of ggplot2 layers.

### Use and limits

Needs the per-sample layout list used by the locus composer, including packed read/mod coordinates. Prefer plot_locus() for automatic band allocation.

Direct checks in this function (literal message parts; values may be appended):

- Error: unknown shape name: ... (use circle/triangle/square/diamond or a pch integer)

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
sample_data <- list(reads = prepared$reads, meth = prepared$mods,
                    label = "sample", color = "#336699", n_reads = prepared$n_reads)
base_plot + panel_reads(list(sample_data), 1, "sample", "#336699",
                        31278000, 31338000, 0, 5, reads_h = 5)
```

## panel_smooth

Smoothed methylation fraction panel

Source: [R/pl-locus.R](../../R/pl-locus.R#L5275) · R help: `?panel_smooth` · [Rd source](../../man/panel_smooth.Rd)

```r
panel_smooth(
  smooth_data,
  sample_order,
  labels,
  colors,
  r_start,
  r_end,
  yb,
  yt,
  ymin,
  smax,
  smoothed_h,
  frame_xlim = NULL,
  hilites = NULL,
  highlight_alpha = 0.25,
  show_meth_heatmap = FALSE,
  smooth_linewidth = 1,
  smooth_line_alpha = 1,
  ht_color = NULL,
  ht_range = NULL,
  multi_mod = FALSE,
  no_text = FALSE,
  mod_colors = MOD_COLORS,
  x_col = "genomic_pos",
  gutter = NULL,
  track_labels = NULL
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `smooth_data` | `required` | data.frame with genomic_pos, meth_frac, sample, yplot columns. |
| `sample_order` | `required` | Character vector of sample display order. |
| `labels` | `required` | Named character vector mapping sample IDs to display labels. |
| `colors` | `required` | Named character vector mapping sample IDs to colors. |
| `r_start` | `required` | Region bounds for x-axis. |
| `r_end` | `required` | Region bounds for x-axis. |
| `yb` | `required` | Panel y bounds (bottom, top). |
| `yt` | `required` | Panel y bounds (bottom, top). |
| `ymin` | `required` | Methylation fraction axis range. |
| `smax` | `required` | Methylation fraction axis range. |
| `smoothed_h` | `required` | Panel height in plot units. |
| `frame_xlim` | `NULL` | Drawn x limits of the frame; `NULL` = `c(r_start, r_end)`. |
| `hilites` | `NULL` | List of highlight regions (`start`, `end`, `color`) drawn behind the curves. |
| `highlight_alpha` | `0.25` | Fill transparency for `hilites`. |
| `show_meth_heatmap` | `FALSE` | If TRUE, render as geom_tile instead of geom_line. |
| `smooth_linewidth` | `1` | Line styling. |
| `smooth_line_alpha` | `1` | Line styling. |
| `ht_color` | `NULL` | Heatmap-mode colour gradient and its value range. |
| `ht_range` | `NULL` | Heatmap-mode colour gradient and its value range. |
| `multi_mod` | `FALSE` | If TRUE, curves are coloured by the mod registry (`mod_colors`) instead of the sample colour. |
| `no_text` | `FALSE` | If TRUE, suppress panel labels. |
| `mod_colors` | `MOD_COLORS` | Mod-name-to-colour vector used when `multi_mod = TRUE`. |
| `x_col` | `"genomic_pos"` | Column holding the drawn x positions (`"x_mod"` when the panel sits below the mod-link fan, i.e. in mod space); `"genomic_pos"` default. |
| `gutter` | `NULL` | Left-gutter offsets (tick marks, ladder labels, panel names) as fractions of the drawn span: `c(tick, text, name, name_ladder)`. `NULL` falls back to `.LOCUS_GUTTER_DEFAULT` - the constants a 10-inch-wide figure used to get. [plot_locus()] derives them from the plot width and the text it measures, so the gutter hugs the frame whatever the region size. |
| `track_labels` | `NULL` | Right-aligned sample names drawn just left of the frame (one per sample, centred on the sample line's own y window): the label column a composer such as [plot_multiomics()] shares across every band. `NULL` (default) draws none. Length must match the samples; entries set to `""` or `NA` skip that sample's label. |

### Return value

A list of ggplot2 layers.

### Use and limits

Supply already smoothed rows, sample labels and band limits. The helper does not estimate smooth-window parameters.

### Example (local)

```r
rows <- transform(frequency, yplot = meth_frac)
base_plot + panel_smooth(rows, "sample", "sample", "#336699",
                         31278000, 31338000, 0, 1, ymin = 0, smax = 1, smoothed_h = 1)
```

## plot_locus

Renders per-read methylation data from nanopore BAM files as a multi-panel locus plot.
Supports multi-sample comparison, gene annotation, mod-space coordinate transformation,
sliding window smoothing, and motif filtering.

Source: [R/pl-locus.R](../../R/pl-locus.R#L646) · R help: `?plot_locus` · [Rd source](../../man/plot_locus.Rd)

```r
plot_locus(
  bam_files = NULL,
  gtf_file = NULL,
  region = NULL,
  mods = NULL,
  meth_thresh = 0.8,
  can_thresh = 0.8,
  mod_colors = NULL,
  bam_colors = NULL,
  bam_labels = NULL,
  modcalls_dir = NULL,
  show_mod_align = TRUE,
  read_marker_shape = c("circle", "triangle", "square", "diamond"),
  read_marker_size = NULL,
  read_marker_alpha = 1,
  show_canonical = TRUE,
  meth_shape = NULL,
  unmeth_shape = NULL,
  meth_size = NULL,
  unmeth_size = NULL,
  meth_fill = NULL,
  unmeth_fill = NA,
  meth_color = "#000000",
  unmeth_color = NULL,
  meth_alpha = NULL,
  unmeth_alpha = 0.45,
  show_ambiguous = FALSE,
  ambig_shape = NULL,
  ambig_size = NULL,
  ambig_color = "#999999",
  ambig_alpha = 0.5,
  read_newstyle = FALSE,
  newstyle_mark_size = NULL,
  newstyle_mark_alpha = 0.8,
  newstyle_meth_fill = "#DC267F",
  newstyle_unmeth_fill = "#648FFF",
  newstyle_meth_shape = 19L,
  newstyle_unmeth_shape = 1L,
  show_read_lines = TRUE,
  Read_splice = NULL,
  read_line_type = "solid",
  read_linewidth = 0.7,
  read_line_color = NULL,
  read_line_alpha = 0.55,
  raster_reads = FALSE,
  raster_dpi = 300,
  min_mapq = 0L,
  read_flags = "primary",
  merge_mates = TRUE,
  min_mods_calls = 0L,
  min_mods_coverage = 0,
  min_mods_frac = NULL,
  max_mods_frac = NULL,
  split_strand = FALSE,
  strand_show = c("both", "positive", "negative"),
  strand_colors = NULL,
  highlight_regions = NULL,
  highlight_color = "#FFE066",
  highlight_alpha = 0.25,
  show_mod_link = TRUE,
  show_mod_prob = FALSE,
  mod_prob_size = NULL,
  mod_prob_color = NULL,
  mod_prob_alpha = NULL,
  mod_prob_label = NULL,
  show_meth_smooth = NULL,
  meth_ylim = NULL,
  smooth_func = c("hanning", "hamming", "bartlett", "blackman", "flat"),
  smooth_linewidth = 1,
  smooth_line_alpha = 1,
  smooth_window_size = NULL,
  smooth_window_step = 1,
  meth_smooth_csv = NULL,
  show_meth_heatmap = FALSE,
  meth_ht_color = NULL,
  meth_ht_range = NULL,
  Show_mod_freq = NULL,
  Freq_mincalls = 5L,
  Freq_linewidth = 0.4,
  Freq_barwidth = NULL,
  Freq_alpha = 0.85,
  Freq_style = NULL,
  Freq_color_by = NULL,
  Freq_ylim = NULL,
  Freq_ht_color = NULL,
  Freq_ht_range = NULL,
  show_coverage = FALSE,
  RNA_coverage = NULL,
  coverage_bams = NULL,
  coverage_style = NULL,
  coverage_smooth = 3,
  coverage_ylim = NULL,
  RNA_cov_ylim = NULL,
  coverage_ylim_log = FALSE,
  coverage_nbins = 500L,
  coverage_linetype = "solid",
  coverage_linewidth = 1,
  panel_ratios = NULL,
  panel_label_size = 3.5,
  gutter_labels = TRUE,
  chr_axis = c("default", "ideogram"),
  cytoband_file = NULL,
  chr_ticklabels_pos = c("below", "above", "none"),
  x_axis_pos = c("top", "bottom", "none"),
  x_axis_label = NULL,
  x_axis_limits = NULL,
  x_axis_breaks = NULL,
  x_axis_label_size = 10,
  x_axis_text_size = 8,
  x_axis_text_angle = 0,
  bed_file = NULL,
  bed_label = TRUE,
  gene_show = NULL,
  gene_color = NULL,
  gene_palette = "browser",
  gene_label = "gene_name",
  gene_biotype = NULL,
  exclude_genes = NULL,
  gene_label_size = NULL,
  hide_gene_labels = FALSE,
  show_gene_panel = TRUE,
  transcript_style = "collapse",
  transcript_show = NULL,
  exon_height = 0.6,
  exon_color = NULL,
  exon_color_by = NULL,
  exon_color_palette = NULL,
  intron_width = 0.5,
  intron_color = NULL,
  intron_linetype = "solid",
  arrow_size = 1,
  arrow_color = NULL,
  arrow_type = "open",
  arrow_height_ratio = 0.1,
  utr_height_ratio = 0.5,
  duplex = c("all", "duplex", "simplex"),
  motif = NULL,
  ref_fasta = NULL,
  motif_size = NULL,
  nomask = FALSE,
  reads_mask = NULL,
  mask_cutoff = 1,
  max_mask_frac = NULL,
  ctbam_files = NULL,
  agbam_files = NULL,
  show_phased = FALSE,
  phase_labels = NULL,
  phase_colors = NULL,
  phased_linewidth = 1,
  show_phasediff = FALSE,
  phasediff_ylim = NULL,
  show_phaseset = FALSE,
  show_unphased = FALSE,
  vcf_file = NULL,
  variant_type = NULL,
  variant_shape = 25,
  variant_split = NULL,
  variant_palette = "Set1",
  variant_size = 4,
  extract_files = NULL,
  bedmethyl_files = NULL,
  RNA_mode = FALSE,
  Exon_filter = TRUE,
  max_reads = NULL,
  theme = c("classic", "bw", "minimal", "gray", "dark", "light", "void", "nanopre", "track", "chrom"),
  width = NULL,
  height = NULL,
  ...,
  smooth_bin_size = 1L,
  .return_panels = FALSE
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `bam_files` | `NULL` | Character vector of BAM file paths with MM/ML tags. |
| `gtf_file` | `NULL` | Path to GTF/GFF annotation file (auto-indexed with tabix). |
| `region` | `NULL` | Genomic region in `"chr:start-end"` format (e.g. `"chr8:105535000-105650000"`). |
| `mods` | `NULL` | Modification types to display, e.g. `mods = "5mC"` or `c("5mC", "5hmC")`; `NULL` shows all. Names are matched case-insensitively against the registry, so `"6mA"`, `"6ma"`, `"m6A"` (RNA naming), raw SAM codes (`"m"`, `"a"`, `"21839"`) and synonyms (`"Inosine"`, `"pseU"`) all resolve. DNA names: 5mC, 5hmC, 5fC, 5caC, 5hmU, 5fU, 5caU, 6mA, 8oxoG, Xao, 4mC, Inosine, pseU, 2OmeC, 2OmeA, 2OmeG, 2OmeU; with `RNA_mode = TRUE` ambiguous codes display as RNA names (m6A, m5C). |
| `meth_thresh` | `0.8` | Probability threshold for modified calls (0-1). Either a single value applied to every modification, or a named vector keyed by modification name when one BAM carries several types that need different bars - dense 5mC wants a high threshold, a scarce mark such as 6mA a much lower one (`c("5mC" = 0.8, "6mA" = 0.2)`). Names are matched case-insensitively; unlisted mods fall back to the first value. |
| `can_thresh` | `0.8` | Probability threshold for canonical calls (0-1); the same single-value / named-per-mod forms as `meth_thresh`. Calls between `1 - can_thresh` and `meth_thresh` are classed as ambiguous: drawn as small gray reads-panel marks when `show_ambiguous = TRUE` and always excluded from statistics. |
| `mod_colors` | `NULL` | Named colour vector overriding the modification registry colours (`R/const.R`), e.g. `c("5mC" = "#F0E442", "6mA" = "#D55E00")`. Drives the read lanes/backbones when several mods share one BAM (each mod becomes its own lane and legend entry) and the multi-mod frequency scale. A single unnamed value colours every displayed mod; unknown names are reported. Names are matched case-insensitively. |
| `bam_colors` | `NULL` | Sample color vector (hex). Recycled if shorter than n_samples. (Was `colors` before the 26-9-10 revision; the old name still resolves through `...` with a warning.) |
| `bam_labels` | `NULL` | Sample display labels. Defaults to BAM filenames. (Was `labels`; still accepted via `...` with a warning.) |
| `modcalls_dir` | `NULL` | Path to a `.modcalls` directory produced earlier by [write_modcalls()] (or the WebUI cache under `output/webui_cache/`): re-plot the same data without touching the BAM - the "extract once, use many times" path. Pass the directory itself, e.g. `plot_locus(modcalls_dir = "output/locus_modcalls", "chr19:...")`; the chromosome is read from the region string and only that chromosome's `chrN.tsv.gz` is scanned. When set, skips BAM reading and uses tabix random access instead. |
| `show_mod_align` | `TRUE` | Show the read alignment panel (default TRUE). |
| `read_marker_shape` | `c("circle", "triangle", "square", "diamond")` | Global marker shape family: `"circle"` (default), `"triangle"`, `"square"` or `"diamond"`. Modified marks render as the filled variant, canonical marks as the hollow one (circle = 19/1, triangle = 17/2, square = 15/0, diamond = 18/5). `meth_shape`/`unmeth_shape` override with exact pch values. |
| `read_marker_size` | `NULL` | Modification marker size anchor, in mm. Auto if `NULL` (scales down with read-panel row density). The filled modified dot is drawn at 0.55× this anchor and the hollow canonical mark at 0.65×, so one number moves the whole mark family; `meth_size`/`unmeth_size` override either one absolutely. |
| `read_marker_alpha` | `1` | Marker transparency, applied to modified and canonical marks alike; `meth_alpha`/`unmeth_alpha` override per group. |
| `show_canonical` | `TRUE` | Show canonical (unmodified) marks. |
| `meth_shape` | `NULL` | Shape for modified marks: a pch integer (0-25) or a name (`"circle"`, `"triangle"`, `"square"`, `"diamond"`). `NULL` uses the filled variant of the global `read_marker_shape` family; with several mod types shown together, `NULL` keeps the per-type registry shapes (with legend) and an explicit value collapses them to one uniform mark. |
| `unmeth_shape` | `NULL` | Shape for canonical (unmodified) marks: a pch integer (e.g. 1 hollow circle, 2 hollow triangle) or a name. `NULL` uses the hollow variant of the global `read_marker_shape` family. |
| `meth_size` | `NULL` | Size for modified marks. `NULL` uses `read_marker_size` (scaled by 0.55). In `read_newstyle` mode `newstyle_mark_size` governs instead. |
| `unmeth_size` | `NULL` | Size for unmodified marks. `NULL` uses `read_marker_size`. |
| `meth_fill` | `NULL` | Fill colour for modified marks (visible on fillable pch 21-25). `NULL` follows `meth_color`. |
| `unmeth_fill` | `NA` | Fill colour for canonical marks; `NA` (default) keeps them hollow with the sample edge colour. |
| `meth_color` | `"#000000"` | Colour for modified marks (default black). |
| `unmeth_color` | `NULL` | Colour for the canonical (unmodified) mark edge. `NULL` (default) uses each sample's own colour, matching the frequency panel; a single colour makes every sample's canonical marks identical. |
| `meth_alpha` | `NULL` | Transparency for modified marks. `NULL` follows `read_marker_alpha`. |
| `unmeth_alpha` | `0.45` | Transparency for unmodified marks. |
| `show_ambiguous` | `FALSE` | Show between-threshold ("ambiguous") marks as small gray dots in the reads panel (default FALSE). Display-only: ambiguous calls never enter smoothed statistics, mod-space layout, or masking. |
| `ambig_shape` | `NULL` | Point shape for ambiguous marks (name or pch 0-25; `NULL` = 19, the solid circle the panel drew before this became settable). |
| `ambig_size` | `NULL` | Point size for ambiguous marks (`NULL` = canonical size). |
| `ambig_color` | `"#999999"` | Color for ambiguous marks. |
| `ambig_alpha` | `0.5` | Transparency for ambiguous marks. |
| `read_newstyle` | `FALSE` | Logical; accessible-chromatin colouring mode - modified marks red filled, canonical marks blue hollow (see `newstyle_*` params). |
| `newstyle_mark_size` | `NULL` | Mark size in `read_newstyle` mode. `NULL` scales from `read_marker_size`. |
| `newstyle_mark_alpha` | `0.8` | Mark transparency in `read_newstyle` mode. |
| `newstyle_meth_fill` | `"#DC267F"` | Fill colour for modified marks in `read_newstyle` mode (default `"#DC267F"`). |
| `newstyle_unmeth_fill` | `"#648FFF"` | Fill colour for canonical marks in `read_newstyle` mode (default `"#648FFF"`). |
| `newstyle_meth_shape` | `19L` | Shape for modified marks in `read_newstyle` mode (default 19, filled circle). |
| `newstyle_unmeth_shape` | `1L` | Shape for canonical marks in `read_newstyle` mode (default 1, hollow circle). |
| `show_read_lines` | `TRUE` | Draw read backbone lines. |
| `Read_splice` | `NULL` | **RNA only** - draw spliced reads as thick exon blocks joined by thin connectors (see above). DNA alignments are contiguous, so there is nothing to splice: under `RNA_mode = FALSE` the argument is ignored and an explicit `Read_splice = TRUE` warns. |
| `read_line_type` | `"solid"` | Read backbone line type: `"solid"`, `"dashed"`, `"dotted"`, `"dotdash"`, `"longdash"` or `"twodash"` (applied to the backbone segments; the modification marks on top stay unaffected). |
| `read_linewidth` | `0.7` | Read backbone line width. |
| `read_line_color` | `NULL` | Read backbone colour (default `NULL` = per-sample colours, matching the frequency panel). Pass a single colour (e.g. `"#555555"`) for uniform gray backbones. |
| `read_line_alpha` | `0.55` | Read backbone transparency. |
| `raster_reads` | `FALSE` | Render the reads panel (backbones + mod marks) as a bitmap inside the vector PDF. Deep data (many reads x many calls) paints hundreds of thousands of vector objects into the file - 20+ MB PDFs that editors struggle to open. Rasterising keeps the panel visually identical while the file drops to 1-3 MB; frames, gutters, labels and every other panel stay vector. Default FALSE (fully vector). |
| `raster_dpi` | `300` | Resolution of the rasterised reads panel (dots per inch, default 300). Only used when `raster_reads = TRUE`. |
| `min_mapq` | `0L` | Minimum mapping quality. Reads below this are filtered out. |
| `read_flags` | `"primary"` | Which alignment classes the reads panel keeps, as a subset of "primary", "duplicate", "secondary", "supplementary" (default "primary"). Duplicates and secondary/supplementary records repeat the same molecule, so drawing them stacks near-identical rows; pass e.g. c("primary", "duplicate") to put duplicates back. |
| `merge_mates` | `TRUE` | Merge a read pair's alignments into one fragment row spanning min(start)..max(end), sharing one y position - the mate pair no longer occupies two rows (default TRUE; FALSE draws every alignment record on its own row). |
| `min_mods_calls` | `0L` | Minimum modification calls per read. Reads carrying fewer calls than this are dropped from the reads panel entirely (no backbone row). Default 0 keeps every read in the region; set 1 to hide zero-call backbones. |
| `min_mods_coverage` | `0` | Minimum modification calls per mod-space position. |
| `min_mods_frac` | `NULL` | Minimum fraction of modified calls per read. |
| `max_mods_frac` | `NULL` | Maximum fraction of modified calls per read. |
| `split_strand` | `FALSE` | Split each sample into `+`/`-` strand virtual samples: separate read blocks and frequency tracks per strand. The `-` track is drawn dashed in every panel (reads, smoothed, coverage) so the two strands of a sample are told apart by line style as well as colour. |
| `strand_show` | `c("both", "positive", "negative")` | Which strands to draw once `split_strand` is on: `"both"` (default), `"positive"` (the `+` track only) or `"negative"` (the `-` track only). Setting anything else implies `split_strand = TRUE`. |
| `strand_colors` | `NULL` | Named colours for the two strand tracks, e.g. `c("+" = "#2166AC", "-" = "#B2182B")`. Default `NULL`: a single sample gets a high-contrast blue/red pair (the strand tracks used to differ only by a 15 with several samples each keeps its own colour for `+` and a clearly darker shade for `-` so samples stay identifiable. |
| `highlight_regions` | `NULL` | Highlight regions: a character vector of `"chr:start-end"` / `"start-end"` strings (or comma-separated within one string), a BED file path, or a list of `c(start, end)` pairs. A `chr` prefix on a different chromosome is skipped with a warning. |
| `highlight_color` | `"#FFE066"` | Highlight fill colour (default `"#FFE066"`, matching `plot_bigwig`); a vector is recycled across regions. |
| `highlight_alpha` | `0.25` | Highlight fill transparency. |
| `show_mod_link` | `TRUE` | Show the mod-space link fan. With it on (and a mod-space map available) the panels BELOW the fan - raw probability, smoothed frequency, coverage - are drawn in mod space, i.e. against the fan's bottom edge rather than the genome, so each connector ends on the curve point it describes. With it off the whole figure stays genomic. **RNA only off:** the link fan is a DNA locus convention and is skipped in RNA mode (`show_mod_link = TRUE` there draws no Links panel and prints a notice) - RNA figures are exon-focused, without the per-call fan. |
| `show_mod_prob` | `FALSE` | Show the raw probability panel: one dot per mod call (dot height = the call's ML probability) over faint reference lines at 0/0.5/1 - a per-call view of the same data the dual thresholds classify. Dots sit on a diverging blue (0) to red (1) ramp by default, so the colour reads as the value. `mod_prob_color` sets the ramp (or one flat colour), `mod_prob_size` the dot size and `mod_prob_alpha` the dot transparency. |
| `mod_prob_size` | `NULL` | Dot size for the probability panel (default 0.6). |
| `mod_prob_color` | `NULL` | Colour ramp for the probability dots: `NULL` keeps the diverging blue (0) to red (1) ramp, one colour draws every dot flat, a vector (e.g. `c("blue", "white", "red")`) interpolates a custom ramp. |
| `mod_prob_alpha` | `NULL` | Dot transparency. `NULL` (default) keeps the probability encoded as alpha; a value fixes one alpha for every dot. |
| `mod_prob_label` | `NULL` | Label for the probability panel. `NULL` uses "LLR/Prob". |
| `show_meth_smooth` | `NULL` | Show smoothed frequency panel. Defaults to `TRUE` for DNA and `FALSE` in `RNA_mode` (RNA modifications are discrete sites, drawn directly as per-read marks; smoothing is meaningless and DNA-only). |
| `meth_ylim` | `NULL` | Frequency panel y-axis range as `c(min, max)` (like `plot_bigwig`). `NULL` (default) spans 0 to the data maximum; a negative lower bound such as `c(-0.05, 0.6)` buys headroom below the 0 line. Values outside the range are clamped flat. |
| `smooth_func` | `c("hanning", "hamming", "bartlett", "blackman", "flat")` | Window kernel (default `"hanning"`): a two-stage smoother - each window's raw frequency is `modified / (modified + canonical)` calls, then the frequency series is convolved with the kernel. `"hanning"` weights neighbours by a raised-cosine bell (centre-heavy), `"flat"` is a plain moving average; also `"hamming"`, `"bartlett"`, `"blackman"`. `smooth_func = "flat"` is the plain equal-weight average of the per-site fractions. |
| `smooth_linewidth` | `1` | Smoothed line width. |
| `smooth_line_alpha` | `1` | Smoothed line transparency. |
| `smooth_window_size` | `NULL` | Smoothing window size: the main smoothing-strength knob, counted in **called sites** (mod-space positions) on the BAM/extract paths - a window of 500 therefore averages 500 called positions whether they are 200 bp or 20 kb apart. bedMethyl uses the same site-rank smoothing; optional genomic binning is controlled separately by `smooth_bin_size`. `NULL` auto-scales with the data on all paths ([auto_smooth_window_size()]: `0.0167 * sites + 18`, forced even), which keeps the window a fixed fraction of the called sites instead of a fixed genomic span. Smoothing is skipped when the window reaches the data length. If the curve looks jittery, double this before touching anything else; sparse mods (e.g. 6mA) typically want 200-500, a dense CpG track ~30-60. It is the hanning length applied ONCE on top of the per-site methylation fractions, and the coverage track is convolved with the same window, so the curve and the coverage panel carry the same features. |
| `smooth_window_step` | `1` | Sliding window step: spacing of window centres in called sites. Only affects point density (and cost), never smoothing strength. 1 (default) evaluates every called site; `size/2` gives 50 overlap and half the points; `size` makes windows non-overlapping (cheapest on wide regions). |
| `meth_smooth_csv` | `NULL` | Export smoothed data to CSV at this path (`"auto"` derives the file name from the region). |
| `show_meth_heatmap` | `FALSE` | When `TRUE`, render smoothed panel as heatmap (geom_tile) instead of line plot. Each sample gets a horizontal strip. |
| `meth_ht_color` | `NULL` | Colours for the smoothed-panel heatmap ramp (`show_meth_heatmap = TRUE`), e.g. `c("blue", "white", "red")`. `NULL` keeps the built-in cream-to-navy ramp. |
| `meth_ht_range` | `NULL` | Heatmap colour range as `c(min, max)`. `NULL` pins the scale at `c(0, 1)`; on a low-methylation or single-mod track that range flattens every difference away, so set e.g. `c(0, 0.2)`. Values outside the range are squished to the end colours rather than dropped. |
| `Show_mod_freq` | `NULL` | Draw the methylation-frequency panel (per sample/mod). Defaults `TRUE` in RNA mode (when the smoothed panel is off) and `FALSE` in DNA. |
| `Freq_mincalls` | `5L` | Minimum calls (modified + canonical, per sample per mod) backing a site; sites below it are dropped from the frequency band (default 5 - sparse RNA sites otherwise read as 0/1 noise). `NULL`/`0` keeps every site. |
| `Freq_linewidth` | `0.4` | Frequency line/stem width (default 0.4; the `"bar"` style sizes its bars with `Freq_barwidth` instead - a rect has no stroke width to scale). |
| `Freq_barwidth` | `NULL` | Thickness of the `Freq_style = "bar"` bars, in POINTS (device-independent - the same visual width at any `width`/`dpi`). `NULL` (default) derives the width from the site pitch (half the median gap, capped at 2 sites stay visible. A bar is a rectangle, so `Freq_linewidth` - a stroke width - has no say in it; raise `Freq_barwidth` to fatten the bars (e.g. `3`) or lower it to thin them (e.g. `0.5`). |
| `Freq_alpha` | `0.85` | Frequency line transparency (default 0.85). |
| `Freq_style` | `NULL` | Frequency drawing style. `"bar"` (default) draws each site as its own narrow bar rising from the baseline - per-site values are measurements, so nothing is drawn between two sites; `"spike"` draws a vertical stem per site (the same idea, a thinner mark); `"heatmap"` draws a per-track heat strip (one tile per called site coloured by the methylation fraction - genome-browser missing-data convention: sites absent from a sample stay background). The old `"line"` style (a connected curve) is retired: it interpolated between sites and drew connector triangles wherever the sites thinned out - it now resolves to `"bar"` with a warning. Works in DNA and RNA mode; the RNA comparison stacks draw one track per (sample, mod) pair, and each lane prints its own scale as an in-frame `[min-max]` label in the top-left corner (the bigwig `show_ylim` convention - a gutter ladder collided at the shared lane boundaries). |
| `Freq_color_by` | `NULL` | Colour key of the frequency panel. RNA-mode default (`"sample"` for single-mod input) - one mod would paint every sample the same registry colour; the DNA default is `"mod"`. |
| `Freq_ylim` | `NULL` | Frequency band y-axis window `c(min, max)`, applied to every track of the RNA comparison stack (a band-level knob - there is no per-track ylim). `NULL` follows the smooth band's `meth_ylim` window (0-1 by default). This window is what each lane's in-frame `[min-max]` range label prints. Heatmap colourbar breaks follow `Freq_ht_range`. |
| `Freq_ht_color` | `NULL` | Two or more colours for the `Freq_style = "heatmap"` fill gradient (default the smoothed-heatmap ramp). Ignored by the bar and spike styles. |
| `Freq_ht_range` | `NULL` | Authoritative fill limits for the heatmap colourbar `c(min, max)`; values outside are squished. `NULL` (default) auto-scales to the drawn data - 0 to the lanes' 90th-percentile level rounded up at 0.05 granularity (RNA m6A fractions sit below ~0.15, where the old fixed `c(0, 1)` read every tile as one flat pale colour). |
| `show_coverage` | `FALSE` | Draw the coverage panel (default FALSE in DNA mode - opt in). With BAM input, coverage defaults to one line per sample BAM; for bedMethyl input it derives per-sample coverage from the pileup counts. The panel is always the bottom track of the stack. In RNA mode the panel splits into ONE bigwig/ribbon track per sample on a single shared depth scale (see `coverage_ylim`), computed over exons only when a GTF is available, and it defaults ON - see `RNA_coverage` to turn it off. |
| `RNA_coverage` | `NULL` | **RNA only** - draw the coverage band in `RNA_mode` (default `TRUE`). The RNA figure used to draw coverage implicitly, piggybacked on the frequency panel, which left no way to switch it off; `FALSE` drops the band (and its panel slot) while keeping the frequency band, `TRUE` is the default. Explicit `show_coverage = TRUE` still wins. Ignored in DNA mode, where `show_coverage` is the switch. |
| `coverage_bams` | `NULL` | BAM path(s) for the coverage track. Defaults to the sample BAMs themselves, drawing one coverage line per sample. Pass a vector to use separate BAMs (lines are then labelled by file basename). Lines reuse the sample colours. |
| `coverage_style` | `NULL` | Coverage draw style: `"bar"` draws each site as a thin vertical stem from the lane baseline up to its depth - no connecting line, introns stay empty (the reviewer's panel-5 look); `"line"` keeps the bigwig-style continuous envelope. `NULL` (default) picks by assay: `"bar"` in RNA mode (exon-sparse coverage), `"line"` otherwise (DNA coverage is continuous - stems at every bin fuse into a striped wall). |
| `coverage_smooth` | `3` | Centred moving-average width applied to the coverage counts (default 3, a short window). Raw per-bin counts at `coverage_nbins = 500` render as a sawtooth; `0`/`FALSE` turns the smoothing off, larger values give a smoother envelope. Points are never removed, only averaged. Ignored under `coverage_style = "bar"` - per-bin stems ARE the raw counts. |
| `coverage_ylim` | `NULL` | Coverage track y-axis range `c(min, max)`, like `ylim` (replaces the old `coverage_ymin`/`coverage_ymax`). `NULL` spans 0 to the data maximum; `NA` in either slot leaves that end automatic. Tick lines with numeric labels are drawn in the left gutter. In RNA mode this one range is the SHARED scale behind every per-sample coverage track (a comparison needs a common axis; per-track ylim is not exposed), and `RNA_cov_ylim` overrides it there. |
| `RNA_cov_ylim` | `NULL` | **RNA only** - depth window `c(min, max)` of the RNA coverage band; falls back to `coverage_ylim` when `NULL`. Same semantics as `coverage_ylim` (one range shared by every per-sample track). |
| `coverage_ylim_log` | `FALSE` | Log-transform coverage. |
| `coverage_nbins` | `500L` | Coverage track number of bins (default 500). This is a bin COUNT, not a bin width: raise it for a finer (noisier) polyline, lower it to smooth the shape. Under `coverage_style = "bar"` the bin count IS the bar pitch, and the bars are sampled on the panel's own bin grid over the drawn window; with site positions available and line style the depth is instead sampled AT the mod-space sites the curve is drawn on. |
| `coverage_linetype` | `"solid"` | Coverage line type (`"solid"`, `"dashed"`, ...). |
| `coverage_linewidth` | `1` | Coverage line width. |
| `panel_ratios` | `NULL` | Relative panel heights in canonical panel order: gene model, variants, reads, mod-link, raw probability, smoothed frequency, mod frequency, coverage, phasediff - counting only the panels actually shown (a gene + reads + link + smooth figure takes 4 values, e.g. `c(1, 4, 1, 2)`; each unit is 0.25 in of physical height, inter-panel gaps stay fixed). `NULL` for data-driven defaults. Fewer values than shown panels is an error-free no-op (defaults are kept), so check the count when a change seems ignored; MORE values than shown panels warns and applies the surplus in shown order - a hidden gene panel (no `gtf_file`/`bed_file`) shrinks the count, which used to shift every downstream panel by one. |
| `panel_label_size` | `3.5` | Panel label text size (default 3.5). |
| `gutter_labels` | `TRUE` | Draw the rotated panel names (Genes/Reads/...) in the left gutter. Composers such as [plot_multiomics()] turn these off when the gutter instead carries right-aligned sample/track names for every band (matches the bigWig tracks' label column). |
| `chr_axis` | `c("default", "ideogram")` | Chromosome axis strip on top: `"default"` (none) or `"ideogram"` (whole-chromosome cytoband bar with the viewed window in a red frame; same strip as [plot_bigwig()], needs `cytoband_file`). |
| `cytoband_file` | `NULL` | UCSC `cytoBand.txt(.gz)` path for the ideogram strip. |
| `chr_ticklabels_pos` | `c("below", "above", "none")` | Ideogram tick-label position: `"below"`, `"above"`, or `"none". |
| `x_axis_pos` | `c("top", "bottom", "none")` | X-axis position: `"bottom"`, `"top"`, or `"none"` (no coordinate axis; used by [plot_multiomics()] on the block that does not own the shared axis, so the coordinates render once). |
| `x_axis_label` | `NULL` | X-axis title. `NULL` uses default. |
| `x_axis_limits` | `NULL` | X-axis window `c(min, max)`. `NULL` uses the queried region bounds. A window wider than the region leaves blank margins on both sides; the panel labels and frequency ticks stay outside the frame because they anchor to the window, not the region. |
| `x_axis_breaks` | `NULL` | Numeric vector of x-axis tick positions, or a comma-separated string. `NULL` derives them from the window. |
| `x_axis_label_size` | `10` | X-axis title font size. |
| `x_axis_text_size` | `8` | X-axis tick label font size. |
| `x_axis_text_angle` | `0` | X-axis tick label rotation angle. |
| `bed_file` | `NULL` | Path to BED annotation track. |
| `bed_label` | `TRUE` | Show BED annotation labels (default `TRUE`). The BED rows sit at the TOP of the shared gene panel, above the gene/transcript rows. |
| `gene_show` | `NULL` | Character vector of gene names to filter the gene track. `NULL` shows all genes overlapping the region. |
| `gene_color` | `NULL` | Named colour vector for gene-level colour mapping (e.g. `c("BRCA1" = "red", "TP53" = "blue")`). Names are matched against the GTF gene names *and* the BED row labels, so a `-bed` track labelled "Pomc" is recoloured by the same argument. |
| `gene_palette` | `"browser"` | Gene colour palette name (default `"browser"`, a blue browser-style family). One colour per gene. |
| `gene_label` | `"gene_name"` | Column to use for gene labels (e.g. `"gene_name"`, `"gene_id"`). |
| `gene_biotype` | `NULL` | Keep only genes with these GTF `gene_biotype` values (e.g. `c("protein_coding","lncRNA")`); NULL keeps all. |
| `exclude_genes` | `NULL` | Regular expression(s) matched against gene_name and gene_id; matching genes are dropped entirely (e.g. `"^Gm[0-9]+$"` hides mouse predicted Gm genes, which biotype filtering can't remove - many Gm genes are themselves protein_coding). |
| `gene_label_size` | `NULL` | Gene name font size in mm; NULL (default) auto-fits the gene panel's row height so dense panels don't stack label on label. |
| `hide_gene_labels` | `FALSE` | Hide gene name labels. |
| `show_gene_panel` | `TRUE` | Show gene annotation panel. |
| `transcript_style` | `"collapse"` | `"collapse"` (default; one merged row per gene) or `"expand"` (one labelled row per isoform). |
| `transcript_show` | `NULL` | Optional transcript names to display in expand mode (default `NULL` = all isoforms, longest first). |
| `exon_height` | `0.6` | Exon/CDS rectangle height as a fraction of the row height (default 0.6). UTR = `utr_height_ratio` × this height. |
| `exon_color` | `NULL` | Exon fill colour. `NULL` uses gene_palette; a colour fills all exons (single colour). No outline is drawn. |
| `exon_color_by` | `NULL` | Column whose values map to per-gene / per-transcript colours: `"gene_name"`, `"gene_id"`, or `"transcript_name"` (transcript-level only in expand mode). |
| `exon_color_palette` | `NULL` | Palette name for the `exon_color_by` colour map (`NULL` = follow `gene_palette`, the locus default; `"Set2"` etc. are palette names from `palette_colors()`). |
| `intron_width` | `0.5` | Intron line width. |
| `intron_color` | `NULL` | Intron line colour (`NULL` = inherit exon fill). |
| `intron_linetype` | `"solid"` | Intron line style (`"solid"`, `"dashed"`, etc.). |
| `arrow_size` | `1` | Overall chevron scale (default 1) - scales height and depth for both `"open"` and `"closed"` chevrons (open stroke width scales along). |
| `arrow_color` | `NULL` | Arrow colour. `NULL` (default) = genome-browser convention - white chevrons on coding blocks, gene colour on introns. A colour overrides all. |
| `arrow_type` | `"open"` | Arrowhead style: `"open"` (hollow, default) or `"closed"`. |
| `arrow_height_ratio` | `0.1` | Chevron height as a fraction of the CDS block height (default 0.1, small marks). Chevrons scale with each block and stay a consistent shape across genes; raise for larger marks. |
| `utr_height_ratio` | `0.5` | UTR height relative to CDS height (default 0.5, UTR is half the CDS height). |
| `duplex` | `c("all", "duplex", "simplex")` | Dorado duplex read selection via the `dx` tag: "all" (default), "duplex" or "simplex". No effect without the tag. |
| `motif` | `NULL` | Expected motif sequence (e.g. `"CG"`). Requires `ref_fasta`. |
| `ref_fasta` | `NULL` | Path to reference genome FASTA (indexed) for motif verification. |
| `motif_size` | `NULL` | Motif length in bp (default: `nchar(motif)`). |
| `nomask` | `FALSE` | Skip low-coverage masking entirely. |
| `reads_mask` | `NULL` | Comma-separated intervals to mask reads (e.g. `"1000-2000,3000-4000"`). |
| `mask_cutoff` | `1` | Minimum reads per position for the smoothed panel. |
| `max_mask_frac` | `NULL` | Maximum allowable masked fraction per window (0-1). Windows exceeding this are hidden in the smoothed panel. |
| `ctbam_files` | `NULL` | Character vector of C/T substitution BAM paths. A path that is also in `bam_files` is simply flagged as bisulfite/EM-seq data there (keeping its position, label and colour); a path that is not is appended as an extra C/T sample. |
| `agbam_files` | `NULL` | Character vector of A/G substitution BAM paths (DNA 6mA conversion libraries). Same handling as `ctbam_files`: a path already in `bam_files` is flagged in place, an unknown path is appended. Each file is read at reference `A`/`T` by MD, with the forward (`A`->`G`) vs reverse (`T`->`C`) molecule class auto-detected per read, so a one-strand file (`..._forward`, `..._reverse`) contributes only its own strand. |
| `show_phased` | `FALSE` | Split reads by haplotype using the HP tag. Renamed from `phased`: the old spelling cannot resolve through `...` because it is a prefix of both `phased_linewidth` and `phasediff_ylim` (R stops with "matches multiple formal arguments" before the deprecation handler runs), so `show_phased` is the only valid spelling. |
| `phase_labels` | `NULL` | Custom phase labels in either form: `"key=label"` entries (`c("HP1=Maternal","HP2=Paternal")`) or `"hp:name"` pairs (`"1:Father,2:Mother"`). |
| `phase_colors` | `NULL` | Haplotype colours replacing the per-sample backbone colours for the HP virtual samples. Either a named vector keyed by haplotype (`c("HP1" = "red", "HP2" = "blue")` - also matching the custom names given in `phase_labels`) or a positional vector (`c("red", "blue")` for HP1, HP2, ... in numeric order). Applies to read backbones, smooth/coverage curves and the phasediff panel. |
| `phased_linewidth` | `1` | Line width of the phasediff (HP1 − HP2 difference) curve; default matches `smooth_linewidth`. |
| `show_phasediff` | `FALSE` | Draw the phasediff panel: the pointwise absolute difference of the smoothed methylation curves of each HP1/HP2 pair, one curve per phased sample, coloured with the sample's `phase_colors` colour. |
| `phasediff_ylim` | `NULL` | Phasediff panel y-axis range as `c(min, max)` (like `meth_ylim`). `NULL` (default) follows the smooth panel's window but drops its floor by 0.02 - the difference curve is ≥ 0, and the zero line sitting ON the panel's bottom frame read as "the curve hugs the bottom" (gxh 26-9-30; reviewer asked for a deeper gap than the first 0.01 attempt, 26-10-3). The ladder's printed ticks start at 0.00 - the floor below is window only, no negative numbers. Pass `c(-0.02, 0.5)` for a fixed window: small differences stay low in the panel instead of being stretched to the ceiling. |
| `show_phaseset` | `FALSE` | Group by the PS (phase set) tag as well as HP: reads from different phase blocks never share a virtual sample even when their HP matches (a partially phased region yields one group per PS per HP instead of merging same-HP reads across blocks). Default `FALSE` keeps the plain HP grouping; groups without a PS tag behave identically. Groups are still paired HP1xHP2 within the same PS for the phasediff panel. `FALSE` also skips reading the PS tag. Renamed from `ignore_ps` (inverted; the old spelling resolves through `...` with a warning). |
| `show_unphased` | `FALSE` | Include unphased (HP=0) reads when `show_phased = TRUE`. Renamed from `include_unphased` (the old spelling resolves through `...` with a warning). |
| `vcf_file` | `NULL` | Path to VCF file for variant highlighting; a vector of length equal to the number of BAMs draws sample-specific markers (one VCF per sample). SNVs/indels and structural variants (BND/DEL/DUP/INS/INV, sawfish/sniffles VCFs) are both read; SVs overlap the window by their POS..END span. |
| `variant_type` | `NULL` | Keep only these variant types (case-insensitive): `"SNV"`, `"INDEL"`, or SVTYPE values such as `"DEL"`, `"DUP"`, `"INS"`, `"INV"`, `"BND"`. `NULL` (default) keeps everything. |
| `variant_shape` | `25` | Marker pch per variant type: a single value (default `25`, filled inverted triangle) or a named vector such as `c(DEL = 25, INS = 17)`; accepts pch integers or the names circle/triangle/square/diamond/inverted-triangle. Phased figures key colour on the haplotype, so shape is how types stay distinguishable. |
| `variant_split` | `NULL` | Variant ID to split reads into ref/alt virtual samples. |
| `variant_palette` | `"Set1"` | Variant marker colours, by type: a palette name (`"Set1"` default), a named vector `c(DEL = "red", DUP = "blue")`, or a positional vector aligned with `variant_type`. In phased figures a named vector keyed by `HP1`/`HP2` instead colours the two strip rows (`c(HP1 = "red", HP2 = "blue")`). A bottom legend maps the colours (unphased) or shapes (phased) to types. |
| `variant_size` | `4` | Variant marker size (default 4). |
| `extract_files` | `NULL` | Optional modkit `extract calls` `.txt.gz` file(s) - per-read modification calls with true alignment spans. Alone, a complete read-level source (reads panel, marks, per-read smooth/coverage, stats). Paired with `bedmethyl_files` it adds the read-level panels on top while the aggregate smooth/coverage tracks stay from bedMethyl; lengths must match (or a single file is recycled). Mutually exclusive with `bam_files`/`ctbam_files`/`modcalls_dir`. See also [read_modkit_extract()]. |
| `bedmethyl_files` | `NULL` | Optional modkit pileup `bedMethyl.gz` file(s) - per-position aggregate methylation (no per-read data). Each file is one sample; reads/mod-link/raw-prob panels are disabled, smooth + coverage + gene panels render. Mutually exclusive with `bam_files`/`ctbam_files`/ `modcalls_dir`. See also [read_bedmethyl()]. Binned values are coverage-weighted (`sum(N_mod) / sum(N_valid)` per bin), so a file whose per-position percentages are mostly `0.00` plots near zero however many positions it holds - check `awk '$1=="chr1" {s+=$11; n++} END {print s/n}'` on the file if a curve looks lower than expected. Codes may be letters (`m`/`h`/`a`) or numeric ChEBI IDs (`27551` = 5mC, `76792` = 5hmC); `mods = "5mC"` matches both. |
| `RNA_mode` | `FALSE` | Read BAMs as RNA modifications via [read_rna_bam()]: renames mod codes to m6A/m5C/..., enables exon-only GTF filtering, and turns the smoothed panel off by default (RNA mods are discrete sites, drawn directly as per-read marks; pass `show_meth_smooth = TRUE` to override). |
| `Exon_filter` | `TRUE` | **RNA only** - with `RNA_mode` and a `gtf_file`, keep only modification calls inside annotated exons (default). `FALSE` disables the mark filter; the gene track is drawn from the GTF either way. DNA mode has no exon concept (genomic DNA is contiguous), so a non-default `Exon_filter = FALSE` under `RNA_mode = FALSE` warns. |
| `max_reads` | `NULL` | Cap on reads drawn in the reads panel per sample. `NULL` (default) draws all. Subsampling is uniform at random over the sample's reads (the old rule took the first N in alignment order, so a re-plot always showed the same left-hand block and looked like a rendering bug). The reads panel height follows the drawn count; aggregate panels (smooth/coverage/mod-space) always use the full read set. |
| `theme` | `c("classic", "bw", "minimal", "gray", "dark", "light", "void", "nanopre", "track", "chrom")` | ggplot2 theme: `"bw"`, `"classic"`, `"minimal"`, `"gray"`, `"dark"`, `"light"`, `"void"`, `"nanopre"`, `"track"`, or `"chrom"`. The theme owns the panel border and the legend; each band draws its own frame, so no axis line is drawn - a theme axis line runs along the panel edge, which the left gutter stretches, and would overhang the frames. |
| `width` | `NULL` | Plot width in inches. Auto if `NULL`. |
| `height` | `NULL` | Plot height in inches. Auto if `NULL`. |
| `...` | `forwarded arguments` | Deprecated parameter aliases, resolved with a warning; any other name is an error. |
| `smooth_bin_size` | `1L` | Optional bedMethyl bin width in bp before site-rank smoothing. Default 1 retains each position. Counts are summed within each bin before calculating frequencies; `smooth_window_size` remains the kernel length in sites (or bins when this value exceeds 1). |
| `.return_panels` | `FALSE` | Internal composer hook: return one sub-plot per track band instead of a single figure (used by [plot_multiomics()] so both blocks assemble as a single-level patchwork and their panel columns align exactly). Each sub-plot's y window is its own frame box, and neighbouring frame boxes are contiguous, so the borders the bands share still render as one line. |

### Return value

With `.return_panels = FALSE` (default) a ggplot object with attributes `width`, `height`
and `frame_xlim`; otherwise a list with `panels` (named ggplots, top-down band order),
`heights` (named matching relative heights), `region_label` and `frame_xlim`.

### Use and limits

Returns a composed locus figure. max_reads is display sampling; panel visibility and annotation affect height. Use save_plot() with attached dimensions. DNA/RNA wrappers forward their arguments to plot_locus().

Additional R help details:

`plot_locus()` is a convenience wrapper that stacks six panel functions in a vertical
layout (top to bottom):

       1. `panel_genes` - gene models + BED annotations

       2. `panel_reads` - per-read alignments with modification marks

       3. `panel_mod_link` - genomic to mod-space tick mapping

       4. `panel_raw_prob` - per-read raw modification probabilities (optional)

       5. `panel_smooth` - smoothed methylation fraction (line or heatmap)

       6. `panel_coverage` - read coverage track (optional, bottom)

Use `custom_mod_plot()` + layer functions for custom compositions. Each panel function
can also be used standalone for maximum control.

Mod-space coordinates use dense-rank transform to compress non-modification regions.
Canonical marks are shown as unfilled markers by default.

### Additional behavior

RNA comparison tracks (frequency + coverage)

In RNA mode the frequency and coverage bands render as COMPARISON stacks:
one track per (sample, mod) pair in the frequency band and one track per
sample in the coverage band, each with its own frame and bold name in the
label column. All tracks within a band share ONE y scale - the fixed 0-1
fraction for frequency, one depth window for coverage (`RNA_cov_ylim`,
else `coverage_ylim`, otherwise 0 to the global data maximum) - so heights
read against a common axis; there is no per-track ylim. The coverage band
is on by default in RNA mode and is switched by `RNA_coverage`. With a GTF
available the two bands are computed over exons only (the mod-link fan is
skipped entirely in RNA mode - see `show_mod_link`).


RNA-only parameters

`Exon_filter`, `Read_splice`, `RNA_coverage` and `RNA_cov_ylim` are
RNA-only (marked **RNA only** above):
they exist because RNA alignments splice and RNA modification analysis is
scoped to exons, neither of which applies to contiguous genomic DNA. Used
with `RNA_mode = FALSE` they draw a `warning()` naming the parameter; the
value is ignored and the DNA behaviour is unchanged. The remaining
RNA/DNA differences below are *defaults*, not RNA-only params - passing
them explicitly is meaningful in both modes.

Direct checks in this function (literal message parts; values may be appended):

- Error: smooth_bin_size must be a positive integer
- Error: must be a positive integer
- Error: `meth_thresh` and `can_thresh` must be numeric in [0, 1]: a single ... value or a named vector keyed by modification name.
- Error: ` ... ` needs one named value per modification, e.g. ... c("5mC" = 0.8, "6mA" = 0.3).
- Error: read_flags: unknown class(es) ... ; valid classes are "primary", "duplicate", "secondary", "supplementary".
- Error: min_mods_calls must be a single non-negative number
- Error: a path cannot be both ctbam_files and agbam_files:
- Error: bedmethyl_files cannot be combined with bam_files/ctbam_files/modcalls
- Error: extract_files must have length 1 or match bedmethyl_files ( ... file(s))
- Error: extract_files cannot be combined with bam_files/ctbam_files/modcalls
- Error: phased requires BAM input (HP tags); not available for extract_files
- Error: Region required. Use region = "chr:start-end" or gene.
- Error: Invalid region format: ' ... '. Expected chr:start-end (e.g. chr8:105535000-105650000)
- Error: ylim must be c(min, max) with min < max, e.g. c(0, 0.6) or c(-0.05, 0.6)
- Error: ref_fasta file not found:
- Error: VCF file not found:
- Error: variant_split requires a single VCF, got
- Error: modcalls directory not found:
- Error: No calls for mods = ... on ... in RNA_mode. Available: ... (names resolve case-insensitively; see ?plot_locus)
- Error: Check that the BAM file(s) are indexed and the region is correct.
- Error: Possible causes: no reads in region, all reads filtered by ... thresholds (meth_thresh= ... , can_thresh= ... ), or no MM/ML tags in BAM. ... Try lowering --meth-thresh or checking --mods.
- Warning: `skip_align_plot` is deprecated; use `show_mod_align` ... (inverted logic: show_mod_align = FALSE hides the reads panel).
- Warning: ` ... ` is deprecated; use ` ... `.
- Warning: `ignore_ps` is deprecated; use `show_phaseset` (inverted logic: ... show_phaseset = TRUE groups by the PS tag).
- Warning: `hide_bed_label` is deprecated; use `bed_label` (inverted logic).
- Warning: `coverage_ymin`/`coverage_ymax` are deprecated; use ... `coverage_ylim = c(min, max)`.
- Warning: Ignoring removed plot_locus argument(s):
- Warning: Ignoring unknown plot_locus argument(s):
- Warning: Freq_style = "line" is retired - drawing per-site bars
- Warning: Freq_ht_range must be NULL or c(low, high) with low < high - ... using c(0, 1)
- Warning: `Exon_filter = FALSE` is an RNA-only setting (exon filtering ... needs `RNA_mode = TRUE`); ignored in DNA mode - genomic DNA ... is contiguous, there are no exons to filter to.
- Warning: `Read_splice = TRUE` is an RNA-only setting (spliced read ... backbones need `RNA_mode = TRUE`); ignored in DNA mode - DNA ... alignments are contiguous.
- Warning: `RNA_coverage` is an RNA-only setting (the DNA coverage panel ... is switched by `show_coverage`); ignored in DNA mode.
- Warning: `RNA_cov_ylim` is an RNA-only setting (use `coverage_ylim` in ... DNA mode); ignored.
- Warning: `motif` filtering needs per-read input (BAM/extract/.modcalls); ... ignored for bedMethyl-only tracks.
- Warning: variant_split ID not found in VCF:
- Warning: strand_colors needs named '+' and '-' entries, e.g. ... c('+' = '#2166AC', '-' = '#B2182B'); ignoring
- Warning: min_mapq has no MAPQ column in a .modcalls source; ... filter at read_mod_bam() time instead.
- Warning: Possible causes: no MM/ML tags in BAM, all calls filtered by ... thresholds, or --mods excludes all calls.
- Warning: RNA_mode: no exons overlap ... : ... - ... in the GTF - frequency/coverage tracks keep the full region
- Warning: coverage_bams ignored: bedMethyl input has no reads for a ... coverage track
- Warning: show_coverage/Show_mod_freq need per-read input; bedMethyl ... is a per-position aggregate with no read count
- Warning: panel_ratios has ... values but only ... panels are shown ( ... ); applying the first ... in shown order. ... A hidden gene panel (no gtf_file/bed_file) shrinks the count.
- Warning: panel_ratios needs at least ... values for the panels shown (got ... ); keeping data-driven defaults.
- Warning: phasediff_ylim must be c(min, max) with min < max; ignoring.
- Warning: chr_axis = 'ideogram' needs a cytoband_file; ... no axis strip drawn.
- Warning: No cytobands for ' ... ' in ... ; no axis strip drawn.

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
plot_locus(bam, region = region, mods = "5mC", gtf_file = gtf, max_reads = 40)
```

## plot_locus_6ma

Convenience entry point for the A-to-G conversion chemistry (DNA 6mA), a thin wrapper
over [plot_locus()] that already knows the input is an `agbam_files` source. It differs
from the plain call in three defaults, each overridable:

Source: [R/pl-locus.R](../../R/pl-locus.R#L7381) · R help: `?plot_locus_6ma` · [Rd source](../../man/plot_locus_6ma.Rd)

```r
plot_locus_6ma(agbam_files, region, ...)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `agbam_files` | `required` | A/G substitution BAM path (or paths) - see [plot_locus()]. |
| `region` | `required` | Region string `"chr:start-end"` (1-based inclusive). |
| `...` | `forwarded arguments` | Any other [plot_locus()] arguments. |

### Return value

A ggplot object with attributes `width` and `height`.

### Use and limits

Conversion-specific wrapper with 6mA defaults; requires A/G-conversion BAMs, not ordinary MM/ML DNA input.

Additional R help details:

• `mods = "6mA"` - an A/G library only ever reports this one mark.

        • `show_meth_smooth = FALSE` - 6mA is a discrete, sparse mark; a smoothed
          frequency curve over neighbouring adenines misleads (pass `TRUE` to force it
          back on).

        • `show_mod_prob = TRUE` - the per-call probability dot panel is the natural
          companion to the conversion state, showing the confidence behind each
          `modified` / `canonical` call.

All other arguments, return value and attribute conventions are those of [plot_locus()].
The BAM must carry MD tags (reads without MD yield no calls); forward molecules call on
the reference `A` and reverse molecules on the reference `T`, decided per read, so a
one-strand `..._forward` / `..._reverse` file contributes only its own strand.

### Example (external)

```r
plot_locus_6ma(agbam_files = "sample.AtoG.bam", region = "chr1:100000-110000")
```

## plot_locus_dna

gxh 26-9-10 review: split the DNA and RNA read-level viewers into named entry points
instead of a boolean `RNA_mode` flag. Both forward `...` to [plot_locus()] - the
implementation, CLI flags and webui codegen all stay in the one function, so the wrappers
can never drift from it.

Source: [R/pl-locus.R](../../R/pl-locus.R#L7322) · R help: `?plot_locus_dna` · [Rd source](../../man/plot_locus_dna.Rd)

```r
plot_locus_dna(...)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `...` | `forwarded arguments` | All [plot_locus()] arguments except `RNA_mode`. |

### Return value

A ggplot object with attributes `width` and `height` (see [plot_locus()]).

### Use and limits

Returns a composed locus figure. max_reads is display sampling; panel visibility and annotation affect height. Use save_plot() with attached dimensions. DNA/RNA wrappers forward their arguments to plot_locus().

Additional R help details:

`plot_locus_dna()` is the default behaviour (CpG-style DNA modifications,
smoothed-frequency panel on). `plot_locus_rna()` sets `RNA_mode = TRUE`: mod codes rename
to m6A/m5C/..., the RNA colour/shape registries apply, exon-only GTF filtering turns on,
and the smoothed panel defaults OFF (RNA mods are discrete sites; pass `show_meth_smooth
= TRUE` to force it back on).

### Additional behavior

RNA-mode differences

What changes under `RNA_mode = TRUE` (each overridden by passing the
argument explicitly):

| Parameter | DNA default | RNA default | Why |
|---|---|---|---|
| `show_meth_smooth` | `TRUE` | `FALSE` | RNA mods are discrete sparse sites; a smoothed curve misleads |
| `Show_mod_freq` | `FALSE` | `TRUE` | per-modification frequency panel replaces the smooth track |
| `Freq_style` | `"bar"` | `"bar"` | a frequency site is a measurement, so each one draws its own bar; `"spike"`/`"heatmap"` stay available, the old `"line"` is retired (gxh 26-10-21) |
| `Freq_color_by` | `"mod"` (multi-mod) | `"sample"` (single-mod) | one mod would paint every sample the same registry colour |
| `Read_splice` | `FALSE` | `TRUE` | reads bridge introns; backbones split into exon blocks + thin connectors |
| `RNA_coverage` | - | `TRUE` | the RNA figure draws a CIGAR-aware depth band; `FALSE` drops it (`coverage_ylim`/`RNA_cov_ylim` set its window) |

DNA parameters with no RNA meaning (accepted but unused - do not set
them in RNA mode): `motif`/`motif_size` (CpG-context filtering is
DNA-only), `show_meth_heatmap`/`meth_ht_color`/`meth_ht_range`
(smooth-panel extras, panel is off), `smooth_*` styling (same). The
coverage panel (`show_coverage`, `coverage_*`) works in both modes, its
depth comes from the CIGAR-aligned blocks (so spliced reads cover each of
their exons), and in RNA it aggregates over exons and is switched by
`RNA_coverage` / `RNA_cov_ylim`. Conversely `Exon_filter`, `Read_splice`,
`RNA_coverage` and `RNA_cov_ylim` are RNA-only - see the RNA-only
parameters section on [plot_locus()].

Direct checks in this function (literal message parts; values may be appended):

- Warning: `RNA_mode` is ignored by plot_locus_dna(); ... use plot_locus_rna() for RNA input.

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
plot_locus_dna(bam, region = region, mods = "5mC", gtf_file = gtf, max_reads = 40)
```

## plot_locus_rna

gxh 26-9-10 review: split the DNA and RNA read-level viewers into named entry points
instead of a boolean `RNA_mode` flag. Both forward `...` to [plot_locus()] - the
implementation, CLI flags and webui codegen all stay in the one function, so the wrappers
can never drift from it.

Source: [R/pl-locus.R](../../R/pl-locus.R#L7334) · R help: `?plot_locus_rna` · [Rd source](../../man/plot_locus_dna.Rd)

```r
plot_locus_rna(...)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `...` | `forwarded arguments` | All [plot_locus()] arguments except `RNA_mode`. |

### Return value

A ggplot object with attributes `width` and `height` (see [plot_locus()]).

### Use and limits

Requires actual RNA data; switches shared mod names, exon filtering, splice/read and frequency/coverage defaults. DNA mod-link fans are disabled.

Additional R help details:

`plot_locus_dna()` is the default behaviour (CpG-style DNA modifications,
smoothed-frequency panel on). `plot_locus_rna()` sets `RNA_mode = TRUE`: mod codes rename
to m6A/m5C/..., the RNA colour/shape registries apply, exon-only GTF filtering turns on,
and the smoothed panel defaults OFF (RNA mods are discrete sites; pass `show_meth_smooth
= TRUE` to force it back on).

### Additional behavior

RNA-mode differences

What changes under `RNA_mode = TRUE` (each overridden by passing the
argument explicitly):

| Parameter | DNA default | RNA default | Why |
|---|---|---|---|
| `show_meth_smooth` | `TRUE` | `FALSE` | RNA mods are discrete sparse sites; a smoothed curve misleads |
| `Show_mod_freq` | `FALSE` | `TRUE` | per-modification frequency panel replaces the smooth track |
| `Freq_style` | `"bar"` | `"bar"` | a frequency site is a measurement, so each one draws its own bar; `"spike"`/`"heatmap"` stay available, the old `"line"` is retired (gxh 26-10-21) |
| `Freq_color_by` | `"mod"` (multi-mod) | `"sample"` (single-mod) | one mod would paint every sample the same registry colour |
| `Read_splice` | `FALSE` | `TRUE` | reads bridge introns; backbones split into exon blocks + thin connectors |
| `RNA_coverage` | - | `TRUE` | the RNA figure draws a CIGAR-aware depth band; `FALSE` drops it (`coverage_ylim`/`RNA_cov_ylim` set its window) |

DNA parameters with no RNA meaning (accepted but unused - do not set
them in RNA mode): `motif`/`motif_size` (CpG-context filtering is
DNA-only), `show_meth_heatmap`/`meth_ht_color`/`meth_ht_range`
(smooth-panel extras, panel is off), `smooth_*` styling (same). The
coverage panel (`show_coverage`, `coverage_*`) works in both modes, its
depth comes from the CIGAR-aligned blocks (so spliced reads cover each of
their exons), and in RNA it aggregates over exons and is switched by
`RNA_coverage` / `RNA_cov_ylim`. Conversely `Exon_filter`, `Read_splice`,
`RNA_coverage` and `RNA_cov_ylim` are RNA-only - see the RNA-only
parameters section on [plot_locus()].

Direct checks in this function (literal message parts; values may be appended):

- Warning: `RNA_mode = FALSE` is ignored by plot_locus_rna(); ... use plot_locus_dna() for DNA input.

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (external)

```r
plot_locus_rna(bam_files = "sample.rna.bam", region = "chr1:100000-110000",
               gtf_file = "genes.gtf.gz", mods = "m6A")
```
