# Signal browsers and standalone tracks

← [Function index](README.md) · [Shared contracts](../contracts.md)

Generated from source signatures and R help, with curated examples/caveats.
Run examples from the repository root after `source("docs/reference-data.R")`.
That setup reads a bounded local BAM window, creates interval/cache inputs under
`output/docs/reference/`, and defines the variables used below.
Example labels describe prerequisites, not a claim that optional services were tested.

## plot_bed

Reads one or more BED files and renders each file as a horizontal track row. Each BED
file becomes a separate track with its own label, parameterised like the `bed_*`
arguments of `plot_bigwig` (the two share the same layout rules).

Source: [R/pl-bed.R](../../R/pl-bed.R#L129) · R help: `?plot_bed` · [Rd source](../../man/plot_bed.Rd)

```r
plot_bed(
  bed_files = NULL,
  bed_height = 0.1,
  bed_labels = NULL,
  bed_space = 0.2,
  bed_colors = NULL,
  region = NULL
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `bed_files` | `NULL` | Character vector of paths to BED files. |
| `bed_height` | `0.1` | Rectangle height as a fraction of a track row (default: 0.1). Larger values draw taller rectangles. |
| `bed_labels` | `NULL` | Character vector of track labels (default: file basenames without extension, like `bw_labels`). |
| `bed_space` | `0.2` | Vertical gap between track rows (default: 0.2), analogous to `bw_space` in `plot_bigwig`. |
| `bed_colors` | `NULL` | Fill colours, one per BED file (recycled), or a single palette name resolved through `palette_colors()` (`"Set1"`, `"tab10"`, `"viridis"`, `"browser"`, ...). Default: Set1. |
| `region` | `NULL` | Optional `"chr:start-end"` window; intervals overlapping it are kept, everything else is dropped. `NULL` (default) draws the full span of every file. |

### Return value

A ggplot2 object with `width` / `height` attributes (one slim row per track).

### Use and limits

Standalone linear BED track; BED interval conversion happens in the reader. Use bed_labels/bed_order for per-file naming and order.

Direct checks in this function (literal message parts; values may be appended):

- Error: No BED files provided.
- Error: Length of bed_labels must match length of bed_files.
- Error: Invalid region format. Use: chr:start-end
- Error: No intervals found in the BED files.

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
plot_bed(mouse_peaks[1], region = "chr1:4400000-4700000")
```

## plot_bigwig

Reads one or more bigWig files and renders a stacked track view with optional gene
annotation track. Each bigwig file becomes a horizontal signal track with its own
y-scale. Uses ggplot2 facet_wrap for clean per-track layout.

Source: [R/pl-bigwig.R](../../R/pl-bigwig.R#L627) · R help: `?plot_bigwig` · [Rd source](../../man/plot_bigwig.Rd)

```r
plot_bigwig(
  bw_files,
  gtf_file = NULL,
  region = NULL,
  gene = NULL,
  upstream = 1000,
  downstream = 1000,
  ylim = NULL,
  y_scale = c("free", "fixed"),
  ylim_pos_ratio = c(0.01, 0.8),
  bw_labels = NULL,
  bw_colors = NULL,
  bw_order = NULL,
  bw_space = 0.5,
  bw_label_pos = c("strip", "inside", "none"),
  bw_label_colors = "black",
  bw_label_pos_ratio = c(0.99, 0.8),
  bw_alpha = 0.7,
  back_color = FALSE,
  back_alpha = 0.15,
  highlight_region = NULL,
  highlight_color = "#FFE066",
  highlight_alpha = 0.25,
  bw_ht = FALSE,
  bw_ht_low = "#FFF7EC",
  bw_ht_high = "#1A1A6B",
  x_label = NULL,
  x_label_pos = c("bottom", "top", "none"),
  x_axis_pos = c("bottom", "top", "none"),
  x_axis_breaks = NULL,
  x_axis_angle = 0,
  binSize = NULL,
  show_ylim = TRUE,
  baseline_width = 0.3,
  regions = NULL,
  genes = NULL,
  gtf_tag = "gene_name",
  ncol = 1L,
  row_space = 0.5,
  col_space = 0.08,
  facet_yscale = c("free", "fixed"),
  region_colors = NULL,
  gene_show = NULL,
  gene_biotype = NULL,
  exclude_genes = NULL,
  show_gene_track = TRUE,
  gene_track_pos = c("bottom", "top"),
  transcript_style = "collapse",
  transcript_show = NULL,
  exon_height = 0.6,
  exon_color = NULL,
  exon_color_by = NULL,
  exon_color_palette = "Set2",
  intron_width = 0.8,
  intron_color = NULL,
  intron_linetype = "solid",
  arrow_size = 1,
  arrow_color = NULL,
  arrow_type = "open",
  arrow_height_ratio = 0.1,
  utr_height_ratio = 0.5,
  gene_palette = "browser",
  chr_axis = c("default", "ideogram"),
  cytoband_file = NULL,
  chr_ticklabels_pos = c("below", "above", "none"),
  ht_matrix = NULL,
  ht_color = c("#2166AC", "#B2182B"),
  ht_color_range = c(-2, 0, 2),
  ht_scale = c("row", "none"),
  ht_pos = c("right", "left"),
  bed_files = NULL,
  bed_labels = NULL,
  bed_colors = "black",
  bed_order = NULL,
  bed_height = 0.1,
  bed_space = 0.2,
  bed_label_colors = "black",
  link_files = NULL,
  link_labels = NULL,
  link_colors = NULL,
  link_order = NULL,
  link_space = 0.2,
  link_color_col = "value",
  link_palette = NULL,
  link_linetype = "solid",
  link_linewidth = 0.5,
  link_arc_orient = "down",
  link_arc_height = 0.5,
  link_label_colors = "black",
  motif_files = NULL,
  motif_labels = NULL,
  motif_colors = NULL,
  motif_height = 0.5,
  motif_space = 0.2,
  motif_strand_col = "strand",
  motif_label_colors = "black",
  grid = FALSE,
  theme = c("classic", "bw", "minimal", "gray", "dark", "light", "void", "nanopre", "track", "chrom"),
  width = 12,
  height = NULL,
  base_size = 10,
  panel_ratio = NULL,
  frame_xlim = NULL,
  .return_panels = FALSE,
  ...
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `bw_files` | `required` | Character vector of paths to bigWig files (.bw / .bigwig). |
| `gtf_file` | `NULL` | Path to GTF/GFF annotation file (bgzip+tabix indexed). |
| `region` | `NULL` | browser-style region string `"chr:start-end"` defining the viewed window (default: derived from `gene` when given). |
| `gene` | `NULL` | Query region by gene name (requires `gtf_file`). |
| `upstream` | `1000` | Upstream extension (bp) applied only when `gene` is given (default: 1000). Ignored when a region is supplied via `region`. |
| `downstream` | `1000` | Downstream extension (bp) applied only when `gene` is given (default: 1000). Ignored when a region is supplied via `region`. |
| `ylim` | `NULL` | Y-axis range. A length-2 numeric `c(min, max)` sets one shared window for every track (the view is clamped to it; negative values supported). A list sets per-track windows instead: unnamed elements map positionally onto the tracks in display order, or name them by `bw_labels` - `list(RNA = c(0, 10), Pacbio = c(0, 100))` caps two tracks while unlisted ones keep their free data-driven scale. Per-track windows imply `y_scale = "free"` (a warning is issued when `"fixed"`); windowed tracks report their window in the `show_ylim` range text. Not supported with `bw_ht` tiles (warns and is ignored). |
| `y_scale` | `c("free", "fixed")` | `"free"` (per-track) or `"fixed"` (shared scale). |
| `ylim_pos_ratio` | `c(0.01, 0.8)` | X,Y position of y-axis range text as fraction of panel (default: `c(0.01, 0.8)`). |
| `bw_labels` | `NULL` | Character vector of display labels (default: file basenames without extension). |
| `bw_colors` | `NULL` | Character vector of fill colours (default: Set1 palette). |
| `bw_order` | `NULL` | Character vector of signal-track labels in desired display order (top to bottom). |
| `bw_space` | `0.5` | Vertical spacing between signal tracks in cm (default: 0.5). |
| `bw_label_pos` | `c("strip", "inside", "none")` | Track label display mode: `"strip"` (facet strip text, default), `"inside"` (in-track text), or `"none"`. |
| `bw_label_colors` | `"black"` | Track label colour(s) (default: `"black"`). Recycled over tracks when more than one is given. |
| `bw_label_pos_ratio` | `c(0.99, 0.8)` | X,Y position as fraction of panel for in-track labels (default: `c(0.99, 0.8)`). Only used when `bw_label_pos = "inside"`. |
| `bw_alpha` | `0.7` | Fill transparency (default: 0.7). |
| `back_color` | `FALSE` | Add alternating per-track background shading (default: FALSE). |
| `back_alpha` | `0.15` | Background shading transparency (default: 0.15). |
| `highlight_region` | `NULL` | Genomic interval(s) to highlight. Accepts: a single `"start-end"` string, a character vector of intervals, or a data.frame with `xmin`, `xmax` columns (and optional `color`, `alpha` columns for per-region styling). |
| `highlight_color` | `"#FFE066"` | Fill colour for highlight regions (default: `"#FFE066"`). Overridden by per-row `color` column when `highlight_region` is a data.frame. |
| `highlight_alpha` | `0.25` | Alpha transparency for highlight regions (default: 0.25). |
| `bw_ht` | `FALSE` | Render bigwig signal as heatmap tiles instead of filled bars. |
| `bw_ht_low` | `"#FFF7EC"` | Low colour for heatmap gradient (default: `"#FFF7EC"`). |
| `bw_ht_high` | `"#1A1A6B"` | High colour for heatmap gradient (default: `"#1A1A6B"`). |
| `x_label` | `NULL` | X-axis label (default: chromosome coordinates). When `x_label_pos = "top"`, promoted to a centred plot title and the auto region subtitle (`chr:start-end`) is dropped. A bottom `x_label` that restates the region string is not drawn, so the coordinates render only once (as the region subtitle). |
| `x_label_pos` | `c("bottom", "top", "none")` | X-axis label position: `"bottom"` (default, axis title), `"top"` (centred plot title), or `"none"`. Mirrors `x_axis_pos`; `"top"` lets `x_label` (e.g. a coordinate string) headline the plot in place of the top-left region subtitle. |
| `x_axis_pos` | `c("bottom", "top", "none")` | X-axis position: `"bottom"`, `"top"`, or `"none"`. |
| `x_axis_breaks` | `NULL` | X-axis breaks: `NULL` (auto), an integer (exact number of evenly-spaced tick marks), or a numeric vector (exact positions). |
| `x_axis_angle` | `0` | X-axis text angle in degrees (default: 0). |
| `binSize` | `NULL` | Target bin size in bp for aggregation (default: NULL, uses finest bigwig zoom level). |
| `show_ylim` | `TRUE` | Show y-axis range text inside each track (e.g. `"[0-123]"`). Default: `TRUE`. |
| `baseline_width` | `0.3` | Line width for the y=0 baseline (default: 0.3). |
| `regions` | `NULL` | Character vector of region strings (`"chr:start-end"`) or a data.frame with `chrom`/`start`/`end` columns. When given (or when `genes` is given), enters multi-region grid mode and delegates to `plot_bigwig_grid`; single-region params are then ignored. |
| `genes` | `NULL` | Character vector of gene names (requires `gtf_file`). Triggers multi-region grid mode, like `regions`. |
| `gtf_tag` | `"gene_name"` | GTF attribute tag for gene lookup (default `"gene_name"`). Grid mode only. |
| `ncol` | `1L` | Number of columns in the grid (default: 1). Grid mode only. |
| `row_space` | `0.5` | Vertical spacer between stacked region bands (default 0.5). Grid mode only. |
| `col_space` | `0.08` | Horizontal spacer between side-by-side region columns (default 0.08; only when `ncol > 1`). Grid mode only. |
| `facet_yscale` | `c("free", "fixed")` | Y-axis scale across regions: `"free"` or `"fixed"` (default `"free"`). Grid mode only. |
| `region_colors` | `NULL` | Optional per-region colours (mutually exclusive with `bw_colors`). Grid mode only. |
| `gene_show` | `NULL` | Character vector of gene names to display (NULL = all). |
| `gene_biotype` | `NULL` | Keep only genes with these GTF `gene_biotype` values (e.g. `c("protein_coding","lncRNA")`); NULL keeps all. Ignored with a warning when the GTF lacks the attribute. |
| `exclude_genes` | `NULL` | Regular expression(s) matched against gene_name and gene_id; matching genes are dropped entirely (e.g. `"^Gm[0-9]+$"` hides mouse predicted Gm genes, which biotype filtering can't remove - many Gm genes are themselves protein_coding). |
| `show_gene_track` | `TRUE` | Render the gene annotation panel (default: TRUE). |
| `gene_track_pos` | `c("bottom", "top")` | `"top"` (above signals) or `"bottom"`. |
| `transcript_style` | `"collapse"` | Gene transcript display: `"collapse"` (merged, default) or `"expand"` (one labelled row per isoform, the genome browser "RefSeq All"). |
| `transcript_show` | `NULL` | Optional transcript names to keep in expand mode (`NULL` = all isoforms, longest first). Matches both the GTF `transcript_name` and `transcript_id` attribute, so UCSC RefSeq GTFs (which only carry `transcript_id`) work like GENCODE. |
| `exon_height` | `0.6` | Exon/CDS rectangle height as a fraction of the row height (default 0.6). |
| `exon_color` | `NULL` | Exon fill colour (`NULL` = the `gene_palette` colours). A single colour or one per gene; no outline is drawn. |
| `exon_color_by` | `NULL` | Map per-gene / per-transcript colours from this GTF column (`"gene_name"`, `"gene_id"`, `"transcript_name"`; transcript-level only in expand mode). |
| `exon_color_palette` | `"Set2"` | Palette for the `exon_color_by` mapping. |
| `intron_width` | `0.8` | Intron backbone line width (default 0.8). |
| `intron_color` | `NULL` | Intron backbone colour (`NULL` = inherit exon fill). |
| `intron_linetype` | `"solid"` | Intron backbone line type (`"solid"`, `"dashed"`, etc.). |
| `arrow_size` | `1` | Overall chevron scale (default 1). |
| `arrow_color` | `NULL` | Chevron colour (`NULL` = the genome browser behaviour - white on coding blocks, gene colour on introns). |
| `arrow_type` | `"open"` | `"open"` (hollow, default) or `"closed"`. |
| `arrow_height_ratio` | `0.1` | Chevron height as a fraction of the CDS block height (default 0.1, small the genome browser-like marks). |
| `utr_height_ratio` | `0.5` | UTR height relative to CDS height (default 0.5, UTR is half the CDS height). |
| `gene_palette` | `"browser"` | Named-gene fill palette (`"browser"` default) used only when `exon_color` is `NULL`: one colour per gene, in panel order. Set `exon_color` directly to override. |
| `chr_axis` | `c("default", "ideogram")` | Chromosome axis strip on top of the stack: `"default"` (none) or `"ideogram"` (whole-chromosome strip with the viewed window highlighted in a red frame, and a centromere when the assembly's `acen` bands provide one; requires `cytoband_file`). Not supported in grid mode. |
| `cytoband_file` | `NULL` | UCSC `cytoBand.txt(.gz)` path for `chr_axis = "ideogram"` (see `read_cytoband`). Note: the mouse mm10 cytoBand ships no `acen` rows, so its chromosomes render as one flat band block without a centromere; human hg38/hg19 cytobands carry full centromere data. |
| `chr_ticklabels_pos` | `c("below", "above", "none")` | Chromosome-axis tick label position: `"below"` (default), `"above"`, or `"none"`. |
| `ht_matrix` | `NULL` | Gene expression matrix for a heatmap panel beside the signal tracks. Rows (or, failing that, columns) must match `bw_labels`; each row is one sample aligned with its bigwig track. |
| `ht_color` | `c("#2166AC", "#B2182B")` | Gradient colours for the expression heatmap (default: two-colour blue-to-red). Any number of colours is allowed; with more than two they are spread evenly across `ht_color_range`. |
| `ht_color_range` | `c(-2, 0, 2)` | Numeric gradient breaks for `ht_matrix` (default: `c(-2, 0, 2)`), i.e. the value window after scaling. When its length matches `ht_color`, colours anchor at these values; otherwise the colours spread evenly over the range. |
| `ht_scale` | `c("row", "none")` | Row standardisation for `ht_matrix`: `"row"` (default, z-score per sample row) or `"none"` (raw values). With a single feature column the z-score is taken across samples instead - scaling each one-value row is undefined. |
| `ht_pos` | `c("right", "left")` | Heatmap panel placement: `"right"` (default) or `"left"` of the track stack. |
| `bed_files` | `NULL` | BED file path(s) for peak/annotation tracks below the signal. Each file becomes its own track row. |
| `bed_labels` | `NULL` | Track labels for the BED files (default: basenames without extension, like `bw_labels`). |
| `bed_colors` | `"black"` | Fill colour(s) for the BED track rectangles, one per BED file (default: `"black"`), or a single palette name resolved through `palette_colors()` (`"Set1"`, `"tab10"`, `"viridis"`, `"browser"`, ...) as in `plot_bed`. |
| `bed_order` | `NULL` | Character vector of `bed_labels` in desired top-to-bottom display order. `NULL` (default) keeps the input order. Colours/labels follow their track through the reordering. |
| `bed_height` | `0.1` | Rectangle height of each BED track as a fraction of a track row (default: 0.1). Shared with `plot_bed`. |
| `bed_space` | `0.2` | Vertical gap between BED track rows (default: 0.2), analogous to `bw_space`. |
| `bed_label_colors` | `"black"` | Gutter label colour(s) for the BED tracks (default: `"black"`). |
| `link_files` | `NULL` | Chromatin loops/links: file path(s), a data.frame with `start`/`end` columns, or a list of such data.frames. Each input becomes its own link track row. Plain BED5 files are supported - column 5 (score) becomes the `value` signal for colour mapping. |
| `link_labels` | `NULL` | Track labels for the link inputs (default: `"link1"`, `"link2"`, ...). |
| `link_colors` | `NULL` | Static colour per link track, recycled as needed. Only used when `link_color_col` has no numeric values to map. Colours follow their track when `link_order` reorders rows. |
| `link_order` | `NULL` | Character vector of `link_labels` in desired top-to-bottom display order. `NULL` (default) keeps the input order. |
| `link_space` | `0.2` | Vertical gap between link track rows (default: 0.2), analogous to `bw_space`. |
| `link_color_col` | `"value"` | Column name for numeric signal/strength colour mapping (default: `"value"`; BED score is aliased automatically). Set to `NULL` to use static track colours. |
| `link_palette` | `NULL` | Colours for the signal gradient when `link_color_col` is mapped: 2 values (low, high) or a gradientn vector. |
| `link_linetype` | `"solid"` | Link line type (default: `"solid"`). |
| `link_linewidth` | `0.5` | Link line width (default: 0.5). |
| `link_arc_orient` | `"down"` | Arc opening direction: `"down"` (default, arch/bead shape) or `"up"` (valley). See `make_link_arcs`. |
| `link_arc_height` | `0.5` | Link arc apex height as a fraction of a track row (default: 0.5). Clamped to stay visible. |
| `link_label_colors` | `"black"` | Gutter label colour(s) for the link tracks (default: `"black"`). |
| `motif_files` | `NULL` | Motif site track(s): file path(s), a data.frame with `start`/`end` (and optionally a strand column), or a list of such data.frames. Each input becomes one motif row drawn as directional chevrons (`+` points right, `-` points left). When `motif_strand_col` is set and both strands occur, each file occupies two rows: `+` on top, `-` below, coloured by strand. |
| `motif_labels` | `NULL` | Track labels for the motif inputs (default: file basenames without extension, like `bw_labels`; inputs carrying no filename, or dropped by the region filter, fall back to `"motif1"`, `"motif2"`, ...). |
| `motif_colors` | `NULL` | Fill colour(s) for the motif chevrons: one per track (default grey40), or a named vector `c("+"=..., "-"=...)` to colour by strand. With strand rows active and no named colours, defaults to `c("+"="#E41A1C", "-"="#377EB8")`. |
| `motif_height` | `0.5` | Directional marker height as a fraction of a track row (default: 0.5). |
| `motif_space` | `0.2` | Vertical gap between motif track rows (default: 0.2), analogous to `bw_space`. |
| `motif_strand_col` | `"strand"` | Column name holding the strand (default: `"strand"`); sites without this column are treated as `"+"`. Set to `NULL` to draw one single-colour row per file (no strand split). |
| `motif_label_colors` | `"black"` | Gutter label colour(s) for the motif tracks (default: `"black"`). |
| `grid` | `FALSE` | Show panel grid lines? Default `FALSE`, so every theme (including `"bw"`, `"gray"`, `"light"`) renders a clean blank background like `"classic"`. Set `TRUE` to keep each theme's native grid. |
| `theme` | `c("classic", "bw", "minimal", "gray", "dark", "light", "void", "nanopre", "track", "chrom")` | ggplot2 theme name. Built-in: `"classic"` (default), `"bw"`, `"minimal"`, `"gray"`, `"dark"`, `"light"`, `"void"`, `"nanopre"`, `"track"`, `"chrom"`. |
| `width` | `12` | Plot width in inches (default: 12). Honoured by `save_plot` (see also `height`). |
| `height` | `NULL` | Plot height in inches (default: auto). Honoured by `save_plot`; `ggsave()` ignores plot attributes. |
| `base_size` | `10` | Base font size (default: 10). The single font-size knob: all in-track text (track labels, y-range text, gene labels) and axis text are derived from this. |
| `panel_ratio` | `NULL` | Numeric vector of relative panel heights (signal, and any of bed/link/motif/gene in display order). `NULL` (default) uses auto ratios. |
| `frame_xlim` | `NULL` | Drawn-frame x window in genomic coordinates. The frames, gutter-label anchors and chr-axis window are anchored to this window while the data keeps the full `region`, so a composer (`plot_multiomics`) hands the same frame window to every block and the frames land strictly coincident under patchwork's panel alignment. `NULL` (default) = the region itself. |
| `.return_panels` | `FALSE` | Internal. When `TRUE`, return the un-assembled component panels (a list with `signal`, `gene`, `bed`, `link`, `motif` ggplots plus `region_label` and `heights_by_type`) instead of an assembled plot. Used by `plot_bigwig_grid` to recompose regions into a flat design matrix for cross-region alignment. |
| `...` | `forwarded arguments` | Deprecated aliases (`sample_order`, `bed_color`, the pre-rename `label_pos`/`label_color`/`label_pos_ratio`, `track_space`, `heatmap`/`heatmap_low`/`heatmap_high`, `ticklabels_pos`) for backward compatibility. |

### Return value

A ggplot2 object assembled by `patchwork`, with attributes `width` and `height`.

### Use and limits

Signal panels are filled ribbons or heatmap tiles; BED/link/motif panels share the window. Coordinates and genome identity must match every track.

Additional R help details:

Save with `save_plot` - `width`/`height` are attached to the returned plot as attributes,
and `save_plot()` honours them; a bare `ggsave()` does not, which is the usual reason
these two parameters appear to "have no effect".

Direct checks in this function (literal message parts; values may be appended):

- Error: No bigwig files provided.
- Error: Region required. Use region = "chr:start-end" or gene.
- Error: gtf_file is required when gene is used.
- Error: Gene ' ... ' not found in GTF.
- Error: Invalid region format. Use: chr:start-end
- Error: Invalid region coordinates. Use: chr:start-end
- Error: Length of bw_labels must match length of bw_files.
- Error: bw_labels must be unique; duplicates:
- Error: frame_xlim must be a numeric c(min, max) with min < max.
- Error: No signal data for ... : ... -
- Error: All signal values are zero in ... : ... -
- Error: Length of bed_labels must match length of bed_files.
- Error: bed_order names not present in bed_labels:
- Error: Length of link_labels must match the number of link tracks.
- Error: Length of motif_labels must match the number of motif tracks.
- Warning: `sample_order` is deprecated; use `bw_order`.
- Warning: `bed_color` is deprecated; use `bed_colors`.
- Warning: `label_pos` is deprecated; use `bw_label_pos`.
- Warning: `label_color` is deprecated; use `bw_label_colors`.
- Warning: `label_pos_ratio` is deprecated; use `bw_label_pos_ratio`.
- Warning: `track_space` is deprecated; use `bw_space`.
- Warning: `heatmap` is deprecated; use `bw_ht`.
- Warning: `heatmap_low` is deprecated; use `bw_ht_low`.
- Warning: `heatmap_high` is deprecated; use `bw_ht_high`.
- Warning: `ticklabels_pos` is deprecated; use `chr_ticklabels_pos`.
- Warning: Ignoring unknown plot_bigwig argument(s):
- Warning: plot_bigwig: chr_axis is not supported in grid mode; ignoring.
- Warning: plot_bigwig: expression heatmap (ht_*) is not supported in ... grid mode; ignoring ht_matrix.
- Warning: plot_bigwig: per-track ylim is not supported with bw_ht tiles; ... ignoring the windows.
- Warning: plot_bigwig: per-track ylim implies y_scale = "free"; ... ignoring "fixed".
- Warning: chr_axis = 'ideogram' needs cytoband_file; ... no axis strip drawn.
- Warning: No cytobands for ' ... ' in ... ; no axis strip drawn.

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
plot_bigwig(mouse_bw, region = "chr8:85000000-86000000", gtf_file = mouse_gtf,
            bw_labels = c("RS2", "RS4"))
```

## plot_bigwig_grid

Renders each region / gene as a column of tracks (signal +/- BED +/- link +/- gene) and
assembles them with a flat `patchwork` design matrix, so the signal tracks and gene
tracks of neighbouring columns align on a shared baseline. Shared parameters (`bw_files`,
`bw_colors`, etc.) are passed through `...` to `plot_bigwig`.

Source: [R/pl-bigwig.R](../../R/pl-bigwig.R#L2106) · R help: `?plot_bigwig_grid` · [Rd source](../../man/plot_bigwig_grid.Rd)

```r
plot_bigwig_grid(
  regions = NULL,
  genes = NULL,
  gtf_file = NULL,
  gtf_tag = "gene_name",
  ncol = 1,
  upstream = 1000,
  downstream = 1000,
  facet_yscale = c("free", "fixed"),
  row_space = 0.5,
  col_space = 0.08,
  region_colors = NULL,
  ...
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `regions` | `NULL` | Data frame with columns `chrom`, `start`, `end`, or a character vector of browser-style region strings (`"chr:start-end"`). |
| `genes` | `NULL` | Character vector of gene names (requires `gtf_file`). |
| `gtf_file` | `NULL` | Path to a bgzip+tabix indexed GTF file (required when `genes` is used). |
| `gtf_tag` | `"gene_name"` | GTF attribute tag to match genes against (default: `"gene_name"`). Use `"gene_id"` for Ensembl IDs, `"transcript_id"` for transcript-level queries, or any other tag present in your GTF attributes column. |
| `ncol` | `1` | Number of columns in the grid (default: 1). |
| `upstream` | `1000` | Upstream extension (bp) when resolving `genes` to coordinates (default: 1000). Only used with `genes`; ignored for `regions`. |
| `downstream` | `1000` | Downstream extension (bp) when resolving `genes` to coordinates (default: 1000). Only used with `genes`; ignored for `regions`. |
| `facet_yscale` | `c("free", "fixed")` | Y-axis scale mode across panels: `"free"` (each panel auto-scaled) or `"fixed"` (shared y-range across all regions). Default: `"free"`. |
| `row_space` | `0.5` | Vertical spacing between stacked region bands, as the relative height of an empty spacer row (default: `0.5`). Set to `0` to remove inter-band spacing. |
| `col_space` | `0.08` | Horizontal spacing between side-by-side region columns, as the relative width of an empty spacer column (default: `0.08`). Only used when `ncol > 1`; set to `0` for flush columns or increase (e.g. `0.3`) for wider separation. |
| `region_colors` | `NULL` | Per-region fill colours, applied to all files within each region. When set, file-level `bw_colors` are overridden and tracks within a region share the same colour. Cannot be used together with `bw_colors`. |
| `...` | `forwarded arguments` | Other arguments passed to `plot_bigwig` for every region (e.g. `bw_files`, `bw_colors`, `gtf_file`, `show_gene_track`). |

### Return value

A ggplot2 object assembled by `patchwork`, with attributes `width` and `height`.

### Use and limits

Tiles region/gene views; this is a library API with a dedicated MCP tool, not a separate CLI mode. Ideograms are ignored in grid mode.

Additional R help details:

A gene-structure track is shown by default whenever a GTF is available (via `gtf_file` or
`--gtf` in `...`); pass `show_gene_track = FALSE` in `...` to suppress it.

Direct checks in this function (literal message parts; values may be appended):

- Error: gtf_file is required when using genes.
- Error: No valid regions or genes provided.
- Error: `region_colors` and `bw_colors` cannot be used together. ... Use `region_colors` to colour by region, or `bw_colors` to colour by file.
- Error: No regions could be plotted.
- Warning: Gene ' ... ' not found in GTF (field: ... ), skipping.
- Warning: Invalid region ' ... ', skipping.
- Warning: plot_bigwig_grid forces gene_track_pos = 'bottom'; ' ... ' ignored.
- Warning: Region ' ... ' failed:
- Warning: of ... region(s) could not be plotted and ... were dropped from the grid:

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
plot_bigwig_grid(regions = c("chr8:85000000-85500000", "chr8:85500000-86000000"),
                 bw_files = mouse_bw, bw_labels = c("RS2", "RS4"), ncol = 2)
```

## plot_circos

Plots per-read methylation data on circular chromosomes (e.g., chrM, plasmids) using
`coord_polar`.  Reads are arranged as concentric arcs; modification marks are drawn as
points on those arcs.  An optional outer gene annotation ring uses `load_gtf_genes()`.

Source: [R/pl-circular.R](../../R/pl-circular.R#L40) · R help: `?plot_circos` · [Rd source](../../man/plot_circos.Rd)

```r
plot_circos(
  bam_files,
  region = NULL,
  bw_labels = NULL,
  bw_colors = NULL,
  mods = NULL,
  meth_thresh = 0.8,
  can_thresh = 0.8,
  gene_ring_show = TRUE,
  gtf_file = NULL,
  gene_name = NULL,
  read_marker_size = 1.5,
  marker_alpha = 1,
  read_alpha = 0.4,
  read_linewidth = 0.6,
  show_read_lines = TRUE,
  back_color = NULL,
  back_alpha = 0.15,
  theme = c("bw", "minimal", "void"),
  width = 8,
  height = 8,
  ...
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `bam_files` | `required` | Character vector of BAM file paths with MM/ML tags. |
| `region` | `NULL` | Genomic region in `"chr:start-end"` format. |
| `bw_labels` | `NULL` | Sample display labels (default: file basenames). |
| `bw_colors` | `NULL` | Sample colour vector (default: Set1 palette). |
| `mods` | `NULL` | Modification types to display (e.g. `"5mC"`). |
| `meth_thresh` | `0.8` | Modified base probability threshold (0-1). |
| `can_thresh` | `0.8` | Canonical base probability threshold (0-1). |
| `gene_ring_show` | `TRUE` | Show gene annotation ring. |
| `gtf_file` | `NULL` | Path to GTF/GFF annotation file. |
| `gene_name` | `NULL` | Character vector of gene names to filter the gene ring. |
| `read_marker_size` | `1.5` | Size of modification markers. |
| `marker_alpha` | `1` | Marker transparency (0-1). |
| `read_alpha` | `0.4` | Read backbone transparency (0-1). |
| `read_linewidth` | `0.6` | Read backbone line width. |
| `show_read_lines` | `TRUE` | Draw read backbone arcs. |
| `back_color` | `NULL` | Background shading colour (`NULL` or `FALSE` = no background, white; `TRUE` = the first sample colour), drawn behind every read arc. `back_alpha` is its transparency. |
| `back_alpha` | `0.15` | Background shading transparency. |
| `theme` | `c("bw", "minimal", "void")` | ggplot2 theme name (`"bw"`, `"minimal"`, `"void"`). |
| `width` | `8` | Plot width in inches. |
| `height` | `8` | Plot height in inches. |
| `...` | `forwarded arguments` | Additional parameters (reserved). |

### Return value

A ggplot object with attributes `width` and `height`.

### Use and limits

Displays per-read modification arcs. HP/PS must already be present to interpret phasing elsewhere; a circular layout does not infer phase.

Direct checks in this function (literal message parts; values may be appended):

- Error: Region is required (chr:start-end).
- Error: Invalid region format: ' ... '. Expected chr:start-end.
- Warning: `labels` is deprecated; use `bw_labels`.
- Warning: `colors` is deprecated; use `bw_colors`.
- Warning: `gene_show` is deprecated; use `gene_ring_show`.
- Warning: `genes` is deprecated; use `gene_name`.
- Warning: `plot_width` is deprecated; use `width`.
- Warning: `plot_height` is deprecated; use `height`.

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
plot_circos(bam, region = region, mods = "5mC", bw_labels = "barcode13")
```

## plot_circos_bigwig

Draws aggregate bigWig tracks as concentric rings on a circular genome (e.g., chrM,
plasmids): the first file forms the outermost signal ring, each subsequent file stacks
inward, and bars grow toward the center from each ring's outer edge. An optional
per-gene-coloured annotation ring sits outside the signal stack. The per-read counterpart
is `plot_circos`.

Source: [R/pl-circular.R](../../R/pl-circular.R#L567) · R help: `?plot_circos_bigwig` · [Rd source](../../man/plot_circos_bigwig.Rd)

```r
plot_circos_bigwig(
  bw_files,
  gtf_file = NULL,
  region,
  ylim = NULL,
  y_scale = c("free", "fixed"),
  bw_labels = NULL,
  bw_colors = NULL,
  bw_order = NULL,
  back_color = NULL,
  back_alpha = 0.15,
  bw_label_pos = c("center", "radial", "none"),
  bw_label_colors = NULL,
  binSize = NULL,
  show_ylim = TRUE,
  ring_type = c("histogram", "line"),
  ring_gap = 0.4,
  ring_width = 1.2,
  inner_radius = 2,
  ring_alpha = 0.9,
  ring_linewidth = 0.5,
  gene_name = NULL,
  gene_label = TRUE,
  gene_ring_color = NULL,
  gene_ring_palette = "tab10",
  gene_ring_gap = 0.5,
  gene_ring_width = 1.2,
  gene_ring_show = TRUE,
  bed_files = NULL,
  bed_labels = NULL,
  bed_colors = NULL,
  bed_order = NULL,
  bed_linewidth = 0.3,
  show_bed = TRUE,
  bed_ring_width = 0.45,
  bed_ring_gap = 0.35,
  bed_ring_bg = "#F2F2F2",
  theme = c("void", "bw", "minimal"),
  base_size = 10,
  width = 8,
  height = 8,
  ...
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `bw_files` | `required` | Character vector of bigWig paths. |
| `gtf_file` | `NULL` | Path to GTF/GFF for the gene ring. UCSC/Ensembl mito naming is bridged automatically (`chrM` matches `MT` records). |
| `region` | `required` | Region in `"chr:start-end"` format. Use the true chromosome span — bigWig headers may over-declare mito lengths, and a query running past the data silently falls back to coarser zoom bins. |
| `ylim` | `NULL` | Y-axis window. A length-1 value caps scores (the window `c(0, ylim)`); a length-2 `c(lower, upper)` window is authoritative and the rings scale to it. Either way `show_ylim` prints the window, not the data maximum. |
| `y_scale` | `c("free", "fixed")` | `"free"` (default) normalises each ring to its own maximum; `"fixed"` scales all rings by the global maximum so heights compare across tracks. |
| `bw_labels` | `NULL` | Track labels (default: file basenames without extension). |
| `bw_colors` | `NULL` | Track colours (default: Set1 palette, recycled). |
| `bw_order` | `NULL` | Character vector of `bw_labels` in desired ring display order (first = outermost ring). Colours follow their label. |
| `back_color` | `NULL` | Background shading colour: `NULL`/`FALSE` = no background, `TRUE` = each ring tinted in its own `bw_colors`, a single colour string = every ring, a character vector = one colour per ring (recycled in display order, or matched by name against `bw_labels`). One band per signal ring, as in `plot_bigwig`. `back_alpha` is its transparency (recycled across rings). |
| `back_alpha` | `0.15` | Background shading transparency. |
| `bw_label_pos` | `c("center", "radial", "none")` | `"center"` (stacked down the circle's centre, default), `"radial"` (in each ring's free channel at the region start angle), or `"none"`. |
| `bw_label_colors` | `NULL` | Label colours (default: the track colours). |
| `binSize` | `NULL` | Aggregate to bins of this many bases before drawing (default: reader's 100 bp binning). |
| `show_ylim` | `TRUE` | Show each ring's visible y-range as `[low-high]` in the ring's free channel at the region start angle (default TRUE), mirroring `plot_bigwig`. A user `ylim` window is printed as given (`ylim = c(0, 1)` reads `[0-1]`), otherwise the ring's data maximum (the global maximum under `y_scale = "fixed"`) is shown as its upper bound. |
| `ring_type` | `c("histogram", "line")` | `"histogram"` (filled bars) or `"line"`. |
| `ring_gap` | `0.4` | Radial gap between consecutive signal rings. |
| `ring_width` | `1.2` | Radial extent each signal ring may fill. |
| `inner_radius` | `2` | Radius of the innermost ring's inner edge. |
| `ring_alpha` | `0.9` | Bar/line transparency (default 0.9). |
| `ring_linewidth` | `0.5` | Line width in `"line"` mode. |
| `gene_name` | `NULL` | Gene names to keep (default: all in region). |
| `gene_label` | `TRUE` | Label gene names outside the ring; genes narrower than 1.5 percent of the region skip their label. |
| `gene_ring_color` | `NULL` | Single fill override for every gene. |
| `gene_ring_palette` | `"tab10"` | Qualitative palette for per-gene fills. |
| `gene_ring_gap` | `0.5` | Radial gap between the gene ring and the signal stack. |
| `gene_ring_width` | `1.2` | Ring height. |
| `gene_ring_show` | `TRUE` | Draw the gene annotation ring (default TRUE). |
| `bed_files` | `NULL` | BED file(s) drawn as an innermost annotation ring, the usual way to mark motif sites (e.g. GATC) inside the signal stack. |
| `bed_labels` | `NULL` | Track labels (default: file basenames without extension). |
| `bed_colors` | `NULL` | Tick colours, one per BED file (default: amber). |
| `bed_order` | `NULL` | Character vector of `bed_labels` in desired display order (first = outermost tick lane). Colours follow their label. |
| `bed_linewidth` | `0.3` | Outline width of the tick rectangles (default 0.3). |
| `show_bed` | `TRUE` | Draw the BED ring when `bed_files` is supplied. |
| `bed_ring_width` | `0.45` | Radial extent of the BED ring. |
| `bed_ring_gap` | `0.35` | Gap between the BED ring and the innermost signal ring. |
| `bed_ring_bg` | `"#F2F2F2"` | Band fill behind the ticks (`NULL` = no band). Intervals narrower than 0.4 percent of the region are widened to a minimum visible tick. |
| `theme` | `c("void", "bw", "minimal")` | ggplot2 theme name (`"void"`, `"bw"`, `"minimal"`). |
| `base_size` | `10` | Base font size for all text. |
| `width` | `8` | Plot width in inches. |
| `height` | `8` | Plot height in inches. |
| `...` | `forwarded arguments` | Deprecated parameter aliases, resolved with a warning. |

### Return value

A ggplot object with attributes `width` and `height`.

### Use and limits

Signal grows from each ring's inner edge outward. A length-two ylim is an authoritative display window; ring labels occupy free channels. BED ticks are optional.

Direct checks in this function (literal message parts; values may be appended):

- Error: `region` must be given by name (or in its third position): ... the second argument is `gtf_file`, so ' ... ' was taken ... as a GTF path. Use plot_circos_bigwig(bw_files, region = " ... ", gtf_file = "...").
- Error: Region is required (chr:start-end).
- Error: Invalid region format: ' ... '. Expected chr:start-end.
- Error: bw_files is empty.
- Error: bw_order names not present in bw_labels:
- Error: bed_order names not present in bed_labels:
- Warning: `labels` is deprecated; use `bw_labels`.
- Warning: `colors` is deprecated; use `bw_colors`.
- Warning: `bin_size` is deprecated; use `binSize`.
- Warning: `shared_scale` is deprecated; use `y_scale`.
- Warning: `track_type` is deprecated; use `ring_type`.
- Warning: `track_alpha` is deprecated; use `ring_alpha`.
- Warning: `track_linewidth` is deprecated; use `ring_linewidth`.
- Warning: `gene_height` is deprecated; use `gene_ring_width`.
- Warning: `gene_gap` is deprecated; use `gene_ring_gap`.
- Warning: `circos_type` is deprecated; use `ring_type`.
- Warning: `circos_alpha` is deprecated; use `ring_alpha`.
- Warning: `circos_linewidth` is deprecated; use `ring_linewidth`.
- Warning: `gene_show` is deprecated; use `gene_ring_show`.
- Warning: `genes` is deprecated; use `gene_name`.
- Warning: `gene_palette` is deprecated; use `gene_ring_palette`.
- Warning: `gene_color` is deprecated; use `gene_ring_color`.
- Warning: `label_position` is deprecated; use `bw_label_pos`.
- Warning: `label_colors` is deprecated; use `bw_label_colors`.
- Warning: `plot_width` is deprecated; use `width`.
- Warning: `plot_height` is deprecated; use `height`.

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
plot_circos_bigwig(chrm_bw, region = "chrM:1-16299",
                   gtf_file = mouse_gtf_full, bw_labels = c("NC+", "NC-", "T1+", "T1-"))
```

## plot_link

Draws curved links (e.g. chromatin interactions, peak-to-gene connections) between pairs
of genomic coordinates.

Source: [R/pl-link.R](../../R/pl-link.R#L305) · R help: `?plot_link` · [Rd source](../../man/plot_link.Rd)

```r
plot_link(
  link_files = NULL,
  link_labels = NULL,
  link_colors = NULL,
  link_color_col = "value",
  link_palette = NULL,
  link_linewidth = 0.5,
  link_linetype = "solid",
  link_arc_height = 0.5,
  link_space = 0.2,
  link_order = NULL,
  link_arc_orient = "down",
  region = NULL
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `link_files` | `NULL` | Link data: file path(s), a data.frame with at minimum `start` and `end` columns, or a list of such data.frames. Plain BED5 files are supported — column 5 (score) becomes the `value` signal for colour mapping. |
| `link_labels` | `NULL` | Character vector of track labels (default: `"link1"`, `"link2"`, ...). |
| `link_colors` | `NULL` | Static colour per link track, recycled as needed. Only used when `link_color_col` has no numeric values to map. |
| `link_color_col` | `"value"` | Column name holding a numeric signal/strength value for dynamic colour mapping (default: `"value"`; BED score is aliased automatically). Set to `NULL` to use static track colours. |
| `link_palette` | `NULL` | Colours for the signal gradient when `link_color_col` is mapped: 2 values (low, high) or a vector used as gradientn stops (default: green-to-orange). |
| `link_linewidth` | `0.5` | Link line width (default: 0.5). |
| `link_linetype` | `"solid"` | Link line type (default: `"solid"`). |
| `link_arc_height` | `0.5` | Arc apex height as a fraction of a track row (default: 0.5). Larger = taller arcs. Clamped to stay visible. |
| `link_space` | `0.2` | Vertical gap between link track rows (default: 0.2), analogous to `bw_space` in `plot_bigwig()`. |
| `link_order` | `NULL` | Character vector of `link_labels` in desired top-to-bottom display order. `NULL` (default) keeps the input order. |
| `link_arc_orient` | `"down"` | Arc opening direction: `"down"` (default, arch/bead shape) or `"up"` (valley). See `make_link_arcs`. |
| `region` | `NULL` | Optional `"chr:start-end"` window; links overlapping it are kept (anchors clipped to the edges), everything else is dropped. `NULL` (default) draws the full span of every file — in `plot_bigwig` the shared `region` plays this role. |

### Return value

A ggplot2 object.

### Use and limits

The shared setup supplies synthetic links for rendering. link_arc_height sets the normalized apex; curvature is not a supported argument.

Additional R help details:

Arcs are rendered as normalized half-ellipses with a fixed apex height
(`link_arc_height`) so loops of any span draw completely within the panel — unlike
`geom_curve`, whose arc height grows with x-span and gets clipped. Each input
file/data.frame becomes its own track row, so multiple link sets stack with `link_space`
gaps (mirroring `bed_space` in `plot_bed()`).

Direct checks in this function (literal message parts; values may be appended):

- Error: No link data provided.
- Error: Invalid region format. Use: chr:start-end
- Error: Length of link_labels must match the number of link tracks.
- Error: No link intervals in the data.

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (synthetic)

```r
plot_link(links, region = region, link_arc_height = 0.5)
```

## plot_motif

Plots bound motif sites from BED-like files (`chrom`, `start`, `end`, `strand`) as
directional markers on a linear axis: `+` points right, `-` points left. Strands split
into rows (top = `+`, bottom = `-`) when `motif_strand = "both"`.

Source: [R/pl-motif.R](../../R/pl-motif.R#L34) · R help: `?plot_motif` · [Rd source](../../man/plot_motif.Rd)

```r
plot_motif(
  motif_files,
  motif_labels = NULL,
  motif_colors = NULL,
  motif_style = c("arrow", "rect"),
  motif_strand = c("both", "+", "-"),
  motif_arrow_size = 3,
  motif_space = 0.2,
  region = NULL,
  base_size = 10,
  theme = c("bw", "void", "minimal")
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `motif_files` | `required` | Motif site file(s), a data.frame with `start`/`end` (and a strand column), or a list of such data.frames. 4-column BED files (`chr start end strand`) are read directly. |
| `motif_labels` | `NULL` | Track labels for the motif inputs (default: file basenames without extension, like `plot_bigwig`; inputs carrying no filename, or dropped by the region filter, fall back to `"motif1"`, `"motif2"`, ...). |
| `motif_colors` | `NULL` | Marker colours: a named vector like `c("+"="red","-"="blue")` colours by strand, otherwise one colour per file (default: Set1 palette). |
| `motif_style` | `c("arrow", "rect")` | Marker style: `"arrow"` (default, `>/<` glyphs) or `"rect"` (filled rectangles). |
| `motif_strand` | `c("both", "+", "-")` | Which strands to draw: `"both"` (default, `+` and `-` on separate rows), `"+"`, or `"-"`. |
| `motif_arrow_size` | `3` | Marker size (triangle glyphs in `"arrow"` mode, square blocks in `"rect"` mode). |
| `motif_space` | `0.2` | Vertical gap between track rows (default 0.2). |
| `region` | `NULL` | Optional `"chr:start-end"` window; overlapping sites are kept, everything else is dropped. |
| `base_size` | `10` | Base font size for all text. |
| `theme` | `c("bw", "void", "minimal")` | ggplot2 theme name (`"bw"`, `"void"`, `"minimal"`). |

### Return value

A ggplot2 object with `width` / `height` attributes.

### Use and limits

The local motif table contains synthetic CTCF coordinates for rendering. It is not evidence of sequence-predicted or experimentally bound CTCF sites.

Direct checks in this function (literal message parts; values may be appended):

- Error: Invalid region format. Use: chr:start-end
- Error: Length of motif_labels must match the number of motif tracks.
- Error: No motif sites in the data.

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
plot_motif(mouse_motif, region = "chr17:50277393-50295620", motif_strand = "both")
```

## plot_multiomics

Stacks `plot_bigwig()` (chromosome ideogram -> gene models -> bigWig signal -> BED / link
/ motif tracks) on top of `plot_locus()` (reads -> mod-link -> raw probability ->
smoothed frequency -> coverage) over one shared region. Both blocks keep their own
function as the single source of truth for data handling and styling - the browser only
fixes the panel order, de-duplicates the region label / x-axis and aligns the two stacks.

Source: [R/pl-multiomics.R](../../R/pl-multiomics.R#L113) · R help: `?plot_multiomics` · [Rd source](../../man/plot_multiomics.Rd)

```r
plot_multiomics(
  bw_files = NULL,
  bam_files = NULL,
  region,
  gtf_file = NULL,
  chr_axis = c("ideogram", "default"),
  cytoband_file = NULL,
  chr_ticklabels_pos = c("below", "above", "none"),
  bw_height_ratio = 1,
  x_axis = c("bottom", "top"),
  highlight_region = NULL,
  highlight_color = "#FFE066",
  highlight_alpha = 0.25,
  width = NULL,
  height = NULL,
  bw_args = list(),
  locus_args = list(),
  ...
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `bw_files` | `NULL` | bigWig file(s) for the signal block. `NULL` renders only the locus block. |
| `bam_files` | `NULL` | BAM file(s) for the read-methylation block (passed to `plot_locus()`). `NULL` renders only the bigWig block. |
| `region` | `required` | browser-style region string `"chr:start-end"` (or a `c(chrom, start, end)` vector). Required - both blocks must share exactly one window for the tracks to align. |
| `gtf_file` | `NULL` | GTF for both blocks' gene models. |
| `chr_axis` | `c("ideogram", "default")` | `"ideogram"` draws the chromosome karyotype strip on top (default); `"default"` skips it. |
| `cytoband_file` | `NULL` | UCSC cytoBand file for the ideogram strip (both blocks share one strip, drawn by the bigWig block at the top). |
| `chr_ticklabels_pos` | `c("below", "above", "none")` | Tick-letter placement for the ideogram, forwarded to `plot_bigwig()`. |
| `bw_height_ratio` | `1` | Multiplier on the bigWig block's auto height (the locus block keeps its own); raise it to give the signal tracks more room. |
| `x_axis` | `c("bottom", "top")` | Where the shared coordinate axis lives: `"bottom"` (default, under the locus block) or `"top"` (above the signal block). The other block's axis is dropped so coordinates render once. |
| `highlight_region` | `NULL` | Genomic interval(s) highlighted in BOTH blocks (region string, character vector, data.frame with `xmin`/`xmax` - or `start`/`end` - columns, or a BED path). One unified parse resolves every input form up front; the same interval list is forwarded as `highlight_region` to `plot_bigwig()` and as `highlight_regions` to `plot_locus()`, so both blocks always draw identical highlights. |
| `highlight_color` | `"#FFE066"` | Fill colour for the highlighted interval(s). |
| `highlight_alpha` | `0.25` | Fill transparency for the highlighted interval(s). |
| `width` | `NULL` | Figure width in inches; both blocks share it. `NULL` auto-fits from the region span the way `plot_locus()` does. |
| `height` | `NULL` | Figure height in inches; `NULL` sums the blocks' auto heights. |
| `bw_args` | `list()` | Named list of extra `plot_bigwig()` arguments (was `bigwig_args`; the old name still arrives through `...` with a warning). |
| `locus_args` | `list()` | Named list of extra `plot_locus()` arguments. Browser-reserved parameters (`chr_axis`, `cytoband_file`, the `highlight_*` family, `width`) are rejected here with a warning - the composer's own values win. |
| `...` | `forwarded arguments` | Extra `plot_locus()` arguments (shorthand for `locus_args`). Legacy spellings still arrive here and warn: `theme =` seeds both blocks (each block's own theme wins), `bigwig_args =` folds into `bw_args`. |

### Return value

A patchwork object with `width`/`height` attributes; save with `save_plot()`.

### Use and limits

The local human BAMs and mouse bigWigs must not be combined. A two-block figure needs matched-build signals; use bw_args/locus_args for per-block parameters and composer arguments for shared layout.

Additional R help details:

The two blocks are assembled as a SINGLE-LEVEL patchwork: both are built with their
internal `.return_panels = TRUE` hooks and every track band (ideogram -> genes -> signal
-> reads -> ... -> coverage) enters one `wrap_plots()` call, all carrying the same
coordinate window (the locus block is rendered first and its resolved `eff_xlim` becomes
the bigWig block's `region`). Same-shaped panels make patchwork merge their layouts, so
the panel columns of the two blocks coincide EXACTLY and a shared highlight rectangle
lands at the same x position in every band. The previous nested patchwork (two whole
blocks stacked) could not merge the blocks' column layouts - the locus block's panel
column came out wider and highlights misaligned between signal and reads (gxh 26-9-27).
Because every band is a separate panel, each one's y window is its own frame box and
neighbouring boxes are contiguous, so the border two bands share still draws as ONE line
(windowing the padded band slots instead doubled every inter-band rule, gxh 26-9-28).

The left gutter is one shared label column: the bigWig tracks keep their right-aligned
left-strip names and the locus block draws matching right-aligned sample names beside its
reads band (rotated panel names - Genes/Reads/... - are dropped, `gutter_labels = FALSE`
is the composer default here; pass `gutter_labels = TRUE` through `locus_args` to restore
them). The aggregate bands (raw probability, smoothed frequency, coverage) keep their
numeric axis ladders - the sample names belong to the reads band alone (gxh 26-9-29 PDF).

Common parameters are exposed directly; everything else goes through the passthrough
lists or `...`:

        • `...` and `locus_args` - forwarded to `plot_locus()` (`mods`, thresholds,
          `show_*`, `max_reads`, `rna_mode`, `raster_reads`, `raster_dpi`, ...).
          `chr_axis`, `cytoband_file`, the shared highlight family and `width` are owned
          by the browser: passing them in `locus_args` warns and the composer's value
          wins (each block's theme is its own since the unified one was dropped - set it
          through `locus_args$theme`). With both blocks drawn the bigWig block owns the
          gene models, so the locus Genes band is skipped unless `show_gene_panel = TRUE`
          is passed here (a locus-only figure - no `bw_files` - always keeps its Genes
          band). Default sample labels are compacted from the BAM file names (shared
          leading/trailing tokens dropped: `Mouse_NC_dorado_..._sort.bam` -> `NC`) and
          drawn right-aligned in the shared left label column beside the reads band; pass
          `bam_labels` to override.

        • `bw_args` - forwarded to `plot_bigwig()` (`bw_labels`/`bw_colors`, `ylim`,
          `y_scale`, `bed_files`, `link_files`, `motif_files`, ...).  `region`,
          `gtf_file`, `chr_axis`, `cytoband_file`, `chr_ticklabels_pos`, `width` and the
          x-axis placement are owned by the browser (each block's `theme` is its own
          since the unified one was dropped). The old name `bigwig_args` still works
          through `...` with a deprecation warning.

Direct checks in this function (literal message parts; values may be appended):

- Error: plot_multiomics() needs one shared window: region = "chr:start-end".
- Error: Invalid region format. Use: chr:start-end
- Error: plot_multiomics() needs data: pass bw_files (signal block), bam_files ... (reads block) or a reads source inside locus_args.
- Warning: plot_multiomics(theme=) is deprecated: the bigwig block defaults ... to theme "bw" and the locus block to "classic". Set ... bw_args$theme / locus_args$theme instead.
- Warning: plot_multiomics(bigwig_args=) was renamed to bw_args; ... the old name still works.
- Warning: locus_args contains browser-reserved parameter(s) ... ; ignored - plot_multiomics() owns these (set them via its own ... arguments).

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
plot_multiomics(bam_files = bam, region = region, chr_axis = "default",
                 locus_args = list(mods = "5mC", max_reads = 40))
```
