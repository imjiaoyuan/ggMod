# Composable ggplot layers

← [Function index](README.md) · [Shared contracts](../contracts.md)

Generated from source signatures and R help, with curated examples/caveats.
Run examples from the repository root after `source("docs/reference-data.R")`.
That setup reads a bounded local BAM window, creates interval/cache inputs under
`output/docs/reference/`, and defines the variables used below.
Example labels describe prerequisites, not a claim that optional services were tested.

## create_frequency_data

Create frequency binned data

Source: [R/pl-track-coverage.R](../../R/pl-track-coverage.R#L90) · R help: `?create_frequency_data` · [Rd source](../../man/create_frequency_data.Rd)

```r
create_frequency_data(mod_data, start, end, bin_width = 100, min_reads = 1)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `mod_data` | `required` | Modification data from read_mod_bam() |
| `start` | `required` | Region start |
| `end` | `required` | Region end |
| `bin_width` | `100` | Bin width in base pairs |
| `min_reads` | `1` | Minimum reads per bin (default: 1) |

### Return value

A data.frame with pos (bin centre), freq (calls per distinct read in the bin), n_reads,
genomic_pos (alias of pos), meth_frac (modified / all provided calls) and sample. Exclude
ambiguous calls when a modified/(modified + canonical) denominator is required.

### Use and limits

Returns bin centres, freq (calls per distinct read in the bin), n_reads, genomic_pos, meth_frac and sample. min_reads counts distinct reads; meth_frac counts modified calls / all provided calls. Exclude ambiguous calls first.

### Example (local)

```r
create_frequency_data(md5, 31278000, 31338000, bin_width = 1000)
```

## layer_coverage

Add coverage track layer

Source: [R/pl-track-coverage.R](../../R/pl-track-coverage.R#L53) · R help: `?layer_coverage` · [Rd source](../../man/layer_coverage.Rd)

```r
layer_coverage(coverage_data, y_base = 0, y_height = 1, fill_color = "#440154", alpha = 0.4)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `coverage_data` | `required` | data.frame with pos, count columns |
| `y_base` | `0` | Base y-position |
| `y_height` | `1` | Maximum y-height |
| `fill_color` | `"#440154"` | Fill color |
| `alpha` | `0.4` | Transparency |

### Return value

A list of ggplot2 layer objects

### Use and limits

Normalises the supplied count track to y_height; this low-level layer does not scan BAMs.

### Example (local)

```r
base_plot + layer_coverage(coverage)
```

## layer_frequency_track

Add frequency track layer

Source: [R/pl-track-coverage.R](../../R/pl-track-coverage.R#L18) · R help: `?layer_frequency_track` · [Rd source](../../man/layer_frequency_track.Rd)

```r
layer_frequency_track(
  data,
  ymin = 0,
  ymax = 1,
  y_offset = 0,
  track_height = 1,
  line_color = "#E41A1C",
  fill_color = NA
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `data` | `required` | Frequency data with columns: pos, freq, sample |
| `ymin` | `0` | Y-axis minimum for frequency scaling |
| `ymax` | `1` | Y-axis maximum for frequency scaling |
| `y_offset` | `0` | Y-position offset for the track |
| `track_height` | `1` | Height of the frequency track |
| `line_color` | `"#E41A1C"` | Line color |
| `fill_color` | `NA` | Fill color under the line |

### Return value

A list of ggplot2 layers, added to a plot with +.

### Use and limits

Scales the supplied freq column into a track. It returns a list of layers; it does not calculate fractions.

### Example (local)

```r
base_plot + layer_frequency_track(frequency, ymax = max(frequency$freq))
```

## layer_gene_model

Add gene model layer

Source: [R/pl-track-gene.R](../../R/pl-track-gene.R#L89) · R help: `?layer_gene_model` · [Rd source](../../man/layer_gene_model.Rd)

```r
layer_gene_model(
  gene_data,
  y_position = 1,
  gene_height = 0.5,
  exon_color = "#443983",
  exon_width = NULL,
  exon_height = 0.3,
  utr_height_ratio = 0.5,
  intron_color = NULL,
  intron_width = 0.5,
  intron_linetype = "solid",
  arrow_color = NULL,
  arrow_size = 1,
  arrow_type = c("open", "closed"),
  arrow_height_ratio = 0.1,
  gene_label = c("gene_name", "gene_id", "transcript_name", "none"),
  label_size = 2.5,
  label_color = "#333333",
  label_face = "plain",
  show_gene_len = TRUE,
  text_pos = c("middle", "left", "right"),
  rel_text_dist = 0.4,
  view_start = NULL,
  view_end = NULL,
  exon_color_by = NULL,
  exon_color_palette = "Set2",
  transcript_style = c("collapse", "expand"),
  transcript_show = NULL,
  gene_color = NULL,
  fill_override = NULL,
  label_headroom = 0
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `gene_data` | `required` | Gene model list (single gene or list of genes). Each gene is a list with `id`, `start`, `end`, `strand`, `exons` (data.frame with `start`/`end`), and optionally `cds` (data.frame with `start`/`end` for CDS regions). |
| `y_position` | `1` | Y-position for the gene track bottom. |
| `gene_height` | `0.5` | Height of the gene track. |
| `exon_color` | `"#443983"` | Fill colour for exon/CDS/UTR rectangles (no outline is drawn). Scalar or per-gene vector. |
| `exon_width` | `NULL` | (Legacy, ignored in the genome browser rectangle mode.) |
| `exon_height` | `0.3` | Exon/CDS rectangle height as a fraction of the row height (default 0.3, the genome browser-like thin exons). UTR rectangles render at `utr_height_ratio` × this height. |
| `utr_height_ratio` | `0.5` | UTR height relative to CDS height (default 0.5, i.e. UTR is half the CDS height — clearly visible). |
| `intron_color` | `NULL` | Backbone line colour (`NULL` = inherit exon fill). |
| `intron_width` | `0.5` | Backbone line width. |
| `intron_linetype` | `"solid"` | Backbone line type (`"solid"`, `"dashed"`, etc.). |
| `arrow_color` | `NULL` | Arrow colour. `NULL` (default) uses the gene fill colour. Chevrons are drawn on introns only (never inside exons). |
| `arrow_size` | `1` | Overall chevron scale (default 1) — scales height and depth for both `"open"` and `"closed"` chevrons (open stroke width scales along). |
| `arrow_type` | `c("open", "closed")` | Arrowhead style: `"open"` (hollow, the genome browser default) or `"closed"`. |
| `arrow_height_ratio` | `0.1` | Chevron height as a fraction of the CDS block height (default 0.1 — small the genome browser-like marks). Chevrons scale with each block and their angle is normalised across genes, so they render a consistent shape on every gene; raise it for larger marks. |
| `gene_label` | `c("gene_name", "gene_id", "transcript_name", "none")` | Column used for gene labels: `"gene_name"`, `"gene_id"`, `"transcript_name"`, or `"none"`. |
| `label_size` | `2.5` | Text size for gene name labels. Callers that know the panel's inch-per-row scale should pre-shrink this for dense panels: the label has a fixed physical size (mm) while rows scale with the panel, so a label taller than its row stacks onto the label above it. |
| `label_color` | `"#333333"` | Text colour for gene name labels. |
| `label_face` | `"plain"` | Font face for gene labels. |
| `show_gene_len` | `TRUE` | If `TRUE` (default), append gene length and strand to the label (e.g. `"BRCA1 126.0kb <-"`); if `FALSE`, show the gene name only (useful in narrow multi-region columns). |
| `text_pos` | `c("middle", "left", "right")` | Label horizontal position: `"middle"` (default), `"left"`, or `"right"`. |
| `rel_text_dist` | `0.4` | Vertical offset of labels above transcript line, as a fraction of gene_height (default 0.3). |
| `view_start` | `NULL` | Optional panel x-bounds (genomic coordinates). When supplied, `text_pos = "middle"` labels are auto-shifted inward if the gene sits near a view edge, so the label stays inside the panel instead of being clipped. `NULL` (default) keeps the original centred placement. |
| `view_end` | `NULL` | Optional panel x-bounds (genomic coordinates). When supplied, `text_pos = "middle"` labels are auto-shifted inward if the gene sits near a view edge, so the label stays inside the panel instead of being clipped. `NULL` (default) keeps the original centred placement. |
| `exon_color_by` | `NULL` | Column whose values are mapped to per-gene or per-transcript colours: `"gene_name"`, `"gene_id"`, or `"transcript_name"` (transcript-level mapping only in expand mode). |
| `exon_color_palette` | `"Set2"` | Palette name used for the `exon_color_by` value→colour mapping (default `"Set2"`). |
| `transcript_style` | `c("collapse", "expand")` | `"collapse"` (one merged row per gene) or `"expand"` (one row per transcript/isoform, stacked, each labelled with its transcript name). Default `"collapse"`. |
| `transcript_show` | `NULL` | Optional character vector of transcript names to display in expand mode (`NULL` = all, longest first). If a requested name is not found, the remaining transcripts are shown with a warning. |
| `gene_color` | `NULL` | Named vector of gene-to-color mappings. |
| `fill_override` | `NULL` | Optional per-gene fill colours (aligned with `gene_data` by position). A non-NA entry beats both `exon_color` and the `exon_color_by` palette for that gene — used to honour a matching `gene_color` key. `NULL` (default) disables the override. |
| `label_headroom` | `0` | Vertical space (in `gene_height` units) reserved above the transcript rows for the gene-name labels. Gene labels have a fixed physical size (mm) while rows scale with the panel, so without headroom a multi-transcript panel draws its top row hard against the panel border with the label overlapping both. Callers that know the panel's inch-per-unit scale should pass the label height in data units (default 0 = no headroom, legacy behaviour). |

### Return value

A list of ggplot2 layer objects.

### Use and limits

Needs the gene-model list, not an unparsed GTF path. View bounds should match the surrounding genomic plot.

Direct checks in this function (literal message parts; values may be appended):

- Warning: transcript_show matched no transcripts for gene ... ; showing all isoforms

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
base_plot + layer_gene_model(genes, y_position = 0)
```

## layer_mod_link

Add mod-space link panel layer

Source: [R/pl-track-smooth.R](../../R/pl-track-smooth.R#L15) · R help: `?layer_mod_link` · [Rd source](../../man/layer_mod_link.Rd)

```r
layer_mod_link(link_data, color = "#E41A1C", alpha = 0.5, linewidth = 0.3)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `link_data` | `required` | data.frame from build_mod_space_link_data() with x, xend, y, yend |
| `color` | `"#E41A1C"` | Tick color (default: "#E41A1C") |
| `alpha` | `0.5` | Tick transparency |
| `linewidth` | `0.3` | Tick line width |

### Return value

A ggplot2 layer object

### Use and limits

Draws the supplied endpoints verbatim; map coordinates yourself for a true rank-to-genome bridge.

### Example (local)

```r
base_plot + layer_mod_link(build_mod_space_link_data(mod_map, 31278000, 31338000))
```

## layer_mod_marks

Add modification marks layer

Source: [R/pl-track-read.R](../../R/pl-track-read.R#L126) · R help: `?layer_mod_marks` · [Rd source](../../man/layer_mod_marks.Rd)

```r
layer_mod_marks(
  data,
  x = aes(x = pos),
  y = aes(y = yplot),
  color_by = c("mod", "sample"),
  mod_colors = MOD_COLORS,
  sample_colors = NULL,
  shape = 19,
  can_shape = 1,
  size = 1,
  can_size = 0.5,
  alpha = 0.7,
  can_alpha = 0.3,
  can_color = "#999999",
  show_ambiguous = TRUE,
  ambig_shape = NULL,
  ambig_color = "#999999",
  ambig_size = NULL,
  ambig_alpha = 0.5
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `data` | `required` | Modification data (from read_mod_bam) |
| `x` | `aes(x = pos)` | Aesthetic mapping for x-axis |
| `y` | `aes(y = yplot)` | Aesthetic mapping for y-axis |
| `color_by` | `c("mod", "sample")` | Colour source for the modified marks: `"mod"` (per modification type, using `mod_colors`) or `"sample"` (per sample, using `sample_colors`). |
| `mod_colors` | `MOD_COLORS` | Named vector of colors for modification types |
| `sample_colors` | `NULL` | Named vector of colors for samples, used when `color_by = \"sample\"`. Defaults to the sample palette. |
| `shape` | `19` | Point shape for modified marks (default: circle = 16) |
| `can_shape` | `1` | Point shape for canonical marks (default: circle = 16) |
| `size` | `1` | Point size for modified marks |
| `can_size` | `0.5` | Point size for canonical marks |
| `alpha` | `0.7` | Transparency for modified marks |
| `can_alpha` | `0.3` | Transparency for canonical marks |
| `can_color` | `"#999999"` | Color for canonical marks |
| `show_ambiguous` | `TRUE` | Draw between-threshold ("ambiguous") marks as small gray dots (never used by statistics) |
| `ambig_shape` | `NULL` | Shape for ambiguous marks (NULL = pch 19). |
| `ambig_color` | `"#999999"` | Color for ambiguous marks |
| `ambig_size` | `NULL` | Point size for ambiguous marks (NULL = can_size) |
| `ambig_alpha` | `0.5` | Transparency for ambiguous marks |

### Return value

A ggplot2 layer object

### Use and limits

Needs pos/yplot and mod_name (or sample when color_by="sample"). Canonical/modified/ambiguous classes use separate marks.

Direct checks in this function (literal message parts; values may be appended):

- Error: Data must contain 'sample' column when color_by = 'sample'.
- Error: Data must contain 'mod_name' column when color_by = 'mod'.

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
base_plot + layer_mod_marks(prepared$mods)
```

## layer_raw_probability

Add raw modification probability heatmap layer

Source: [R/pl-track-smooth.R](../../R/pl-track-smooth.R#L65) · R help: `?layer_raw_probability` · [Rd source](../../man/layer_raw_probability.Rd)

```r
layer_raw_probability(data, low_color = "#FFFFFF", high_color = "#E41A1C", alpha = 0.7)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `data` | `required` | data.frame with pos, probability, yrawstat columns |
| `low_color` | `"#FFFFFF"` | Color for low probability |
| `high_color` | `"#E41A1C"` | Color for high probability |
| `alpha` | `0.7` | Transparency |

### Return value

A list of ggplot2 layer objects

### Use and limits

The standalone layer is a probability heatmap requiring yrawstat. It differs from the locus raw-probability point panel.

### Example (local)

```r
base_plot + layer_raw_probability(transform(md5, yrawstat = probability))
```

## layer_read_segments

Add read segment layer

Source: [R/pl-track-read.R](../../R/pl-track-read.R#L228) · R help: `?layer_read_segments` · [Rd source](../../man/layer_read_segments.Rd)

```r
layer_read_segments(data, color = "#374151", linewidth = 0.6, alpha = 0.4, linetype = "solid")
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `data` | `required` | Read data with columns: id, start, end, ypos, sample |
| `color` | `"#374151"` | Color for read segments |
| `linewidth` | `0.6` | Line width |
| `alpha` | `0.4` | Transparency |
| `linetype` | `"solid"` | Read backbone line type (`"solid"`, `"dashed"`, `"dotted"`, `"dotdash"`, `"longdash"`, `"twodash"`). |

### Return value

A ggplot2 layer object

### Use and limits

Needs packed start/end/ypos columns. It only draws backbones; modification calls are separate layers.

Direct checks in this function (literal message parts; values may be appended):

- Error: Data must contain 'start', 'end', 'yplot' columns

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
base_plot + layer_read_segments(prepared$reads)
```

## layer_smoothed_frequency

Add smoothed methylation fraction layer

Source: [R/pl-track-smooth.R](../../R/pl-track-smooth.R#L38) · R help: `?layer_smoothed_frequency` · [Rd source](../../man/layer_smoothed_frequency.Rd)

```r
layer_smoothed_frequency(smooth_data, color = NULL, linewidth = 1, alpha = 1)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `smooth_data` | `required` | data.frame with columns: genomic_pos, meth_frac, sample, yplot |
| `color` | `NULL` | Line color |
| `linewidth` | `1` | Line width |
| `alpha` | `1` | Transparency |

### Return value

A ggplot2 layer object

### Use and limits

Uses the supplied meth_frac/yplot values. Calling the layer does not run a smoothing kernel.

### Example (local)

```r
base_plot + layer_smoothed_frequency(transform(frequency, yplot = meth_frac))
```

## layer_smoothed_heatmap

Renders smoothed methylation fraction as a heatmap with samples on the y-axis and genomic
positions on the x-axis.  Each sample occupies a horizontal strip; fill colour encodes
meth_frac.

Source: [R/pl-track-smooth.R](../../R/pl-track-smooth.R#L114) · R help: `?layer_smoothed_heatmap` · [Rd source](../../man/layer_smoothed_heatmap.Rd)

```r
layer_smoothed_heatmap(
  smooth_data,
  y_base,
  y_top,
  sample_order = NULL,
  na_color = "#E8E8E8",
  low_color = "#FFF7EC",
  high_color = "#1A1A6B",
  ht_color = NULL,
  ht_range = NULL,
  x_col = "genomic_pos"
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `smooth_data` | `required` | data.frame with columns: genomic_pos, meth_frac, sample |
| `y_base` | `required` | Bottom y-position of the heatmap panel |
| `y_top` | `required` | Top y-position of the heatmap panel |
| `sample_order` | `NULL` | Integer vector of sample indices in display order |
| `na_color` | `"#E8E8E8"` | Colour for NA/masked positions |
| `low_color` | `"#FFF7EC"` | Colour for meth_frac = 0 |
| `high_color` | `"#1A1A6B"` | Colour for meth_frac = 1 |
| `ht_color` | `NULL` | Two or more colours overriding the default `low/mid/high` gradient of the heatmap fill. |
| `ht_range` | `NULL` | Authoritative `c(min, max)` fill limits; the default pins `c(0, 1)`. |
| `x_col` | `"genomic_pos"` | Column holding the tile x positions. [plot_locus()] passes `"x_mod"` when the heatmap sits below the mod-link fan, i.e. in mod space. |

### Return value

A list of ggplot2 layer objects

### Use and limits

Needs genomic_pos/meth_frac/sample and a compatible sample_order when supplied; missing values use na_color.

### Example (local)

```r
base_plot + layer_smoothed_heatmap(frequency, y_base = 0, y_top = 1)
```

## prepare_per_read_data

Prepare data for per-read visualization

Source: [R/pl-track-read.R](../../R/pl-track-read.R#L254) · R help: `?prepare_per_read_data` · [Rd source](../../man/prepare_per_read_data.Rd)

```r
prepare_per_read_data(mod_data, chrom, start, end, max_reads = NULL, sample_label = "sample")
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `mod_data` | `required` | Modification data from read_mod_bam() |
| `chrom` | `required` | Chromosome name |
| `start` | `required` | Region start |
| `end` | `required` | Region end |
| `max_reads` | `NULL` | Maximum reads to display (NULL = all) |
| `sample_label` | `"sample"` | Sample label for coloring |

### Return value

List with prepared data: reads, mods, n_reads, n_rows

### Use and limits

Returns packed reads/mods tables and counts. Call-derived extents are not a substitute for original BAM CIGAR/alignment boundaries.

### Example (local)

```r
prepare_per_read_data(md5, "chr17", 31278000, 31338000, max_reads = 30)
```
