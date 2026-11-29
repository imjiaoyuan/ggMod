# QC, interval and metagene figures


Generated from source signatures and R help, with curated examples/caveats.
Run examples from the repository root after `source("docs/reference-data.R")`.
That setup reads a bounded local BAM window, creates interval/cache inputs under
`output/docs/reference/`, and defines the variables used below.
Example labels describe prerequisites, not a claim that optional services were tested.

## arrange_plots

Uses base grid to build a composite grob - no extra package dependencies. Returns a gTree
that `grid.draw()` can render, compatible with `ggplot2::ggsave()`.

Source: [R/pl-qc.R](../../R/pl-qc.R#L1631) · R help: `?arrange_plots` · [Rd source](../../man/arrange_plots.Rd)

```r
arrange_plots(plots, ncol = 2, nrow = NULL, design = NULL, widths = NULL, heights = NULL)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `plots` | `required` | List of ggplot objects. |
| `ncol` | `2` | Number of columns. |
| `nrow` | `NULL` | Number of rows (auto if NULL). |
| `design` | `NULL` | Optional layout matrix, e.g. `c("AB", "CD")`. |
| `widths` | `NULL` | Relative column widths (auto if NULL). |
| `heights` | `NULL` | Relative row heights (auto if NULL). |

### Return value

A patchwork wrapped composition, suitable for plotting or saving.

### Use and limits

Combines plots through patchwork; returns a wrapped composition rather than a data.frame. A design string controls placement and # denotes an empty cell.

### Example (local)

```r
arrange_plots(list(plot_mod_frequency(md), plot_mod_composition(md)), ncol = 2)
```

## combine_mod_data

Stacks several mod-call data.frames (as returned by read_mod_bam() and friends) into one
with a `sample` factor column; every QC plot function switches to per-sample comparison
when that column carries more than one level.

Source: [R/pl-qc.R](../../R/pl-qc.R#L30) · R help: `?combine_mod_data` · [Rd source](../../man/combine_mod_data.Rd)

```r
combine_mod_data(..., samples = NULL)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `...` | `forwarded arguments` | One or more mod-call data.frames (named arguments give sample names); a single unnamed list may be passed instead |
| `samples` | `NULL` | Optional character vector of sample names overriding the argument names |

### Return value

A single data.frame with an extra `sample` factor column; columns are unioned across
inputs

### Use and limits

Stacks call tables with a sample factor. Shared setup duplicates a sample only to demonstrate rendering, not a replicate design.

Direct checks in this function (literal message parts; values may be appended):

- Error: combine_mod_data(): no input data.frames
- Error: combine_mod_data(): all inputs must be data.frames
- Error: combine_mod_data(): samples length ( ... ) != number of inputs ( ... )
- Error: combine_mod_data(): duplicate sample names:

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
combine_mod_data(md5, md5, samples = c("demo_A", "demo_B"))
```

## plot_annotation_bar

Plots the category distribution of a `summarize_region_features()` table (or an
`annotate_regions()` result, summarised first) as a horizontal bar chart, one facet per
category column (feature / cpg_context / …).

Source: [R/pl-dmr.R](../../R/pl-dmr.R#L570) · R help: `?plot_annotation_bar` · [Rd source](../../man/plot_annotation_bar.Rd)

```r
plot_annotation_bar(
  summary,
  palette = "Set1",
  label_bars = TRUE,
  title = NULL,
  width = 7,
  height = NULL
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `summary` | `required` | A `summarize_region_features()` data.frame (category/term/n/percent), or an `annotate_regions()` result, which is summarised first with the default categories. |
| `palette` | `"Set1"` | Colour palette for the bars. |
| `label_bars` | `TRUE` | Print "n (percent)" at the bar ends (default TRUE). |
| `title` | `NULL` | Plot title; NULL auto-builds one. |
| `width` | `7` | Figure size in inches. |
| `height` | `NULL` | Figure size in inches. |

### Return value

A ggplot object with attributes `width` and `height`.

### Use and limits

Displays category counts/fractions from annotation summaries; it is not a target/background enrichment test.

Direct checks in this function (literal message parts; values may be appended):

- Error: summary must be a non-empty summarize_region_features() table
- Error: summary is missing column(s):

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
plot_annotation_bar(summarize_region_features(annot))
```

## plot_composite

Stretches per-element methylation profiles to a uniform TE consensus length via linear
interpolation, then stacks and averages them. Produces a 3-panel figure: mean
methylation, TE structure + motifs, wiggle profiles.

Source: [R/pl-composite.R](../../R/pl-composite.R#L35) · R help: `?plot_composite` · [Rd source](../../man/plot_composite.Rd)

```r
plot_composite(
  bam_paths,
  segdata_bed,
  ref_fasta,
  teref_fasta,
  motif = "CG",
  mod = NULL,
  meth_thresh = 0.8,
  can_thresh = 0.8,
  smooth_window_size = NULL,
  smooth_func = "hanning",
  lenfrac = 0.95,
  palette = "tab10",
  labels = NULL,
  colors = NULL,
  maxelts = 50,
  minelts = 5,
  linewidth = 0.8,
  alpha = 0.25,
  width = 16,
  height = 6,
  blocks_path = NULL
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `bam_paths` | `required` | Character vector of BAM file paths |
| `segdata_bed` | `required` | Path to BED3+ file with TE intervals |
| `ref_fasta` | `required` | Path to indexed reference genome FASTA |
| `teref_fasta` | `required` | Path to TE consensus FASTA (single sequence) |
| `motif` | `"CG"` | Expected modification motif (e.g., "CG") |
| `mod` | `NULL` | Modification type (e.g., "5mC"). Auto-detected if NULL. |
| `meth_thresh` | `0.8` | Modified threshold (default: 0.8) |
| `can_thresh` | `0.8` | Canonical threshold (default: 0.8) |
| `smooth_window_size` | `NULL` | Window size for smoothing (auto if NULL) |
| `smooth_func` | `"hanning"` | Window function (default: "hanning") |
| `lenfrac` | `0.95` | Minimum fraction of TE length that must align (default: 0.95) |
| `palette` | `"tab10"` | Color palette name (default: "tab10") |
| `labels` | `NULL` | Sample labels (default: basename) |
| `colors` | `NULL` | Sample colors (default: auto) |
| `maxelts` | `50` | Max elements to plot per sample (default: 50) |
| `minelts` | `5` | Min elements required per sample (default: 5) |
| `linewidth` | `0.8` | Line width for wiggle plot (default: 0.8) |
| `alpha` | `0.25` | Transparency for wiggle plot (default: 0.25) |
| `width` | `16` | Plot width in inches (default: 16) |
| `height` | `6` | Plot height in inches (default: 6) |
| `blocks_path` | `NULL` | Optional BED file for block annotations on TE structure |

### Return value

A ggplot object with attributes `width` and `height`

### Use and limits

Requires TE-family intervals, genomic reference and matching consensus sequences. The curated dataset does not contain these assay-specific inputs.

Direct checks in this function (literal message parts; values may be appended):

- Error: TE consensus FASTA not found:
- Error: No valid BED intervals found in:
- Error: Could not detect modification type. Use --mod.

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (external)

```r
plot_composite("sample.bam", "TE.intervals.bed", "genome.fa", "TE.consensus.fa")
```

## plot_cooccurrence

One bar per distinct modification COMBINATION carried by a read.

Source: [R/pl-qc.R](../../R/pl-qc.R#L1360) · R help: `?plot_cooccurrence` · [Rd source](../../man/plot_cooccurrence.Rd)

```r
plot_cooccurrence(
  mod_data,
  sample_labels = NULL,
  sample_colors = NULL,
  sample_alpha = 1,
  theme = "classic",
  max_sets = 12,
  RNA_mode = FALSE,
  ...
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `mod_data` | `required` | data.frame from read_mod_bam() |
| `sample_labels` | `NULL` | Sample display names, replacing the `sample` factor levels in the legend: a named vector maps by level (partial renames safe), an unnamed vector must cover every sample in order |
| `sample_colors` | `NULL` | Named colour vector for the `sample` levels (combine_mod_data() input; matched against the RENAMED levels when `sample_labels` is given); single-sample data ignores it |
| `sample_alpha` | `1` | Bar opacity in [0, 1] (default 1 = opaque; the bar design value is 0.85) |
| `theme` | `"classic"` | Theme name: classic (default, framed), bw, minimal, gray, dark, light, void, nanopre, track, chrom |
| `max_sets` | `12` | Number of combination bars kept before the rest fold into "Other" (default 12) |
| `RNA_mode` | `FALSE` | If TRUE, DNA-ambiguous mod names (`6mA`/`5mC`) display under their RNA names (`m6A`/`m5C`); unambiguous names are unchanged |
| `...` | `forwarded arguments` | Deprecated RNA-family spellings (`rna_mode` etc.) still arrive here and redirect to the capitalised name with a warning; anything else is reported as an unknown argument. |

### Return value

A ggplot object

### Use and limits

Counts each distinct read once per observed modification combination. max_sets defaults to 12; rarer combinations collapse into Other. Co-occurrence does not establish interaction.

Additional R help details:

The bar label prints the mod names, e.g. "5mC+6mA", together with the read count and its
share of all reads. Combinations beyond `max_sets` by read count fold into a trailing
"Other" bar whose label reports how many combination sets were folded.

Direct checks in this function (literal message parts; values may be appended):

- Warning: ` ... ` is deprecated; use ` ... `.
- Warning: Ignoring unknown plot_cooccurrence argument(s):

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
plot_cooccurrence(md)
```

## plot_correlation

Computes pairwise Pearson or Spearman correlations between samples using per-interval
methylation fractions, then renders a correlation heatmap. Useful for QC: biological
replicates should cluster together.

Source: [R/pl-qc.R](../../R/pl-qc.R#L1536) · R help: `?plot_correlation` · [Rd source](../../man/plot_correlation.Rd)

```r
plot_correlation(
  segmeth_data,
  mod = NULL,
  method = c("pearson", "spearman"),
  min_calls = 10,
  palette = "Blues",
  show_values = NULL,
  reorder = TRUE,
  theme = "classic",
  width = NULL,
  height = NULL
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `segmeth_data` | `required` | data.frame from `run_segmeth()`. |
| `mod` | `NULL` | Mod type to use for correlation. `NULL` uses the first detected. |
| `method` | `c("pearson", "spearman")` | Correlation method: `"pearson"` or `"spearman"`. |
| `min_calls` | `10` | Minimum total calls per interval required in ALL samples. |
| `palette` | `"Blues"` | Color palette name (default: `"Blues"`). |
| `show_values` | `NULL` | Display correlation values in tiles. Auto if `NULL`. |
| `reorder` | `TRUE` | Reorder samples by hierarchical clustering. |
| `theme` | `"classic"` | Theme name: classic (default, framed), bw, minimal, gray, dark, light, void, nanopre, track, chrom |
| `width` | `NULL` | Plot width in inches. Auto if `NULL`. |
| `height` | `NULL` | Plot height in inches. Auto if `NULL`. |

### Return value

A ggplot object.

### Use and limits

Correlation is calculated across retained interval fractions, not raw sequencing reads. A constant profile or few shared intervals limits interpretation.

Direct checks in this function (literal message parts; values may be appended):

- Error: Empty segmeth data
- Error: Need at least 2 samples for correlation
- Error: Mod ' ... ' not found. Available:
- Error: Fewer than 2 samples with valid data after filtering

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
plot_correlation(segs, mod = "5mC")
```

## plot_dmr_heatmap

One row per DMR region, two columns (experimental then control), tile fill = modified
fraction with a diverging red-white-blue ramp. Rows are grouped into an up block above a
down block (dmr_test() `group` column), each sorted by effect size so the ramp runs
top-to-bottom.

Source: [R/pl-dmr.R](../../R/pl-dmr.R#L375) · R help: `?plot_dmr_heatmap` · [Rd source](../../man/plot_dmr_heatmap.Rd)

```r
plot_dmr_heatmap(
  dmr_data,
  mod = NULL,
  exper_col = "frac1",
  control_col = "frac2",
  meth_colors = c("#E64B35FF", "#FFFFFF", "#4DBBD5FF"),
  meth_range = c(0, 1),
  meth_alpha = 0.5,
  scale = c("row", "none"),
  group_show = c("up", "down"),
  show_labels = TRUE,
  dmr_labels = NULL,
  theme = "bw",
  width = 8,
  height = 7
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `dmr_data` | `required` | A `dmr_test()` long table (or any table with `group`/`seg_id`/`seg_name` and the two fraction columns). |
| `mod` | `NULL` | Modification to show; NULL uses the first row's mod (a mixed table stops - the two fractions are per-mod values). |
| `exper_col` | `"frac1"` | Columns holding the experimental/control methylation fractions (defaults `frac1`/`frac2`). |
| `control_col` | `"frac2"` | Columns holding the experimental/control methylation fractions (defaults `frac1`/`frac2`). |
| `meth_colors` | `c("#E64B35FF", "#FFFFFF", "#4DBBD5FF")` | Diverging ramp: low, middle, high methylation. |
| `meth_range` | `c(0, 1)` | Fill scale limits for `scale = "none"` (default the full 0-1). Ignored under `scale = "row"`, which uses a symmetric z-score range around 0. |
| `meth_alpha` | `0.5` | Tile transparency (default 0.5). |
| `scale` | `c("row", "none")` | Row standardisation: `"row"` (default) z-scores each row across the exper/control columns so small-but-consistent contrasts read as loudly as large ones; `"none"` plots the raw modified fractions on `meth_range`. |
| `group_show` | `c("up", "down")` | Which `group` classes to draw, in display order (default up block above down block). A table without a `group` column draws every row as one block. |
| `show_labels` | `TRUE` | Label rows with `seg_name`/`seg_id`; rows beyond 80 fall back to an unlabelled axis (too dense to read). |
| `dmr_labels` | `NULL` | Character vector of `seg_name`/`seg_id` values to label explicitly (default NULL = the automatic axis). When given, ONLY matching rows are labelled - every other row renders blank - and the 80-row label budget is waived, so a handful of regions can be read out of a tall table. Entries matching nothing are reported with a warning; needs `show_labels = TRUE` (the default). |
| `theme` | `"bw"` | Theme name resolved by [resolve_theme_choice()]. |
| `width` | `8` | Figure size in inches; `height` is a floor - the figure grows past it when there are many rows. |
| `height` | `7` | Figure size in inches; `height` is a floor - the figure grows past it when there are many rows. |

### Return value

A ggplot object with attributes `width` and `height`.

### Use and limits

Requires dmr_test() output (group/frac1/frac2). Up block above down block, each sorted by effect size; scale = 'row' (default) z-scores each row across the exper/control columns, scale = 'none' keeps raw fractions on meth_range; meth_colors is the diverging low/mid/high ramp. dmr_labels picks rows by seg_name/seg_id for explicit labelling (only those rows labelled, 80-row budget waived).

Direct checks in this function (literal message parts; values may be appended):

- Error: dmr_data must be a non-empty DMR result data.frame
- Error: dmr_data is missing column(s):
- Error: meth_colors must hold exactly three colours (low/mid/high)
- Error: no rows match mod = ' ... '
- Error: no rows match group_show =
- Warning: dmr_labels: ... entr ... match no row ( ... )
- Warning: dmr_labels: no entry matches seg_name/seg_id - ... keeping the automatic axis

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
plot_dmr_heatmap(dmr)
```

## plot_dmr_volcano

X axis is the effect size, Y axis the significance, one point per region x modification.
Accepts a `dmr_test()` long table (effect = `log2or`, significance = `padj`), a
`read_modkit_dmr()` table (effect = `diff_frac`, significance = `padj` on single-site
files or the score-ranking `significant` flag on regions files), or a modkit segments
table (`read_modkit_segments()`, effect = `diff_frac`, all points drawn in one colour).
Significant points (where the column exists) colour by direction; the rest render as a
clearly visible grey background cloud - by default ALL points are drawn, including the
null regions a significant-only figure would misread as "everything is DMR".

Source: [R/pl-dmr.R](../../R/pl-dmr.R#L74) · R help: `?plot_dmr_volcano` · [Rd source](../../man/plot_dmr_volcano.Rd)

```r
plot_dmr_volcano(
  dmr_data,
  mods = NULL,
  logfc_col = NULL,
  pval_col = NULL,
  logfc_cutoff = 1,
  pval_cutoff = 0.05,
  bg_padj = NULL,
  label_top = 0,
  label_width = 24,
  dmr_label = NULL,
  colors = NULL,
  point_size = 1.4,
  point_alpha = NULL,
  x_lab = NULL,
  y_lab = NULL,
  title = NULL,
  theme = "bw",
  width = 7,
  height = 6,
  ...
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `dmr_data` | `required` | DMR result: a `dmr_test()` / `read_modkit_dmr()` / `read_modkit_segments()` data.frame. |
| `mods` | `NULL` | Modification types to show (NULL = all). |
| `logfc_col` | `NULL` | Override the auto-detected effect/significance columns (must exist in `dmr_data`); `pval_col = "pvalue"` plots raw p-values instead of adjusted ones. Auto-detection prefers `log2frac`/`padj` (the `dmr_test()` defaults) and falls back to `log2or`/`diff_frac` for modkit tables. |
| `pval_col` | `NULL` | Override the auto-detected effect/significance columns (must exist in `dmr_data`); `pval_col = "pvalue"` plots raw p-values instead of adjusted ones. Auto-detection prefers `log2frac`/`padj` (the `dmr_test()` defaults) and falls back to `log2or`/`diff_frac` for modkit tables. |
| `logfc_cutoff` | `1` | Absolute effect-size cutoff drawn as vertical dashed lines and used to gate up/down (default 1 = the \|log2\| scale of `dmr_test()`; pass 0.1 for modkit fraction-difference tables). Applies to whichever column `logfc_col` selected. |
| `pval_cutoff` | `0.05` | Significance cutoff drawn as a horizontal dashed line on the -log10 scale (default 0.05). Applies to whichever column `pval_col` selected. Ignored when the y axis carries no p-values. |
| `bg_padj` | `NULL` | Points above this adjusted-p threshold are thinned to the background cloud (default NULL = draw everything, so the null regions stay visible). Pass e.g. 0.9 to thin the null cloud of a 100k-site file. |
| `label_top` | `0` | Label the top `n` significant points by effect size with their `name`/`region_id` (default 0 = none). Requires the `ggrepel` namespace at draw time when n > 0. |
| `label_width` | `24` | Length at which labels are truncated (default 24). |
| `dmr_label` | `NULL` | Character vector of `seg_id`/`seg_name` (or `name`/`region_id`) values to label explicitly, in addition to the top `label_top` (default NULL = none). |
| `colors` | `NULL` | Palette name or explicit colours for the up/down/ns (and per-mod) classes; unnamed vectors fill Up, Down, ns positionally, named vectors match case-insensitively (e.g. `c(up = "#E64B35FF", down = "#4DBBD5FF", ns = "#3C5488FF")`). Defaults to red/teal with a grey null cloud. |
| `point_size` | `1.4` | Point size (default 1.4). |
| `point_alpha` | `NULL` | Point transparency; NULL uses the per-class defaults (0.9 for up/down, 0.45 for the null cloud so it reads as background without disappearing), a number applies the same alpha to every point. |
| `x_lab` | `NULL` | Axis labels; NULL uses the auto-built defaults. |
| `y_lab` | `NULL` | Axis labels; NULL uses the auto-built defaults. |
| `title` | `NULL` | Plot title; NULL auto-builds one from samples/mods. |
| `theme` | `"bw"` | Theme name resolved by [resolve_theme_choice()] (default `"bw"` = framed panels). |
| `width` | `7` | Figure size in inches. |
| `height` | `6` | Figure size in inches. |
| `...` | `forwarded arguments` | Deprecated argument names redirect with a warning: `effect_col`/`x_col` to `logfc_col`, `padj_col`/`y_col` to `pval_col`, `min_effect`/`effect_cutoff` to `logfc_cutoff`, `alpha`/`padj_cutoff` to `pval_cutoff`, `max_padj` to `bg_padj`, `label_max` to `label_width`, `palette` to `colors`. |

### Return value

A ggplot object with attributes `width` and `height`.

### Use and limits

The effect/p-value columns depend on source format (logfc_col/pval_col). label_top > 0 requires ggrepel; logfc_cutoff units must match logfc_col. ns points draw by default (bg_padj = NULL). Pre-rename names (x_col/y_col, effect_cutoff/padj_cutoff) redirect with a warning.

Direct checks in this function (literal message parts; values may be appended):

- Error: dmr_data must be a non-empty DMR result data.frame
- Error: no effect column found (log2frac/log2or/diff_frac/effect_size)
- Error: no rows match mods = ' ... '
- Error: effect column ' ... ' holds no finite values
- Error: no plottable points after filtering
- Warning: unknown plot_dmr_volcano argument(s) ignored:

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
plot_dmr_volcano(dmr, label_top = 0)
```

## plot_enrich_barplot

Horizontal bars ordered by the x metric; bar fill maps the same colour scale as
`plot_enrich_dotplot`. Same input family and `terms =`/`n_terms =` selection semantics.

Source: [R/pl-enrich.R](../../R/pl-enrich.R#L365) · R help: `?plot_enrich_barplot` · [Rd source](../../man/plot_enrich_barplot.Rd)

```r
plot_enrich_barplot(
  x,
  terms = NULL,
  n_terms = 10,
  x_metric = c("fold", "log10p"),
  color_by = c("pvalue", "padj"),
  label_wrap = 38,
  show_counts = TRUE,
  title = NULL,
  colors = "viridis",
  theme = "bw"
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `x` | `required` | Enrichment result: clusterProfiler result object, the `enrich_great()` stacked table, or the `enrich_features()` table. |
| `terms` | `NULL` | Character: select entries by term ID or description (both work, case-insensitive; entries are matched exactly first, then by case-insensitive regex). NULL (default) draws the top `n_terms` by pvalue. NOT mutually exclusive with `n_terms`: explicit terms always win. |
| `n_terms` | `10` | Top-N cutoff by pvalue when `terms` is NULL. |
| `x_metric` | `c("fold", "log10p")` | `"fold"` (fold enrichment; falls back to -log10 p when the source has none) or `"log10p"` (-log10 pvalue). |
| `color_by` | `c("pvalue", "padj")` | `"pvalue"` or `"padj"` for the colour gradient. The gradient maps on the log10 scale and the colourbar is labelled with the actual values in scientific notation (1e-08, 1e-06, ...), matching the order-of-magnitude spread of enrichment p-values. |
| `label_wrap` | `38` | Wrap term labels at this many characters. |
| `show_counts` | `TRUE` | Append "(k/n)" gene counts to the bar labels when the source carries them (clusterProfiler/features shapes). |
| `title` | `NULL` | Passed to the plot title. |
| `colors` | `"viridis"` | Palette name (viridis/mako/...) or explicit colour vector for the value gradient. |
| `theme` | `"bw"` | Theme name resolved by [resolve_theme_choice()] (default `"bw"` = framed panels). |

### Return value

ggplot figure with `width`/`height` attributes.

### Use and limits

Accepts the documented enrichment result schemas. Set x_metric and color_by according to the table; an empty selected term set has no meaningful figure.

Direct checks in this function (literal message parts; values may be appended):

- Error: no terms to draw

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
plot_enrich_barplot(feature_enrichment)
```

## plot_enrich_dotplot

clusterProfiler-style bubble chart rewritten natively in ggplot2: one row per term, x =
fold enrichment (or -log10 p), bubble size = gene count, bubble colour = pvalue / padj.
Accepts an `enrich_go()` / `enrich_kegg()` result object (or its data.frame), an
`enrich_great()` stacked table, or an `enrich_features()` table.

Source: [R/pl-enrich.R](../../R/pl-enrich.R#L257) · R help: `?plot_enrich_dotplot` · [Rd source](../../man/plot_enrich_dotplot.Rd)

```r
plot_enrich_dotplot(
  x,
  terms = NULL,
  n_terms = 10,
  x_metric = c("fold", "log10p"),
  color_by = c("pvalue", "padj"),
  size_by = c("count", "ratio"),
  label_wrap = 38,
  title = NULL,
  colors = "viridis",
  theme = "bw",
  label_terms = FALSE
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `x` | `required` | Enrichment result: clusterProfiler result object, the `enrich_great()` stacked table, or the `enrich_features()` table. |
| `terms` | `NULL` | Character: select entries by term ID or description (both work, case-insensitive; entries are matched exactly first, then by case-insensitive regex). NULL (default) draws the top `n_terms` by pvalue. NOT mutually exclusive with `n_terms`: explicit terms always win. |
| `n_terms` | `10` | Top-N cutoff by pvalue when `terms` is NULL. |
| `x_metric` | `c("fold", "log10p")` | `"fold"` (fold enrichment; falls back to -log10 p when the source has none) or `"log10p"` (-log10 pvalue). |
| `color_by` | `c("pvalue", "padj")` | `"pvalue"` or `"padj"` for the colour gradient. The gradient maps on the log10 scale and the colourbar is labelled with the actual values in scientific notation (1e-08, 1e-06, ...), matching the order-of-magnitude spread of enrichment p-values. |
| `size_by` | `c("count", "ratio")` | `"count"` (gene count) or `"ratio"` (gene ratio); features/GREAT tables without counts fall back to `"ratio"` with a warning. |
| `label_wrap` | `38` | Wrap term labels at this many characters. |
| `title` | `NULL` | Passed to the plot title. |
| `colors` | `"viridis"` | Palette name (viridis/mako/...) or explicit colour vector for the value gradient. |
| `theme` | `"bw"` | Theme name resolved by [resolve_theme_choice()] (default `"bw"` = framed panels). |
| `label_terms` | `FALSE` | Label each bubble with its (wrapped) term text in a left gutter sized to the longest wrapped line, right-aligned clear of the largest bubble (no bubble overlap, identical point coordinates to `label_terms = FALSE`) instead of drawing a y axis - the compact variant figures use; keep FALSE (axis labels) for the familiar look. |

### Return value

ggplot figure with `width`/`height` attributes (pass to `save_plot`).

### Use and limits

Accepts the documented enrichment result schemas. Set x_metric and color_by according to the table; an empty selected term set has no meaningful figure.

Direct checks in this function (literal message parts; values may be appended):

- Error: no terms to draw
- Warning: this result carries no gene counts ( ... shape) - sizing by gene ratio instead

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
plot_enrich_dotplot(feature_enrichment)
```

## plot_enrich_genes

A compact one-figure alternative to cnetplot/emapplot: genes on the x axis (ordered by
membership), terms on the y axis, a filled cell where a gene belongs to a term. Needs a
result object that still carries the geneID column (clusterProfiler shapes) -
GREAT/features tables have no gene lists and stop with a message.

Source: [R/pl-enrich.R](../../R/pl-enrich.R#L494) · R help: `?plot_enrich_genes` · [Rd source](../../man/plot_enrich_genes.Rd)

```r
plot_enrich_genes(
  x,
  terms = NULL,
  n_terms = 10,
  max_genes = 30,
  title = NULL,
  colors = "viridis",
  theme = "bw"
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `x` | `required` | Enrichment result: clusterProfiler result object, the `enrich_great()` stacked table, or the `enrich_features()` table. |
| `terms` | `NULL` | Character: select entries by term ID or description (both work, case-insensitive; entries are matched exactly first, then by case-insensitive regex). NULL (default) draws the top `n_terms` by pvalue. NOT mutually exclusive with `n_terms`: explicit terms always win. |
| `n_terms` | `10` | Top-N cutoff by pvalue when `terms` is NULL. |
| `max_genes` | `30` | Cap the gene columns (top rows by term count, then alphabetical); gene labels rotate 90 degrees. |
| `title` | `NULL` | Plot title. |
| `colors` | `"viridis"` | Palette name (viridis/mako/...) or explicit colour vector for the value gradient. |
| `theme` | `"bw"` | Theme name resolved by [resolve_theme_choice()] (default `"bw"` = framed panels). |

### Return value

ggplot figure with `width`/`height` attributes.

### Use and limits

Requires a GO/KEGG-style result with per-term gene membership. A plain feature-category enrichment table has no such gene list.

Direct checks in this function (literal message parts; values may be appended):

- Error: plot_enrich_genes() needs the per-term gene lists (geneID column) - ... only clusterProfiler-shaped results carry them; GREAT/features ... tables do not
- Error: no gene-term memberships to draw

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (optional)

```r
go_result <- enrich_go(c("NF1", "BRCA1"), species = "human", key_type = "SYMBOL")
plot_enrich_genes(go_result, max_genes = 20)
```

## plot_enrich_lollipop

Stem + tip variant of the dotplot (clusterProfiler has no direct equivalent; it reads
better than bubbles when counts are similar). Same input family and selection semantics
as `plot_enrich_dotplot`.

Source: [R/pl-enrich.R](../../R/pl-enrich.R#L431) · R help: `?plot_enrich_lollipop` · [Rd source](../../man/plot_enrich_lollipop.Rd)

```r
plot_enrich_lollipop(
  x,
  terms = NULL,
  n_terms = 10,
  x_metric = c("fold", "log10p"),
  color_by = c("pvalue", "padj"),
  label_wrap = 38,
  title = NULL,
  colors = "viridis",
  theme = "bw"
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `x` | `required` | Enrichment result: clusterProfiler result object, the `enrich_great()` stacked table, or the `enrich_features()` table. |
| `terms` | `NULL` | Character: select entries by term ID or description (both work, case-insensitive; entries are matched exactly first, then by case-insensitive regex). NULL (default) draws the top `n_terms` by pvalue. NOT mutually exclusive with `n_terms`: explicit terms always win. |
| `n_terms` | `10` | Top-N cutoff by pvalue when `terms` is NULL. |
| `x_metric` | `c("fold", "log10p")` | `"fold"` (fold enrichment; falls back to -log10 p when the source has none) or `"log10p"` (-log10 pvalue). |
| `color_by` | `c("pvalue", "padj")` | `"pvalue"` or `"padj"` for the colour gradient. The gradient maps on the log10 scale and the colourbar is labelled with the actual values in scientific notation (1e-08, 1e-06, ...), matching the order-of-magnitude spread of enrichment p-values. |
| `label_wrap` | `38` | Wrap term labels at this many characters. |
| `title` | `NULL` | Passed to the plot title. |
| `colors` | `"viridis"` | Palette name (viridis/mako/...) or explicit colour vector for the value gradient. |
| `theme` | `"bw"` | Theme name resolved by [resolve_theme_choice()] (default `"bw"` = framed panels). |

### Return value

ggplot figure with `width`/`height` attributes.

### Use and limits

Accepts the documented enrichment result schemas. Set x_metric and color_by according to the table; an empty selected term set has no meaningful figure.

Direct checks in this function (literal message parts; values may be appended):

- Error: no terms to draw

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
plot_enrich_lollipop(feature_enrichment)
```

## plot_genome_track

Plot modification track for a genomic region

Source: [R/pl-qc.R](../../R/pl-qc.R#L1102) · R help: `?plot_genome_track` · [Rd source](../../man/plot_genome_track.Rd)

```r
plot_genome_track(
  mod_data,
  chrom,
  start = NULL,
  end = NULL,
  bin_width = 200,
  smooth_method = c("loess", "none"),
  smooth_span = 0.1,
  sample_labels = NULL,
  sample_colors = NULL,
  sample_alpha = 1,
  theme = "classic",
  RNA_mode = FALSE,
  ...
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `mod_data` | `required` | data.frame from read_mod_bam(); with several samples (combine_mod_data()) each sample draws its own smoothed track |
| `chrom` | `required` | Chromosome to plot |
| `start` | `NULL` | Start position |
| `end` | `NULL` | End position |
| `bin_width` | `200` | Bin width for aggregation (default: 200bp) |
| `smooth_method` | `c("loess", "none")` | Smoothing method: "loess" or "none" |
| `smooth_span` | `0.1` | Span for loess smoothing (default: 0.1) |
| `sample_labels` | `NULL` | Sample display names, replacing the `sample` factor levels in the legend: a named vector maps by level (partial renames safe), an unnamed vector must cover every sample in order |
| `sample_colors` | `NULL` | Named colour vector for the `sample` levels (default: `palette_colors("Set1", n)`; matched against the RENAMED levels when `sample_labels` is given); single-sample data keeps the mod colours |
| `sample_alpha` | `1` | Overall layer opacity in [0, 1] (default 1 = opaque); every layer multiplies its designed default by it. |
| `theme` | `"classic"` | Theme name: classic (default, framed), bw, minimal, gray, dark, light, void, nanopre, track, chrom |
| `RNA_mode` | `FALSE` | If TRUE, DNA-ambiguous mod names (`6mA`/`5mC`) display under their RNA names (`m6A`/`m5C`); unambiguous names are unchanged |
| `...` | `forwarded arguments` | Deprecated RNA-family spellings (`rna_mode` etc.) still arrive here and redirect to the capitalised name with a warning; anything else is reported as an unknown argument. |

### Return value

A ggplot object

### Use and limits

Plots a binned genomic profile for one chromosome; it does not fetch a new BAM region or restore missing calls.

Direct checks in this function (literal message parts; values may be appended):

- Error: No data for chromosome:
- Error: No data in specified region
- Error: No modification calls with known mod names in region
- Warning: ` ... ` is deprecated; use ` ... `.
- Warning: Ignoring unknown plot_genome_track argument(s):
- Warning: plot_genome_track(): dropped ... call(s) with unregistered mod names

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
plot_genome_track(md5, "chr17", start = 31278000, end = 31338000,
                  smooth_method = "none")
```

## plot_haplotype

Compares methylation fractions between two haplotypes (e.g. maternal vs paternal) across
genomic intervals. Each point is one interval; the diagonal marks no allele-specific
methylation (ASM). Intervals with large differences are highlighted as candidate ASM
sites.

Source: [R/pl-haplotype.R](../../R/pl-haplotype.R#L27) · R help: `?plot_haplotype` · [Rd source](../../man/plot_haplotype.Rd)

```r
plot_haplotype(
  segmeth_a,
  segmeth_b,
  label_a = "Haplotype 1",
  label_b = "Haplotype 2",
  mod = NULL,
  min_calls = 10,
  highlight_asm = TRUE,
  asm_threshold = 0.3,
  palette = "Set1",
  alpha = 0.5,
  size = 1.5,
  width = 8,
  height = 7
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `segmeth_a` | `required` | data.frame from `run_segmeth()` for haplotype 1. |
| `segmeth_b` | `required` | data.frame from `run_segmeth()` for haplotype 2. |
| `label_a` | `"Haplotype 1"` | X-axis label for haplotype 1 (default: `"Haplotype 1"`). |
| `label_b` | `"Haplotype 2"` | Y-axis label for haplotype 2 (default: `"Haplotype 2"`). |
| `mod` | `NULL` | Mod type to compare. `NULL` uses first mod found in both. |
| `min_calls` | `10` | Minimum total calls per interval in both haplotypes. |
| `highlight_asm` | `TRUE` | Highlight intervals with \|diff\| > asm_threshold. |
| `asm_threshold` | `0.3` | Methylation difference threshold for ASM calling. |
| `palette` | `"Set1"` | Color palette name. |
| `alpha` | `0.5` | Point transparency. |
| `size` | `1.5` | Point size. |
| `width` | `8` | Plot width in inches. |
| `height` | `7` | Plot height in inches. |

### Return value

A ggplot object with attributes `width` and `height`.

### Use and limits

The duplicated demo tables exercise rendering only. Real allele-specific analysis needs separately obtained haplotype summaries; this function does not phase reads.

Direct checks in this function (literal message parts; values may be appended):

- Error: Empty segmeth_a data
- Error: Empty segmeth_b data
- Error: No common mod types between the two datasets
- Error: Mod ' ... ' not found in both datasets
- Error: Missing columns in segmeth_a:
- Error: Missing columns in segmeth_b:
- Error: No matching seg_ids between the two datasets
- Error: No intervals pass min_calls filter

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
plot_haplotype(segs, segs, label_a = "demo_A", label_b = "demo_B")
```

## plot_metagene

Plot global modification profile along reads

Source: [R/pl-qc.R](../../R/pl-qc.R#L1238) · R help: `?plot_metagene` · [Rd source](../../man/plot_metagene.Rd)

```r
plot_metagene(
  mod_data,
  n_bins = 50,
  sample_labels = NULL,
  sample_colors = NULL,
  sample_alpha = 1,
  theme = "classic",
  RNA_mode = FALSE,
  ...
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `mod_data` | `required` | data.frame from read_mod_bam() |
| `n_bins` | `50` | Number of relative position bins |
| `sample_labels` | `NULL` | Sample display names, replacing the `sample` factor levels in the legend: a named vector maps by level (partial renames safe), an unnamed vector must cover every sample in order |
| `sample_colors` | `NULL` | Named colour vector for the `sample` levels (combine_mod_data() input; matched against the RENAMED levels when `sample_labels` is given); single-sample data ignores it |
| `sample_alpha` | `1` | Overall layer opacity in [0, 1] (default 1 = opaque); scales the line/point/ribbon transparency |
| `theme` | `"classic"` | Theme name: classic (default, framed), bw, minimal, gray, dark, light, void, nanopre, track, chrom |
| `RNA_mode` | `FALSE` | If TRUE, DNA-ambiguous mod names (`6mA`/`5mC`) display under their RNA names (`m6A`/`m5C`); unambiguous names are unchanged |
| `...` | `forwarded arguments` | Deprecated RNA-family spellings (`rna_mode` etc.) still arrive here and redirect to the capitalised name with a warning; anything else is reported as an unknown argument. |

### Return value

A ggplot object

### Use and limits

Relative modification profile along reads; this differs from gene-body metagene analysis.

Direct checks in this function (literal message parts; values may be appended):

- Warning: ` ... ` is deprecated; use ` ... `.
- Warning: Ignoring unknown plot_metagene argument(s):

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
plot_metagene(md)
```

## plot_metagene_genes

Aggregates modification calls over gene bodies scaled to [0,1] with fixed-bp
upstream/downstream flanks, producing a meta-gene profile. Bin assignment runs in C
(`C_metagene_bins`); minus-strand genes are flipped so the 5' flank always sits left of
the body.

Source: [R/pl-metagene.R](../../R/pl-metagene.R#L29) · R help: `?plot_metagene_genes` · [Rd source](../../man/plot_metagene_genes.Rd)

```r
plot_metagene_genes(
  mod_data,
  genes,
  chrom = NULL,
  upstream = 2000,
  downstream = 2000,
  n_bins = 40,
  flank_bins = 20,
  mod = NULL,
  min_reads = 1,
  alpha = 0.2,
  linewidth = 0.8,
  colors = NULL,
  base_size = 10,
  width = 8,
  height = 4
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `mod_data` | `required` | data.frame as returned by [read_mod_bam()] / [read_rna_bam()] (needs chr, pos, call, mod_name, strand). |
| `genes` | `required` | Either a data.frame with columns chrom, start, end, strand (optional name), or the gene list returned by [load_gtf_genes()] (which carries no chromosome — supply `chrom` or a single-chromosome mod_data). |
| `chrom` | `NULL` | Chromosome of the genes when `genes` is a list. Default: the unique chr of `mod_data`. |
| `upstream` | `2000` | Flank sizes in bp (default 2000 each). |
| `downstream` | `2000` | Flank sizes in bp (default 2000 each). |
| `n_bins` | `40` | Gene-body bins (default 40). |
| `flank_bins` | `20` | Bins per flank (default 20). |
| `mod` | `NULL` | Modification type(s) to plot (NULL = all present). |
| `min_reads` | `1` | Minimum calls per bin to draw a fraction (default 1). |
| `alpha` | `0.2` | Ribbon transparency and line width. |
| `linewidth` | `0.8` | Ribbon transparency and line width. |
| `colors` | `NULL` | Optional named vector of mod colors. |
| `base_size` | `10` | Theme base size. |
| `width` | `8` | Saved-size attributes for [save_plot()]. |
| `height` | `4` | Saved-size attributes for [save_plot()]. |

### Return value

A ggplot with x in relative coordinates: upstream [-1,0), body [0,1], downstream (1,2];
breaks at the TSS/TES. Bins below `min_reads` carry NA fractions.

### Use and limits

Scales gene bodies with fixed-bp flanks and flips minus-strand genes. Limited locus extraction cannot describe genes/flanks outside its sampled window.

Direct checks in this function (literal message parts; values may be appended):

- Error: mod_data is missing column(s):
- Error: genes data.frame is missing column(s):
- Error: genes list carries no chromosome and mod_data spans ... chromosomes; pass chrom =
- Error: genes must be a data.frame or a list of gene entries
- Error: no genes on chromosome
- Error: no modification calls on chromosome
- Error: none of the requested mods found in mod_data

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
plot_metagene_genes(md5, genes, chrom = "chr17", mod = "5mC")
```

## plot_metagene_heatmap

Heatmap of per-gene methylation over scaled gene bodies with fixed-bp flanks: one tile
row per gene, columns following the same relative layout as `plot_metagene_genes`
(upstream [-1,0), body [0,1], downstream (1,2]), with an aggregate mean profile on top
and optional row clustering. Multiple samples draw side-by-side facets sharing one row
order (computed from the pooled counts).

Source: [R/pl-metagene-heatmap.R](../../R/pl-metagene-heatmap.R#L55) · R help: `?plot_metagene_heatmap` · [Rd source](../../man/plot_metagene_heatmap.Rd)

```r
plot_metagene_heatmap(
  mod_data,
  genes = NULL,
  gtf_file = NULL,
  chrom = NULL,
  upstream = 2000,
  downstream = 2000,
  n_bins = 40,
  flank_bins = 20,
  mod = NULL,
  min_reads = 1,
  cluster_rows = TRUE,
  max_rows = 2000L,
  show_mean_profile = TRUE,
  gene_label_max = 60L,
  palette = "Blues",
  na_color = "#F3F4F6",
  base_size = 10,
  width = 9,
  height = NULL
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `mod_data` | `required` | Per-call modification data in one of three forms: a data.frame as returned by `read_mod_bam()` (needs chr, pos, call, mod_name; an optional `sample` column splits samples), a named list of such data.frames (names = sample labels), or a named character vector of `.modcalls` directory paths (read via `read_modcalls` over the gene span). |
| `genes` | `NULL` | Gene set: a data.frame (chrom, start, end, strand, optional gene_name), a gene list from `load_gtf_genes` (supply `chrom`) or `annotate_regions`-style entries (which carry `$chrom`), or NULL with `gtf_file` to collect genes over the `mod_data` chrom span. |
| `gtf_file` | `NULL` | GTF path used when `genes = NULL`. |
| `chrom` | `NULL` | Chromosome to plot (default: the unique chr of the data). |
| `upstream` | `2000` | Flank sizes in bp. |
| `downstream` | `2000` | Flank sizes in bp. |
| `n_bins` | `40` | Gene-body bins and bins per flank. |
| `flank_bins` | `20` | Gene-body bins and bins per flank. |
| `mod` | `NULL` | Single modification type to plot (NULL = first found). |
| `min_reads` | `1` | Minimum calls per gene x bin for a fraction tile (NA otherwise). |
| `cluster_rows` | `TRUE` | Order rows by hierarchical clustering of the pooled fractions (complete rows only; NA rows follow in genomic order). |
| `max_rows` | `2000L` | Row cap — `stats::dist()` is O(n^2); above the cap genes are truncated in genomic order with a warning. For >1000 genes prefer PNG output over PDF. |
| `show_mean_profile` | `TRUE` | Draw the aggregate profile panel on top. |
| `gene_label_max` | `60L` | Show gene names on the rows up to this many rows. |
| `palette` | `"Blues"` | Fill gradient palette name and NA tile colour. |
| `na_color` | `"#F3F4F6"` | Fill gradient palette name and NA tile colour. |
| `base_size` | `10` | Theme base size. |
| `width` | `9` | Saved-size attributes for `save_plot()`. |
| `height` | `NULL` | Saved-size attributes for `save_plot()`. |

### Return value

A patchwork composite (mean profile over heatmap, facets per sample) with width/height
attributes.

### Use and limits

Each row is a gene. max_rows limits quadratic clustering memory; NA tiles represent insufficient evidence, not zero modification.

Direct checks in this function (literal message parts; values may be appended):

- Error: mod_data spans ... chromosomes; pass chrom =
- Error: no genes on chromosome
- Error: no modification calls on chromosome
- Error: no calls of mod ' ... ' on chromosome
- Warning: metagene heatmap: ... genes exceed max_rows = ... ; keeping the first ... in genomic order

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
plot_metagene_heatmap(md5, genes = genes, chrom = "chr17", mod = "5mC",
                      cluster_rows = FALSE)
```

## plot_meth_heatmap

Renders a heatmap of per-interval methylation fractions. Rows are intervals ordered by
genomic position (or clustered), columns are samples, and fill intensity represents
methylation level. Reveals block-level methylation patterns across conditions.

Source: [R/pl-heatmap.R](../../R/pl-heatmap.R#L24) · R help: `?plot_meth_heatmap` · [Rd source](../../man/plot_meth_heatmap.Rd)

```r
plot_meth_heatmap(
  segmeth_data,
  samples = NULL,
  mods = NULL,
  min_calls = 10,
  cluster_samples = FALSE,
  cluster_intervals = FALSE,
  palette = "Blues",
  na_color = "#F3F4F6",
  show_interval_labels = NULL,
  width = 10,
  height = NULL
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `segmeth_data` | `required` | data.frame from `run_segmeth()`. |
| `samples` | `NULL` | Sample filter. `NULL` for all. |
| `mods` | `NULL` | Mod filter. `NULL` uses the first detected. |
| `min_calls` | `10` | Minimum total calls per interval-sample pair. |
| `cluster_samples` | `FALSE` | Cluster columns hierarchically. |
| `cluster_intervals` | `FALSE` | Cluster rows hierarchically (instead of genomic order). |
| `palette` | `"Blues"` | Color palette name (default: `"Blues"`). |
| `na_color` | `"#F3F4F6"` | Color for missing values. |
| `show_interval_labels` | `NULL` | Show interval name labels on y-axis. Auto if `NULL`. |
| `width` | `10` | Plot width in inches. |
| `height` | `NULL` | Plot height in inches. Auto if `NULL`. |

### Return value

A ggplot object with attributes `width` and `height`.

### Use and limits

Rows are intervals, columns are samples; clustering depends on missingness and coverage filtering.

Direct checks in this function (literal message parts; values may be appended):

- Error: Empty segmeth data
- Error: No matching samples in data
- Error: Mod ' ... ' not found
- Error: No data passes filters

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
plot_meth_heatmap(segs, mods = "5mC")
```

## plot_meth_scatter

Plots methylation fractions of two samples against each other across genomic intervals.
Each point is one interval; the diagonal marks no difference. DMR intervals (when
`predict_dmr=TRUE` was used in `run_segmeth()`) draw larger and in the DMR colour,
dimming the null intervals behind them.

Source: [R/pl-scatter.R](../../R/pl-scatter.R#L43) · R help: `?plot_meth_scatter` · [Rd source](../../man/plot_meth_scatter.Rd)

```r
plot_meth_scatter(
  segmeth_data,
  exper,
  control,
  mod = NULL,
  highlight_dmr = TRUE,
  min_calls = 10,
  colors = NULL,
  dmr_color = NULL,
  dmr_label = NULL,
  alpha = 0.5,
  size = 1.5,
  show_density = FALSE,
  show_smooth = TRUE,
  density_color = "#94A3B8",
  density_alpha = 0.6,
  smooth_line_color = "#374151",
  smooth_line_alpha = 0.15,
  theme = "bw",
  width = 8,
  height = 7,
  ...
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `segmeth_data` | `required` | data.frame from `run_segmeth()`. |
| `exper` | `required` | Sample names; experimental first, control second (axis orientation follows: control on x, exper on y). |
| `control` | `required` | Sample names; experimental first, control second (axis orientation follows: control on x, exper on y). |
| `mod` | `NULL` | Mod type to compare. `NULL` uses the first detected. |
| `highlight_dmr` | `TRUE` | Colour/size points by DMR status (requires `_dmr` columns). |
| `min_calls` | `10` | Minimum total calls per interval in both samples. |
| `colors` | `NULL` | Palette name or explicit colour for the (non-DMR) points; hex vectors are accepted directly. |
| `dmr_color` | `NULL` | Colour for DMR points; NULL derives from `colors`. |
| `dmr_label` | `NULL` | Character vector of `seg_id`/`seg_name` values to label with arrowed text (ggrepel when available); NULL draws none. |
| `alpha` | `0.5` | Point transparency. |
| `size` | `1.5` | Point size. |
| `show_density` | `FALSE` | Add top/right marginal density panels. |
| `show_smooth` | `TRUE` | Add a loess smooth line to the scatter. |
| `density_color` | `"#94A3B8"` | Marginal density fill. |
| `density_alpha` | `0.6` | Marginal density fill. |
| `smooth_line_color` | `"#374151"` | Smooth line / ribbon styling. |
| `smooth_line_alpha` | `0.15` | Smooth line / ribbon styling. |
| `theme` | `"bw"` | Theme name resolved by [resolve_theme_choice()] (default `"bw"` = framed panels). |
| `width` | `8` | Plot width in inches. |
| `height` | `7` | Plot height in inches. |
| `...` | `forwarded arguments` | Unused; unknown arguments warn so stale calls surface. |

### Return value

A ggplot object (a patchwork when `show_density=TRUE`) with attributes `width` and
`height`.

### Use and limits

Control on x, exper on y (arguments still take exper first). colors accepts a palette name or hex vector; dmr_label tags seg_id/seg_name values with repelled labels. show_density composes top/right marginal density panels through patchwork.

Direct checks in this function (literal message parts; values may be appended):

- Error: Empty segmeth data
- Error: Sample ' ... ' not found. Available:
- Error: exper and control must be different
- Error: Mod ' ... ' not found. Available:
- Error: Missing columns:
- Error: No intervals pass min_calls filter
- Warning: unknown plot_meth_scatter argument(s) ignored:
- Warning: dmr_label matched no seg_id/seg_name in the plotted data

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
plot_meth_scatter(segs, exper = "sample1", control = "sample2", show_density = TRUE)
```

## plot_mod_composition

One ring/solid disc per sample over the `calls_show` call classes. Segments carry their
percentage at two decimals (1.86 segments keep an exact share instead of vanishing into a
rounded 0 Labels sit inside the segment where they fit (fraction >= `label_min`) and
outside the rim with a leader line otherwise - never dropped.

Source: [R/pl-qc.R](../../R/pl-qc.R#L759) · R help: `?plot_mod_composition` · [Rd source](../../man/plot_mod_composition.Rd)

```r
plot_mod_composition(
  mod_data,
  calls_show = "modified",
  chart_type = c("donut", "pie"),
  sample_labels = NULL,
  mod_colors = NULL,
  sample_alpha = 1,
  label_min = 0.05,
  RNA_mode = FALSE,
  ...
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `mod_data` | `required` | data.frame from read_mod_bam(); with several samples (combine_mod_data() or a multi-path read) one ring/solid disc per sample is faceted |
| `calls_show` | `"modified"` | Which `call` classes to include: "modified" (default - the historical per-mod donut), "all" (every class present, ambiguous only when the reader kept it) or an explicit subset such as c("modified", "canonical"). Requesting a class the reader dropped warns (ambiguous needs `read_mod_bam(keep_ambiguous = TRUE)`); when a single class fills the whole disc the legend title names it, "Modification (modified)" |
| `chart_type` | `c("donut", "pie")` | "donut" (default, ring with a hollow centre) or "pie" (solid disc) |
| `sample_labels` | `NULL` | Sample display names, replacing the `sample` factor levels in the facet strips: a named vector maps by level (partial renames safe), an unnamed vector must cover every sample in order |
| `mod_colors` | `NULL` | Optional named colour vector overriding the mod palette (names = mod names, e.g. `c("5mC" = "#ff7f0e")`); also fixes the segment stacking order to the named order; mods without an entry fall back to grey #999999 |
| `sample_alpha` | `1` | Segment opacity in [0, 1] (default 1 = opaque) |
| `label_min` | `0.05` | Inside-label floor as a segment fraction (default 0.05); thinner segments move their percentage label outside the rim |
| `RNA_mode` | `FALSE` | If TRUE, display shared DNA mod names with RNA naming (6mA as m6A, 5mC as m5C); unambiguous names are unchanged. |
| `...` | `forwarded arguments` | Deprecated RNA-family spellings (`rna_mode` etc.) still arrive here and redirect to the capitalised name with a warning; anything else is reported as an unknown argument. |

### Return value

A ggplot object

### Use and limits

Call composition by modification/class, with one ring per sample. This is not the fraction of all sequenced bases that are modified.

Direct checks in this function (literal message parts; values may be appended):

- Error: label_min must be a single number in [0, 1]
- Warning: ` ... ` is deprecated; use ` ... `.
- Warning: Ignoring unknown plot_mod_composition argument(s):

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
plot_mod_composition(md_all)
```

## plot_mod_density

Smooth probability-bin percentages, using a Gaussian smoother with a bandwidth of one bin
followed by shape-preserving cubic interpolation. The y axis is the approximate
percentage of calls per `prob_binwidth` (default 0.02), rather than probability density.
Smoothing preserves the total binned percentage within each sample/modification, stays
nonnegative, and is restricted to [0, 1]. Peaks may be lower than the raw bin counts.

Source: [R/pl-qc.R](../../R/pl-qc.R#L601) · R help: `?plot_mod_density` · [Rd source](../../man/plot_mod_density.Rd)

```r
plot_mod_density(
  mod_data,
  separate = TRUE,
  sample_labels = NULL,
  sample_colors = NULL,
  sample_alpha = 1,
  prob_binwidth = 0.02,
  meth_thresh = 0.8,
  can_thresh = 0.8,
  theme = "classic",
  RNA_mode = FALSE,
  ...
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `mod_data` | `required` | data.frame from read_mod_bam(); with several samples (combine_mod_data()) each sample draws its own curve, coloured by `sample_colors` (facet columns stay per-modification) |
| `separate` | `TRUE` | If TRUE, use separate facets per modification type |
| `sample_labels` | `NULL` | Sample display names, replacing the `sample` factor levels in the legend/strips: a named vector maps by level (partial renames safe), an unnamed vector must cover every sample in order |
| `sample_colors` | `NULL` | Named colour vector for the `sample` levels (default: `palette_colors("Set1", n)`; matched against the RENAMED levels when `sample_labels` is given); single-sample data keeps the mod colours |
| `sample_alpha` | `1` | Overall layer opacity in [0, 1] (default 1 = opaque); scales the area fill's built-in 0.3 shading, the outline stays opaque |
| `prob_binwidth` | `0.02` | Probability bin width for the percentage histogram (default: 0.02, i.e. 50 bins over [0, 1]) |
| `meth_thresh` | `0.8` | Modified base probability threshold used when the data was read (default: 0.8, matching read_mod_bam()); marks the modified cutoff with a dashed line |
| `can_thresh` | `0.8` | Canonical base probability threshold used when the data was read (default: 0.8, matching read_mod_bam()); marks the canonical cutoff at `1 - can_thresh` with a dashed line |
| `theme` | `"classic"` | Theme name: classic (default, framed), bw, minimal, gray, dark, light, void, nanopre, track, chrom |
| `RNA_mode` | `FALSE` | If TRUE, DNA-ambiguous mod names (`6mA`/`5mC`) display under their RNA names (`m6A`/`m5C`); unambiguous names are unchanged |
| `...` | `forwarded arguments` | Deprecated RNA-family spellings (`rna_mode` etc.) still arrive here and redirect to the capitalised name with a warning; anything else is reported as an unknown argument. |

### Return value

A ggplot object

### Use and limits

Retain ambiguous calls when inspecting the full probability distribution. Calls discarded during reading cannot reappear in the density.

Direct checks in this function (literal message parts; values may be appended):

- Warning: ` ... ` is deprecated; use ` ... `.
- Warning: Ignoring unknown plot_mod_density argument(s):

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
plot_mod_density(md_all)
```

## plot_mod_frequency

By default the bars count modified calls only (the historical per-mod figure). With
several call classes selected via `calls_show`, each chromosome gets one side-by-side bar
per class (red = modified, blue = canonical, grey = ambiguous) and per-sample data facets
one panel per sample.

Source: [R/pl-qc.R](../../R/pl-qc.R#L455) · R help: `?plot_mod_frequency` · [Rd source](../../man/plot_mod_frequency.Rd)

```r
plot_mod_frequency(
  mod_data,
  calls_show = "modified",
  top_n = NULL,
  group_by = c("chrom", "region"),
  regions = NULL,
  sample = c("dodge", "stack", "facet", NULL),
  sample_labels = NULL,
  sample_colors = NULL,
  sample_alpha = 1,
  theme = "classic",
  RNA_mode = FALSE,
  ...
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `mod_data` | `required` | data.frame from read_mod_bam(); with several samples (combine_mod_data()) bars are dodged per sample, or stacked per sample when `sample_position = "fill"`-style comparison is preferred |
| `calls_show` | `"modified"` | Which `call` classes to count: "modified" (default - the historical per-mod figure), "all" (every class present, ambiguous included only when the reader kept it), or an explicit subset such as c("modified", "canonical") / "ambiguous". Requesting a class the reader dropped warns (ambiguous needs `read_mod_bam(keep_ambiguous = TRUE)`); selecting exactly one keeps the per-mod figure, two or more switch to per-class dodged bars |
| `top_n` | `NULL` | Number of top chromosomes (or regions under `group_by = "region"`) to show |
| `group_by` | `c("chrom", "region")` | What the x axis groups: `"chrom"` (default - one bar group per chromosome) or `"region"` (one bar group per named genomic region; the only way two regions on the same chromosome stay comparable, a chromosome merge silently pools them) |
| `regions` | `NULL` | Named region strings used when `group_by = "region"`, e.g. `c(gapdh = "chr7:73600000-73760000", tubulin = "chr12:53000000-53200000")`; labels may also come from a `region` column already present in `mod_data` (then `regions` stays NULL). Calls outside every region are dropped with a warning |
| `sample` | `c("dodge", "stack", "facet", NULL)` | When the data carries multiple samples (`sample` column): `"dodge"` groups bars side by side, `"stack"` stacks them, `"facet"` facets one panel per sample, `NULL` (single-sample data) ignores it |
| `sample_labels` | `NULL` | Sample display names, replacing the `sample` factor levels in the legend/strips: a named vector maps by level (partial renames safe), an unnamed vector must cover every sample in order |
| `sample_colors` | `NULL` | Named colour vector for the `sample` levels (default: `palette_colors("Set1", n)`; matched against the RENAMED levels when `sample_labels` is given); single-sample data ignores it |
| `sample_alpha` | `1` | Overall layer opacity in [0, 1] (default 1 = opaque); shared by every QC plot |
| `theme` | `"classic"` | Theme name: classic (default, framed), bw, minimal, gray, dark, light, void, nanopre, track, chrom |
| `RNA_mode` | `FALSE` | If TRUE, DNA-ambiguous mod names (`6mA`/`5mC`) display under their RNA names (`m6A`/`m5C`); unambiguous names are unchanged |
| `...` | `forwarded arguments` | Deprecated RNA-family spellings (`rna_mode` etc.) still arrive here and redirect to the capitalised name with a warning; anything else is reported as an unknown argument. |

### Return value

A ggplot object

### Use and limits

Counts requested call classes (modified by default) by chromosome or named region. It is not a per-site methylation-fraction curve.

Direct checks in this function (literal message parts; values may be appended):

- Warning: ` ... ` is deprecated; use ` ... `.
- Warning: Ignoring unknown plot_mod_frequency argument(s):
- Warning: dropped ... call(s) outside every region

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
plot_mod_frequency(md)
```

## plot_mod_landscape

Plot modification landscape across chromosomes

Source: [R/pl-qc.R](../../R/pl-qc.R#L980) · R help: `?plot_mod_landscape` · [Rd source](../../man/plot_mod_landscape.Rd)

```r
plot_mod_landscape(
  mod_data,
  bin_width = 1e+05,
  chroms = NULL,
  sample_labels = NULL,
  sample_colors = NULL,
  sample_alpha = 1,
  theme = "classic",
  RNA_mode = FALSE,
  ...
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `mod_data` | `required` | data.frame from read_mod_bam(); with several samples (combine_mod_data()) each sample draws its own line per panel |
| `bin_width` | `1e+05` | Bin width for position aggregation (default: 100kb) |
| `chroms` | `NULL` | Chromosomes to include (NULL = all) |
| `sample_labels` | `NULL` | Sample display names, replacing the `sample` factor levels in the legend: a named vector maps by level (partial renames safe), an unnamed vector must cover every sample in order |
| `sample_colors` | `NULL` | Named colour vector for the `sample` levels (default: `palette_colors("Set1", n)`; matched against the RENAMED levels when `sample_labels` is given); single-sample data keeps the mod colours |
| `sample_alpha` | `1` | Overall layer opacity in [0, 1] (default 1 = opaque); scales the line/point transparency |
| `theme` | `"classic"` | Theme name: classic (default, framed), bw, minimal, gray, dark, light, void, nanopre, track, chrom |
| `RNA_mode` | `FALSE` | If TRUE, DNA-ambiguous mod names (`6mA`/`5mC`) display under their RNA names (`m6A`/`m5C`); unambiguous names are unchanged |
| `...` | `forwarded arguments` | Deprecated RNA-family spellings (`rna_mode` etc.) still arrive here and redirect to the capitalised name with a warning; anything else is reported as an unknown argument. |

### Return value

A ggplot object

### Use and limits

Binned genomic call landscape; the magnitude depends on retained calls and sampling. Match bin_width and filters across samples.

Direct checks in this function (literal message parts; values may be appended):

- Warning: ` ... ` is deprecated; use ` ... `.
- Warning: Ignoring unknown plot_mod_landscape argument(s):

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
plot_mod_landscape(md)
```

## plot_scatter

Renamed for clarity: the function draws a methylation-vs-methylation scatter of two
samples. Old argument names (`sampleA`, `sampleB`, `palette`) redirect with a warning.

Source: [R/pl-scatter.R](../../R/pl-scatter.R#L250) · R help: `?plot_scatter` · [Rd source](../../man/plot_scatter.Rd)

```r
plot_scatter(...)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `...` | `forwarded arguments` | Arguments passed to [plot_meth_scatter()]. |

### Return value

Same contract as [plot_meth_scatter()].

### Use and limits

Deprecated alias for plot_meth_scatter(); old argument names (sampleA/sampleB/palette) redirect with a warning.

Direct checks in this function (literal message parts; values may be appended):

- Warning: plot_scatter() is deprecated; use plot_meth_scatter()

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
plot_scatter(segs, "sample1", "sample2")
```

## plot_scoredist

Density plot of per-read modification probabilities across samples, with vertical
threshold lines for modified/canonical classification.

Source: [R/pl-scoredist.R](../../R/pl-scoredist.R#L25) · R help: `?plot_scoredist` · [Rd source](../../man/plot_scoredist.Rd)

```r
plot_scoredist(
  bam_paths,
  mods = NULL,
  meth_thresh = 0.8,
  can_thresh = 0.8,
  n_sample = 1e+05,
  labels = NULL,
  colors = NULL,
  palette = "tab10",
  xmin = NULL,
  xmax = NULL,
  width = 8,
  height = 5
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `bam_paths` | `required` | Character vector of BAM file paths |
| `mods` | `NULL` | Character vector of modification types to include (e.g., "5mC") |
| `meth_thresh` | `0.8` | Modified base probability threshold (default: 0.8) |
| `can_thresh` | `0.8` | Canonical base probability threshold (default: 0.8) |
| `n_sample` | `1e+05` | Maximum reads processed per BAM (forwarded to read_mod_bam(max_reads = ...)); it does not select a fixed number of calls. |
| `labels` | `NULL` | Sample labels (default: basename of BAM paths) |
| `colors` | `NULL` | Sample colors (default: automatic palette) |
| `palette` | `"tab10"` | Color palette name (default: "tab10") |
| `xmin` | `NULL` | Optional x-axis lower limit |
| `xmax` | `NULL` | Optional x-axis upper limit |
| `width` | `8` | Plot width in inches (default: 8) |
| `height` | `5` | Plot height in inches (default: 5) |

### Return value

A ggplot object with attributes `width` and `height`

### Use and limits

n_sample currently caps reads passed to read_mod_bam(max_reads=), not a uniformly drawn set of that many modification calls. There is no region argument.

Direct checks in this function (literal message parts; values may be appended):

- Error: No modification data found in any BAM
- Warning: No modification data found in:

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
plot_scoredist(bam, mods = "5mC", n_sample = 200)
```

## plot_segplot

Visualizes methylation fraction distributions across BED intervals from `run_segmeth()`
output.

Source: [R/pl-segplot.R](../../R/pl-segplot.R#L26) · R help: `?plot_segplot` · [Rd source](../../man/plot_segplot.Rd)

```r
plot_segplot(
  segmeth_data,
  type = c("strip", "violin", "ridge", "combined"),
  samples = NULL,
  mods = NULL,
  categories = NULL,
  labels = NULL,
  group_by_annotation = FALSE,
  palette = "tab10",
  min_calls = 10,
  min_reads = 1,
  y_label = "Methylation",
  width = NULL,
  height = 6
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `segmeth_data` | `required` | data.frame from run_segmeth() |
| `type` | `c("strip", "violin", "ridge", "combined")` | Plot type: "strip", "violin", or "ridge" |
| `samples` | `NULL` | Sample filter (NULL = all) |
| `mods` | `NULL` | Mod filter (NULL = all) |
| `categories` | `NULL` | Category (seg_name) filter (NULL = all) |
| `labels` | `NULL` | Sample display labels (character vector). Replaces sample names in the plot when provided. Must be same length as samples. |
| `group_by_annotation` | `FALSE` | Group by seg_name instead of sample |
| `palette` | `"tab10"` | Color palette name (default: "tab10") |
| `min_calls` | `10` | Min calls per site (default: 10) |
| `min_reads` | `1` | Min reads per site (default: 1) |
| `y_label` | `"Methylation"` | Y-axis label |
| `width` | `NULL` | Plot width in inches (auto if NULL) |
| `height` | `6` | Plot height in inches (default: 6) |

### Return value

A ggplot object

### Use and limits

Category names come from interval metadata unless overridden. Coverage filters can remove intervals; violin/ridge styles need enough observations.

Direct checks in this function (literal message parts; values may be appended):

- Error: Empty segmeth data
- Error: No data passes filters

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
plot_segplot(segs, type = "strip")
```

## plot_summary_composite

Produces two composite figures:

Source: [R/pl-qc.R](../../R/pl-qc.R#L1718) · R help: `?plot_summary_composite` · [Rd source](../../man/plot_summary_composite.Rd)

```r
plot_summary_composite(
  mod_data,
  type = c("composition", "genomic"),
  chrom = NULL,
  bin_width = 1e+05,
  sample_labels = NULL,
  sample_colors = NULL,
  sample_alpha = 1,
  mod_colors = NULL,
  chart_type = "donut",
  prob_binwidth = 0.02,
  theme = "classic",
  RNA_mode = FALSE,
  ...,
  output_dir = NULL
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `mod_data` | `required` | data.frame from read_mod_bam(); with several samples (combine_mod_data()) every panel switches to per-sample comparison |
| `type` | `c("composition", "genomic")` | "composition" (Figure 1) or "genomic" (Figure 2). |
| `chrom` | `NULL` | Chromosome for genome_track (auto-detected if NULL). |
| `bin_width` | `1e+05` | Bin width for landscape (default: 1e5). |
| `sample_labels` | `NULL` | Sample display names, replacing the `sample` factor levels in every panel's legend/strips: a named vector maps by level (partial renames safe), an unnamed vector must cover every sample in order |
| `sample_colors` | `NULL` | Named colour vector for the `sample` levels (default: `palette_colors("Set1", n)`; matched against the RENAMED levels when `sample_labels` is given). |
| `sample_alpha` | `1` | Overall layer opacity in [0, 1] (default 1 = opaque), passed to every panel. |
| `mod_colors` | `NULL` | Optional named colour vector for the composition donut (see [plot_mod_composition()]). |
| `chart_type` | `"donut"` | "donut" (default) or "pie" for the composition panel (see [plot_mod_composition()]). |
| `prob_binwidth` | `0.02` | Probability bin width passed to the density panel (default: 0.02, see [plot_mod_density()]). |
| `theme` | `"classic"` | Theme name passed to every panel: classic (default, framed), bw, minimal, gray, dark, light, void, nanopre, track, chrom |
| `RNA_mode` | `FALSE` | If TRUE, DNA-ambiguous mod names (`6mA`/`5mC`) display under their RNA names (`m6A`/`m5C`) in every panel. |
| `...` | `forwarded arguments` | Deprecated RNA-family spellings (`rna_mode` etc.) still arrive here and redirect to the capitalised name with a warning; anything else is reported as an unknown argument. |
| `output_dir` | `NULL` | Output directory for PDFs. If NULL, returns grob without saving. |

### Return value

A patchwork wrapped composition; also saves PDFs to `output_dir` if provided.

### Use and limits

Builds a multi-plot composition or genomic summary. Supplying output_dir also saves figure files; chart return types follow the composition wrapper.

Additional R help details:

**Figure 1 - Composition** (2x2 layout):

       1. Donut chart: modification type proportions

       2. Density plot: modification probability distributions (per-mod facet)

       3. Bar chart: co-occurrence of multiple mod types per read

       4. Line plot: metagene profile along reads (5'->3')

**Figure 2 - Genomic** (1x2 + full-width landscape):

       1. Genome track: modification frequency in a single region

       2. Landscape: per-chromosome modification density (faceted)

       3. Bar chart: per-chromosome modification site counts (full width bottom)

Direct checks in this function (literal message parts; values may be appended):

- Error: plot_summary_composite(): no positioned calls for chromosome " ... " -- cannot derive a genomic window
- Warning: ` ... ` is deprecated; use ` ... `.
- Warning: Ignoring unknown plot_summary_composite argument(s):

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
plot_summary_composite(md, type = "composition")
```
