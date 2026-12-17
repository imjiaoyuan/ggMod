# bigWig browser

`plot_bigwig()` renders aggregate signal: each bigWig becomes a horizontal
ribbon track with its own y-scale, with the gene track, BED peaks, chromatin
links, motif sites and the ideogram chromosome axis stacking around them. Use
it for ChIP/coverage/modification-signal tracks, or any interval + score data
that fits a browser view. Decoding is native (`bigwig.c`, direct binary parse,
rtracklayer is not used). Generated parameter tables:
[reference/browsers.md](reference/browsers.md#plot_bigwig); the curated tables
at the bottom of this page collect implementation caveats.

## Read the figure

Top to bottom: the ideogram strip (`chr_axis = "ideogram"`), one filled ribbon
per bigWig (`bw_order` sets top-to-bottom display order; each track prints its
y window as `[low-high]` text), one slim row per BED file, one arc row per
link file, one chevron row per motif file, and the gene panel last
(`gene_track_pos = "top"` moves it above the signals). One x position is the
same genomic base in every panel, and `y_scale = "fixed"` makes ribbon heights
comparable across tracks.

The examples use the GSE242515 H3K4me3 tracks from the repository's test data (`RS2`/`RS4`/`RS8`,
mm10, chr1 peaks) with the mm10 Ensembl GTF; other file names stand for your own
data.

Run from the repository root after `source("docs/example-data.R")` to define
these local paths and shared variables (see [curated test data](test-data.md)).
Generic `sample*.bam` and other unmatched filenames require your own data.

```r
p <- plot_bigwig(c("test/mouse/bigwig/GSE242515_H3K4me3.RS2.merged.ext150.bigWig",
                   "test/mouse/bigwig/GSE242515_H3K4me3.RS4.merged.ext150.bigWig"),
                 region = "chr8:85000000-86000000",
                 gtf_file = "test/mouse/gtf/mm10_ensembl_full.gtf.bgz.gz",
                 bw_labels = c("RS2", "RS4"))
```

![bigwig-basic](assets/bigwig-basic.webp)

`bw_ht = TRUE` switches every track to tile heatmaps; the two-colour gradient (`bw_ht_low`, `bw_ht_high`) is spaced at the signal quantiles (0/50%/90%/max), because ChIP/mod signal is so right-skewed that a linear ramp renders the whole background as the lowest colour:

```r
p <- plot_bigwig(mouse_bw, region = "chr8:85000000-86000000",
                 bw_ht = TRUE, bw_labels = c("RS2", "RS4"))
```

![bigwig-heatmap](assets/bigwig-heatmap.webp)

Signal is a filled `geom_ribbon` per track; the **only** fill scale is the manual track palette, and per-track background shading (`back_color`) is drawn before the ribbon so it cannot hijack that scale. `ylim` clamps every track to the same window; `y_scale = "fixed"` shares one scale across tracks. `plot_bigwig_grid()` tiles several regions/genes into a grid:

```r
p <- plot_bigwig_grid(genes = c("Itfg1"), gtf_file = "test/mouse/gtf/mm10_ensembl_full.gtf.bgz.gz",
                      bw_files = mouse_bw, bw_labels = c("RS2", "RS4"),
                      ncol = 1)
```

![bigwig-grid](assets/bigwig-grid.webp)

Modification-call bigWigs read the same way — one track per modification (a
modkit/dorado `mods.<mod>.bw` export), so an RNA sample's m6A/m5C/pseU signal
stacks as separate ribbons:

```r
p <- plot_bigwig(c("sample1.mods.m6A.bw", "sample1.mods.m5C.bw",
                   "sample1.mods.pseU.bw"),
                 region = "chr7:5553000-5560000",
                 bw_labels = c("m6A", "m5C", "pseU"))
```

![bigwig-rna](assets/bigwig-rna.webp)

BED peaks stack as slim per-file rows below the signal tracks, and link files (loops, peak-to-gene connections) draw one arc row per file. Links accept plain BED5, the score column is aliased to `value`, and when the colour column holds numbers the arcs map onto a signal gradient (`link_palette`, two colours = low/high) instead of static per-track colours. The shared `region` governs every panel: overlapping intervals and loop anchors are kept and clipped at the edges, so nothing spills and nothing overlapping is silently dropped:

```r
p <- plot_bigwig(mouse_bw, region = "chr1:4400000-4700000",
                 bw_labels = c("RS2", "RS4"),
                 bed_files = c("test/mouse/bed/GSE242515_H3K4me3_RS2_peaks.bed",
                               "test/mouse/bed/GSE242515_H3K4me3_RS4_peaks.bed"),
                 bed_labels = c("RS2 peaks", "RS4 peaks"),
                 link_files = "loops.bed5", link_labels = "Hi-C",
                 link_color_col = "value",
                 link_palette = c("#2166AC", "#B2182B"))
```

![bigwig-peaks](assets/bigwig-peaks.webp)

Directional motif sites (e.g. CTCF) render as one row of chevrons per file, with bound motifs pointing right (`+`) and reverse-strand motifs pointing left (`-`). The repository's fake CTCF table covers the Dazl locus; pass your own `chr/start/end/strand` table for real calls:

```r
p <- plot_bigwig(mouse_bw[1], region = "chr17:50277393-50295620",
                 bw_labels = "RS2", gtf_file = "test/mouse/gtf/mm10_ensembl_full.gtf.bgz.gz",
                 motif_files = "test/mouse/motif/DAZL_CTCF_motif.txt",
                 motif_labels = "CTCF (fake)", motif_height = 0.5)
```

![bigwig-motif](assets/bigwig-motif.webp)

When the view widens to a whole chromosome, a chromosome-level axis strip can top the stack so motif and signal tracks keep their cytogenetic context: `chr_axis = "ideogram"` draws the whole chromosome and shades its cytobands from a UCSC `cytoBand.txt.gz` passed as `cytoband_file` (`read_cytoband()` reads it; the file for your assembly is a few KB from `hgdownload.soe.ucsc.edu/goldenPath/<assembly>/database/`). The p and q arms render as two flat-ended blocks whose inner edges taper into inward-pointing centromere-red tips meeting tip-to-tip at the centromere, and italic p/q letters on the side opposite the Mb tick labels make the viewed window's arm readable at a glance; the window itself is marked by a red frame, kept at a minimum visible width so even a few-kb view stays a box on a 100+ Mb chromosome. The centromere comes from the assembly's own `acen` bands; a table without them (mm10) simply has none to place and renders as one flat band block. An ideogram without a cytoband file, or for a chromosome that has no bands (chrM), draws no strip and warns; grid mode ignores the axis entirely:

```r
p <- plot_bigwig(mouse_bw[1:2], region = "chr8:85000000-86000000",
                 bw_labels = c("RS2", "RS4"), gtf_file = "test/mouse/gtf/mm10_ensembl_full.gtf.bgz.gz",
                 chr_axis = "ideogram", cytoband_file = "test/mouse/cytoband/mm10.cytoBand.txt.gz")
```

![bigwig-chr-axis](assets/bigwig-chr-axis.webp)

An RNA-seq expression matrix can ride along beside the tracks (`ht_matrix`): rows line up with the signal tracks, one row per `bw_labels` entry, orientation detected from whichever dimension matches, values are optionally row z-scored (`ht_scale = "row"`, the default), clipped to `ht_color_range` on a `ht_color` gradient, and the panel sits left or right of the stack (`ht_pos`) with its rows aligned to the ribbons, not stretched over the gene model. `read_expr_matrix()` loads a plain tsv/csv (first column used as row names when it is non-numeric):

```r
expr <- read_expr_matrix("rnaseq.tsv")           # rows = samples, cols = genes
p <- plot_bigwig(mouse_bw, region = "chr8:85000000-86000000",
                 bw_labels = c("RS2", "RS4"),
                 ht_matrix = expr, ht_color = c("#2166AC", "#B2182B"),
                 ht_color_range = c(-2, 0, 2), ht_pos = "right")
```

### `plot_bigwig()` parameter reference

**Tracks and region**

| Argument | Default | Meaning / implementation |
|---|---|---|
| `bw_files` | (none) | bigWig paths, one track each |
| `region` | `NULL` | The window as a `"chr:start-end"` string (the old `chrom`/`start`/`end` triple is gone; positional string wins) |
| `gene` + `gtf_file` | `NULL` | Resolve region by gene name (`gtf_tag`); `upstream`/`downstream` extend it (ignored when a region is given) |
| `bw_labels`, `bw_colors` | basenames, Set1 | Track labels/fills |
| `bw_order` | `NULL` | Signal-track display order by label (top to bottom) |
| `binSize` | `NULL` | Aggregate to this bin width; `NULL` = finest zoom level |
| `bw_alpha` | `0.7` | Ribbon transparency |
| `ylim`, `y_scale` | `NULL`, `"free"` | Y-window clamp; `"fixed"` shares scale |
| `baseline_width` | `0.3` | y=0 baseline line width |

**Gene track / annotations**

| Argument | Default | Meaning / implementation |
|---|---|---|
| `gtf_file`, `gene_show` | `NULL` | Gene panel; gene-name filter |
| `show_gene_track`, `gene_track_pos` | `TRUE`, `"bottom"` | Panel on/off and position |
| `transcript_style`, `transcript_show`, `gene_biotype`, `exclude_genes` | as `plot_locus` | Same gene-model engine; `transcript_show` accepts `transcript_id` too (UCSC RefSeq GTFs carry no `transcript_name`); gene labels auto-fit the row height |
| `exon_height`, `exon_color`, `exon_color_by`, `exon_color_palette`, `intron_width`, `intron_color`, `intron_linetype`, `arrow_size`, `arrow_color`, `arrow_type`, `arrow_height_ratio`, `utr_height_ratio`, `gene_palette` | as `plot_locus` | Full gene-model styling; `exon_color = NULL` falls back to the `gene_palette` colours |
| `bed_files`, `bed_labels`, `bed_colors`, `bed_order`, `bed_height`, `bed_space`, `bed_label_colors` | `NULL`, basenames, `"black"`, `NULL`, `0.1`, `0.2`, `"black"` | BED peak tracks below the signals, one slim row per file; `bed_order` lists labels top-to-bottom and colours follow their track; rows sit in a black-framed panel aligned to the signal tracks with labels in the shared left gutter |
| `link_files`, `link_labels`, `link_colors`, `link_label_colors`, `link_color_col`, `link_palette`, `link_linewidth`, `link_linetype`, `link_arc_height`, `link_space`, `link_order`, `link_arc_orient` | `NULL`, `link1...`, Set1, `"black"`, `"value"`, green-orange, `0.5`, `"solid"`, `0.5`, `0.2`, `NULL`, `"down"` | Chromatin links: file path(s) / data.frame(s), one arc row per input; arcs are normalized half-ellipses with a fixed apex; `link_order` lists labels top-to-bottom and `link_arc_orient` = `"down"` (arch) or `"up"` (valley); a numeric `link_color_col` (BED5 score aliases to `value`) maps arcs onto the `link_palette` gradient |
| `motif_files`, `motif_labels`, `motif_colors`, `motif_label_colors`, `motif_strand_col`, `motif_height`, `motif_space` | `NULL`, basenames, grey40, `"black"`, `"strand"`, `0.5`, `0.2` | Directional motif tracks: `+` points right and `-` points left; with `motif_strand_col` set and both strands present each file splits into two rows (`+` above `-`, coloured by strand; a named `motif_colors = c("+"=…, "-"=…)` overrides the red/blue default); `motif_strand_col = NULL` keeps one single-colour row per file |
| `ht_matrix`, `ht_color`, `ht_color_range`, `ht_scale`, `ht_pos` | `NULL`, blue-red, `c(-2,0,2)`, `"row"`, `"right"` | Expression heatmap beside the tracks; rows align with `bw_labels`; `read_expr_matrix()` loads tsv/csv |
| `highlight_region`, `highlight_color`, `highlight_alpha` | `NULL`, `"#FFE066"`, `0.25` | Shaded intervals |

**Display**

| Argument | Default | Meaning / implementation |
|---|---|---|
| `bw_ht`, `bw_ht_low`, `bw_ht_high` | `FALSE`, `"#FFF7EC"`, `"#1A1A6B"` | Tile mode (diverges entirely from ribbon mode) |
| `chr_axis`, `cytoband_file`, `chr_ticklabels_pos` | `"default"`, `NULL`, `"below"` | Chromosome axis strip on top: `"ideogram"` (whole-chromosome cytoband shading, flat-ended p/q arm blocks with centromere tips meeting tip-to-tip, 4-6 Mb ticks, the viewed window in a red frame; needs UCSC cytoBand via `cytoband_file`, the centromere is drawn only when the table carries `acen` rows, so mm10 (no `acen`) renders as one flat band block with no centromere; `chr_ticklabels_pos` `"above"`/`"below"`/`"none"`). Ignored in grid mode |
| `back_color`, `back_alpha` | `FALSE`, `0.15` | Alternating per-track shading |
| `bw_label_pos` | `"strip"` | `"inside"` (in-track, positioned by `bw_label_pos_ratio`) or `"none"`; `bw_label_colors` colours labels (per-track vectors supported) |
| `show_ylim`, `ylim_pos_ratio` | `TRUE`, `c(0.01, 0.8)` | Y-range text inside tracks |
| `x_label`, `x_label_pos`, `x_axis_pos`, `x_axis_angle`, `x_axis_breaks` | see signature | Axis chrome; `x_label_pos = "top"` promotes the label to a centred title |
| `grid` | `FALSE` | Panel grid lines |
| `bw_space`, `panel_ratio` | `0.5`, `NULL` | Track spacing (cm) and panel heights |
| `width`, `height`, `base_size`, `theme` | `10`, auto, `10`, `"classic"` | Figure chrome |
| `frame_xlim` | `NULL` | Shared drawn-frame window for composition; defaults to the region. Normally managed by `plot_multiomics()` |
| `regions`, `genes`, `ncol` | `NULL`, `NULL`, `1L` | Grid regions or gene names and column count |
| `row_space`, `col_space`, `facet_yscale`, `region_colors` | `0.5`, `0.08`, `"free"`, `NULL` | Grid spacing, shared/free signal scales and per-region colours |

**Grid mode** (`plot_bigwig_grid()`): `regions` (strings or a data.frame with `chrom/start/end/name`) or `genes` + `gtf_file`, `ncol`, `facet_yscale`, `row_space`/`col_space`, per-region `region_colors`; all other arguments pass through to `plot_bigwig()`.

Standalone annotation drawers: `plot_bed()` (stacked BED tracks, per-file `bed_colors` as a palette name or colour vector, optional `region` window) and `plot_link()` (link arcs from a start/end data.frame or file):

```r
plot_bed("test/mouse/bed/GSE242515_H3K4me3_RS2_peaks.bed", region = "chr1:4400000-4700000",
         bed_colors = "tab10")
plot_link(data.frame(start = c(4410000, 4490000, 4580000),
                     end   = c(4490000, 4580000, 4660000)),
          region = "chr1:4400000-4700000", link_arc_height = 0.6)
```

![bed-track](assets/bed-track.webp)

![link-arcs](assets/link-arcs.webp)

`.return_panels` is an internal composition hook; use `plot_multiomics()` for shared-frame signal/read figures.
