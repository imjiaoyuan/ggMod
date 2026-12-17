# Interval, QC, metagene and layer plots

This page collects the figures outside the three visual workhorses: per-interval
distribution plots built on a `run_segmeth()` table, QC composites built on any
per-call frame, circular layouts, gene-body metagene profiles, and the
composable `layer_*()` API for figures `plot_locus()` cannot express. Inputs
come from [input data and readers](input-data.md); the DMR figures fed by the
same segmeth table are in [aggregation and statistics](analysis.md).

## Interval-based analysis plots

These plots consume a `run_segmeth()` data.frame (BAMs + interval BED). Run
[the local interval
walkthrough](test-data.md#interval-analysis-from-the-existing-bams) before the
examples below — it creates `output/docs/regions.bed` and `segs` with sample
labels `sample1`/`sample2` from ONT barcodes 13/14. Run from the repository
root after `source("docs/example-data.R")` to define the local paths (see
[curated test data](test-data.md)); generic `sample*.bam` and other unmatched
filenames require your own data.

```r
segs <- run_segmeth(c(ont_b13, ont_b14), "output/docs/regions.bed",
                    mods = "5mC", labels = c("sample1", "sample2"),
                    verbose = FALSE)
```

`plot_segplot()`, per-interval methylation by category; four geometry families
via `type =`. Read it as the distribution of per-interval methylation: strip
shows the raw values, violin and ridge their shapes; combined tiles all three
into one patchwork figure.

```r
plot_segplot(segs, type = "strip")     # also "violin", "ridge", "combined"
```

![Per-interval methylation strip plot](assets/segplot-strip.webp)

![Per-interval methylation violin plot](assets/segplot-violin.webp)

![Per-interval methylation ridge plot](assets/segplot-ridge.webp)

![Combined segplot geometry](assets/segplot-combined.webp)

`categories` maps BED names to groups (else the name column is used);
`group_by_annotation = TRUE` facets by the fourth BED column;
`min_calls`/`min_reads` drop thin intervals.

`plot_meth_scatter()`, sample-vs-sample methylation scatter with DMR
highlight, marginal density panels and loess trend (`show_density`,
`show_smooth`; `exper` first/x, `control` second/y; `colors` takes a palette
name or hex vector, `dmr_color` recolours DMR points, `dmr_label` tags
specific `seg_id`/`seg_name` values, `theme` picks the frame). The diagonal is
agreement: points off it are the intervals that shifted, and labelled points
are the gated DMRs.

```r
plot_meth_scatter(segs, exper = "sample1", control = "sample2",
                  show_density = TRUE, dmr_label = c("cgi1", "cgi2"))
```

![Sample-vs-sample interval methylation scatter with DMR highlights](assets/scatter.webp)

`plot_meth_heatmap()`, samples × intervals tile matrix with optional
hierarchical clustering on either axis (`cluster_samples`,
`cluster_intervals`). Rows are intervals, columns samples, tile colour the
methylation fraction; a colour step between two columns is the DMR signal.

```r
plot_meth_heatmap(segs, cluster_intervals = TRUE)
```

![Samples by intervals methylation heatmap](assets/meth-heatmap.webp)

`plot_correlation()`, sample-sample correlation matrix (Pearson/Spearman) —
the global agreement check before trusting any single DMR:

```r
plot_correlation(segs, method = "pearson")
```

![Sample correlation heatmap](assets/correlation.webp)

`plot_haplotype()` (here `segs_a`/`segs_b` are user-supplied
haplotype-specific interval tables), allele-specific methylation scatter
between two haplotypes (or any two samples); `asm_threshold` flags ASM
candidate intervals:

```r
plot_haplotype(segs_a, segs_b, label_a = "sample1", label_b = "sample2")
```

![Allele-specific methylation scatter between two haplotypes](assets/haplotype.webp)

`plot_scoredist()`, the probability-score histogram per sample, the direct
visual check for threshold choice (reads a BAM directly, `n_sample` calls
sampled). Where the canonical and modified peaks sit tells you whether the
default 0.8/0.8 thresholds separate cleanly:

```r
plot_scoredist(c(ont_b13, ont_b14), labels = c("sample1", "sample2"))
```

![Per-sample modification probability score distributions](assets/scoredist.webp)

`plot_composite()`, transposable-element composite profile: matches motif
positions in a target reference (`teref_fasta`), maps reads, and smooths
modification over the aligned element bodies (GMM/`lenfrac` filter for
full-length elements):

```r
plot_composite("sample1.bam", "te_intervals.bed", "ref.fa", "te_consensus.fa",
               motif = "CG", mod = "5mC")
```

![Composite methylation profile over aligned transposable elements](assets/composite.webp)

## Circular layouts

`plot_circos()`, circular per-read layout for a whole region:

```r
plot_circos("test/human/ont_dorado/barcode13_dorado_2.1.2_5mC_5hmC_6mA_hg38_chr2_13_17_sort.bam",
            region = "chr17:31278000-31338000", mods = "5mC",
            bw_labels = "barcode13", gtf_file = "test/human/gtf/Homo_sapiens.GRCh38.97.chr.sorted.gtf.gz")
```

![Circular per-read methylation layout](assets/circos.webp)

When the data is aggregate signal rather than per-read calls,
`plot_circos_bigwig()` stacks one ring per bigWig inside a per-gene-coloured
annotation ring. The classic use case is strand-specific coverage over the
mitochondrial genome: pass the four strand bigwigs with forward tracks in blue
and reverse in red, and the first file becomes the outermost ring with bars
anchored at each ring's inner edge and growing outward (away from the centre)
while later files stack inward.

```r
plot_circos_bigwig(c("test/mouse/chrm/NC_forward.bigwig", "test/mouse/chrm/NC_reverse.bigwig",
                     "test/mouse/chrm/Treat1_forward.bigwig", "test/mouse/chrm/Treat1_reverse.bigwig"),
  region = "chrM:1-16299",
  bw_labels = c("NC fwd", "NC rev", "Treat1 fwd", "Treat1 rev"),
  bw_colors = c("#3B6FB6", "#D64550", "#3B6FB6", "#D64550"),
  gtf_file = "test/mouse/gtf/mm10_ensembl_full.gtf.bgz.gz")
```

![Strand-specific mitochondrial coverage rings](assets/circos-chrm.webp)

Read the rings as one lane per signal track: bar height is the binned score,
the `[low-high]` text quotes each ring's scaled window, and gene blocks fill
the annotation ring.

Track labels stack down the centre of the circle in the track colours by
default (`bw_label_pos = "center"`; the row pitch scales with the label size,
so a bigger `base_size` spaces the rows instead of letting them collide, and a
stack too deep for the disc shrinks the font down to a legibility floor);
`bw_label_pos = "radial"` moves them into each ring's own free channel at the
region start angle instead, `"none"` drops them, and `bw_label_colors`
decouples label colour from track colour.

Every label is drawn inside a channel that holds no graphics — the `ring_gap`
after its own ring, the `gene_ring_gap` for the outermost ring, the
`bed_ring_gap` for the BED label — so text never sits on a ring. A deep
channel stacks the range text under the label, a shallow one puts them side by
side, and a tighter one shrinks them; below 60 percent the label is parked
outside the stack instead, and the radial limit grows to hold it. Range text
quotes the ring's scaled window, so `ylim = c(0, 1)` reads `[0-1]` rather than
the data maximum the ring was scaled from.

Gene names stay horizontal and upright outside the ring, each docked at the
smallest radius where its whole text box clears the figure: horizontal text
near the 3 and 9 o'clock spokes is pushed outward by half its width (a leader
tick ties it back to the gene block, stopping short of the glyphs), while
labels near the top and bottom sit close to the ring.

Rings normalise to their own maximum so each fills its width, which makes
shape comparisons easy but hides absolute differences; `y_scale = "fixed"`
rescales every ring by the global maximum instead, and `ylim` caps or windows
scores before either (a length-1 value caps at `c(0, ylim)`, `c(0, 1)` is an
authoritative window). For smoother rings switch `ring_type` to `"line"`, and
when a track is finer than the plot needs, `binSize` re-aggregates it in
bases.

The geometry is fully exposed: `inner_radius` anchors the innermost ring,
`ring_width` is how far bars may grow outward from each ring's inner edge, and
`ring_gap` separates consecutive rings, so a dense stack can be spread with
`ring_gap = 0.8` without touching the data. `bw_order` lists ring labels in
display order (first = outermost), `show_ylim` (default TRUE) prints each
ring's visible y-range as `[low-high]`, and `back_color`/`back_alpha` shade
each signal ring's band (off by default): `back_color = TRUE` tints every ring
in its own track colour, a single colour tints them all, and a vector gives
one colour per ring (recycled in display order, or matched by name against
`bw_labels`), and `base_size` scales all text. A ring's geometry is set with
`ring_type`/`ring_alpha`/`ring_linewidth`, and the gene ring with
`gene_name`/`gene_ring_show`/`gene_ring_color`/`gene_ring_palette`. Gene fills
come from `gene_ring_palette` per gene (or a single `gene_ring_color`), genes
narrower than 1.5 percent of the region skip their labels to keep a 37-gene
mito genome readable, and UCSC `chrM` coordinates pick up Ensembl `MT` records
automatically. Region strings should use the true chromosome span, because
bigWig headers can over-declare mito lengths and a query running past the data
silently drops to coarser zoom bins.

Motif sites marked in a BED file get their own ring innermost, inside every
signal ring — how a Dam/GATC experiment reads at a glance: the amber ticks sit
under the signal and show where the enzyme could act.

```r
plot_circos_bigwig(c("test/mouse/chrm/Treat2_GATC_forward.bigwig", "test/mouse/chrm/Treat2_GATC_reverse.bigwig"),
  region = "chrM:1-16299",
  bw_labels = c("GATC fwd", "GATC rev"),
  gtf_file = "test/mouse/gtf/mm10_ensembl_full.gtf.bgz.gz",
  bed_files = "test/mouse/bed/mm10_chrM_GATC_locate.bed", bed_labels = "GATC")
```

`bed_files` takes one or more BED files; `bed_ring_width`/`bed_ring_gap` place
the ring relative to `inner_radius`, and `bed_ring_bg` (default light grey) is
the band the ticks sit on (`NULL` draws ticks only). `bed_colors` sets the
tick colour per file (default amber), and the `bed_labels` join the radial
label slot when `bw_label_pos = "radial"`; `bed_order` reorders lanes and
`bed_linewidth` sets the tick outline. Intervals narrower than 0.4 percent of
the region — every 3 bp `GATC` site on a 16 kb mito genome — are widened about
their midpoint to a visible tick, so single sites never drop below one pixel,
while wider intervals (peaks, callable regions) keep their true extent.
`show_bed = FALSE` suppresses the ring.

Directional motif sites on a linear axis (e.g. CTCF) are drawn by
`plot_motif()`: `+` points right, `-` points left, and by default the two
strands split into separate rows.

```r
plot_motif("test/mouse/motif/DAZL_CTCF_motif.txt", region = "chr17:50277393-50295620",
           motif_labels = "CTCF (fake)", motif_strand = "both",
           motif_colors = c("+" = "#E41A1C", "-" = "#377EB8"))
```

## QC plots

QC functions take the per-call data.frame from any reader and return plain
ggplot objects, so checks are assembled into composite figures with
`arrange_plots()` (a patchwork wrapper taking `ncol`/`nrow`/`design`/
`widths`/`heights`) rather than inspected one by one. The composition-side
checks: calls per chromosome (`plot_mod_frequency`), probability density per
mod (`plot_mod_density`), call-class composition (`plot_mod_composition`), mod
co-occurrence within reads (`plot_cooccurrence`):

```r
md <- read_mod_bam(bam, region = region, max_reads = 4000,
                   verbose = FALSE)

p1 <- plot_mod_frequency(md, top_n = 8)
p2 <- plot_mod_density(md)
p3 <- plot_mod_composition(md)
p4 <- plot_cooccurrence(md)
qc_comp <- arrange_plots(list(p1, p2, p3, p4), ncol = 2)
```

![QC composition composite: frequency, density, donut, co-occurrence](assets/qc-panel-composition.webp)

The density panel doubles as the threshold check: two well-separated peaks
mean the dual thresholds classify cleanly. The co-occurrence bars count
distinct reads per modification combination.

Every reader tags each call `modified`/`canonical` (`ambiguous` when read with
`keep_ambiguous = TRUE`). `plot_mod_frequency()` and `plot_mod_composition()`
count only `modified` calls by default (`calls_show = "modified"`); pass
`"all"` or an explicit vector to switch or split the counted classes. A single
class keeps the legacy figure and just changes what is counted; several
classes split it — the frequency bars dodge side by side per class (red
modified / blue canonical, sample comparison moves to per-sample facets), and
the composition donut segments into class × mod arcs. Requesting a class the
data lacks (ambiguous in a BAM read without `keep_ambiguous = TRUE`) warns and
drops it; unknown names stop; if nothing remains the function stops:

```r
plot_mod_frequency(md, calls_show = "all")                    # dodge modified vs canonical
plot_mod_frequency(md, calls_show = c("modified", "canonical"))
plot_mod_composition(md, calls_show = "all")                  # donut segmented by class

bam_amb <- read_mod_bam(bam, region = region, keep_ambiguous = TRUE)
plot_mod_frequency(bam_amb, calls_show = "ambiguous")          # needs keep_ambiguous
```

### Donut palette: `mod_colors`

`plot_mod_composition()` colours its arcs from the mod registry by default;
`mod_colors` overrides it with a **named** vector (names = mod names, order =
arc order). Mods without an entry fall back to grey `#999999`, so a partial
map highlights a few mods and mutes the rest:

```r
plot_mod_composition(md, mod_colors = c("5mC" = "#E69F00", "6mA" = "#E41A1C"))
plot_mod_composition(md, mod_colors = c("5mC" = "black"))   # others grey
```

The genomic-side checks: genome-wide fraction landscape (`plot_mod_landscape`,
`bin_width` bins), fraction along a region with a loess trend
(`plot_genome_track`), and calls along a normalized read axis (`plot_metagene`):

```r
g1 <- plot_mod_landscape(md, bin_width = 5000)
g2 <- plot_genome_track(md, "chr17", 31278000, 31338000)   # any window
g3 <- plot_metagene(md, n_bins = 50)
qc_gen <- arrange_plots(list(g1, g2, g3), ncol = 2)
```

![QC genomic composite: fraction landscape, region track and read-axis metagene](assets/qc-panel-genomic.webp)

`plot_summary_composite()` builds the same two composites in one call and
writes them as PDFs (`QC_composition.pdf`, `QC_genomic.pdf` in `output_dir`;
pass `chrom`/`bin_width` through for the genomic side;
`sample_alpha`/`mod_colors` flow through to the composition panels):

```r
plot_summary_composite(md, type = "composition", output_dir = "qc")
plot_summary_composite(md, type = "genomic",    output_dir = "qc")
```

### Opacity: `sample_alpha`

Every QC plot function takes `sample_alpha` (single number in [0, 1], default
1 = the historical look). Each layer multiplies its design opacity by the
knob, so relative shading within a figure is preserved while the whole figure
lightens — useful when several QC figures are stacked in a report or the
default fill is too heavy:

![QC composition summary composite](assets/qc-summary-composition.webp)

![QC genomic summary composite](assets/qc-summary-genomic.webp)

### Restrict QC to gene regions

QC statistics over whole-chromosome scans can be heavy on large BAMs; the
readers restrict the indexed scan to one or more gene-sized windows via
`region` (thousands separators tolerated), which caps memory where the QC
figures draw from. Empty `region` keeps the genome-wide behaviour:

```r
md <- read_mod_bam(c(NC = "nc.bam", Treat1 = "t1.bam", Treat2 = "t2.bam"),
                   region = "chr17:43,042,295-43,127,364",  # BRCA1
                   max_reads = 20000, verbose = FALSE)
plot_summary_composite(md, type = "genomic", bin_width = 1e3)
```

### Group the frequency bars by region instead of chromosome

The frequency figure groups by chromosome by default, which MERGES two regions
that sit on the same chromosome (two housekeeping genes on chr7 become one bar
and cannot be compared). `group_by = "region"` switches the x axis to named
genomic regions; labels come from the named `regions` vector or a `region`
column in the data. Calls outside every region are dropped with a warning:

```r
plot_mod_frequency(md, sample = "facet",
                   group_by = "region",
                   regions = c(gapdh    = "chr7:73,600,000-73,760,000",
                               tubulin  = "chr7:73,900,000-74,160,000",
                               actin    = "chr12:53,000,000-53,200,000"))
```

### RNA naming

Every QC plot function takes `RNA_mode = TRUE` to display the RNA-ambiguous
modifications under their RNA names (`m6A`/`m5C` instead of the DNA
`6mA`/`5mC`); `read_rna_bam()` output already carries the RNA names, but
frames read through `read_mod_bam()` need the flag to label RNA figures
correctly.

### Multi-sample QC and themes

`combine_mod_data()` stacks several per-call data.frames into one with a
`sample` factor column (named arguments name the samples; positional frames
become Sample1..SampleN). The BAM readers accept the vector directly too:
`read_mod_bam(c(NC = "nc.bam", Treat1 = "t1.bam", Treat2 = "t2.bam"))` returns
the same stacked frame (named paths name the samples; bare paths use the file
basename), so `combine_mod_data()` is only needed to merge frames from
different readers. Every QC plot function switches to per-sample comparison
when that column carries more than one level: frequency bars dodge/stack/facet
per sample, density overlays one density per sample, landscape/genome
track/metagene draw one coloured line per sample, and co-occurrence bars sit
side by side with per-sample fractions. Sample colours map BY NAME via
`sample_colors` (default `palette_colors("Set1", n)`), and every QC function
takes `theme = "classic"` (framed panels) with `bw`, `minimal`, `dark`,
`void`, … accepted as well:

```r
comb <- combine_mod_data(
  NC     = read_mod_bam("nc.bam",     max_reads = 4000, verbose = FALSE),
  Treat1 = read_mod_bam("t1.bam",     max_reads = 4000, verbose = FALSE),
  Treat2 = read_mod_bam("t2.bam",     max_reads = 4000, verbose = FALSE)
)

plot_mod_frequency(comb, sample = "facet")              # one panel per sample
plot_mod_density(comb)                                   # overlaid densities
plot_mod_landscape(comb, bin_width = 2e6)                # per-sample lines
plot_cooccurrence(comb)                                  # dodged per sample
plot_mod_density(comb, theme = "bw")                    # switch theme
plot_metagene(comb, sample_alpha = 0.6)                  # lighten every layer
```

Co-occurrence bars are labelled with the modification **combination** each
read carries (`5mC+6mA`, `5hmC+5mC`, …) on the x axis — the count is per
distinct read (a read with 60 5mC calls counts once), each bar reads `n (%)`
against that per-sample read total, and combinations beyond `max_sets`
(default 12, kept combinations are the most frequent) collapse into a
trailing `Other (N sets)` bar.

## Gene-body metagene

`plot_metagene_genes()` / `plot_metagene_heatmap()` aggregate calls over gene
bodies scaled to [0,1] with fixed-bp flanks; bin assignment runs in C
(`C_metagene_bins`), minus-strand genes are flipped so the 5' flank always
sits left. Bins below `min_reads` carry `NA` fractions. X is relative:
upstream [−1,0), body [0,1], downstream (1,2], with breaks at the TSS/TES.

```r
md <- read_mod_bam(bam, region = region, mods = "5mC", verbose = FALSE)
genes <- load_gtf_genes(gtf, "chr17", 31278000, 31338000)
p <- plot_metagene_genes(md, genes, chrom = "chr17", mod = "5mC")
```

![Mean per-gene methylation profile over the ONT chr17 walkthrough genes](assets/metagene-genes.webp)

`genes` is the `load_gtf_genes()` list or a data.frame with
`chrom/start/end/strand`; `upstream`/`downstream` (2000 bp each), `n_bins`
(40), `flank_bins` (20), `min_reads`, ribbon `alpha`/`linewidth`.

The per-gene heatmap companion keeps one tile row per gene instead of averaging
them all away: `plot_metagene_heatmap()` bins every gene separately in C
(`C_metagene_bins_matrix`, the per-gene sibling of the aggregating counter),
draws the pooled mean profile on top, and orders rows by hierarchical
clustering of the pooled fractions (NA rows follow in genomic order). Samples
arrive as a named list or a named vector of `.modcalls` directories and render
as side-by-side facets sharing one row order.

```r
p <- plot_metagene_heatmap(md, genes = genes, chrom = "chr17", mod = "5mC")
# User-data template: two independently extracted samples
p <- plot_metagene_heatmap(c(NC = "NC.modcalls", Treat = "Treat.modcalls"),
                           gtf_file = "genes.gtf.gz", chrom = "chr8",
                           mod = "5mC", cluster_rows = TRUE, max_rows = 2000L)
```

![Per-gene gene-body methylation heatmap](assets/metagene-heatmap.webp)

Rows cap at `max_rows` (2000) before clustering because `dist()` is O(n²); for
more than ~1000 genes prefer a PNG output over PDF. Gene names label the rows
up to `gene_label_max` (60). The CLI mode wraps it over `.modcalls`
directories:

```bash
Rscript ggMod.R metagene NC.modcalls,Treat.modcalls --gtf genes.gtf.gz \
  --chrom chr8 --mods 5mC --output metagene.pdf
```

## Composable layer API

`plot_locus()` is a fixed layout; the layer API builds custom figures.
`custom_mod_plot(mod_data, chrom, start, end)` returns a bare ggplot with read
segments and mod marks already drawn, then you add layers with `+`:

```r
# md = read_mod_bam(..., region = "chr17:31278000-31338000")  (ONT walkthrough)
genes <- load_gtf_genes("test/human/gtf/Homo_sapiens.GRCh38.97.chr.sorted.gtf.gz",
                        "chr17", 31278000, 31338000)
p <- custom_mod_plot(md, "chr17", 31278000, 31338000) +
  layer_gene_model(genes, y_position = -2) +
  theme_nanopre()
```

![Custom figure: mod plot plus gene model layer](assets/layers-custom.webp)

| Layer | Data contract | Draws |
|---|---|---|
| `layer_read_segments(data)` | `prepare_per_read_data()$reads` (`id,start,end,ypos,yplot`) | read backbones |
| `layer_mod_marks(data)` | `prepare_per_read_data()$mods` (`read_id,pos,call,mod_name,probability,yplot`) | per-call marks; `color_by = "mod"/"sample"` |
| `layer_frequency_track(data)` | `create_frequency_data()` bins | raw frequency line |
| `layer_smoothed_frequency(smooth_data)` | `slide_window()` output | smoothed fraction line |
| `layer_smoothed_heatmap(smooth_data, y_base, y_top)` | smoothed per-sample grid | fraction heatmap |
| `layer_raw_probability(data)` | per-call frame with `probability` | probability tile gradient |
| `layer_coverage(coverage_data)` | `calculate_bam_coverage()` output | coverage bar |
| `layer_gene_model(gene_data)` | `load_gtf_genes()` list | Genome-browser gene model (same engine as `panel_genes`) |
| `layer_mod_link(link_data)` | `build_mod_space_link_data()` | genomic↔mod-space ticks |
| `layer_bed_annotations(bed_data)` | `read_bed_annotations()` | BED blocks in genomic coordinates |

`prepare_per_read_data(mod_data, chrom, start, end, max_reads)` runs the read
packing in one C call and returns `list(reads, mods, n_reads, n_rows)`;
`panel_reads()`, `panel_smooth()`, `panel_genes()`, `panel_coverage()`,
`panel_mod_link()`, `panel_raw_prob()` are the pre-built panels `plot_locus()`
itself uses, also composable. Themes: `theme_nanopre()`, `theme_track()`,
`theme_chrom()` (all via `theme_ggmod(type =)`); save with `save_plot(p,
file)` which reads the attached width/height attributes.

`panel_mod_freq()` builds the independent per-site frequency band.
`mod_frame_x()` maps site ranks onto the drawn frame for alignment with
`panel_mod_link()`; custom compositions must apply that same map to every
panel below the bridge. `ggMod_cli()` is the programmatic CLI dispatcher;
prefer the R plotting/analysis functions when composing a script directly.
