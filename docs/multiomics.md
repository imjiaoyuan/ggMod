# MultiOmics browser

`plot_multiomics()` stacks two engines into one aligned figure: the bigWig signal
browser on top and the per-read locus figure below, over one shared genomic window.
Use it when per-read methylation needs its aggregate context in the same view —
ChIP-seq or coverage tracks above the reads, peak BEDs, chromatin links or motif
sites between them, and the ideogram strip above everything. Each block keeps its
own function as the single source of truth for data handling and styling; the
composer fixes only what must be shared: the window, the gene model, the
chromosome axis and the highlights. Full signature and parameter tables:
[reference/browsers.md](reference/browsers.md#plot_multiomics).

## How the figure is assembled

Panel order, top to bottom: ideogram chromosome strip (`chr_axis = "ideogram"`,
the default), bigWig signal, BED/link/motif tracks, the gene panel, then the
locus bands (variant strip, reads, mod link, raw probability, smoothed
frequency, coverage). The bigWig block keeps `plot_bigwig()`'s default layout,
so its gene panel sits at the bottom of the block, directly above the locus
bands. The two
blocks are assembled as a single-level patchwork — every band enters one
`wrap_plots()` call carrying the same coordinate window — so panel columns
coincide exactly and a highlight rectangle lands at the same x position in the
signal and in the reads.

Read the figure column by column: one x position is the same genomic base in
every band. The left gutter is one shared label column — right-aligned track
names for the signal block, right-aligned sample names beside the reads band
(compacted from the BAM file names by default; `bam_labels` overrides), while
the aggregate bands keep their numeric axis ladders. Rotated panel names
(Genes/Reads/...) are off by default in the composer; restore them with
`locus_args = list(gutter_labels = TRUE)`.

Either block runs alone. `bw_files = NULL` gives a locus figure with
composer-level chrome; `bam_files = NULL` gives a signal figure. With both
blocks drawn the bigWig block owns the gene models, so the locus Genes band is
skipped unless you pass `show_gene_panel = TRUE` through `locus_args`; a
locus-only figure always keeps its Genes band.

## Run with the curated local data

The curated dataset holds human BAMs and mouse bigWigs. Run them separately: a
two-block figure needs signal and reads from the same assembly and window.

Locus-only (human ONT, walkthrough window):

```r
source("docs/example-data.R")
p <- plot_multiomics(bam_files = bam, region = region, gtf_file = gtf,
                    chr_axis = "default", locus_args = list(mods = "5mC", max_reads = 80))
save_plot(p, "output/docs/multiomics-reads.pdf")
```

![MultiOmics with only the locus block on the curated ONT data](assets/multiomics-reads.webp)

Read it as a locus figure (see [locus plots](locus-plots.md#read-the-figure)):
filled marks are called 5mC, hollow marks canonical cytosine, and the bands
below the reads show the per-site frequency, raw probability and coverage on the
same x axis.

Signal-only (mouse H3K4me3):

```r
p <- plot_multiomics(bw_files = mouse_bw, region = "chr8:85000000-86000000",
                    gtf_file = mouse_gtf, chr_axis = "default",
                    bw_args = list(bw_labels = c("RS2", "RS4")))
save_plot(p, "output/docs/multiomics-signal.pdf")
```

![MultiOmics with only the signal block on the mouse bigWigs](assets/multiomics-signal.webp)

Filled ribbons carry the signal, one track per bigWig; peak BEDs, links and
motifs would attach as further panels (see [the bigWig
browser](bigwig-browser.md)).

## Combine matched signals and reads

With matched signal and reads (one assembly, one window) the figure adds the
signal block above the reads. The `sample.hg38.bw` below is user-supplied
signal on hg38, not a local fixture:

```r
source("docs/example-data.R")
p <- plot_multiomics(
  bw_files = "sample.hg38.bw", bam_files = bam, region = region, gtf_file = gtf,
  cytoband_file = "test/human/cytoband/hg38.cytoBand.txt.gz",
  bw_height_ratio = 1.5, x_axis = "bottom",
  highlight_region = "chr17:31300000-31310000",
  bw_args = list(bw_labels = "Signal", y_scale = "fixed", theme = "bw"),
  locus_args = list(mods = "5mC", max_reads = 80, raster_reads = TRUE,
                    theme = "classic")
)
save_plot(p, "output/docs/multiomics.pdf")
```

The highlight interval is shaded in both blocks, `bw_height_ratio` gives the
signal block more vertical room, and `raster_reads` keeps the PDF small when
many reads carry many calls.

## Parameter ownership

Common parameters are exposed directly on the composer; per-block settings go
through the passthrough lists.

| Parameters | Where to set them |
|---|---|
| `bw_files`, `bam_files`, `region`, `gtf_file` | Composer arguments |
| `chr_axis`, `cytoband_file`, `chr_ticklabels_pos`, `x_axis` | Composer arguments; one shared axis/ideogram |
| `highlight_region`, `highlight_color`, `highlight_alpha`, `width`, `height` | Composer arguments; shared by both blocks |
| `bw_height_ratio` | Composer argument multiplying signal block height |
| `bw_args` | Named list passed to `plot_bigwig()`, including signal labels/colors, `ylim`, `bed_files`/`link_files`/`motif_files` and `theme` |
| `locus_args` / `...` | Named locus settings, including `mods`, thresholds, panel toggles, `modcalls_dir`, `extract_files` and read styling |

Rules that bite:

- Themes are per block: `bw_args$theme` (signal, default `"bw"`) and
  `locus_args$theme` (reads, default `"classic"`). The deprecated top-level
  `theme =` seeds both blocks with a warning; `bigwig_args =` still works but
  warns as renamed.
- `locus_args` entries for browser-reserved parameters (`chr_axis`,
  `cytoband_file`, the `highlight_*` family, `width`) warn and the composer's
  value wins.
- Use the singular `highlight_region` on the composer; it forwards the
  appropriate spelling (`highlight_regions`) to the locus block.
- See `?plot_multiomics` for the complete signature and composition rules.

The result is a patchwork object with `width`/`height` attributes; save it with
`save_plot()`.

## CLI and WebUI

```sh
Rscript ggMod.R multiomics --bams test/human/ont_dorado/barcode13_dorado_2.1.2_5mC_5hmC_6mA_hg38_chr2_13_17_sort.bam chr17:31278000-31338000 --mods 5mC --max-reads 80 --chr-axis default --output output/docs/multiomics-cli.pdf
```

Add `--bw sample.hg38.bw` when a matching signal is available. `--bw-theme` and
`--theme` select the signal/read themes separately; flags conflicting with the
shared layout are filtered from the merged specification. The exact accepted
flags are listed by `Rscript ggMod.R multiomics --help` and summarized in the
[CLI reference](cli-reference.md#4b-multiomics-mode-integrated-bigwig--locus).

The WebUI MultiOmics tab drives the same composer and shows the generated R
call. Reinstall the package after changing its sources before testing the tab
(see [CLI, WebUI and development](cli-webui-dev.md)).
