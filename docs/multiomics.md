# Integrated MultiOmics browser

`plot_multiomics()` composes `plot_bigwig()` and `plot_locus()` over one genomic
window. Track order is ideogram, genes, signal, BED/link/motif, then locus read
and aggregate panels. Shared frame coordinates align the blocks; `x_axis`
selects a single top or bottom coordinate axis. Either block may run alone.

## Run with the curated local data

The curated dataset contains human BAMs and mouse bigWigs. Run them separately;
an integrated figure needs signal and reads from the same assembly and window.

```r
source("docs/example-data.R")
p <- plot_multiomics(bam_files = bam, region = region, gtf_file = gtf,
                    chr_axis = "default", locus_args = list(mods = "5mC", max_reads = 80))
save_plot(p, "output/docs/multiomics-reads.pdf")
```

![MultiOmics with only the locus block on the curated ONT data](assets/multiomics-reads.webp)

```r
p <- plot_multiomics(bw_files = mouse_bw, region = "chr8:85000000-86000000",
                    gtf_file = mouse_gtf, chr_axis = "default",
                    bw_args = list(bw_labels = c("RS2", "RS4")))
save_plot(p, "output/docs/multiomics-signal.pdf")
```

![MultiOmics with only the signal block on the mouse bigWigs](assets/multiomics-signal.webp)

## Combine matched signals and reads

The `sample.hg38.bw` below is user-supplied signal on hg38, not a local fixture.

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

## Parameter ownership

| Parameters | Where to set them |
|---|---|
| `bw_files`, `bam_files`, `region`, `gtf_file` | Composer arguments |
| `chr_axis`, `cytoband_file`, `chr_ticklabels_pos`, `x_axis` | Composer arguments; one shared axis/ideogram |
| `highlight_region`, `highlight_color`, `highlight_alpha`, `width`, `height` | Composer arguments; shared by both blocks |
| `bw_height_ratio` | Composer argument multiplying signal block height |
| `bw_args` | Named list passed to `plot_bigwig()`, including signal labels/colors and `theme` |
| `locus_args` / `...` | Named locus settings, including `modcalls_dir`, `extract_files`, thresholds, panel toggles and read styling |

Reserved browser parameters inside block lists warn and the composer's value
wins. Use the singular `highlight_region` on the composer; it forwards the
appropriate spelling to each block. Set themes explicitly in the block lists;
the deprecated top-level `theme` and `bigwig_args` aliases warn. See
`?plot_multiomics` for the complete signature and composition rules.

## CLI and WebUI

```sh
Rscript ggMod.R multiomics --bams test/human/ont_dorado/barcode13_dorado_2.1.2_5mC_5hmC_6mA_hg38_chr2_13_17_sort.bam chr17:31278000-31338000 --mods 5mC --max-reads 80 --chr-axis default --output output/docs/multiomics-cli.pdf
```

Add `--bw sample.hg38.bw` when a matching signal is available. `--bw-theme` and
`--theme` select the signal/read themes separately; flags conflicting with shared
layout are filtered from the merged specification. The exact accepted flags are
listed by `Rscript ggMod.R multiomics --help` and summarized in the
[CLI reference](cli-reference.md#4b-multiomics-mode-integrated-bigwig--locus).

The WebUI MultiOmics tab uses the same composer and generates its corresponding
R call. Reinstall the package after changing its sources before testing the tab.
