# ggMod

A ggplot2-based R package for per-read nanopore methylation visualization. Renders base modification data (MM/ML tags) directly from BAM files using ggplot2's layered grammar of graphics. Replicates [](https://github.com//) in R/ggplot2, with added RNA-modification support and a multi-track bigWig browser.

## Features

- **Per-read locus plots** — 6-panel layout (gene model, reads with modification marks, mod-space link, raw probabilities, smoothed methylation fraction, coverage track) matching conventions
- **Multi-sample comparison** — stack multiple BAM files with independent read packing, shared x-axis, and per-sample colored frequency tracks
- **RNA modification mode** — `--rna` reads RNA BAMs (m6A/m5C/Inosine/pseU) with optional exon-only filtering via GTF; works in locus, segmeth, and wgmeth modes
- **Mod-space coordinate transform** — dense-rank compression of non-modification regions for compact, information-dense views
- **Sliding-window smoothing** — five window functions (Hanning, Hamming, Bartlett, Blackman, flat) with automatic window size estimation
- **Dual-threshold filtering** — independent modified/canonical probability thresholds with explicit ambiguous call handling
- **GTF gene annotation** — TabixFile-based GTF parsing (exon/CDS/UTR rendering), no TxDb or org.*.eg.db dependencies
- **Motif-filtered methylation** — CpG context verification against a reference genome via `Rsamtools::scanFa()`
- **C/T substitution mode** — WGBS/EM-seq data without MM/ML tags
- **modkit text inputs** — `--bedMethyl` pileup aggregates (smooth/coverage tracks, no reads panel) and `--extractCalls` per-read calls with true alignment spans (a complete read-level source alone, or paired with `--bedMethyl` for reads + aggregate tracks)
- **VCF variant highlighting** — colored triangle markers at SNV positions with per-allele read splitting
- **BED interval aggregation (segmeth)** — per-interval modified/canonical call counts with GMM-based DMR prediction
- **Genome-wide output (wgmeth)** — bedMethyl and DSS-compatible formats
- **Multi-track bigWig browser** — `plot_bigwig()` / `plot_bigwig_grid()` with gene track, BED peaks, chromatin links, heatmap mode, and cross-region alignment
- **QC plots** — frequency, density, composition, landscape, genome track, metagene, co-occurrence, correlation
- **ggplot2 extension interface** — composable `layer_*` functions for custom per-read methylation plots
- **Pairwise comparison, heatmaps, haplotype plots** — segmeth-driven analysis plots

## Installation

```r
devtools::install_github("imjiaoyuan/ggMod")
```

BAM files need an index (`.bai`, or `.csi` for large genomes —
`samtools index --csi in.bam`).

## Quick Start

### R library

```r
library(ggMod)

# Per-read locus plot (DNA)
p <- plot_locus("control.bam", region = "chr8:105535000-105650000", mods = "5mC")
ggplot2::ggsave("locus.pdf", p,
  width = attr(p, "width"), height = attr(p, "height"), limitsize = FALSE)

# RNA modification mode (m6A/m5C), optional exon filtering
p <- plot_locus("rna.bam", region = "chr1:1000-50000", rna_mode = TRUE,
                mods = "m6A", gtf_file = "genes.gtf.gz")

# Multi-region / multi-gene bigWig browser
p <- plot_bigwig_grid(genes = c("Dazl", "Crem"), gtf_file = "genes.gtf.gz",
                      bw_files = c("sample1.bw", "sample2.bw"), ncol = 2)
```

### CLI (4 modes: default locus, segmeth, wgmeth, bigwig)

```bash
# Locus (default)
Rscript ggMod.R control.bam chr8:105535000-105650000 --mods 5mC --smooth-func hanning

# RNA locus
Rscript ggMod.R rna.bam chr1:1000-50000 --rna --mods m6A --gtf genes.gtf.gz

# modkit extract calls: per-read plot without a BAM; or paired with pileup
Rscript ggMod.R chr16:23884573-23895958 --extractCalls calls.txt.gz --mods 5mC
Rscript ggMod.R chr16:23884573-23895958 --bedMethyl pileup.bedMethyl.gz --extractCalls calls.txt.gz --mods 5mC,5hmC

# Aggregate methylation over BED intervals → TSV
Rscript ggMod.R segmeth control.bam --intervals regions.bed --mods 5mC

# Genome-wide bedMethyl/DSS
Rscript ggMod.R wgmeth control.bam --mods 5mC --format bedmethyl

# Multi-track bigWig browser
Rscript ggMod.R bigwig s1.bw,s2.bw chr1:1000-50000 --gtf genes.gtf.gz
```

Run `Rscript ggMod.R --help` or `Rscript ggMod.R <subcommand> --help` for full option lists.

![Locus plot](docs/assets/01_locus_mouse_nc.webp)

## Documentation

- [Pipeline](docs/pipeline.md) — guided tour: BAM → QC → locus → segmeth → bigwig → layer API
- [Module Reference](docs/modules.md) — every function grouped by module, with signatures
- [CLI Reference](docs/cli-reference.md) — the 4 CLI modes with all options and defaults
- [Data Requirements](docs/data-requirements.md) — required input files per mode

For function-level help in R: `?plot_locus`, `?plot_bigwig`, `?run_segmeth`. The repo-local `CLAUDE.md` is the authoritative developer reference (not shipped with the package).
