#!/usr/bin/env Rscript
# ggMod CLI -- per-read methylation plot (-compatible)
#
# Usage:
#   Rscript ggMod.R <bam1,bam2> <chr:start-end> [options]        # locus mode
#   Rscript ggMod.R segmeth <bam1,bam2> --intervals BED [options]
#   Rscript ggMod.R wgmeth <bam> [options]
#   Rscript ggMod.R bigwig <bw1,bw2,...> <chrom:start-end> [options]
# Run with --help for full options.

library(ggMod)
ggMod_cli()
