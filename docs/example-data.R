# Run from the repository root: source("docs/example-data.R").
# Paths describe the curated local test dataset; no downloads or data edits.
library(ggMod)
ont_b13 <- "test/human/ont_dorado/barcode13_dorado_2.1.2_5mC_5hmC_6mA_hg38_chr2_13_17_sort.bam"
ont_b14 <- sub("barcode13", "barcode14", ont_b13)
ont_b15 <- sub("barcode13", "barcode15", ont_b13)
bam <- ont_b13
region <- "chr17:31278000-31338000"
gtf <- "test/human/gtf/Homo_sapiens.GRCh38.97.chr.sorted.gtf.gz"
# No reference FASTA ships with the dataset: ref_fasta/motif examples expect a
# user-supplied indexed FASTA for the assembly (e.g. "hg38_chr17.fa").
use1_bam <- "test/human/pacbio/m84009_250920_065744_s3.120Gb.GRCh38.haplotagged_sort_chr19.bam"
use2_bam <- "test/human/pacbio/pb_hg002_use2_haplotagged_chr19.bam"
use1_vcf <- "test/human/vcf/m84009_250920_065744_s3.120Gb.small_variants.phased.vcf.gz"
use2_vcf <- sub("250920_065744", "250921_121606", use1_vcf)
pb_region <- "chr19:56779437-56871371"
mouse_bw <- paste0("test/mouse/bigwig/GSE242515_H3K4me3.RS", c(2, 4),
                   ".merged.ext150.bigWig")
mouse_gtf <- "test/mouse/gtf/mm10_ensembl_full.gtf.bgz.gz"
mouse_peaks <- paste0("test/mouse/bed/GSE242515_H3K4me3_RS", c(2, 4), "_peaks.bed")
mouse_motif <- "test/mouse/motif/DAZL_CTCF_motif.txt"
chrm_bw <- paste0("test/mouse/chrm/", c("NC_forward", "NC_reverse",
                                      "Treat1_forward", "Treat1_reverse"), ".bigwig")
chrm_gatc <- paste0("test/mouse/chrm/Treat2_GATC_", c("forward", "reverse"), ".bigwig")
chrm_bed <- "test/mouse/bed/mm10_chrM_GATC_locate.bed"
stopifnot(all(file.exists(c(bam, ont_b14, ont_b15, gtf, use1_bam, use2_bam,
                           use1_vcf, use2_vcf, mouse_bw, mouse_gtf,
                           mouse_peaks, mouse_motif, chrm_bw, chrm_gatc, chrm_bed))))
dir.create("output/docs", recursive = TRUE, showWarnings = FALSE)
