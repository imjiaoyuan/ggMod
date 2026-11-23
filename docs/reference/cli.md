# Complete CLI flag specification

← [CLI usage guide](../cli-reference.md) · [Function index](README.md)

Generated from the installed mode specifications after checking source API signatures.
Defaults below are the effective destination defaults of parse_flag_args(),
including paired positive/negative flags and shared specification groups.
NULL can mean an assay-dependent choice made later by the plotting function.
Mode-level required inputs and mutual exclusions are described in the usage guide;
a listed flag does not bypass those checks.

## locus

| Flag / alias | R destination | Type | Effective default | Validation | Meaning |
|---|---|---|---|---|---|
| `--bams` | `bam_files` | `str_list` | `NULL` | `NULL` | BAM files (comma-separated) |
| `--ctbams` | `ctbam_files` | `str_list` | `NULL` | `NULL` | C/T substitution BAM(s) |
| `--agbams` | `agbam_files` | `str_list` | `NULL` | `NULL` | A/G substitution BAM(s) (DNA 6mA) |
| `--modcalls` | `modcalls_dir` | `str` | `NULL` | `NULL` | Path to .modcalls directory (pre-extracted mod data) |
| `--bedMethyl` | `bedmethyl_files` | `str_list` | `NULL` | `NULL` | modkit pileup bedMethyl .gz file(s) (per-position aggregate; no reads panel) |
| `--extractCalls` | `extract_files` | `str_list` | `NULL` | `NULL` | modkit extract calls .txt.gz file(s), per-read; alone = full read-level plot, with --bedMethyl = adds reads panel while smooth/coverage stay from bedMethyl |
| `--mods` | `mods` | `str_list` | `NULL` | `NULL` | Mod types: 5mC,6mA,... |
| `--meth-thresh` | `meth_thresh` | `named_num_list` | `0.8` | `c("function (v) ", "all(is.finite(v) & v >= 0 & v <= 1)")` | Modified base threshold; NAME=VALUE pairs give per-mod thresholds |
| `--can-thresh` | `can_thresh` | `named_num_list` | `0.8` | `c("function (v) ", "all(is.finite(v) & v >= 0 & v <= 1)")` | Canonical base threshold; NAME=VALUE pairs give per-mod thresholds |
| `--bam-colors` | `bam_colors` | `str_list` | `NULL` | `NULL` | Sample colors (HEX,...) |
| `--bam-labels` | `bam_labels` | `str_list` | `NULL` | `NULL` | Sample labels |
| `--mod-colors` | `mod_colors` | `str_list` | `NULL` | `NULL` | Per-modification colors, e.g. 5mC=#E69F00,6mA=#0072B2 |
| `--panel-ratios` | `panel_ratios` | `num_list` | `NULL` | `NULL` | Panel height ratios |
| `--read-linewidth` | `read_linewidth` | `num` | `0.7` | `c(0, 10)` | Read line width |
| `--read-alpha` | `read_line_alpha` | `num` | `0.55` | `c(0, 1)` | Read transparency |
| `--raster-reads` | `raster_reads` | `flag` | `FALSE` | `NULL` | Rasterise the reads panel (bitmap inside the PDF): same look, much smaller file for deep data |
| `--no-raster-reads` | `raster_reads` | `neg_flag` | `FALSE` | `NULL` | Keep the reads panel fully vector (default) |
| `--raster-dpi` | `raster_dpi` | `int` | `300` | `c(72, 1200)` | Raster resolution for --raster-reads (dots per inch) |
| `--shape` | `read_marker_shape` | `str` | `"circle"` | `c("circle", "triangle", "square", "diamond")` | Mod mark shape family (filled=modified, hollow=canonical) |
| `--meth-ylim` | `meth_ylim` | `num_list` | `NULL` | `NULL` | Freq track y range c(min,max), e.g. -0.05,0.6 |
| `--no-gene` | `no_gene` | `flag` | `FALSE` | `NULL` | Skip gene model |
| `--gtf` | `gtf_file` | `str` | `NULL` | `NULL` | GTF/GFF annotation file |
| `--output` | `output` | `str` | `NULL` | `NULL` | Output file |
| `--smooth-window-size` | `smooth_window_size` | `int` | `NULL` | `c(2, 10000)` | Smoothing window size in called sites (default: auto) |
| `--smooth-bin-size` | `smooth_bin_size` | `int` | `1` | `c(1, 10000000)` | Optional bedMethyl genomic bin width in bp before smoothing (default: 1) |
| `--smooth-window-step` | `smooth_window_step` | `int` | `1` | `c(1, 1000)` | Sliding window step |
| `--smooth-func` | `smooth_func` | `str` | `"hanning"` | `c("hanning", "hamming", "bartlett", "blackman", "flat")` | Window function |
| `--show-canonical` / `--canonical` | `show_canonical` | `flag` | `TRUE` | `NULL` | Show unmodified marks |
| `--no-canonical` | `show_canonical` | `neg_flag` | `TRUE` | `NULL` | Hide unmodified marks |
| `--ambiguous` | `show_ambiguous` | `flag` | `FALSE` | `NULL` | Draw between-threshold calls as gray dots (display-only, never counted in statistics) |
| `--no-ambiguous` | `show_ambiguous` | `neg_flag` | `FALSE` | `NULL` | Drop ambiguous calls entirely |
| `--smoothed` | `show_meth_smooth` | `flag` | `NULL` | `NULL` | Show smoothed meth panel (default: on for DNA, off with --rna) |
| `--no-smoothed` | `show_meth_smooth` | `neg_flag` | `NULL` | `NULL` | Hide smoothed meth panel |
| `--heatmap` | `show_meth_heatmap` | `flag` | `FALSE` | `NULL` | Show smoothed meth as heatmap (tile) instead of lines |
| `--no-heatmap` | `show_meth_heatmap` | `neg_flag` | `FALSE` | `NULL` | Show smoothed meth as lines (default) |
| `--smooth-csv` | `meth_smooth_csv` | `str` | `NULL` | `NULL` | Export smoothed data to CSV |
| `--mask-cutoff` | `mask_cutoff` | `int` | `1` | `c(1, 1000000)` | Min read coverage for smoothed panel |
| `--nomask` | `nomask` | `flag` | `FALSE` | `NULL` | Skip low-coverage masking |
| `--min-calls` | `min_mods_coverage` | `int` | `0` | `c(0, 1000000)` | Min calls per mod-space position |
| `--max-masked-frac` | `max_mask_frac` | `num` | `NULL` | `c(0, 1)` | Max fraction of masked positions per sample |
| `--show-mod-prob` / `--raw-stat` | `show_mod_prob` | `flag` | `FALSE` | `NULL` | Show raw probability panel |
| `--no-show-mod-prob` / `--no-raw-stat` | `show_mod_prob` | `neg_flag` | `FALSE` | `NULL` | Hide raw probability panel |
| `--mod-link` | `show_mod_link` | `flag` | `TRUE` | `NULL` | Show mod-space link panel |
| `--no-mod-link` | `show_mod_link` | `neg_flag` | `TRUE` | `NULL` | Hide mod-space link panel |
| `--show-mod-align` | `show_mod_align` | `flag` | `TRUE` | `NULL` | Show the read alignment panel |
| `--no-mod-align` | `show_mod_align` | `neg_flag` | `TRUE` | `NULL` | Hide the read alignment panel |
| `--skip-align-plot` | `skip_align_plot` | `flag` | `NULL` | `NULL` | [deprecated] Hide the read alignment panel; use --no-mod-align |
| `--coverage-bams` | `coverage_bams` | `str` | `NULL` | `NULL` | Coverage track BAM(s); omit to use the sample BAMs (one line per sample) |
| `--show-coverage` | `show_coverage` | `flag` | `FALSE` | `NULL` | Draw the per-sample coverage panel |
| `--rna-coverage` | `rna_coverage` | `flag` | `NULL` | `NULL` | Draw the RNA coverage band (RNA mode: on by default) |
| `--no-rna-coverage` | `rna_coverage` | `neg_flag` | `NULL` | `NULL` | Hide the RNA coverage band (frequency band stays) |
| `--rna-cov-ylim` | `rna_cov_ylim` | `num_list` | `NULL` | `NULL` | RNA coverage band y-axis window c(min, max); falls back to --coverage-ylim |
| `--show-mod-freq` | `show_mod_freq` | `flag` | `NULL` | `NULL` | Draw the per-mod frequency peak panel (0-1). RNA mode: on by default |
| `--freq-mincalls` | `freq_mincalls` | `int` | `5` | `c(0, 100000)` | Min calls backing a frequency site; lower-count sites are dropped |
| `--freq-linewidth` | `freq_linewidth` | `num` | `0.4` | `c(0, 10)` | Frequency line/stem width (the bar style uses --freq-barwidth) |
| `--freq-barwidth` | `freq_barwidth` | `num` | `NULL` | `c(0, 40)` | Frequency bar thickness in points (bar style; default sizes bars from the site pitch) |
| `--freq-alpha` | `freq_alpha` | `num` | `0.85` | `c(0, 1)` | Frequency line transparency |
| `--freq-style` | `freq_style` | `str` | `NULL` | `c("bar", "spike", "heatmap")` | Frequency drawing style: bar (default, one bar per site), spike (stems), heatmap |
| `--freq-ylim` | `freq_ylim` | `num_list` | `NULL` | `NULL` | Frequency band y-axis window c(min, max) shared by every RNA track |
| `--freq-color-by` | `freq_color_by` | `str` | `NULL` | `c("sample", "mod")` | Frequency line colour: sample (single-mod default) or mod |
| `--read-splice` | `read_splice` | `flag` | `FALSE` | `NULL` | Splice-aware read backbones (exon blocks + intron connectors). RNA mode: on by default |
| `--no-read-splice` | `read_splice` | `neg_flag` | `FALSE` | `NULL` | Straight start-to-end read backbones (DNA default) |
| `--log-coverage` | `coverage_ylim_log` | `flag` | `FALSE` | `NULL` | Log-transform coverage |
| `--mod-prob-label` / `--raw-signal-label` | `mod_prob_label` | `str` | `NULL` | `NULL` | Probability panel y-axis label (unset = the sample name) |
| `--mod-prob-size` | `mod_prob_size` | `num` | `NULL` | `c(0, 20)` | Probability dot size (default 0.6) |
| `--mod-prob-color` | `mod_prob_color` | `str_list` | `NULL` | `NULL` | Probability dot colour(s): one flat colour or a ramp (e.g. blue,white,red) |
| `--mod-prob-alpha` | `mod_prob_alpha` | `num` | `NULL` | `c(0, 1)` | Probability dot transparency (unset = map probability to alpha) |
| `--coverage-nbins` | `coverage_nbins` | `int` | `500` | `c(1, 10000)` | Coverage bin count |
| `--coverage-style` | `coverage_style` | `str` | `NULL` | `c("bar", "line")` | Coverage draw style: bar (per-bin stems) or line (envelope); default bar in RNA mode, line otherwise |
| `--coverage-ylim` | `coverage_ylim` | `num_list` | `NULL` | `NULL` | Coverage y-axis range c(min, max); one value sets the minimum |
| `--coverage-linetype` | `coverage_linetype` | `str` | `"solid"` | `c("solid", "dashed", "dotted", "dotdash", "longdash", "twodash")` | Coverage line type |
| `--coverage-linewidth` | `coverage_linewidth` | `num` | `1` | `c(0, 10)` | Coverage line width |
| `--coverage-smooth` | `coverage_smooth` | `int` | `3` | `c(0, 1000)` | Coverage moving-average width (0 = raw polyline) |
| `--meth-ht-color` | `meth_ht_color` | `str_list` | `NULL` | `NULL` | Heatmap ramp colours, e.g. blue,white,red |
| `--meth-ht-range` | `meth_ht_range` | `num_list` | `NULL` | `NULL` | Heatmap colour range c(min,max), e.g. 0,0.3 |
| `--bed` | `bed_file` | `str` | `NULL` | `NULL` | BED annotation track (BED3+) |
| `--bed-label` | `bed_label` | `flag` | `TRUE` | `NULL` | Show BED labels |
| `--no-bed-label` | `bed_label` | `neg_flag` | `TRUE` | `NULL` | Hide BED labels |
| `--highlight-region` | `highlight_regions` | `str` | `NULL` | `NULL` | Highlight regions: chr:start-end,... or a BED file |
| `--highlight-color` | `highlight_color` | `str` | `"#FFE066"` | `NULL` | Highlight fill color (recycled across regions) |
| `--highlight-alpha` | `highlight_alpha` | `num` | `0.25` | `c(0, 1)` | Highlight transparency |
| `--genes` | `gene_show` | `str_list` | `NULL` | `NULL` | Filter genes by name |
| `--hide-gene-labels` | `hide_gene_labels` | `flag` | `FALSE` | `NULL` | Hide gene name labels |
| `--exon-height` | `exon_height` | `num` | `0.6` | `c(0, 5)` | Exon/CDS rectangle height (fraction of row height) |
| `--exon-color` | `exon_color` | `str` | `NULL` | `NULL` | Exon fill color |
| `--exon-color-by` | `exon_color_by` | `str` | `NULL` | `c("gene_name", "gene_id", "transcript_name")` | Color exons by gene/transcript |
| `--intron-width` | `intron_width` | `num` | `0.8` | `c(0, 10)` | Intron line width |
| `--intron-color` | `intron_color` | `str` | `NULL` | `NULL` | Intron line color |
| `--intron-linetype` | `intron_linetype` | `str` | `"solid"` | `c("solid", "dashed", "dotted", "dotdash", "longdash", "twodash")` | Intron line type |
| `--arrow-size` | `arrow_size` | `num` | `1` | `c(0.1, 5)` | Strand arrow size (overall scale, default 1) |
| `--arrow-color` | `arrow_color` | `str` | `NULL` | `NULL` | Strand arrow color |
| `--arrow-type` | `arrow_type` | `str` | `"open"` | `c("closed", "open")` | Arrow head style |
| `--arrow-height-ratio` | `arrow_height_ratio` | `num` | `0.1` | `c(0.1, 3)` | Arrow height as fraction of CDS block height (default 0.1) |
| `--gene-label` | `gene_label` | `str` | `"gene_name"` | `c("gene_name", "gene_id", "transcript_name", "none")` | Gene label type |
| `--transcript-style` | `transcript_style` | `str` | `"collapse"` | `c("expand", "collapse")` | Transcript display: collapse = merged, expand = all isoforms (one labelled row each) |
| `--transcript-show` | `transcript_show` | `str_list` | `NULL` | `NULL` | Transcript names to show in expand mode (comma-separated; default = all) |
| `--gene-biotype` | `gene_biotype` | `str_list` | `NULL` | `NULL` | Keep only genes with these GTF gene_biotype values (comma-separated, e.g. protein_coding,lncRNA) |
| `--exclude-genes` | `exclude_genes` | `str_list` | `NULL` | `NULL` | Drop genes whose name/id matches these regex patterns (comma-separated, e.g. ^Gm[0-9]+$) |
| `--gene-label-size` | `gene_label_size` | `num` | `NULL` | `NULL` | Gene label font size in mm (default: auto-fit to the gene panel row height) |
| `--max-reads` | `max_reads` | `int` | `NULL` | `c(1, 1000000000)` | Cap reads drawn in the reads panel per sample, leftmost first (default: all) |
| `--utr-height-ratio` | `utr_height_ratio` | `num` | `0.5` | `c(0, 1)` | UTR height relative to CDS height (default 0.5) |
| `--gene-palette` | `gene_palette` | `str` | `"browser"` | `NULL` | Gene color palette (default: browser blue) |
| `--gene-color` | `gene_color` | `str` | `NULL` | `NULL` | Gene-to-color mapping (Gene=#RRGGBB,...) |
| `--read-marker-size` | `read_marker_size` | `num` | `NULL` | `c(0, 20)` | Mark size anchor (modified dot 0.55x, canonical 0.65x; auto when unset) |
| `--marker-alpha` | `read_marker_alpha` | `num` | `1` | `c(0, 1)` | Marker transparency |
| `--amb-shape` | `ambig_shape` | `str` | `NULL` | `NULL` | Ambiguous mark shape (name or pch 0-25; default 19) |
| `--amb-color` | `ambig_color` | `str` | `"#999999"` | `NULL` | Ambiguous marker color |
| `--amb-size` | `ambig_size` | `num` | `NULL` | `c(0, 20)` | Ambiguous mark size |
| `--amb-alpha` | `ambig_alpha` | `num` | `0.5` | `c(0, 1)` | Ambiguous mark transparency |
| `--meth-shape` | `meth_shape` | `str` | `NULL` | `c("function (v) ", "v %in% c(\"circle\", \"triangle\", \"square\", \"diamond\") \|\| (grepl(\"^[0-9]+$\", ", " v) && as.integer(v) %in% 0:25)")` | Modified mark shape (name or pch 0-25) |
| `--unmeth-shape` | `unmeth_shape` | `str` | `NULL` | `c("function (v) ", "v %in% c(\"circle\", \"triangle\", \"square\", \"diamond\") \|\| (grepl(\"^[0-9]+$\", ", " v) && as.integer(v) %in% 0:25)")` | Unmodified mark shape (name or pch 0-25) |
| `--meth-fill` | `meth_fill` | `str` | `NULL` | `NULL` | Modified mark fill color |
| `--unmeth-fill` | `unmeth_fill` | `str` | `NULL` | `NULL` | Unmodified mark fill color |
| `--meth-color` | `meth_color` | `str` | `"#000000"` | `NULL` | Modified mark color |
| `--meth-size` | `meth_size` | `num` | `NULL` | `c(0, 20)` | Modified mark size (default 0.55 x read_marker_size) |
| `--meth-alpha` | `meth_alpha` | `num` | `NULL` | `c(0, 1)` | Modified mark transparency (NULL follows read_marker_alpha) |
| `--unmeth-color` | `unmeth_color` | `str` | `NULL` | `NULL` | Uniform color for unmodified marks (NULL = per-sample color) |
| `--unmeth-alpha` | `unmeth_alpha` | `num` | `0.45` | `c(0, 1)` | Unmodified mark transparency |
| `--unmeth-size` | `unmeth_size` | `num` | `NULL` | `c(0, 20)` | Unmodified mark size (default 0.65 x read_marker_size) |
| `--show-read-lines` | `show_read_lines` | `flag` | `TRUE` | `NULL` | Draw read backbone lines |
| `--no-read-lines` | `show_read_lines` | `neg_flag` | `TRUE` | `NULL` | Hide read backbone lines |
| `--read-line-type` | `read_line_type` | `str` | `"solid"` | `c("solid", "dashed", "dotted", "dotdash", "longdash", "twodash")` | Read line type |
| `--read-line-color` | `read_line_color` | `str` | `NULL` | `NULL` | Read backbone colour override (default: per-sample colours) |
| `--read-newstyle` | `read_newstyle` | `flag` | `FALSE` | `NULL` | Accessible-chromatin colouring mode |
| `--newstyle-meth-fill` | `newstyle_meth_fill` | `str` | `"#DC267F"` | `NULL` | Newstyle modified mark fill colour |
| `--newstyle-unmeth-fill` | `newstyle_unmeth_fill` | `str` | `"#648FFF"` | `NULL` | Newstyle canonical mark colour |
| `--reads-mask` | `reads_mask` | `str` | `NULL` | `NULL` | Mask read sub-intervals |
| `--smooth-alpha` | `smooth_line_alpha` | `num` | `1` | `c(0, 1)` | Smooth line transparency |
| `--smooth-linewidth` | `smooth_linewidth` | `num` | `1` | `c(0, 10)` | Smooth line width |
| `--x-axis-limits` | `x_axis_limits` | `num_list` | `NULL` | `NULL` | X-axis limits (min,max) |
| `--x-axis-breaks` | `x_axis_breaks` | `str` | `NULL` | `NULL` | X-axis tick breaks |
| `--x-axis-label` | `x_axis_label` | `str` | `NULL` | `NULL` | X-axis title |
| `--x-axis-label-size` | `x_axis_label_size` | `num` | `10` | `NULL` | X-axis title size |
| `--x-axis-text-size` | `x_axis_text_size` | `num` | `8` | `NULL` | X-axis tick label size |
| `--x-axis-text-angle` | `x_axis_text_angle` | `num` | `0` | `c(0, 360)` | X-axis tick label angle |
| `--x-axis-pos` | `x_axis_pos` | `str` | `"top"` | `c("bottom", "top")` | X-axis position |
| `--chr-axis` | `chr_axis` | `str` | `"default"` | `c("default", "ideogram")` | Chromosome axis strip on top |
| `--cytoband-file` | `cytoband_file` | `str` | `NULL` | `NULL` | UCSC cytoBand.txt(.gz) for --chr-axis ideogram |
| `--chr-ticklabels-pos` | `chr_ticklabels_pos` | `str` | `"below"` | `c("below", "above", "none")` | Ideogram tick-label position |
| `--width` | `width` | `num` | `NULL` | `c(1, 200)` | Plot width in inches |
| `--height` | `height` | `num` | `NULL` | `c(1, 200)` | Plot height in inches |
| `--svg` | `svg_output` | `flag` | `FALSE` | `NULL` | Output SVG format |
| `--theme` | `theme` | `str` | `"classic"` | `c("classic", "bw", "minimal", "gray", "dark", "light", "void", "nanopre", "track", "chrom")` | ggplot2 theme |
| `--ref` | `ref_fasta` | `str` | `NULL` | `NULL` | Reference genome FASTA |
| `--motif` | `motif` | `str` | `NULL` | `NULL` | Expected motif (e.g. CG); keeps only calls matching the reference context |
| `--motif-size` | `motif_size` | `int` | `NULL` | `c(1, 10)` | Motif size |
| `--gene` | `gene_name` | `str` | `NULL` | `NULL` | Auto-query gene coordinates |
| `--variants` | `vcf_file` | `str_list` | `NULL` | `NULL` | VCF file with variants (one per bam, or a single shared file) |
| `--variant-split` | `variant_split` | `str` | `NULL` | `NULL` | Variant ID for sample splitting |
| `--variant-type` | `variant_type` | `str_list` | `NULL` | `NULL` | Keep only these variant types (SNV/INDEL/DEL/DUP/INS/INV/BND) |
| `--variant-shape` | `variant_shape` | `str_list` | `NULL` | `NULL` | Marker pch per type: single pch or TYPE=pch pairs (e.g. DEL=25,INS=17) |
| `--split-strand` | `split_strand` | `flag` | `FALSE` | `NULL` | Split reads/frequency tracks by strand |
| `--strand-show` | `strand_show` | `str` | `"both"` | `c("both", "positive", "negative")` | Strand to draw when split: both/positive/negative |
| `--strand-colors` | `strand_colors` | `str_list` | `NULL` | `NULL` | Colors for + and - strands when split (one value tints the negative strand) |
| `--duplex` | `duplex` | `str` | `"all"` | `NULL` | Dorado duplex read selection (all/duplex/simplex) |
| `--variant-palette` | `variant_palette` | `str_list` | `"Set1"` | `NULL` | Variant marker colors by type: palette name or TYPE=color pairs |
| `--variant-size` | `variant_size` | `num` | `4` | `c(0.1, 20)` | Size of variant markers |
| `--show-phased` | `show_phased` | `flag` | `FALSE` | `NULL` | Split reads by haplotype (HP) |
| `--phased` | `show_phased` | `flag` | `FALSE` | `NULL` | (deprecated, use --show-phased) Split reads by haplotype (HP tag) |
| `--phase-colors` | `phase_colors` | `str_list` | `NULL` | `NULL` | Haplotype colors, positional or HP-keyed (HP1=red,HP2=blue) |
| `--phased-linewidth` | `phased_linewidth` | `num` | `1` | `c(0.1, 5)` | Line width of the phasediff difference curve |
| `--phasediff-ylim` | `phasediff_ylim` | `num_list` | `NULL` | `NULL` | Phasediff panel y range c(min,max), e.g. -0.02,0.5 (default adds a 0.02 gap below 0; ticks print from 0) |
| `--phasediff` | `show_phasediff` | `flag` | `FALSE` | `NULL` | Draw the HP1-vs-HP2 methylation difference panel (with --show-phased) |
| `--show-phaseset` | `show_phaseset` | `flag` | `FALSE` | `NULL` | Group by PS (phase set) as well as HP: reads from different phase blocks never share a group |
| `--ignore-ps` | `ignore_ps` | `flag` | `FALSE` | `NULL` | (deprecated, inverted; use --show-phaseset) Ignore PS tag |
| `--phase-labels` | `phase_labels` | `str_list` | `NULL` | `NULL` | HP label mapping: HP1=Name1,HP2=Name2 or 1:Dad,2:Mum |
| `--show-unphased` | `show_unphased` | `flag` | `FALSE` | `NULL` | Include unphased (HP=0) reads |
| `--include-unphased` | `show_unphased` | `flag` | `FALSE` | `NULL` | (deprecated, use --show-unphased) Include unphased reads |
| `--min-mapq` | `min_mapq` | `int` | `0` | `c(0, 60)` | Min mapping quality |
| `--no-exon-filter` | `exon_filter` | `neg_flag` | `TRUE` | `NULL` | Disable RNA exon-only mark filtering (gene track unaffected) |
| `--min-calls-per-read` | `min_mods_calls` | `int` | `0` | `c(0, 1000000)` | Min mod calls per read (0 keeps zero-call reads) |
| `--keep-read-flags` | `read_flags` | `str_list` | `"primary"` | `NULL` | Alignment classes kept in the reads panel, from primary duplicate secondary supplementary |
| `--no-merge-mates` | `merge_mates` | `neg_flag` | `TRUE` | `NULL` | Draw each alignment record on its own row (skip mate merging) |
| `--min-mod-frac` | `min_mods_frac` | `num` | `NULL` | `c(0, 1)` | Min modified fraction per read |
| `--max-mod-frac` | `max_mods_frac` | `num` | `NULL` | `c(0, 1)` | Max modified fraction per read |
| `--min-prob` | `min_prob` | `num` | `NULL` | `NULL` | [legacy] Shorthand for --meth-thresh |
| `--rna` | `rna_mode` | `flag` | `FALSE` | `NULL` | RNA modification mode (uses RNA mod naming: m6A, m5C, etc.) |

## segmeth

| Flag / alias | R destination | Type | Effective default | Validation | Meaning |
|---|---|---|---|---|---|
| `--bams` | `bam_files` | `str_list` | `NULL` | `NULL` | BAM files (comma-separated) |
| `--intervals` | `intervals_bed` | `str` | `NULL` | `NULL` | BED file with intervals (required) |
| `--mods` | `mods` | `str_list` | `NULL` | `NULL` | Mod types |
| `--meth-thresh` | `meth_thresh` | `num` | `0.8` | `c(0, 1)` | Modified threshold |
| `--can-thresh` | `can_thresh` | `num` | `0.8` | `c(0, 1)` | Canonical threshold |
| `--min-prob` | `min_prob` | `num` | `NULL` | `NULL` | [legacy] Shorthand for --meth-thresh |
| `--rna` | `rna_mode` | `flag` | `FALSE` | `NULL` | RNA modification mode (uses RNA mod naming: m6A, m5C, etc.) |
| `--labels` | `labels` | `str_list` | `NULL` | `NULL` | Sample labels |
| `--max-reads` | `max_reads` | `int` | `NULL` | `c(1, 10000000)` | Max reads per interval |
| `--predict-dmr` | `predict_dmr` | `flag` | `FALSE` | `NULL` | Predict differentially methylated regions |
| `--pairwise-test` | `pairwise_test` | `flag` | `FALSE` | `NULL` | Two-sample DMR test (Fisher exact + effect size, needs 2 BAMs) |
| `--dmr-minreads` | `dmr_minreads` | `int` | `8` | `c(1, 1000000)` | Min reads for DMR |
| `--dmr-minratio` | `dmr_minratio` | `num` | `0.05` | `c(0, 1)` | Min ratio for DMR |
| `--dmr-maxoverlap` | `dmr_maxoverlap` | `num` | `0.15` | `c(0, 1)` | Max overlap for DMR |
| `--dmr-mindiff` | `dmr_mindiff` | `num` | `0.3` | `c(0, 1)` | Min difference for DMR |
| `--output` | `output` | `str` | `NULL` | `NULL` | Output TSV file |

## wgmeth

| Flag / alias | R destination | Type | Effective default | Validation | Meaning |
|---|---|---|---|---|---|
| `--bam` | `bam_path` | `str` | `NULL` | `NULL` | BAM file |
| `--mods` | `mods` | `str_list` | `NULL` | `NULL` | Mod types |
| `--meth-thresh` | `meth_thresh` | `num` | `0.8` | `c(0, 1)` | Modified threshold |
| `--can-thresh` | `can_thresh` | `num` | `0.8` | `c(0, 1)` | Canonical threshold |
| `--min-prob` | `min_prob` | `num` | `NULL` | `NULL` | [legacy] Shorthand for --meth-thresh |
| `--rna` | `rna_mode` | `flag` | `FALSE` | `NULL` | RNA modification mode (uses RNA mod naming: m6A, m5C, etc.) |
| `--window` | `window` | `int` | `1` | `c(1, 10000000)` | Window size for binning |
| `--min-coverage` | `min_coverage` | `int` | `1` | `c(1, 1000000)` | Min coverage per site |
| `--chroms` | `chroms` | `str_list` | `NULL` | `NULL` | Chromosomes to process |
| `--region` | `region` | `str` | `NULL` | `NULL` | Restrict parsing to genomic region(s) chr:start-end (comma-separated) |
| `--dss` | `dss` | `flag` | `FALSE` | `NULL` | Output DSS format instead of bedMethyl |
| `--output` | `output` | `str` | `NULL` | `NULL` | Output TSV file |

## bigwig

| Flag / alias | R destination | Type | Effective default | Validation | Meaning |
|---|---|---|---|---|---|
| `--bw` | `bw_files` | `str_list` | `NULL` | `NULL` | Bigwig files (comma-separated) |
| `--region` | `region` | `str` | `NULL` | `NULL` | Region string (chr:start-end) |
| `--gtf` | `gtf_file` | `str` | `NULL` | `NULL` | GTF annotation file for gene track |
| `--gene` | `gene` | `str` | `NULL` | `NULL` | Gene name for coordinate lookup (requires --gtf) |
| `--upstream` | `upstream` | `int` | `1000` | `c(0, 10000000)` | Upstream extension (bp); only used with --gene, ignored with a region |
| `--downstream` | `downstream` | `int` | `1000` | `c(0, 10000000)` | Downstream extension (bp); only used with --gene, ignored with a region |
| `--show-genes` | `gene_show` | `str_list` | `NULL` | `NULL` | Filter genes by name (comma-separated) |
| `--no-gene-track` | `show_gene_track` | `neg_flag` | `TRUE` | `NULL` | Hide gene annotation panel |
| `--gene-track-pos` | `gene_track_pos` | `str` | `"bottom"` | `c("top", "bottom")` | Gene track position: top or bottom |
| `--exon-height` | `exon_height` | `num` | `0.6` | `c(0, 5)` | Exon/CDS rectangle height (fraction of row height) |
| `--exon-color` | `exon_color` | `str` | `NULL` | `NULL` | Exon fill color (default: gene palette) |
| `--exon-color-by` | `exon_color_by` | `str` | `NULL` | `c("gene_name", "gene_id", "transcript_name")` | Color exons by gene/transcript |
| `--exon-color-palette` | `exon_color_palette` | `str` | `"Set2"` | `NULL` | Palette for exon-color-by mapping |
| `--intron-width` | `intron_width` | `num` | `0.8` | `c(0, 10)` | Intron line width |
| `--intron-color` | `intron_color` | `str` | `NULL` | `NULL` | Intron line color |
| `--intron-linetype` | `intron_linetype` | `str` | `"solid"` | `c("solid", "dashed", "dotted", "dotdash", "longdash", "twodash")` | Intron line type |
| `--arrow-size` | `arrow_size` | `num` | `1` | `c(0.1, 5)` | Strand arrow size (overall scale, default 1) |
| `--arrow-color` | `arrow_color` | `str` | `NULL` | `NULL` | Strand arrow color |
| `--arrow-type` | `arrow_type` | `str` | `"open"` | `c("closed", "open")` | Arrow head style |
| `--arrow-height-ratio` | `arrow_height_ratio` | `num` | `0.1` | `c(0.1, 3)` | Arrow height as fraction of CDS block height (default 0.1) |
| `--transcript-style` | `transcript_style` | `str` | `"collapse"` | `c("expand", "collapse")` | Gene transcript display: collapse = merged, expand = all isoforms (one labelled row each) |
| `--transcript-show` | `transcript_show` | `str_list` | `NULL` | `NULL` | Transcript names to show in expand mode (comma-separated; default = all) |
| `--gene-biotype` | `gene_biotype` | `str_list` | `NULL` | `NULL` | Keep only genes with these GTF gene_biotype values (comma-separated, e.g. protein_coding,lncRNA) |
| `--exclude-genes` | `exclude_genes` | `str_list` | `NULL` | `NULL` | Drop genes whose name/id matches these regex patterns (comma-separated, e.g. ^Gm[0-9]+$) |
| `--utr-height-ratio` | `utr_height_ratio` | `num` | `0.5` | `c(0, 1)` | UTR height relative to CDS height (default 0.5) |
| `--bed` | `bed_files` | `str_list` | `NULL` | `NULL` | BED annotation files (comma-separated) |
| `--bed-colors` | `bed_colors` | `str_list` | `NULL` | `NULL` | BED track fill colour(s) (comma-separated) |
| `--bed-order` | `bed_order` | `str_list` | `NULL` | `NULL` | BED track labels in top-to-bottom display order (comma-separated) |
| `--bed-height` | `bed_height` | `num` | `0.1` | `NULL` | BED track rectangle height as a fraction of a track row (default 0.1) |
| `--bed-space` | `bed_space` | `num` | `0.2` | `NULL` | Vertical gap between BED track rows (default 0.2) |
| `--links` | `link_files` | `str_list` | `NULL` | `NULL` | Link/loop files (comma-separated; BED-like or headered table with start/end, BED5 score maps to colour) |
| `--link-labels` | `link_labels` | `str_list` | `NULL` | `NULL` | Link track labels (comma-separated; default link1,link2,...) |
| `--link-colors` | `link_colors` | `str_list` | `NULL` | `NULL` | Static colour per link track (comma-separated; default Set1 palette) |
| `--link-color-col` | `link_color_col` | `str` | `"value"` | `NULL` | Numeric column for link colour mapping (default: value = BED5 score) |
| `--link-palette` | `link_palette` | `str_list` | `NULL` | `NULL` | Link signal gradient colours (2 = low,high; >2 = gradientn stops; default green-to-orange) |
| `--link-linewidth` | `link_linewidth` | `num` | `0.5` | `NULL` | Link arc line width (default 0.5) |
| `--link-linetype` | `link_linetype` | `str` | `"solid"` | `c("solid", "dashed", "dotted", "dotdash", "longdash", "twodash")` | Link arc line type |
| `--link-order` | `link_order` | `str_list` | `NULL` | `NULL` | Link track labels in top-to-bottom display order (comma-separated) |
| `--link-arc-orient` | `link_arc_orient` | `str` | `"down"` | `c("down", "up")` | Link arc opening direction (down = arch, up = valley) |
| `--link-arc-height` | `link_arc_height` | `num` | `0.5` | `c(0.05, 0.95)` | Link arc apex height as a fraction of a track row (default 0.5) |
| `--link-space` | `link_space` | `num` | `0.2` | `c(0, 5)` | Vertical gap between link track rows (default 0.2) |
| `--ht-matrix` | `ht_matrix` | `str` | `NULL` | `NULL` | RNAseq expression matrix file (tsv/csv; row or column names must match track labels) |
| `--ht-color` | `ht_color` | `str_list` | `c("#2166AC", "#B2182B")` | `NULL` | Expression heatmap gradient colours (low,high) |
| `--ht-color-range` | `ht_color_range` | `num_list` | `c(-2, 0, 2)` | `NULL` | Expression heatmap gradient breaks (e.g. -2,0,2) |
| `--ht-scale` | `ht_scale` | `str` | `"row"` | `c("row", "none")` | Expression heatmap scaling |
| `--ht-pos` | `ht_pos` | `str` | `"right"` | `c("right", "left")` | Expression heatmap placement beside the tracks |
| `--bw-labels` | `bw_labels` | `str_list` | `NULL` | `NULL` | Display labels (comma-separated) |
| `--bw-colors` | `bw_colors` | `str_list` | `NULL` | `NULL` | Fill colours (comma-separated hex or names) |
| `--bin-size` | `binSize` | `int` | `NULL` | `c(0, 1000000)` | Bin size for aggregation (NULL = full resolution) |
| `--bw-alpha` | `bw_alpha` | `num` | `0.7` | `c(0, 1)` | Fill transparency (0-1) |
| `--x-label` | `x_label` | `str` | `NULL` | `NULL` | X-axis label |
| `--bw-label-colors` | `bw_label_colors` | `str_list` | `"black"` | `NULL` | Track label colour (one per track, comma-separated) |
| `--theme` | `theme` | `str` | `"classic"` | `c("classic", "bw", "minimal", "gray", "dark", "light", "void", "nanopre", "track")` | ggplot2 theme (classic/bw/minimal/gray/dark/light/void/nanopre/track) |
| `--output` | `output` | `str` | `NULL` | `NULL` | Output file path (.pdf/.svg) |
| `--width` | `width` | `num` | `10` | `NULL` | Plot width in inches |
| `--height` | `height` | `num` | `NULL` | `NULL` | Plot height in inches (auto if NULL) |
| `--svg` | `svg_output` | `flag` | `FALSE` | `NULL` | Output as SVG |
| `--ylim` | `ylim` | `str_list` | `NULL` | `NULL` | Y range: 'min,max' for all tracks, or per-track 'label:min-max' entries (comma-separated; labels = bw_labels) |
| `--y-scale` | `y_scale` | `str` | `"free"` | `c("free", "fixed")` | Y-axis scale: free (per-track) or fixed (shared) |
| `--highlight-region` | `highlight_region` | `str_list` | `NULL` | `NULL` | Highlight intervals (comma-separated start-end pairs) |
| `--highlight-color` | `highlight_color` | `str_list` | `"#FFE066"` | `NULL` | Highlight region colour(s) |
| `--highlight-alpha` | `highlight_alpha` | `num` | `0.25` | `c(0, 1)` | Highlight region transparency (0-1) |
| `--motif` | `motif_files` | `str_list` | `NULL` | `NULL` | Directional motif track files (bigwig mode; comma-separated BED-like with a strand column) |
| `--motif-label` | `motif_labels` | `str_list` | `NULL` | `NULL` | Motif track labels (comma-separated; default basenames) |
| `--motif-strand-col` | `motif_strand_col` | `str` | `"strand"` | `NULL` | Column holding motif strand (+/-) |
| `--motif-height` | `motif_height` | `num` | `0.5` | `c(0.05, 0.95)` | Motif chevron height as a fraction of a track row (default 0.5) |
| `--motif-space` | `motif_space` | `num` | `0.2` | `c(0, 5)` | Vertical gap between motif track rows (default 0.2) |
| `--motif-color` | `motif_colors` | `str_list` | `NULL` | `NULL` | Motif chevron colour(s) |
| `--bw-order` | `bw_order` | `str_list` | `NULL` | `NULL` | Signal-track display order (comma-separated labels) |
| `--baseline-width` | `baseline_width` | `num` | `0.3` | `NULL` | Line width for the y=0 baseline |
| `--bw-ht` | `bw_ht` | `flag` | `FALSE` | `NULL` | Render as heatmap tiles instead of bars |
| `--bw-ht-low` | `bw_ht_low` | `str` | `"#FFF7EC"` | `NULL` | Heatmap low colour |
| `--bw-ht-high` | `bw_ht_high` | `str` | `"#1A1A6B"` | `NULL` | Heatmap high colour |
| `--back-color` | `back_color` | `flag` | `FALSE` | `NULL` | Add per-track background shading |
| `--no-back-color` | `back_color` | `neg_flag` | `FALSE` | `NULL` | No background shading |
| `--back-alpha` | `back_alpha` | `num` | `0.15` | `c(0, 1)` | Background shading transparency (0-1) |
| `--chr-axis` | `chr_axis` | `str` | `"default"` | `c("default", "ideogram")` | Chromosome axis strip on top: default (none) or ideogram (needs --cytoband) |
| `--cytoband` | `cytoband_file` | `str` | `NULL` | `NULL` | UCSC cytoBand.txt(.gz) for the ideogram chromosome axis |
| `--chr-ticklabels-pos` | `chr_ticklabels_pos` | `str` | `"below"` | `c("below", "above", "none")` | Chromosome-axis tick label position: below, above, or none |
| `--show-ylim` | `show_ylim` | `flag` | `TRUE` | `NULL` | Show y-axis range text inside each track |
| `--no-show-ylim` | `show_ylim` | `neg_flag` | `TRUE` | `NULL` | No in-track y-axis text |
| `--bw-label-pos` | `bw_label_pos` | `str` | `"strip"` | `c("strip", "inside", "none")` | Label position: strip, inside, or none |
| `--x-axis-pos` | `x_axis_pos` | `str` | `"bottom"` | `c("bottom", "top", "none")` | X-axis position: bottom, top, or none |
| `--x-label-pos` | `x_label_pos` | `str` | `"bottom"` | `c("bottom", "top", "none")` | X-axis label position: bottom, top, or none. 'top' promotes the x-label to a centred title and hides the region subtitle |
| `--grid` | `grid` | `flag` | `FALSE` | `NULL` | Show panel grid lines (default off: clean background) |
| `--x-axis-angle` | `x_axis_angle` | `num` | `0` | `c(0, 90)` | X-axis text angle (degrees) |
| `--x-axis-breaks` | `x_axis_breaks` | `str` | `NULL` | `NULL` | X-axis breaks: integer N or comma-separated positions |
| `--bw-space` | `bw_space` | `num` | `0.5` | `NULL` | Vertical spacing between tracks (cm) |
| `--panel-ratio` | `panel_ratio` | `num_list` | `NULL` | `NULL` | Panel height ratios (comma-separated) |

## multiomics

| Flag / alias | R destination | Type | Effective default | Validation | Meaning |
|---|---|---|---|---|---|
| `--bw` | `bw_files` | `str_list` | `NULL` | `NULL` | BigWig files (comma-separated) |
| `--region` | `region` | `str` | `NULL` | `NULL` | Region string (chr:start-end) |
| `--cytoband` | `cytoband_file` | `str` | `NULL` | `NULL` | UCSC cytoBand file for the ideogram strip |
| `--bw-height-ratio` | `bw_height_ratio` | `num` | `1` | `c(0.1, 10)` | Signal-block height multiplier |
| `--x-axis` | `x_axis` | `str` | `"bottom"` | `c("bottom", "top")` | Shared coordinate axis: bottom (default) or top |
| `--highlight-region` | `highlight_region` | `str_list` | `NULL` | `NULL` | Highlight intervals in both blocks (chr:start-end,... or a BED file) |
| `--highlight-color` | `highlight_color` | `str_list` | `"#FFE066"` | `NULL` | Highlight region colour(s) (recycled across intervals) |
| `--highlight-alpha` | `highlight_alpha` | `num` | `0.25` | `c(0, 1)` | Highlight region transparency (0-1) |
| `--bams` | `bam_files` | `str_list` | `NULL` | `NULL` | BAM files (comma-separated) |
| `--ctbams` | `ctbam_files` | `str_list` | `NULL` | `NULL` | C/T substitution BAM(s) |
| `--agbams` | `agbam_files` | `str_list` | `NULL` | `NULL` | A/G substitution BAM(s) (DNA 6mA) |
| `--modcalls` | `modcalls_dir` | `str` | `NULL` | `NULL` | Path to .modcalls directory (pre-extracted mod data) |
| `--bedMethyl` | `bedmethyl_files` | `str_list` | `NULL` | `NULL` | modkit pileup bedMethyl .gz file(s) (per-position aggregate; no reads panel) |
| `--extractCalls` | `extract_files` | `str_list` | `NULL` | `NULL` | modkit extract calls .txt.gz file(s), per-read; alone = full read-level plot, with --bedMethyl = adds reads panel while smooth/coverage stay from bedMethyl |
| `--mods` | `mods` | `str_list` | `NULL` | `NULL` | Mod types: 5mC,6mA,... |
| `--meth-thresh` | `meth_thresh` | `named_num_list` | `0.8` | `c("function (v) ", "all(is.finite(v) & v >= 0 & v <= 1)")` | Modified base threshold; NAME=VALUE pairs give per-mod thresholds |
| `--can-thresh` | `can_thresh` | `named_num_list` | `0.8` | `c("function (v) ", "all(is.finite(v) & v >= 0 & v <= 1)")` | Canonical base threshold; NAME=VALUE pairs give per-mod thresholds |
| `--bam-colors` | `bam_colors` | `str_list` | `NULL` | `NULL` | Sample colors (HEX,...) |
| `--bam-labels` | `bam_labels` | `str_list` | `NULL` | `NULL` | Sample labels |
| `--mod-colors` | `mod_colors` | `str_list` | `NULL` | `NULL` | Per-modification colors, e.g. 5mC=#E69F00,6mA=#0072B2 |
| `--panel-ratios` | `panel_ratios` | `num_list` | `NULL` | `NULL` | Panel height ratios |
| `--read-linewidth` | `read_linewidth` | `num` | `0.7` | `c(0, 10)` | Read line width |
| `--read-alpha` | `read_line_alpha` | `num` | `0.55` | `c(0, 1)` | Read transparency |
| `--raster-reads` | `raster_reads` | `flag` | `FALSE` | `NULL` | Rasterise the reads panel (bitmap inside the PDF): same look, much smaller file for deep data |
| `--no-raster-reads` | `raster_reads` | `neg_flag` | `FALSE` | `NULL` | Keep the reads panel fully vector (default) |
| `--raster-dpi` | `raster_dpi` | `int` | `300` | `c(72, 1200)` | Raster resolution for --raster-reads (dots per inch) |
| `--shape` | `read_marker_shape` | `str` | `"circle"` | `c("circle", "triangle", "square", "diamond")` | Mod mark shape family (filled=modified, hollow=canonical) |
| `--meth-ylim` | `meth_ylim` | `num_list` | `NULL` | `NULL` | Freq track y range c(min,max), e.g. -0.05,0.6 |
| `--no-gene` | `no_gene` | `flag` | `FALSE` | `NULL` | Skip gene model |
| `--gtf` | `gtf_file` | `str` | `NULL` | `NULL` | GTF/GFF annotation file |
| `--output` | `output` | `str` | `NULL` | `NULL` | Output file |
| `--smooth-window-size` | `smooth_window_size` | `int` | `NULL` | `c(2, 10000)` | Smoothing window size in called sites (default: auto) |
| `--smooth-bin-size` | `smooth_bin_size` | `int` | `1` | `c(1, 10000000)` | Optional bedMethyl genomic bin width in bp before smoothing (default: 1) |
| `--smooth-window-step` | `smooth_window_step` | `int` | `1` | `c(1, 1000)` | Sliding window step |
| `--smooth-func` | `smooth_func` | `str` | `"hanning"` | `c("hanning", "hamming", "bartlett", "blackman", "flat")` | Window function |
| `--show-canonical` / `--canonical` | `show_canonical` | `flag` | `TRUE` | `NULL` | Show unmodified marks |
| `--no-canonical` | `show_canonical` | `neg_flag` | `TRUE` | `NULL` | Hide unmodified marks |
| `--ambiguous` | `show_ambiguous` | `flag` | `FALSE` | `NULL` | Draw between-threshold calls as gray dots (display-only, never counted in statistics) |
| `--no-ambiguous` | `show_ambiguous` | `neg_flag` | `FALSE` | `NULL` | Drop ambiguous calls entirely |
| `--smoothed` | `show_meth_smooth` | `flag` | `NULL` | `NULL` | Show smoothed meth panel (default: on for DNA, off with --rna) |
| `--no-smoothed` | `show_meth_smooth` | `neg_flag` | `NULL` | `NULL` | Hide smoothed meth panel |
| `--heatmap` | `show_meth_heatmap` | `flag` | `FALSE` | `NULL` | Show smoothed meth as heatmap (tile) instead of lines |
| `--no-heatmap` | `show_meth_heatmap` | `neg_flag` | `FALSE` | `NULL` | Show smoothed meth as lines (default) |
| `--smooth-csv` | `meth_smooth_csv` | `str` | `NULL` | `NULL` | Export smoothed data to CSV |
| `--mask-cutoff` | `mask_cutoff` | `int` | `1` | `c(1, 1000000)` | Min read coverage for smoothed panel |
| `--nomask` | `nomask` | `flag` | `FALSE` | `NULL` | Skip low-coverage masking |
| `--min-calls` | `min_mods_coverage` | `int` | `0` | `c(0, 1000000)` | Min calls per mod-space position |
| `--max-masked-frac` | `max_mask_frac` | `num` | `NULL` | `c(0, 1)` | Max fraction of masked positions per sample |
| `--show-mod-prob` / `--raw-stat` | `show_mod_prob` | `flag` | `FALSE` | `NULL` | Show raw probability panel |
| `--no-show-mod-prob` / `--no-raw-stat` | `show_mod_prob` | `neg_flag` | `FALSE` | `NULL` | Hide raw probability panel |
| `--mod-link` | `show_mod_link` | `flag` | `TRUE` | `NULL` | Show mod-space link panel |
| `--no-mod-link` | `show_mod_link` | `neg_flag` | `TRUE` | `NULL` | Hide mod-space link panel |
| `--show-mod-align` | `show_mod_align` | `flag` | `TRUE` | `NULL` | Show the read alignment panel |
| `--no-mod-align` | `show_mod_align` | `neg_flag` | `TRUE` | `NULL` | Hide the read alignment panel |
| `--skip-align-plot` | `skip_align_plot` | `flag` | `NULL` | `NULL` | [deprecated] Hide the read alignment panel; use --no-mod-align |
| `--coverage-bams` | `coverage_bams` | `str` | `NULL` | `NULL` | Coverage track BAM(s); omit to use the sample BAMs (one line per sample) |
| `--show-coverage` | `show_coverage` | `flag` | `FALSE` | `NULL` | Draw the per-sample coverage panel |
| `--rna-coverage` | `rna_coverage` | `flag` | `NULL` | `NULL` | Draw the RNA coverage band (RNA mode: on by default) |
| `--no-rna-coverage` | `rna_coverage` | `neg_flag` | `NULL` | `NULL` | Hide the RNA coverage band (frequency band stays) |
| `--rna-cov-ylim` | `rna_cov_ylim` | `num_list` | `NULL` | `NULL` | RNA coverage band y-axis window c(min, max); falls back to --coverage-ylim |
| `--show-mod-freq` | `show_mod_freq` | `flag` | `NULL` | `NULL` | Draw the per-mod frequency peak panel (0-1). RNA mode: on by default |
| `--freq-mincalls` | `freq_mincalls` | `int` | `5` | `c(0, 100000)` | Min calls backing a frequency site; lower-count sites are dropped |
| `--freq-linewidth` | `freq_linewidth` | `num` | `0.4` | `c(0, 10)` | Frequency line/stem width (the bar style uses --freq-barwidth) |
| `--freq-barwidth` | `freq_barwidth` | `num` | `NULL` | `c(0, 40)` | Frequency bar thickness in points (bar style; default sizes bars from the site pitch) |
| `--freq-alpha` | `freq_alpha` | `num` | `0.85` | `c(0, 1)` | Frequency line transparency |
| `--freq-style` | `freq_style` | `str` | `NULL` | `c("bar", "spike", "heatmap")` | Frequency drawing style: bar (default, one bar per site), spike (stems), heatmap |
| `--freq-ylim` | `freq_ylim` | `num_list` | `NULL` | `NULL` | Frequency band y-axis window c(min, max) shared by every RNA track |
| `--freq-color-by` | `freq_color_by` | `str` | `NULL` | `c("sample", "mod")` | Frequency line colour: sample (single-mod default) or mod |
| `--read-splice` | `read_splice` | `flag` | `FALSE` | `NULL` | Splice-aware read backbones (exon blocks + intron connectors). RNA mode: on by default |
| `--no-read-splice` | `read_splice` | `neg_flag` | `FALSE` | `NULL` | Straight start-to-end read backbones (DNA default) |
| `--log-coverage` | `coverage_ylim_log` | `flag` | `FALSE` | `NULL` | Log-transform coverage |
| `--mod-prob-label` / `--raw-signal-label` | `mod_prob_label` | `str` | `NULL` | `NULL` | Probability panel y-axis label (unset = the sample name) |
| `--mod-prob-size` | `mod_prob_size` | `num` | `NULL` | `c(0, 20)` | Probability dot size (default 0.6) |
| `--mod-prob-color` | `mod_prob_color` | `str_list` | `NULL` | `NULL` | Probability dot colour(s): one flat colour or a ramp (e.g. blue,white,red) |
| `--mod-prob-alpha` | `mod_prob_alpha` | `num` | `NULL` | `c(0, 1)` | Probability dot transparency (unset = map probability to alpha) |
| `--coverage-nbins` | `coverage_nbins` | `int` | `500` | `c(1, 10000)` | Coverage bin count |
| `--coverage-style` | `coverage_style` | `str` | `NULL` | `c("bar", "line")` | Coverage draw style: bar (per-bin stems) or line (envelope); default bar in RNA mode, line otherwise |
| `--coverage-ylim` | `coverage_ylim` | `num_list` | `NULL` | `NULL` | Coverage y-axis range c(min, max); one value sets the minimum |
| `--coverage-linetype` | `coverage_linetype` | `str` | `"solid"` | `c("solid", "dashed", "dotted", "dotdash", "longdash", "twodash")` | Coverage line type |
| `--coverage-linewidth` | `coverage_linewidth` | `num` | `1` | `c(0, 10)` | Coverage line width |
| `--coverage-smooth` | `coverage_smooth` | `int` | `3` | `c(0, 1000)` | Coverage moving-average width (0 = raw polyline) |
| `--meth-ht-color` | `meth_ht_color` | `str_list` | `NULL` | `NULL` | Heatmap ramp colours, e.g. blue,white,red |
| `--meth-ht-range` | `meth_ht_range` | `num_list` | `NULL` | `NULL` | Heatmap colour range c(min,max), e.g. 0,0.3 |
| `--bed` | `bed_file` | `str` | `NULL` | `NULL` | BED annotation track (BED3+) |
| `--bed-label` | `bed_label` | `flag` | `TRUE` | `NULL` | Show BED labels |
| `--no-bed-label` | `bed_label` | `neg_flag` | `TRUE` | `NULL` | Hide BED labels |
| `--genes` | `gene_show` | `str_list` | `NULL` | `NULL` | Filter genes by name |
| `--hide-gene-labels` | `hide_gene_labels` | `flag` | `FALSE` | `NULL` | Hide gene name labels |
| `--exon-height` | `exon_height` | `num` | `0.6` | `c(0, 5)` | Exon/CDS rectangle height (fraction of row height) |
| `--exon-color` | `exon_color` | `str` | `NULL` | `NULL` | Exon fill color |
| `--exon-color-by` | `exon_color_by` | `str` | `NULL` | `c("gene_name", "gene_id", "transcript_name")` | Color exons by gene/transcript |
| `--intron-width` | `intron_width` | `num` | `0.8` | `c(0, 10)` | Intron line width |
| `--intron-color` | `intron_color` | `str` | `NULL` | `NULL` | Intron line color |
| `--intron-linetype` | `intron_linetype` | `str` | `"solid"` | `c("solid", "dashed", "dotted", "dotdash", "longdash", "twodash")` | Intron line type |
| `--arrow-size` | `arrow_size` | `num` | `1` | `c(0.1, 5)` | Strand arrow size (overall scale, default 1) |
| `--arrow-color` | `arrow_color` | `str` | `NULL` | `NULL` | Strand arrow color |
| `--arrow-type` | `arrow_type` | `str` | `"open"` | `c("closed", "open")` | Arrow head style |
| `--arrow-height-ratio` | `arrow_height_ratio` | `num` | `0.1` | `c(0.1, 3)` | Arrow height as fraction of CDS block height (default 0.1) |
| `--gene-label` | `gene_label` | `str` | `"gene_name"` | `c("gene_name", "gene_id", "transcript_name", "none")` | Gene label type |
| `--transcript-style` | `transcript_style` | `str` | `"collapse"` | `c("expand", "collapse")` | Transcript display: collapse = merged, expand = all isoforms (one labelled row each) |
| `--transcript-show` | `transcript_show` | `str_list` | `NULL` | `NULL` | Transcript names to show in expand mode (comma-separated; default = all) |
| `--gene-biotype` | `gene_biotype` | `str_list` | `NULL` | `NULL` | Keep only genes with these GTF gene_biotype values (comma-separated, e.g. protein_coding,lncRNA) |
| `--exclude-genes` | `exclude_genes` | `str_list` | `NULL` | `NULL` | Drop genes whose name/id matches these regex patterns (comma-separated, e.g. ^Gm[0-9]+$) |
| `--gene-label-size` | `gene_label_size` | `num` | `NULL` | `NULL` | Gene label font size in mm (default: auto-fit to the gene panel row height) |
| `--max-reads` | `max_reads` | `int` | `NULL` | `c(1, 1000000000)` | Cap reads drawn in the reads panel per sample, leftmost first (default: all) |
| `--utr-height-ratio` | `utr_height_ratio` | `num` | `0.5` | `c(0, 1)` | UTR height relative to CDS height (default 0.5) |
| `--gene-palette` | `gene_palette` | `str` | `"browser"` | `NULL` | Gene color palette (default: browser blue) |
| `--gene-color` | `gene_color` | `str` | `NULL` | `NULL` | Gene-to-color mapping (Gene=#RRGGBB,...) |
| `--read-marker-size` | `read_marker_size` | `num` | `NULL` | `c(0, 20)` | Mark size anchor (modified dot 0.55x, canonical 0.65x; auto when unset) |
| `--marker-alpha` | `read_marker_alpha` | `num` | `1` | `c(0, 1)` | Marker transparency |
| `--amb-shape` | `ambig_shape` | `str` | `NULL` | `NULL` | Ambiguous mark shape (name or pch 0-25; default 19) |
| `--amb-color` | `ambig_color` | `str` | `"#999999"` | `NULL` | Ambiguous marker color |
| `--amb-size` | `ambig_size` | `num` | `NULL` | `c(0, 20)` | Ambiguous mark size |
| `--amb-alpha` | `ambig_alpha` | `num` | `0.5` | `c(0, 1)` | Ambiguous mark transparency |
| `--meth-shape` | `meth_shape` | `str` | `NULL` | `c("function (v) ", "v %in% c(\"circle\", \"triangle\", \"square\", \"diamond\") \|\| (grepl(\"^[0-9]+$\", ", " v) && as.integer(v) %in% 0:25)")` | Modified mark shape (name or pch 0-25) |
| `--unmeth-shape` | `unmeth_shape` | `str` | `NULL` | `c("function (v) ", "v %in% c(\"circle\", \"triangle\", \"square\", \"diamond\") \|\| (grepl(\"^[0-9]+$\", ", " v) && as.integer(v) %in% 0:25)")` | Unmodified mark shape (name or pch 0-25) |
| `--meth-fill` | `meth_fill` | `str` | `NULL` | `NULL` | Modified mark fill color |
| `--unmeth-fill` | `unmeth_fill` | `str` | `NULL` | `NULL` | Unmodified mark fill color |
| `--meth-color` | `meth_color` | `str` | `"#000000"` | `NULL` | Modified mark color |
| `--meth-size` | `meth_size` | `num` | `NULL` | `c(0, 20)` | Modified mark size (default 0.55 x read_marker_size) |
| `--meth-alpha` | `meth_alpha` | `num` | `NULL` | `c(0, 1)` | Modified mark transparency (NULL follows read_marker_alpha) |
| `--unmeth-color` | `unmeth_color` | `str` | `NULL` | `NULL` | Uniform color for unmodified marks (NULL = per-sample color) |
| `--unmeth-alpha` | `unmeth_alpha` | `num` | `0.45` | `c(0, 1)` | Unmodified mark transparency |
| `--unmeth-size` | `unmeth_size` | `num` | `NULL` | `c(0, 20)` | Unmodified mark size (default 0.65 x read_marker_size) |
| `--show-read-lines` | `show_read_lines` | `flag` | `TRUE` | `NULL` | Draw read backbone lines |
| `--no-read-lines` | `show_read_lines` | `neg_flag` | `TRUE` | `NULL` | Hide read backbone lines |
| `--read-line-type` | `read_line_type` | `str` | `"solid"` | `c("solid", "dashed", "dotted", "dotdash", "longdash", "twodash")` | Read line type |
| `--read-line-color` | `read_line_color` | `str` | `NULL` | `NULL` | Read backbone colour override (default: per-sample colours) |
| `--read-newstyle` | `read_newstyle` | `flag` | `FALSE` | `NULL` | Accessible-chromatin colouring mode |
| `--newstyle-meth-fill` | `newstyle_meth_fill` | `str` | `"#DC267F"` | `NULL` | Newstyle modified mark fill colour |
| `--newstyle-unmeth-fill` | `newstyle_unmeth_fill` | `str` | `"#648FFF"` | `NULL` | Newstyle canonical mark colour |
| `--reads-mask` | `reads_mask` | `str` | `NULL` | `NULL` | Mask read sub-intervals |
| `--smooth-alpha` | `smooth_line_alpha` | `num` | `1` | `c(0, 1)` | Smooth line transparency |
| `--smooth-linewidth` | `smooth_linewidth` | `num` | `1` | `c(0, 10)` | Smooth line width |
| `--x-axis-limits` | `x_axis_limits` | `num_list` | `NULL` | `NULL` | X-axis limits (min,max) |
| `--x-axis-breaks` | `x_axis_breaks` | `str` | `NULL` | `NULL` | X-axis tick breaks |
| `--x-axis-label` | `x_axis_label` | `str` | `NULL` | `NULL` | X-axis title |
| `--x-axis-label-size` | `x_axis_label_size` | `num` | `10` | `NULL` | X-axis title size |
| `--x-axis-text-size` | `x_axis_text_size` | `num` | `8` | `NULL` | X-axis tick label size |
| `--x-axis-text-angle` | `x_axis_text_angle` | `num` | `0` | `c(0, 360)` | X-axis tick label angle |
| `--x-axis-pos` | `x_axis_pos` | `str` | `"top"` | `c("bottom", "top")` | X-axis position |
| `--chr-axis` | `chr_axis` | `str` | `"default"` | `c("default", "ideogram")` | Chromosome axis strip on top |
| `--cytoband-file` | `cytoband_file` | `str` | `NULL` | `NULL` | UCSC cytoBand.txt(.gz) for --chr-axis ideogram |
| `--chr-ticklabels-pos` | `chr_ticklabels_pos` | `str` | `"below"` | `c("below", "above", "none")` | Ideogram tick-label position |
| `--width` | `width` | `num` | `10` | `c(1, 200)` | Plot width in inches |
| `--height` | `height` | `num` | `NULL` | `c(1, 200)` | Plot height in inches |
| `--svg` | `svg_output` | `flag` | `FALSE` | `NULL` | Output SVG format |
| `--ref` | `ref_fasta` | `str` | `NULL` | `NULL` | Reference genome FASTA |
| `--motif` | `motif` | `str` | `NULL` | `NULL` | Expected motif (e.g. CG); keeps only calls matching the reference context |
| `--motif-size` | `motif_size` | `int` | `NULL` | `c(1, 10)` | Motif size |
| `--gene` | `gene_name` | `str` | `NULL` | `NULL` | Auto-query gene coordinates |
| `--variants` | `vcf_file` | `str_list` | `NULL` | `NULL` | VCF file with variants (one per bam, or a single shared file) |
| `--variant-split` | `variant_split` | `str` | `NULL` | `NULL` | Variant ID for sample splitting |
| `--variant-type` | `variant_type` | `str_list` | `NULL` | `NULL` | Keep only these variant types (SNV/INDEL/DEL/DUP/INS/INV/BND) |
| `--variant-shape` | `variant_shape` | `str_list` | `NULL` | `NULL` | Marker pch per type: single pch or TYPE=pch pairs (e.g. DEL=25,INS=17) |
| `--split-strand` | `split_strand` | `flag` | `FALSE` | `NULL` | Split reads/frequency tracks by strand |
| `--strand-show` | `strand_show` | `str` | `"both"` | `c("both", "positive", "negative")` | Strand to draw when split: both/positive/negative |
| `--strand-colors` | `strand_colors` | `str_list` | `NULL` | `NULL` | Colors for + and - strands when split (one value tints the negative strand) |
| `--duplex` | `duplex` | `str` | `"all"` | `NULL` | Dorado duplex read selection (all/duplex/simplex) |
| `--variant-palette` | `variant_palette` | `str_list` | `"Set1"` | `NULL` | Variant marker colors by type: palette name or TYPE=color pairs |
| `--variant-size` | `variant_size` | `num` | `4` | `c(0.1, 20)` | Size of variant markers |
| `--show-phased` | `show_phased` | `flag` | `FALSE` | `NULL` | Split reads by haplotype (HP) |
| `--phased` | `show_phased` | `flag` | `FALSE` | `NULL` | (deprecated, use --show-phased) Split reads by haplotype (HP tag) |
| `--phase-colors` | `phase_colors` | `str_list` | `NULL` | `NULL` | Haplotype colors, positional or HP-keyed (HP1=red,HP2=blue) |
| `--phased-linewidth` | `phased_linewidth` | `num` | `1` | `c(0.1, 5)` | Line width of the phasediff difference curve |
| `--phasediff-ylim` | `phasediff_ylim` | `num_list` | `NULL` | `NULL` | Phasediff panel y range c(min,max), e.g. -0.02,0.5 (default adds a 0.02 gap below 0; ticks print from 0) |
| `--phasediff` | `show_phasediff` | `flag` | `FALSE` | `NULL` | Draw the HP1-vs-HP2 methylation difference panel (with --show-phased) |
| `--show-phaseset` | `show_phaseset` | `flag` | `FALSE` | `NULL` | Group by PS (phase set) as well as HP: reads from different phase blocks never share a group |
| `--ignore-ps` | `ignore_ps` | `flag` | `FALSE` | `NULL` | (deprecated, inverted; use --show-phaseset) Ignore PS tag |
| `--phase-labels` | `phase_labels` | `str_list` | `NULL` | `NULL` | HP label mapping: HP1=Name1,HP2=Name2 or 1:Dad,2:Mum |
| `--show-unphased` | `show_unphased` | `flag` | `FALSE` | `NULL` | Include unphased (HP=0) reads |
| `--include-unphased` | `show_unphased` | `flag` | `FALSE` | `NULL` | (deprecated, use --show-unphased) Include unphased reads |
| `--min-mapq` | `min_mapq` | `int` | `0` | `c(0, 60)` | Min mapping quality |
| `--no-exon-filter` | `exon_filter` | `neg_flag` | `TRUE` | `NULL` | Disable RNA exon-only mark filtering (gene track unaffected) |
| `--min-calls-per-read` | `min_mods_calls` | `int` | `0` | `c(0, 1000000)` | Min mod calls per read (0 keeps zero-call reads) |
| `--keep-read-flags` | `read_flags` | `str_list` | `"primary"` | `NULL` | Alignment classes kept in the reads panel, from primary duplicate secondary supplementary |
| `--no-merge-mates` | `merge_mates` | `neg_flag` | `TRUE` | `NULL` | Draw each alignment record on its own row (skip mate merging) |
| `--min-mod-frac` | `min_mods_frac` | `num` | `NULL` | `c(0, 1)` | Min modified fraction per read |
| `--max-mod-frac` | `max_mods_frac` | `num` | `NULL` | `c(0, 1)` | Max modified fraction per read |
| `--no-gene-track` | `show_gene_track` | `neg_flag` | `TRUE` | `NULL` | Hide gene annotation panel |
| `--gene-track-pos` | `gene_track_pos` | `str` | `"bottom"` | `c("top", "bottom")` | Gene track position: top or bottom |
| `--exon-height` | `exon_height` | `num` | `0.6` | `c(0, 5)` | Exon/CDS rectangle height (fraction of row height) |
| `--exon-color` | `exon_color` | `str` | `NULL` | `NULL` | Exon fill color (default: gene palette) |
| `--exon-color-by` | `exon_color_by` | `str` | `NULL` | `c("gene_name", "gene_id", "transcript_name")` | Color exons by gene/transcript |
| `--exon-color-palette` | `exon_color_palette` | `str` | `"Set2"` | `NULL` | Palette for exon-color-by mapping |
| `--intron-width` | `intron_width` | `num` | `0.8` | `c(0, 10)` | Intron line width |
| `--intron-color` | `intron_color` | `str` | `NULL` | `NULL` | Intron line color |
| `--intron-linetype` | `intron_linetype` | `str` | `"solid"` | `c("solid", "dashed", "dotted", "dotdash", "longdash", "twodash")` | Intron line type |
| `--arrow-size` | `arrow_size` | `num` | `1` | `c(0.1, 5)` | Strand arrow size (overall scale, default 1) |
| `--arrow-color` | `arrow_color` | `str` | `NULL` | `NULL` | Strand arrow color |
| `--arrow-type` | `arrow_type` | `str` | `"open"` | `c("closed", "open")` | Arrow head style |
| `--arrow-height-ratio` | `arrow_height_ratio` | `num` | `0.1` | `c(0.1, 3)` | Arrow height as fraction of CDS block height (default 0.1) |
| `--transcript-style` | `transcript_style` | `str` | `"collapse"` | `c("expand", "collapse")` | Gene transcript display: collapse = merged, expand = all isoforms (one labelled row each) |
| `--transcript-show` | `transcript_show` | `str_list` | `NULL` | `NULL` | Transcript names to show in expand mode (comma-separated; default = all) |
| `--gene-biotype` | `gene_biotype` | `str_list` | `NULL` | `NULL` | Keep only genes with these GTF gene_biotype values (comma-separated, e.g. protein_coding,lncRNA) |
| `--exclude-genes` | `exclude_genes` | `str_list` | `NULL` | `NULL` | Drop genes whose name/id matches these regex patterns (comma-separated, e.g. ^Gm[0-9]+$) |
| `--utr-height-ratio` | `utr_height_ratio` | `num` | `0.5` | `c(0, 1)` | UTR height relative to CDS height (default 0.5) |
| `--bed` | `bed_files` | `str_list` | `NULL` | `NULL` | BED annotation files (comma-separated) |
| `--bed-colors` | `bed_colors` | `str_list` | `NULL` | `NULL` | BED track fill colour(s) (comma-separated) |
| `--bed-order` | `bed_order` | `str_list` | `NULL` | `NULL` | BED track labels in top-to-bottom display order (comma-separated) |
| `--bed-height` | `bed_height` | `num` | `0.1` | `NULL` | BED track rectangle height as a fraction of a track row (default 0.1) |
| `--bed-space` | `bed_space` | `num` | `0.2` | `NULL` | Vertical gap between BED track rows (default 0.2) |
| `--links` | `link_files` | `str_list` | `NULL` | `NULL` | Link/loop files (comma-separated; BED-like or headered table with start/end, BED5 score maps to colour) |
| `--link-labels` | `link_labels` | `str_list` | `NULL` | `NULL` | Link track labels (comma-separated; default link1,link2,...) |
| `--link-colors` | `link_colors` | `str_list` | `NULL` | `NULL` | Static colour per link track (comma-separated; default Set1 palette) |
| `--link-color-col` | `link_color_col` | `str` | `"value"` | `NULL` | Numeric column for link colour mapping (default: value = BED5 score) |
| `--link-palette` | `link_palette` | `str_list` | `NULL` | `NULL` | Link signal gradient colours (2 = low,high; >2 = gradientn stops; default green-to-orange) |
| `--link-linewidth` | `link_linewidth` | `num` | `0.5` | `NULL` | Link arc line width (default 0.5) |
| `--link-linetype` | `link_linetype` | `str` | `"solid"` | `c("solid", "dashed", "dotted", "dotdash", "longdash", "twodash")` | Link arc line type |
| `--link-order` | `link_order` | `str_list` | `NULL` | `NULL` | Link track labels in top-to-bottom display order (comma-separated) |
| `--link-arc-orient` | `link_arc_orient` | `str` | `"down"` | `c("down", "up")` | Link arc opening direction (down = arch, up = valley) |
| `--link-arc-height` | `link_arc_height` | `num` | `0.5` | `c(0.05, 0.95)` | Link arc apex height as a fraction of a track row (default 0.5) |
| `--link-space` | `link_space` | `num` | `0.2` | `c(0, 5)` | Vertical gap between link track rows (default 0.2) |
| `--ht-matrix` | `ht_matrix` | `str` | `NULL` | `NULL` | RNAseq expression matrix file (tsv/csv; row or column names must match track labels) |
| `--ht-color` | `ht_color` | `str_list` | `c("#2166AC", "#B2182B")` | `NULL` | Expression heatmap gradient colours (low,high) |
| `--ht-color-range` | `ht_color_range` | `num_list` | `c(-2, 0, 2)` | `NULL` | Expression heatmap gradient breaks (e.g. -2,0,2) |
| `--ht-scale` | `ht_scale` | `str` | `"row"` | `c("row", "none")` | Expression heatmap scaling |
| `--ht-pos` | `ht_pos` | `str` | `"right"` | `c("right", "left")` | Expression heatmap placement beside the tracks |
| `--bw-labels` | `bw_labels` | `str_list` | `NULL` | `NULL` | Display labels (comma-separated) |
| `--bw-colors` | `bw_colors` | `str_list` | `NULL` | `NULL` | Fill colours (comma-separated hex or names) |
| `--bin-size` | `binSize` | `int` | `NULL` | `c(0, 1000000)` | Bin size for aggregation (NULL = full resolution) |
| `--bw-alpha` | `bw_alpha` | `num` | `0.7` | `c(0, 1)` | Fill transparency (0-1) |
| `--x-label` | `x_label` | `str` | `NULL` | `NULL` | X-axis label |
| `--bw-label-colors` | `bw_label_colors` | `str_list` | `"black"` | `NULL` | Track label colour (one per track, comma-separated) |
| `--width` | `width` | `num` | `10` | `NULL` | Plot width in inches |
| `--height` | `height` | `num` | `NULL` | `NULL` | Plot height in inches (auto if NULL) |
| `--ylim` | `ylim` | `str_list` | `NULL` | `NULL` | Y range: 'min,max' for all tracks, or per-track 'label:min-max' entries (comma-separated; labels = bw_labels) |
| `--y-scale` | `y_scale` | `str` | `"free"` | `c("free", "fixed")` | Y-axis scale: free (per-track) or fixed (shared) |
| `--motif` | `motif_files` | `str_list` | `NULL` | `NULL` | Directional motif track files (bigwig mode; comma-separated BED-like with a strand column) |
| `--motif-label` | `motif_labels` | `str_list` | `NULL` | `NULL` | Motif track labels (comma-separated; default basenames) |
| `--motif-strand-col` | `motif_strand_col` | `str` | `"strand"` | `NULL` | Column holding motif strand (+/-) |
| `--motif-height` | `motif_height` | `num` | `0.5` | `c(0.05, 0.95)` | Motif chevron height as a fraction of a track row (default 0.5) |
| `--motif-space` | `motif_space` | `num` | `0.2` | `c(0, 5)` | Vertical gap between motif track rows (default 0.2) |
| `--motif-color` | `motif_colors` | `str_list` | `NULL` | `NULL` | Motif chevron colour(s) |
| `--bw-order` | `bw_order` | `str_list` | `NULL` | `NULL` | Signal-track display order (comma-separated labels) |
| `--baseline-width` | `baseline_width` | `num` | `0.3` | `NULL` | Line width for the y=0 baseline |
| `--bw-ht` | `bw_ht` | `flag` | `FALSE` | `NULL` | Render as heatmap tiles instead of bars |
| `--bw-ht-low` | `bw_ht_low` | `str` | `"#FFF7EC"` | `NULL` | Heatmap low colour |
| `--bw-ht-high` | `bw_ht_high` | `str` | `"#1A1A6B"` | `NULL` | Heatmap high colour |
| `--back-color` | `back_color` | `flag` | `FALSE` | `NULL` | Add per-track background shading |
| `--no-back-color` | `back_color` | `neg_flag` | `FALSE` | `NULL` | No background shading |
| `--back-alpha` | `back_alpha` | `num` | `0.15` | `c(0, 1)` | Background shading transparency (0-1) |
| `--show-ylim` | `show_ylim` | `flag` | `TRUE` | `NULL` | Show y-axis range text inside each track |
| `--no-show-ylim` | `show_ylim` | `neg_flag` | `TRUE` | `NULL` | No in-track y-axis text |
| `--bw-label-pos` | `bw_label_pos` | `str` | `"strip"` | `c("strip", "inside", "none")` | Label position: strip, inside, or none |
| `--x-axis-pos` | `x_axis_pos` | `str` | `"top"` | `c("bottom", "top", "none")` | X-axis position: bottom, top, or none |
| `--x-label-pos` | `x_label_pos` | `str` | `"bottom"` | `c("bottom", "top", "none")` | X-axis label position: bottom, top, or none. 'top' promotes the x-label to a centred title and hides the region subtitle |
| `--grid` | `grid` | `flag` | `FALSE` | `NULL` | Show panel grid lines (default off: clean background) |
| `--x-axis-angle` | `x_axis_angle` | `num` | `0` | `c(0, 90)` | X-axis text angle (degrees) |
| `--x-axis-breaks` | `x_axis_breaks` | `str` | `NULL` | `NULL` | X-axis breaks: integer N or comma-separated positions |
| `--bw-space` | `bw_space` | `num` | `0.5` | `NULL` | Vertical spacing between tracks (cm) |
| `--panel-ratio` | `panel_ratio` | `num_list` | `NULL` | `NULL` | Panel height ratios (comma-separated) |

## annotate

| Flag / alias | R destination | Type | Effective default | Validation | Meaning |
|---|---|---|---|---|---|
| `--gtf` | `gtf_file` | `str` | `NULL` | `NULL` | GTF file (required) |
| `--cpg` | `cpg_file` | `str` | `NULL` | `NULL` | UCSC CpG island BED (cpgIslandExt) |
| `--tss-up` | `tss_up` | `int` | `2000` | `c(1, 1000000)` | Promoter upstream of TSS [bp] |
| `--tss-down` | `tss_down` | `int` | `1000` | `c(1, 1000000)` | Promoter downstream of TSS [bp] |
| `--promoter-level` | `promoter_level` | `str` | `"gene"` | `c("gene", "transcript")` | Promoter windows per gene or per transcript isoform |
| `--shore` | `shore` | `int` | `2000` | `c(1, 1000000)` | CpG shore width [bp] |
| `--shelf` | `shelf` | `int` | `2000` | `c(1, 1000000)` | CpG shelf width [bp] |
| `--downstream` | `downstream` | `int` | `2000` | `c(1, 1000000)` | Downstream window past TES [bp] |
| `--biotype` | `gene_biotype` | `str_list` | `NULL` | `NULL` | Gene biotype keep-list (comma-separated) |
| `--exclude-genes` | `exclude_genes` | `str_list` | `NULL` | `NULL` | Drop genes by name/id regex (comma-separated) |
| `--no-dedup` | `no_dedup` | `flag` | `FALSE` | `NULL` | Keep per-mod rows (dmr_test long tables annotate per row) |
| `--output` | `output` | `str` | `NULL` | `NULL` | Output TSV file |

## enrich

| Flag / alias | R destination | Type | Effective default | Validation | Meaning |
|---|---|---|---|---|---|
| `--gtf` | `gtf_file` | `str` | `NULL` | `NULL` | GTF file (required unless input is an annotate TSV) |
| `--cpg` | `cpg_file` | `str` | `NULL` | `NULL` | UCSC CpG island BED (reused for background annotation) |
| `--background` | `background` | `str` | `NULL` | `NULL` | Background regions (BED/TSV/annotate TSV) for the enrichment universe |
| `--no-features` | `no_features` | `flag` | `FALSE` | `NULL` | Skip feature-distribution enrichment |
| `--upkb` | `upkb` | `num` | `5` | `c(0, 1000)` | Gene window upstream of TSS [kb] |
| `--downkb` | `downkb` | `num` | `1` | `c(0, 1000)` | Gene window downstream of TES [kb] |
| `--go` | `go` | `flag` | `FALSE` | `NULL` | GO enrichment (needs clusterProfiler + org db installed) |
| `--kegg` | `kegg` | `flag` | `FALSE` | `NULL` | KEGG enrichment (needs clusterProfiler + org db installed) |
| `--ont` | `ont` | `str` | `"BP"` | `c("BP", "MF", "CC")` | GO ontology for --go |
| `--species` | `species` | `str` | `NULL` | `NULL` | Species for GO/KEGG (mouse, human, ...) |
| `--orgdb` | `orgdb` | `str` | `NULL` | `NULL` | org.Xx.eg.db package name (overrides --species) |
| `--keytype` | `keytype` | `str` | `"auto"` | `c("auto", "ENSEMBL", "SYMBOL", "ENTREZID")` | Gene id type |
| `--great` | `great` | `flag` | `FALSE` | `NULL` | GREAT online enrichment (needs rGREAT installed + internet) |
| `--genome` | `genome` | `str` | `"mm10"` | `NULL` | GREAT assembly name |
| `--plot` | `plot` | `str` | `"dotplot"` | `c("dotplot", "barplot", "lollipop", "none")` | Enrichment figure style (drawn next to the TSVs) |
| `--terms` | `terms` | `str_list` | `NULL` | `NULL` | Draw only these GO/KEGG terms (IDs or name fragments, comma-separated; |
| `--topn` | `topn` | `int` | `15` | `c(1, 500)` | Top rows per table (also feeds the AI prompt) |
| `--ai` | `ai` | `flag` | `FALSE` | `NULL` | AI interpretation of the results (needs an HTTP client installed) |
| `--ai-provider` | `ai_provider` | `str` | `NULL` | `c("anthropic", "openai")` | anthropic (default) or openai; env GG_MOD_AI_PROVIDER |
| `--ai-model` | `ai_model` | `str` | `NULL` | `NULL` | Model name; env GG_MOD_AI_MODEL (default claude-opus-5) |
| `--ai-base-url` | `ai_base_url` | `str` | `NULL` | `NULL` | API endpoint; env GG_MOD_AI_BASE_URL (OpenAI-compatible services) |
| `--output` | `output` | `str` | `NULL` | `NULL` | Output stem (files: <stem>_feature_enrichment.tsv, _gene_targets.tsv, |

## recommend

| Flag / alias | R destination | Type | Effective default | Validation | Meaning |
|---|---|---|---|---|---|
| `--goal` | `goal` | `str` | `NULL` | `NULL` | The biological question in one or two sentences (required) |
| `--samples` | `samples` | `str_list` | `NULL` | `NULL` | Sample labels matching the input files order (comma-separated) |
| `--species` | `species` | `str` | `NULL` | `NULL` | Species name (mouse, human, ...) for GO/KEGG step selection |
| `--genome` | `genome` | `str` | `NULL` | `NULL` | Genome build (mm10, hg38, ...) |
| `--mods` | `mods` | `str_list` | `NULL` | `NULL` | Modification types of interest (5mC, 6mA, m6A, ...) |
| `--constraints` | `constraints` | `str` | `NULL` | `NULL` | Extra constraints the plan must respect (quoted string) |
| `--no-ai` | `no_ai` | `flag` | `FALSE` | `NULL` | Skip the AI call: build the local heuristic skeleton instead |
| `--ai-provider` | `ai_provider` | `str` | `NULL` | `c("anthropic", "openai")` | anthropic (default) or openai; env GG_MOD_AI_PROVIDER |
| `--ai-model` | `ai_model` | `str` | `NULL` | `NULL` | Model name; env GG_MOD_AI_MODEL (default claude-opus-5) |
| `--ai-base-url` | `ai_base_url` | `str` | `NULL` | `NULL` | API endpoint; env GG_MOD_AI_BASE_URL (OpenAI-compatible services) |
| `--output` | `output` | `str` | `NULL` | `NULL` | Output stem (files: <stem>_plan.md and <stem>_plan.R) |

## metagene

| Flag / alias | R destination | Type | Effective default | Validation | Meaning |
|---|---|---|---|---|---|
| `--labels` | `labels` | `str_list` | `NULL` | `NULL` | Sample labels (comma-separated, matching the dirs) |
| `--gtf` | `gtf_file` | `str` | `NULL` | `NULL` | GTF file (genes collected over the data span) |
| `--chrom` | `chrom` | `str` | `NULL` | `NULL` | Chromosome (default: the unique chr in the data) |
| `--mods` | `mods` | `str` | `NULL` | `NULL` | Single mod type (default: first found) |
| `--upstream` | `upstream` | `int` | `2000` | `c(1, 1000000)` | Upstream flank [bp] |
| `--downstream` | `downstream` | `int` | `2000` | `c(1, 1000000)` | Downstream flank [bp] |
| `--n-bins` | `n_bins` | `int` | `40` | `c(1, 1000)` | Gene-body bins |
| `--flank-bins` | `flank_bins` | `int` | `20` | `c(1, 1000)` | Bins per flank |
| `--min-reads` | `min_reads` | `int` | `1` | `c(1, 1000000)` | Min calls per gene x bin |
| `--no-cluster` | `no_cluster` | `flag` | `FALSE` | `NULL` | Keep genomic row order (skip hclust) |
| `--max-rows` | `max_rows` | `int` | `2000` | `c(1, 1000000)` | Row cap (above it, genes truncate in genomic order) |
| `--palette` | `palette` | `str` | `"Blues"` | `NULL` | Fill palette |
| `--output` | `output` | `str` | `NULL` | `NULL` | Output file (extension picks the device; PNG advised >1000 genes) |

## annotation

| Flag / alias | R destination | Type | Effective default | Validation | Meaning |
|---|---|---|---|---|---|
| `--source` | `source` | `str` | `NULL` | `NULL` | Annotation source filter (GENCODE, Ensembl, Ensembl Plants, UCSC) |
| `--version` | `version` | `str` | `NULL` | `NULL` | Annotation version filter (e.g. v49) |
| `--type` | `type` | `str` | `"gtf"` | `c("gtf", "cytoband")` | Resource type: gtf (gene annotation) or cytoband (ideogram axis) |
| `--force` | `force` | `flag` | `FALSE` | `NULL` | Re-download even when the annotation is already cached |
| `--installed` | `installed` | `flag` | `FALSE` | `NULL` | List only annotations already in the local cache |
| `--path` | `path` | `flag` | `FALSE` | `NULL` | Print only the cached file path of the selected annotation |
