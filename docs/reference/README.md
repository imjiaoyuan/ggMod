# Function reference


This index covers all **133 exported functions**. Each card has the full
source signature, one row per formal parameter, return contract, usage limits
and a curated example. The *Returns* row of each card is the authoritative
result contract.

Examples use `source("docs/reference-data.R")` from the repository root.
`local` uses curated data; `synthetic` demonstrates a small artificial input;
`external` needs user data; `optional`/`network` need dependencies/services;
`interactive` starts an application; `cache` needs installed annotation;
`destructive` removes cached files; `deprecated` shows a retained legacy API.
The latter examples are templates and are not run by the local example driver.

| Function | Purpose | Module | Example prerequisites |
|---|---|---|---|
| [ai_complete](enrichment.md#ai_complete) | One completion call over either protocol | `calc-interpret.R` | network |
| [annotate_regions](enrichment.md#annotate_regions) | Annotate genomic regions by gene feature and CpG context | `calc-annotate.R` | local |
| [annotation_path](annotations.md#annotation_path) | Resolve a genome id to a cached annotation file | `io-annot.R` | cache |
| [arrange_plots](summaries.md#arrange_plots) | Arrange ggplots into a composite layout | `pl-qc.R` | local |
| [as_regions](readers.md#as_regions) | Coerce input into a regions object | `const.R` | local |
| [assign_region_genes](enrichment.md#assign_region_genes) | Assign regions to genes by TSS proximity (GREAT-style) | `calc-enrich.R` | local |
| [auto_mod_space](transforms.md#auto_mod_space) | Calculate auto mod-space spacing | `xfm-modspace.R` | synthetic |
| [auto_smooth_window_size](transforms.md#auto_smooth_window_size) | Auto-calculate smooth window size from mod-space size | `xfm-smooth.R` | synthetic |
| [bigwig_chroms](readers.md#bigwig_chroms) | List chromosome names in a bigWig file | `io-bigwig.R` | local |
| [build_mod_space_link_data](transforms.md#build_mod_space_link_data) | Build data for the mod-space link panel | `xfm-modspace.R` | synthetic |
| [build_mod_space_map](transforms.md#build_mod_space_map) | Build the mapping between genomic and mod-space coordinates | `xfm-modspace.R` | synthetic |
| [calculate_bam_coverage](readers.md#calculate_bam_coverage) | Calculate read coverage from a BAM file over a genomic region | `io-bam-core.R` | local |
| [clear_bedmethyl_cache](readers.md#clear_bedmethyl_cache) | Clear the in-session bedMethyl read cache | `io-bedmethyl.R` | synthetic |
| [clear_extract_cache](readers.md#clear_extract_cache) | Clear the in-session modkit extract read cache | `io-extract.R` | synthetic |
| [combine_mod_data](summaries.md#combine_mod_data) | Combine per-call data.frames for multi-sample QC plots | `pl-qc.R` | local |
| [create_frequency_data](layers.md#create_frequency_data) | Create frequency binned data | `pl-track-coverage.R` | local |
| [custom_mod_plot](locus.md#custom_mod_plot) | Create custom modification plot from scratch | `pl-locus.R` | local |
| [dmr_test](statistics.md#dmr_test) | Two-sample DMR significance test on segmeth results | `calc-segmeth.R` | local |
| [enrich_features](enrichment.md#enrich_features) | Feature-distribution enrichment of annotated regions | `calc-enrich.R` | local |
| [enrich_go](enrichment.md#enrich_go) | GO enrichment over region-associated genes (optional extension) | `calc-enrich.R` | optional |
| [enrich_great](enrichment.md#enrich_great) | GREAT genomic-region enrichment, online (optional extension) | `calc-enrich.R` | network |
| [enrich_kegg](enrichment.md#enrich_kegg) | KEGG pathway enrichment over region-associated genes (optional extension) | `calc-enrich.R` | network |
| [expand_motif](transforms.md#expand_motif) | Expand an IUPAC motif into literal k-mers | `mod-motif.R` | synthetic |
| [generate_window](transforms.md#generate_window) | Sliding window and smoothing utilities | `xfm-smooth.R` | synthetic |
| [ggMod_cli](themes-entrypoints.md#ggmod_cli) | Run the ggMod CLI | `cli.R` | synthetic |
| [ggmod_agent](themes-entrypoints.md#ggmod_agent) | Run a minimal ggMod agent from one natural-language request | `agent.R` | network |
| [ggmod_ai_setup](themes-entrypoints.md#ggmod_ai_setup) | Store the AI endpoint credentials in the user config file | `calc-interpret.R` | local |
| [install_annotation](annotations.md#install_annotation) | Download and index a built-in annotation | `io-annot.R` | network |
| [interpret_enrichment](enrichment.md#interpret_enrichment) | AI interpretation of annotation and enrichment results | `calc-interpret.R` | network |
| [ks_test_meth](statistics.md#ks_test_meth) | Kolmogorov-Smirnov test between two methylation distributions | `calc-stats.R` | synthetic |
| [ks_test_segmeth](statistics.md#ks_test_segmeth) | Kolmogorov-Smirnov test between two samples of a segmeth result | `calc-stats.R` | local |
| [layer_bed_annotations](readers.md#layer_bed_annotations) | Create a ggplot2 layer for BED annotations | `io-bed.R` | local |
| [layer_coverage](layers.md#layer_coverage) | Add coverage track layer | `pl-track-coverage.R` | local |
| [layer_frequency_track](layers.md#layer_frequency_track) | Add frequency track layer | `pl-track-coverage.R` | local |
| [layer_gene_model](layers.md#layer_gene_model) | Add gene model layer | `pl-track-gene.R` | local |
| [layer_mod_link](layers.md#layer_mod_link) | Add mod-space link panel layer | `pl-track-smooth.R` | local |
| [layer_mod_marks](layers.md#layer_mod_marks) | Add modification marks layer | `pl-track-read.R` | local |
| [layer_raw_probability](layers.md#layer_raw_probability) | Add raw modification probability heatmap layer | `pl-track-smooth.R` | local |
| [layer_read_segments](layers.md#layer_read_segments) | Add read segment layer | `pl-track-read.R` | local |
| [layer_smoothed_frequency](layers.md#layer_smoothed_frequency) | Add smoothed methylation fraction layer | `pl-track-smooth.R` | local |
| [layer_smoothed_heatmap](layers.md#layer_smoothed_heatmap) | Add smoothed methylation heatmap layer | `pl-track-smooth.R` | local |
| [list_annotations](annotations.md#list_annotations) | List built-in annotations and their local status | `io-annot.R` | synthetic |
| [load_gtf_genes](readers.md#load_gtf_genes) | Load genes from a GTF file for a genomic region | `io-gtf.R` | local |
| [mask_meth_frac](transforms.md#mask_meth_frac) | Mask methylation fraction data at low-coverage positions | `xfm-smooth.R` | synthetic |
| [methylation_entropy](statistics.md#methylation_entropy) | Methylation entropy over sliding windows | `calc-stats.R` | local |
| [mod_frame_x](transforms.md#mod_frame_x) | Map mod-space ranks onto the drawn genome frame | `xfm-modspace.R` | synthetic |
| [mod_to_genomic](transforms.md#mod_to_genomic) | Convert mod-space index back to genomic position | `xfm-modspace.R` | synthetic |
| [new_regions](readers.md#new_regions) | Create a regions object | `const.R` | local |
| [pack_bed_annotations](readers.md#pack_bed_annotations) | Pack BED annotations to avoid overlapping labels | `io-bed.R` | local |
| [panel_coverage](locus.md#panel_coverage) | Coverage track panel | `pl-locus.R` | local |
| [panel_genes](locus.md#panel_genes) | Gene model + BED annotation panel | `pl-locus.R` | local |
| [panel_mod_freq](locus.md#panel_mod_freq) | Per-modification frequency panel (per-mod frequency peaks) | `pl-locus.R` | synthetic |
| [panel_mod_link](locus.md#panel_mod_link) | Mod-space link panel | `pl-locus.R` | local |
| [panel_raw_prob](locus.md#panel_raw_prob) | Raw probability / LLR panel | `pl-locus.R` | local |
| [panel_reads](locus.md#panel_reads) | Read alignment + modification marks panel | `pl-locus.R` | local |
| [panel_smooth](locus.md#panel_smooth) | Smoothed methylation fraction panel | `pl-locus.R` | local |
| [plan_analysis](enrichment.md#plan_analysis) | AI-recommended analysis plan (orchestration, one level above `interpret_enrichment()`) | `calc-recommend.R` | local |
| [plot_annotation_bar](summaries.md#plot_annotation_bar) | Bar plot of region annotation categories | `pl-dmr.R` | local |
| [plot_bed](browsers.md#plot_bed) | Visualize BED intervals as stacked tracks | `pl-bed.R` | local |
| [plot_bigwig](browsers.md#plot_bigwig) | Multi-track bigwig signal browser plot | `pl-bigwig.R` | local |
| [plot_bigwig_grid](browsers.md#plot_bigwig_grid) | Plot bigwig tracks for multiple regions or genes in a grid | `pl-bigwig.R` | local |
| [plot_circos](browsers.md#plot_circos) | Circular genome methylation plot | `pl-circular.R` | local |
| [plot_circos_bigwig](browsers.md#plot_circos_bigwig) | Circular bigWig signal browser | `pl-circular.R` | local |
| [plot_composite](summaries.md#plot_composite) | Plot composite TE methylation profiles | `pl-composite.R` | external |
| [plot_cooccurrence](summaries.md#plot_cooccurrence) | Plot modification co-occurrence per read | `pl-qc.R` | local |
| [plot_correlation](summaries.md#plot_correlation) | Sample correlation heatmap from segmeth data | `pl-qc.R` | local |
| [plot_dmr_heatmap](summaries.md#plot_dmr_heatmap) | Heatmap of up/down DMR methylation across the two samples | `pl-dmr.R` | local |
| [plot_dmr_volcano](summaries.md#plot_dmr_volcano) | Volcano plot of a two-sample DMR result | `pl-dmr.R` | local |
| [plot_enrich_barplot](summaries.md#plot_enrich_barplot) | Enrichment barplot | `pl-enrich.R` | local |
| [plot_enrich_dotplot](summaries.md#plot_enrich_dotplot) | Enrichment dotplot (bubble chart) | `pl-enrich.R` | local |
| [plot_enrich_genes](summaries.md#plot_enrich_genes) | Enrichment category bubbling (clusterProfiler emap/cnet alternative) | `pl-enrich.R` | optional |
| [plot_enrich_lollipop](summaries.md#plot_enrich_lollipop) | Enrichment lollipop | `pl-enrich.R` | local |
| [plot_enrichment](enrichment.md#plot_enrichment) | One-shot region enrichment plot (assign → GO/KEGG/GREAT → native dotplot) | `calc-enrich.R` | optional |
| [plot_genome_track](summaries.md#plot_genome_track) | Plot modification track for a genomic region | `pl-qc.R` | local |
| [plot_haplotype](summaries.md#plot_haplotype) | Haplotype methylation comparison scatter | `pl-haplotype.R` | local |
| [plot_link](browsers.md#plot_link) | Visualize genomic coordinate links as curved arcs | `pl-link.R` | synthetic |
| [plot_locus](locus.md#plot_locus) | Per-read nanopore methylation visualization (locus plot) | `pl-locus.R` | local |
| [plot_locus_6ma](locus.md#plot_locus_6ma) | 6mA A/G-substitution locus viewer | `pl-locus.R` | external |
| [plot_locus_dna](locus.md#plot_locus_dna) | DNA / RNA variants of [plot_locus()] | `pl-locus.R` | local |
| [plot_locus_rna](locus.md#plot_locus_rna) | DNA / RNA variants of [plot_locus()] | `pl-locus.R` | external |
| [plot_metagene](summaries.md#plot_metagene) | Plot global modification profile along reads | `pl-qc.R` | local |
| [plot_metagene_genes](summaries.md#plot_metagene_genes) | Gene-body methylation profile with flanks | `pl-metagene.R` | local |
| [plot_metagene_heatmap](summaries.md#plot_metagene_heatmap) | Gene-body metagene heatmap | `pl-metagene-heatmap.R` | local |
| [plot_meth_heatmap](summaries.md#plot_meth_heatmap) | Methylation heatmap across intervals and samples | `pl-heatmap.R` | local |
| [plot_meth_scatter](summaries.md#plot_meth_scatter) | Pairwise sample methylation comparison scatter | `pl-scatter.R` | local |
| [plot_mod_composition](summaries.md#plot_mod_composition) | Plot modification composition (donut or pie) | `pl-qc.R` | local |
| [plot_mod_density](summaries.md#plot_mod_density) | Plot modification probability distributions | `pl-qc.R` | local |
| [plot_mod_frequency](summaries.md#plot_mod_frequency) | Plot modification frequency per chromosome | `pl-qc.R` | local |
| [plot_mod_landscape](summaries.md#plot_mod_landscape) | Plot modification landscape across chromosomes | `pl-qc.R` | local |
| [plot_motif](browsers.md#plot_motif) | Directional motif track | `pl-motif.R` | local |
| [plot_multiomics](browsers.md#plot_multiomics) | Integrated genome-browser view: bigWig tracks + nanopore read methylation | `pl-multiomics.R` | local |
| [plot_scatter](summaries.md#plot_scatter) | Deprecated alias for [plot_meth_scatter()] | `pl-scatter.R` | local |
| [plot_scoredist](summaries.md#plot_scoredist) | Plot modification score distributions | `pl-scoredist.R` | local |
| [plot_segplot](summaries.md#plot_segplot) | Segment methylation plot (strip / violin / ridge) | `pl-segplot.R` | local |
| [plot_summary_composite](summaries.md#plot_summary_composite) | Composite summary methylation plots (2 figures, 7 plots total) | `pl-qc.R` | local |
| [prepare_per_read_data](layers.md#prepare_per_read_data) | Prepare data for per-read visualization | `pl-track-read.R` | local |
| [print_annotations](annotations.md#print_annotations) | Built-in annotation catalogue (console view) | `io-annot.R` | synthetic |
| [read_ag_bam](readers.md#read_ag_bam) | Extract A/G substitution 6mA data from a BAM file | `io-agbam.R` | external |
| [read_bed_annotations](readers.md#read_bed_annotations) | BED annotation utilities | `io-bed.R` | local |
| [read_bedmethyl](readers.md#read_bedmethyl) | Read a modkit pileup bedMethyl file for a genomic region | `io-bedmethyl.R` | external |
| [read_bigwig](readers.md#read_bigwig) | Read bigwig signal for a genomic region | `io-bigwig.R` | local |
| [read_ct_bam](readers.md#read_ct_bam) | Extract C/T substitution methylation data from a WGBS/EM-seq BAM file | `io-ctbam.R` | external |
| [read_cytoband](readers.md#read_cytoband) | Read UCSC cytoband annotations | `io-bed.R` | local |
| [read_expr_matrix](readers.md#read_expr_matrix) | Read a gene expression matrix for the bigwig side heatmap | `io-parse.R` | external |
| [read_mod_bam](readers.md#read_mod_bam) | Read modification data from a nanopore DNA BAM file | `io-dna-bam.R` | local |
| [read_modcalls](readers.md#read_modcalls) | Read per-call modification data from .modcalls directory | `io-modcalls.R` | local |
| [read_modkit_dmr](readers.md#read_modkit_dmr) | Read a modkit dmr output file | `io-dmr.R` | external |
| [read_modkit_extract](readers.md#read_modkit_extract) | Read per-read modification calls from a modkit extract TSV for a region | `io-extract.R` | external |
| [read_modkit_segments](readers.md#read_modkit_segments) | Read modkit dmr -segment output | `io-dmr.R` | external |
| [read_modpos](readers.md#read_modpos) | Read per-position summary data from .modpos directory | `io-modpos.R` | local |
| [read_rna_bam](readers.md#read_rna_bam) | Extract modification data from an RNA BAM file | `io-rna-bam.R` | external |
| [remove_annotation](annotations.md#remove_annotation) | Remove a cached built-in annotation | `io-annot.R` | destructive |
| [resolve_motif](transforms.md#resolve_motif) | Resolve a named motif preset to its IUPAC motif | `mod-motif.R` | synthetic |
| [run_mcp_server](themes-entrypoints.md#run_mcp_server) | Run the ggMod MCP server over stdio | `mcp-protocol.R` | interactive |
| [run_pipeline](transforms.md#run_pipeline) | Run the full extraction pipeline on one or more BAM files | `proc-pipeline.R` | deprecated |
| [run_segmeth](statistics.md#run_segmeth) | Segment methylation aggregation | `calc-segmeth.R` | local |
| [run_webui](themes-entrypoints.md#run_webui) | Launch the ggMod web interface | `cli.R` | interactive |
| [save_plot](themes-entrypoints.md#save_plot) | Save a ggplot object using its width/height attributes | `cli.R` | local |
| [slide_window](transforms.md#slide_window) | Compute sliding window methylation fraction | `xfm-smooth.R` | synthetic |
| [smooth_np](transforms.md#smooth_np) | Apply numpy-style convolution smoothing | `xfm-smooth.R` | synthetic |
| [subsample_mod_space](transforms.md#subsample_mod_space) | Filter mod-space map to display ticks at regular intervals | `xfm-modspace.R` | synthetic |
| [summarize_mod_positions](readers.md#summarize_mod_positions) | Summarize modification data by genomic position | `io-modpos.R` | local |
| [summarize_read_mods](statistics.md#summarize_read_mods) | Per-read modification summary | `calc-stats.R` | local |
| [summarize_region_features](enrichment.md#summarize_region_features) | Summarise the feature/CpG distribution of annotated regions | `calc-annotate.R` | local |
| [theme_chrom](themes-entrypoints.md#theme_chrom) | Unified ggMod ggplot2 theme | `pl-themes.R` | synthetic |
| [theme_ggmod](themes-entrypoints.md#theme_ggmod) | Unified ggMod ggplot2 theme | `pl-themes.R` | synthetic |
| [theme_nanopre](themes-entrypoints.md#theme_nanopre) | Unified ggMod ggplot2 theme | `pl-themes.R` | synthetic |
| [theme_track](themes-entrypoints.md#theme_track) | Unified ggMod ggplot2 theme | `pl-themes.R` | synthetic |
| [to_mod_space](transforms.md#to_mod_space) | Mod-space coordinate system Convert genomic positions to mod-space indices | `xfm-modspace.R` | synthetic |
| [write_modcalls](readers.md#write_modcalls) | Write per-call modification data to .modcalls directory | `io-modcalls.R` | local |
| [write_modpos](readers.md#write_modpos) | Write per-position summary data to .modpos directory | `io-modpos.R` | local |
| [write_segmeth](statistics.md#write_segmeth) | Write segmeth results to TSV | `calc-segmeth.R` | local |
| [write_wgmeth](statistics.md#write_wgmeth) | Write genome-wide methylation data in standard formats | `calc-wgmeth.R` | local |

## Maintenance

Edit R roxygen comments for parameter/return descriptions and
`docs/reference-notes.json` for curated examples/caveats. Regenerate R help,
install the current package, then run:

```sh
python3 docs/build_reference.py
python3 docs/build_reference.py --check
```

The generator checks public-function/parameter/return coverage and inventories
all top-level named R functions plus registered C calls. It does not prove
semantic completeness or exercise external services. Runtime example results
are produced separately by `Rscript docs/run_reference_examples.R`.

[Module and internal-symbol inventory](modules.md) · [Native backend](native.md) · [CLI specification](cli.md)
