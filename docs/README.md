# ggMod Documentation

ggMod renders base-modification landscapes from long-read sequencing data: one reader call per input chemistry, then per-read locus figures, interval aggregation and DMR testing, genome-wide export, signal browsers and circular layouts — every figure a plain ggplot object. Start with [Getting started](get-started.md); it walks every core use case with representative figures on the curated local data.

## Guides

* [Getting started](get-started.md): what ggMod is for, installation, and a figure-first tour of every core use case
* [Curated local test data](test-data.md): real paths, shared setup, example windows and interval analysis
* [Data requirements](data-requirements.md): input files needed for each mode
* [Input data and readers](input-data.md): which reader for which file, supported formats (BAM MM/ML, RNA, C/T, bedMethyl, modkit extract), the reader API, `.modcalls`/`.modpos` intermediates, call classification, motifs and mod-space transforms
* [Locus plots](locus-plots.md): `plot_locus()` in depth: every panel, phasing, strand/variant splitting, RNA mode, the full parameter reference
* [bigWig browser](bigwig-browser.md): `plot_bigwig()` signal tracks, heatmap mode, BED/link/motif panels, the ideogram chromosome axis, the full parameter reference
* [MultiOmics browser](multiomics.md): integrated signal/read plots and per-block settings
* [Aggregation and statistics](analysis.md): interval aggregation (segmeth), DMR testing, KS tests, per-read summaries, methylation entropy, region annotation and enrichment (GO/KEGG/GREAT, AI interpretation)
* [Other plots](other-plots.md): interval analyses (segplot/scatter/heatmap), QC composites, gene-body metagene, the composable `layer_*()`/`panel_*()` API
* [Output formats and plot semantics](formats-semantics.md): output file formats, the classification and plotting rules every figure follows, performance notes

## Reference

* [Function reference](reference/README.md): every exported function, parameter/default, result, caveat and example
* [Modification types](modifications.md): the mod registry, name spelling, dual-threshold classification and the "marks" counter
* [Data and execution contracts](contracts.md): schemas, coordinates, denominators, missingness and side effects
* [Feature matrix](feature-matrix.md): R/CLI/WebUI/MCP support and workflow boundaries
* [Source module reference](reference/modules.md): all R modules, internal signatures and dependencies; [native backend](reference/native.md)
* [CLI reference](cli-reference.md): all 10 CLI modes, flag tables and defaults
* [CLI, WebUI and development](cli-webui-dev.md): command-line usage, the Shiny web interface, and development/contribution notes
* [MCP design record](mcp-plan.md): the JSON-RPC server design (user manual: [MCP server](../inst/mcp/README.md))

The authoritative developer reference is `AGENTS.md` (repo-local, not shipped). For function-level help in R, see `?plot_locus`, `?plot_bigwig`, `?run_segmeth`, etc.
