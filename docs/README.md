# ggMod Documentation

Start here:

* [Data requirements](data-requirements.md): input files needed for each mode
* [Input data and readers](input-data.md): supported formats (BAM MM/ML, RNA, C/T, bedMethyl, modkit extract), the reader API, `.modcalls`/`.modpos` intermediates, call classification, motifs and mod-space transforms
* [Aggregation and statistics](analysis.md): interval aggregation (segmeth), DMR testing, KS tests, per-read summaries, methylation entropy, region annotation and enrichment (GO/KEGG/GREAT, AI interpretation)
* [Locus plots](locus-plots.md): `plot_locus()` in depth: every panel, phasing, strand/variant splitting, RNA mode, the full parameter reference
* [bigWig browser](bigwig-browser.md): `plot_bigwig()` signal tracks, heatmap mode, BED/link/motif panels, the ideogram chromosome axis, the full parameter reference
* [Other plots](other-plots.md): interval analyses (segplot/scatter/heatmap), QC composites, gene-body metagene, the composable `layer_*()`/`panel_*()` API
* [Output formats and plot semantics](formats-semantics.md): output file formats, the classification and plotting rules every figure follows, performance notes

Reference:

* [Modification types](modifications.md): the mod registry, name spelling, dual-threshold classification and the "marks" counter
* [CLI reference](cli-reference.md): all 10 CLI modes with every flag and default
* [CLI, WebUI and development](cli-webui-dev.md): command-line usage, the Shiny web interface, and development/contribution notes
* [MCP design notes](mcp-plan.md): the JSON-RPC server design (user manual: `inst/mcp/README.md`)

The authoritative developer reference is `AGENTS.md` (repo-local, not shipped). For function-level help in R, see `?plot_locus`, `?plot_bigwig`, `?run_segmeth`, etc.
