# Source modules and internal functions


The package has 66 R source modules and 584 top-level named
function definitions (133 exported, 451 internal).
Anonymous/nested callbacks are implementation details, not additional public APIs.
The following inventory records module responsibility, static package call
dependencies, exported interfaces and every internal signature. Internal names
are not a stable user API. Follow source links for implementation and callers;
a dependency shown here is a syntactic call, not necessarily an executed path.

## Data flow

```text
BAM / conversion / text readers -> call tables -> caches / statistics / figures
BED + GTF -> region annotation -> gene assignment / enrichment -> optional AI
bigWig + annotations -> signal browsers / circos / integrated composition
CLI / WebUI / MCP -> selected installed R APIs -> native .Call hot paths
```

## agent.R

Minimal in-session agent: OpenAI-compatible tool loop over four meta tools that execute allow-listed ggMod functions, plus on-demand schema loading and the user credential file.

Source: [R/agent.R](../../R/agent.R)

Public API: [ggmod_agent](themes-entrypoints.md#ggmod_agent).

Direct package-call dependencies: `calc-interpret.R`, `calc-recommend.R`, `const.R`, `mcp-api.R`, `mcp-discovery.R`, `mcp-registry.R`, `mcp-validate.R`.

| Internal function | Signature | Purpose / documented result |
|---|---|---|
| [.agent_tool_defs](../../R/agent.R#L12) | `.agent_tool_defs()` | Minimal in-session agent: OpenAI-compatible tool loop over four meta tools that execute allow-listed ggMod functions, plus on-demand schema loading and the user credential file |
| [.agent_tool_schema](../../R/agent.R#L56) | `.agent_tool_schema(name)` | Minimal in-session agent: OpenAI-compatible tool loop over four meta tools that execute allow-listed ggMod functions, plus on-demand schema loading and the user credential file |
| [.agent_result](../../R/agent.R#L62) | `.agent_result(text, artifacts = list(), error = FALSE, summary = NULL)` | Minimal in-session agent: OpenAI-compatible tool loop over four meta tools that execute allow-listed ggMod functions, plus on-demand schema loading and the user credential file |
| [.agent_error_text](../../R/agent.R#L67) | `.agent_error_text(text)` | Minimal in-session agent: OpenAI-compatible tool loop over four meta tools that execute allow-listed ggMod functions, plus on-demand schema loading and the user credential file |
| [.agent_help_text](../../R/agent.R#L73) | `.agent_help_text(name, max_chars = 14000L)` | Minimal in-session agent: OpenAI-compatible tool loop over four meta tools that execute allow-listed ggMod functions, plus on-demand schema loading and the user credential file |
| [.agent_tool_catalog](../../R/agent.R#L104) | `.agent_tool_catalog(args, session)` | Minimal in-session agent: OpenAI-compatible tool loop over four meta tools that execute allow-listed ggMod functions, plus on-demand schema loading and the user credential file |
| [.agent_tool_help](../../R/agent.R#L133) | `.agent_tool_help(args, session)` | Minimal in-session agent: OpenAI-compatible tool loop over four meta tools that execute allow-listed ggMod functions, plus on-demand schema loading and the user credential file |
| [.agent_format_manifest](../../R/agent.R#L148) | `.agent_format_manifest(manifest)` | Minimal in-session agent: OpenAI-compatible tool loop over four meta tools that execute allow-listed ggMod functions, plus on-demand schema loading and the user credential file |
| [.agent_tool_call](../../R/agent.R#L183) | `.agent_tool_call(args, session)` | Minimal in-session agent: OpenAI-compatible tool loop over four meta tools that execute allow-listed ggMod functions, plus on-demand schema loading and the user credential file |
| [.agent_tool_find](../../R/agent.R#L208) | `.agent_tool_find(args, session)` | Minimal in-session agent: OpenAI-compatible tool loop over four meta tools that execute allow-listed ggMod functions, plus on-demand schema loading and the user credential file |
| [.agent_run_meta_tool](../../R/agent.R#L231) | `.agent_run_meta_tool(name, args, session)` | Minimal in-session agent: OpenAI-compatible tool loop over four meta tools that execute allow-listed ggMod functions, plus on-demand schema loading and the user credential file |
| [.agent_chat](../../R/agent.R#L249) | `.agent_chat(cfg, messages, tools, max_tokens, timeout_sec, max_retries = 3L)` | Minimal in-session agent: OpenAI-compatible tool loop over four meta tools that execute allow-listed ggMod functions, plus on-demand schema loading and the user credential file |
| [.agent_new_session](../../R/agent.R#L293) | `.agent_new_session(output_dir = NULL)` | Minimal in-session agent: OpenAI-compatible tool loop over four meta tools that execute allow-listed ggMod functions, plus on-demand schema loading and the user credential file |
| [.agent_inventory](../../R/agent.R#L306) | `.agent_inventory(files = NULL, session, max_files = 30L)` | Minimal in-session agent: OpenAI-compatible tool loop over four meta tools that execute allow-listed ggMod functions, plus on-demand schema loading and the user credential file |
| [.agent_system_prompt](../../R/agent.R#L332) | `.agent_system_prompt(inventory, output_dir)` | Minimal in-session agent: OpenAI-compatible tool loop over four meta tools that execute allow-listed ggMod functions, plus on-demand schema loading and the user credential file |
| [print.ggMod_agent_result](../../R/agent.R#L519) | `print.ggMod_agent_result(x, ...)` | Minimal in-session agent: OpenAI-compatible tool loop over four meta tools that execute allow-listed ggMod functions, plus on-demand schema loading and the user credential file |

## calc-annotate.R

Strand-aware gene-feature/TSS annotation and CpG-island context assignment with deterministic category precedence.

Source: [R/calc-annotate.R](../../R/calc-annotate.R)

Public API: [annotate_regions](enrichment.md#annotate_regions), [summarize_region_features](enrichment.md#summarize_region_features).

Direct package-call dependencies: `const.R`, `io-bed.R`, `io-dmr.R`, `io-gtf.R`.

| Internal function | Signature | Purpose / documented result |
|---|---|---|
| [read_regions_file](../../R/calc-annotate.R#L21) | `read_regions_file(path)` | BED files (plain or gzipped) stream through `read_bed_annotations()`; modkit dmr pair/multi outputs (by their "chrom\tstart\tend\tname\tscore" header or the 14-column headerless schema) parse through `read_modkit_dmr()`; anything else is read as a headered TSV and validated later by `coerce_regions()` (segmeth/dmr_test exports, chrom/start/end tables). |
| [looks_like_modkit_dmr](../../R/calc-annotate.R#L46) | `looks_like_modkit_dmr(path)` | Strand-aware gene-feature/TSS annotation and CpG-island context assignment with deterministic category precedence |
| [coerce_regions](../../R/calc-annotate.R#L79) | `coerce_regions(x, dedupe = TRUE)` | Accepts a `dmr_test()`/`run_segmeth()` result (seg_* columns, one row per interval x modification), a data.frame with chrom/start/end (or chr/start/end), or a file path. Long-format inputs are collapsed to unique regions unless `dedupe = FALSE`. |
| [gtf_cache_key](../../R/calc-annotate.R#L133) | `gtf_cache_key(gtf_file, chr, transcript_style, gene_biotype, exclude_genes)` | Strand-aware gene-feature/TSS annotation and CpG-island context assignment with deterministic category precedence |
| [gtf_cache_get](../../R/calc-annotate.R#L144) | `gtf_cache_get(key)` | Strand-aware gene-feature/TSS annotation and CpG-island context assignment with deterministic category precedence |
| [gtf_cache_put](../../R/calc-annotate.R#L154) | `gtf_cache_put(key, genes)` | Strand-aware gene-feature/TSS annotation and CpG-island context assignment with deterministic category precedence |
| [gtf_cache_clear](../../R/calc-annotate.R#L167) | `gtf_cache_clear()` | Strand-aware gene-feature/TSS annotation and CpG-island context assignment with deterministic category precedence |
| [collect_gtf_genes](../../R/calc-annotate.R#L191) | `collect_gtf_genes(gtf_file, regions, gene_biotype = NULL, exclude_genes = NULL, transcript_style = "collapse", verbose = TRUE)` | `load_gtf_genes()` is window-scoped (one tabix query per call), so loading a whole-genome GTF is never necessary: query once per chromosome the regions touch. Thousands of scattered regions cost a handful of queries instead of one per cluster, and Distal Intergenic stays correct because the whole chromosome's genes are in hand. Chromosome-wide parses are cached for the session (keys carry the file's mtime/size and the style/filters, LRU-capped), so the repeated `annotate_regions()` / `assign_region_genes()` calls of one analysis parse the GTF once. |
| [flatten_transcript_entries](../../R/calc-annotate.R#L256) | `flatten_transcript_entries(gene_list)` | Transcript-level annotation: every isoform's TSS opens its own promoter window and exon/intron membership is judged per transcript. This flattens `load_gtf_genes(transcript_style = "expand")` output into feature_intervals-compatible entries that carry the parent gene fields, so the per-transcript promoters feed the same annotation loop. |
| [utr_intervals](../../R/calc-annotate.R#L298) | `utr_intervals(gene_list, side = c("5", "3"))` | Mirrors the UTR derivation used by the gene-model layer (setdiff of exons vs CDS); the 5'/3' split compares each UTR piece against the CDS extent so mixed exons (CDS + UTR in one exon) land on the right side. Non-coding genes have no UTR rows and fall through to Exon/Intron. |
| [feature_intervals](../../R/calc-annotate.R#L346) | `feature_intervals(gene_list, class, tss_up, tss_down, downstream)` | Build the interval table for one feature class over all genes |
| [.empty_intervals](../../R/calc-annotate.R#L397) | `.empty_intervals()` | Strand-aware gene-feature/TSS annotation and CpG-island context assignment with deterministic category precedence |
| [cpg_contexts](../../R/calc-annotate.R#L411) | `cpg_contexts(region_gr, cpg_file, shore = 2000L, shelf = 2000L)` | Overlap-based precedence Island > Shore > Shelf, with the UCSC convention of 2 kb shores flanking the island and 2 kb shelves flanking the shores. Regions matching nothing are Open Sea and carry the distance to the nearest island. |

## calc-enrich.R

Gene assignment and native feature enrichment, optional GO/KEGG/GREAT wrappers and one-shot enrichment figures. Target/background choice belongs to the caller.

Source: [R/calc-enrich.R](../../R/calc-enrich.R)

Public API: [enrich_features](enrichment.md#enrich_features), [assign_region_genes](enrichment.md#assign_region_genes), [enrich_go](enrichment.md#enrich_go), [enrich_kegg](enrichment.md#enrich_kegg), [enrich_great](enrichment.md#enrich_great), [plot_enrichment](enrichment.md#plot_enrichment).

Direct package-call dependencies: `calc-annotate.R`, `const.R`, `pl-themes.R`.

| Internal function | Signature | Purpose / documented result |
|---|---|---|
| [.assign_genes_one](../../R/calc-enrich.R#L168) | `.assign_genes_one(regions, gtf_file, upstream_kb, downstream_kb, gene_biotype, exclude_genes, verbose)` | Region-to-gene assignment for one region set |
| [.need_packages](../../R/calc-enrich.R#L252) | `.need_packages(pkgs)` | Require optional packages at runtime, with a manual install hint |
| [.gene_ids](../../R/calc-enrich.R#L266) | `.gene_ids(x)` | Extract gene ids from the accepted target/universe inputs |
| [.auto_key_type](../../R/calc-enrich.R#L277) | `.auto_key_type(ids)` | Detect Ensembl vs symbol ids (Ensembl first: symbols never match ^ENS) |
| [.resolve_org_db](../../R/calc-enrich.R#L285) | `.resolve_org_db(species, org_db)` | Resolve the org.*.eg.db package name from species / direct argument |
| [.map_to_entrez](../../R/calc-enrich.R#L301) | `.map_to_entrez(ids, key_type, org_db)` | Map ids to ENTREZID through clusterProfiler::bitr with loss accounting |
| [get_s3_method](../../R/calc-enrich.R#L737) | `get_s3_method(generic, class)` | Locate an S3 method in the package namespaces that register it |

## calc-interpret.R

AI provider/key/base-URL resolution, Anthropic/OpenAI HTTP protocols and enrichment interpretation. Remote calls are explicit and optional.

Source: [R/calc-interpret.R](../../R/calc-interpret.R)

Public API: [ggmod_ai_setup](themes-entrypoints.md#ggmod_ai_setup), [ai_complete](enrichment.md#ai_complete), [interpret_enrichment](enrichment.md#interpret_enrichment).

Direct package-call dependencies: `calc-annotate.R`, `const.R`.

| Internal function | Signature | Purpose / documented result |
|---|---|---|
| [ai_config](../../R/calc-interpret.R#L26) | `ai_config(provider = NULL, api_key = NULL, base_url = NULL, model = NULL, provider_default = "anthropic")` | Resolution order: explicit argument > environment variable > config file (see `ggmod_ai_setup`) > default. Environment variables: `GG_MOD_AI_PROVIDER` (`"anthropic"` or `"openai"`), `GG_MOD_AI_API_KEY` (the provider-native `ANTHROPIC_API_KEY` / `OPENAI_API_KEY` work as fallbacks), `GG_MOD_AI_BASE_URL` (for proxies / alternative OpenAI-compatible services), `GG_MOD_AI_MODEL`. `GG_MOD_AI_CONFIG` overrides the config-file location. |
| [ai_config_file](../../R/calc-interpret.R#L78) | `ai_config_file()` | AI provider/key/base-URL resolution, Anthropic/OpenAI HTTP protocols and enrichment interpretation |
| [ai_config_read](../../R/calc-interpret.R#L84) | `ai_config_read(path = ai_config_file())` | AI provider/key/base-URL resolution, Anthropic/OpenAI HTTP protocols and enrichment interpretation |
| [.need_ai_client](../../R/calc-interpret.R#L154) | `.need_ai_client()` | Detect an available HTTP client (priority: httr2 > httr > curl, + jsonlite) |
| [.ai_post_once](../../R/calc-interpret.R#L180) | `.ai_post_once(client, url, headers, body, timeout_sec)` | AI provider/key/base-URL resolution, Anthropic/OpenAI HTTP protocols and enrichment interpretation |
| [.ai_header](../../R/calc-interpret.R#L209) | `.ai_header(headers, name)` | AI provider/key/base-URL resolution, Anthropic/OpenAI HTTP protocols and enrichment interpretation |
| [.ai_sse_state](../../R/calc-interpret.R#L219) | `.ai_sse_state(provider)` | AI provider/key/base-URL resolution, Anthropic/OpenAI HTTP protocols and enrichment interpretation |
| [.ai_sse_line](../../R/calc-interpret.R#L230) | `.ai_sse_line(state, line)` | AI provider/key/base-URL resolution, Anthropic/OpenAI HTTP protocols and enrichment interpretation |
| [.ai_sse_feed](../../R/calc-interpret.R#L262) | `.ai_sse_feed(state, chunk)` | AI provider/key/base-URL resolution, Anthropic/OpenAI HTTP protocols and enrichment interpretation |
| [.ai_post_stream](../../R/calc-interpret.R#L278) | `.ai_post_stream(client, cfg, url, headers, body, timeout_sec)` | AI provider/key/base-URL resolution, Anthropic/OpenAI HTTP protocols and enrichment interpretation |
| [.ai_request_body](../../R/calc-interpret.R#L298) | `.ai_request_body(cfg, prompt, system_prompt, max_tokens, stream)` | AI provider/key/base-URL resolution, Anthropic/OpenAI HTTP protocols and enrichment interpretation |
| [build_interpretation_prompt](../../R/calc-interpret.R#L427) | `build_interpretation_prompt(annotated = NULL, feature_enrichment = NULL, gene_assignment = NULL, go_results = NULL, kegg_results = NULL, great_results = NULL, dmr_table = NULL, top_n = 15L, extra_context = NULL, max_chars = 15000L)` | Pure string building (offline-testable). Blocks are capped row-wise and the whole prompt is hard-capped at `max_chars` characters. |
| [interpretation_missing_sections](../../R/calc-interpret.R#L534) | `interpretation_missing_sections(text)` | Report requested interpretation sections missing from a markdown answer |
| [print.ggMod_interpretation](../../R/calc-interpret.R#L670) | `print.ggMod_interpretation(x, ...)` | AI provider/key/base-URL resolution, Anthropic/OpenAI HTTP protocols and enrichment interpretation |

## calc-recommend.R

Inventory-driven analysis planning, local heuristic fallback, capability allow-list and reproducible script generation. AI receives inventory metadata.

Source: [R/calc-recommend.R](../../R/calc-recommend.R)

Public API: [plan_analysis](enrichment.md#plan_analysis).

Direct package-call dependencies: `calc-interpret.R`, `const.R`.

| Internal function | Signature | Purpose / documented result |
|---|---|---|
| [mod_capability_catalogue](../../R/calc-recommend.R#L19) | `mod_capability_catalogue()` | Pure data (offline-testable): every exported entry point the model may recommend, with its role, key arguments and when it applies. Kept as a deliberate allow-list - the model cannot invent functions that are not listed here, and a new export only needs one new entry to become recommendable. |
| [describe_inventory_entry](../../R/calc-recommend.R#L166) | `describe_inventory_entry(entry)` | Describe one inventory entry for the prompt (name, size, assay, provenance) |
| [guess_inventory_kind](../../R/calc-recommend.R#L191) | `guess_inventory_kind(path)` | Guess the file kind from its extension (prompt hint only, never a gate) |
| [build_recommendation_prompt](../../R/calc-recommend.R#L213) | `build_recommendation_prompt(inventory, goal, species = NULL, genome = NULL, mods = NULL, samples = NULL, constraints = NULL, max_chars = 15000L)` | Pure string building (offline-testable like build_interpretation_prompt). |
| [qvec](../../R/calc-recommend.R#L296) | `qvec(x)` | Quote a character vector as R source: c("a", "b") argument text |
| [qstr](../../R/calc-recommend.R#L307) | `qstr(x)` | Inventory-driven analysis planning, local heuristic fallback, capability allow-list and reproducible script generation |
| [build_heuristic_plan](../../R/calc-recommend.R#L314) | `build_heuristic_plan(inventory, goal, species = NULL, genome = NULL, mods = NULL, samples = NULL)` | Used when `ai = FALSE` and as the offline-testable core of the recommendation. Builds a deterministic plan from the inventory kinds. |
| [plan_arg_literal](../../R/calc-recommend.R#L515) | `plan_arg_literal(v)` | Inventory-driven analysis planning, local heuristic fallback, capability allow-list and reproducible script generation |
| [normalize_plan_args](../../R/calc-recommend.R#L535) | `normalize_plan_args(args)` | Inventory-driven analysis planning, local heuristic fallback, capability allow-list and reproducible script generation |
| [validate_plan_args](../../R/calc-recommend.R#L559) | `validate_plan_args(fun, args)` | Inventory-driven analysis planning, local heuristic fallback, capability allow-list and reproducible script generation |
| [validate_plan_script](../../R/calc-recommend.R#L597) | `validate_plan_script(script)` | Validate a generated plan script (parses, ggMod calls resolve to exports) |
| [synthesize_plan_script](../../R/calc-recommend.R#L668) | `synthesize_plan_script(steps)` | Inventory-driven analysis planning, local heuristic fallback, capability allow-list and reproducible script generation |
| [parse_recommendation_json](../../R/calc-recommend.R#L681) | `parse_recommendation_json(txt)` | Parse the JSON plan returned by the model |
| [format_recommendation_md](../../R/calc-recommend.R#L744) | `format_recommendation_md(plan)` | Render a plan object to markdown (CLI file + webui view) |
| [print.ggMod_plan](../../R/calc-recommend.R#L883) | `print.ggMod_plan(x, ...)` | Inventory-driven analysis planning, local heuristic fallback, capability allow-list and reproducible script generation |

## calc-segmeth.R

Batched interval aggregation, BED interval merging for scanning, optional GMM bimodality and two-sample Fisher tests. Separates call-position and read-overlap counts.

Source: [R/calc-segmeth.R](../../R/calc-segmeth.R)

Public API: [run_segmeth](statistics.md#run_segmeth), [write_segmeth](statistics.md#write_segmeth), [dmr_test](statistics.md#dmr_test).

Direct package-call dependencies: `RcppExports.R`, `const.R`, `io-bam-core.R`, `io-parse.R`, `io-rna-bam.R`.

| Internal function | Signature | Purpose / documented result |
|---|---|---|
| [mixmodel_gmm](../../R/calc-segmeth.R#L11) | `mixmodel_gmm(fracs, reg_covar = 1e-04, max_iter = 500L, tol = 1e-04)` | Fit 1D Gaussian Mixture Model via EM algorithm |
| [merge_interval_ranges](../../R/calc-segmeth.R#L26) | `merge_interval_ranges(df, gap = 1000)` | Reduces N individual BAM index lookups to M << N merged region lookups. Reads are later split back to original intervals by start position. |
| [parse_segmeth_cols](../../R/calc-segmeth.R#L794) | `parse_segmeth_cols(col_names)` | Column format is `{sample}_{mod}_methfrac`. The sample is everything before the last two underscore-separated tokens; the mod is the second-to-last token. |

## calc-stats.R

KS comparison, per-read modification summaries and k-site methylation-pattern entropy. Statistical units and missing/low-coverage values matter.

Source: [R/calc-stats.R](../../R/calc-stats.R)

Public API: [ks_test_meth](statistics.md#ks_test_meth), [ks_test_segmeth](statistics.md#ks_test_segmeth), [summarize_read_mods](statistics.md#summarize_read_mods), [methylation_entropy](statistics.md#methylation_entropy).

Direct package-call dependencies: `RcppExports.R`, `calc-segmeth.R`, `const.R`.


## calc-wgmeth.R

Whole-genome/selected-alignment aggregation into headered seven-column BED-style or four-column DSS summaries. Output coordinate conventions differ by format.

Source: [R/calc-wgmeth.R](../../R/calc-wgmeth.R)

Public API: [write_wgmeth](statistics.md#write_wgmeth).

Direct package-call dependencies: `RcppExports.R`, `io-dna-bam.R`, `io-rna-bam.R`.


## cli.R

Mode flag specifications, strict parsing, plot export, dispatch and the installed-package WebUI launcher. Only advertised modes/flags are CLI operations.

Source: [R/cli.R](../../R/cli.R)

Public API: [save_plot](themes-entrypoints.md#save_plot), [ggMod_cli](themes-entrypoints.md#ggmod_cli), [run_webui](themes-entrypoints.md#run_webui).

Direct package-call dependencies: `calc-annotate.R`, `calc-enrich.R`, `calc-interpret.R`, `calc-recommend.R`, `calc-segmeth.R`, `const.R`, `io-annot.R`, `io-bed.R`, `io-gtf.R`, `io-parse.R`.

| Internal function | Signature | Purpose / documented result |
|---|---|---|
| [flag_spec](../../R/cli.R#L12) | `flag_spec(flags, dest, type = c("flag", "neg_flag", "str", "num", "int", "str_list", "num_list", "named_num_list"), default = NULL, help = "", validate = NULL, category = "")` | Define a CLI flag specification |
| [shared_specs](../../R/cli.R#L34) | `shared_specs()` | Mode flag specifications, strict parsing, plot export, dispatch and the installed-package WebUI launcher |
| [parse_flag_args](../../R/cli.R#L54) | `parse_flag_args(args, specs, start_idx = 1L)` | Parse CLI arguments according to flag specifications |
| [format_one_spec](../../R/cli.R#L183) | `format_one_spec(s)` | Format a single flag spec for help output |
| [format_default](../../R/cli.R#L201) | `format_default(val, type)` | Format a default value for display |
| [format_help_from_specs](../../R/cli.R#L228) | `format_help_from_specs(title, usage, specs, footer = NULL, file = "")` | Format help text from flag specifications |
| [resolve_output_path](../../R/cli.R#L262) | `resolve_output_path(output, svg_output = FALSE, default_stem = "ggmod_output", default_ext = ".pdf")` | Resolve output path with SVG support |
| [locus_specs](../../R/cli.R#L299) | `locus_specs()` | Locus mode CLI flag specifications |
| [print_locus_help](../../R/cli.R#L1036) | `print_locus_help()` | Print locus mode help text |
| [parse_locus_args](../../R/cli.R#L1089) | `parse_locus_args(args)` | Parse CLI arguments for locus (default) mode |
| [bigwig_specs](../../R/cli.R#L1318) | `bigwig_specs()` | Mode flag specifications, strict parsing, plot export, dispatch and the installed-package WebUI launcher |
| [print_bigwig_help](../../R/cli.R#L1684) | `print_bigwig_help()` | Mode flag specifications, strict parsing, plot export, dispatch and the installed-package WebUI launcher |
| [parse_ylim_flag](../../R/cli.R#L1704) | `parse_ylim_flag(x)` | `min,max` stays a length-2 numeric (the historical form); entries shaped `label:min-max` become a named list of per-track windows for `plot_bigwig` (labels must match `bw_labels`; tracks left out keep their free data-driven scale). Mixing the two forms is rejected - one or the other. |
| [parse_bigwig_args](../../R/cli.R#L1732) | `parse_bigwig_args(args)` | Parse CLI arguments for bigwig mode |
| [segmeth_specs](../../R/cli.R#L1892) | `segmeth_specs()` | Mode flag specifications, strict parsing, plot export, dispatch and the installed-package WebUI launcher |
| [print_segmeth_help](../../R/cli.R#L1956) | `print_segmeth_help()` | Print segmeth mode help text |
| [parse_segmeth_args](../../R/cli.R#L1969) | `parse_segmeth_args(args)` | Parse CLI arguments for segmeth mode |
| [wgmeth_specs](../../R/cli.R#L2034) | `wgmeth_specs()` | Mode flag specifications, strict parsing, plot export, dispatch and the installed-package WebUI launcher |
| [print_wgmeth_help](../../R/cli.R#L2082) | `print_wgmeth_help()` | Print wgmeth mode help text |
| [parse_wgmeth_args](../../R/cli.R#L2095) | `parse_wgmeth_args(args)` | Parse CLI arguments for wgmeth mode |
| [annotate_specs](../../R/cli.R#L2151) | `annotate_specs()` | annotate mode CLI flag specifications |
| [print_annotate_help](../../R/cli.R#L2206) | `print_annotate_help()` | Print annotate mode help text |
| [parse_annotate_args](../../R/cli.R#L2218) | `parse_annotate_args(args)` | Parse CLI arguments for annotate mode |
| [enrich_specs](../../R/cli.R#L2253) | `enrich_specs()` | enrich mode CLI flag specifications |
| [print_enrich_help](../../R/cli.R#L2350) | `print_enrich_help()` | Print enrich mode help text |
| [parse_enrich_args](../../R/cli.R#L2366) | `parse_enrich_args(args)` | Parse CLI arguments for enrich mode |
| [.run_enrich_cli](../../R/cli.R#L2408) | `.run_enrich_cli(parsed)` | Execute the enrich CLI pipeline (writes the requested output files) |
| [metagene_specs](../../R/cli.R#L2528) | `metagene_specs()` | metagene mode CLI flag specifications |
| [print_metagene_help](../../R/cli.R#L2587) | `print_metagene_help()` | Print metagene mode help text |
| [parse_metagene_args](../../R/cli.R#L2601) | `parse_metagene_args(args)` | Parse CLI arguments for metagene mode |
| [recommend_specs](../../R/cli.R#L2647) | `recommend_specs()` | AI (or heuristic) analysis orchestration: ggMod reads the data inventory and the stated goal, then writes a step-by-step plan plus a runnable R script. Files are positional (comma-separated for multiple), like other modes' inputs. |
| [print_recommend_help](../../R/cli.R#L2698) | `print_recommend_help()` | Print recommend mode help text |
| [parse_recommend_args](../../R/cli.R#L2713) | `parse_recommend_args(args)` | Parse CLI arguments for recommend mode |
| [.run_recommend_cli](../../R/cli.R#L2751) | `.run_recommend_cli(parsed)` | Run the recommend subcommand: plan + script to disk |
| [annotation_specs](../../R/cli.R#L2781) | `annotation_specs()` | Annotation mode CLI flag specifications |
| [print_annotation_help](../../R/cli.R#L2812) | `print_annotation_help()` | Print annotation mode help text |
| [parse_annotation_args](../../R/cli.R#L2841) | `parse_annotation_args(args)` | Parse CLI arguments for annotation mode |
| [run_annotation_cli](../../R/cli.R#L2863) | `run_annotation_cli(parsed)` | Run annotation mode |
| [multiomics_specs](../../R/cli.R#L2919) | `multiomics_specs()` | Mode flag specifications, strict parsing, plot export, dispatch and the installed-package WebUI launcher |
| [print_multiomics_help](../../R/cli.R#L2968) | `print_multiomics_help()` | Mode flag specifications, strict parsing, plot export, dispatch and the installed-package WebUI launcher |
| [positional_tokens](../../R/cli.R#L2984) | `positional_tokens(args, specs, start_idx = 1L)` | Mode flag specifications, strict parsing, plot export, dispatch and the installed-package WebUI launcher |
| [parse_multiomics_args](../../R/cli.R#L3006) | `parse_multiomics_args(args)` | Mode flag specifications, strict parsing, plot export, dispatch and the installed-package WebUI launcher |

## const.R

Modification registry and S3 constructors. Initialises the shared SAM-code mapping used by R and C; region constructors define annotation input currency.

Source: [R/const.R](../../R/const.R)

Public API: [new_regions](readers.md#new_regions), [as_regions](readers.md#as_regions).

Direct package-call dependencies: `RcppExports.R`, `calc-annotate.R`.

| Internal function | Signature | Purpose / documented result |
|---|---|---|
| [mod_name](../../R/const.R#L151) | `mod_name(code)` | Get full modification name from code |
| [mod_base](../../R/const.R#L159) | `mod_base(code)` | Get canonical base for a modification code |
| [mod_color](../../R/const.R#L167) | `mod_color(mod)` | Get color for a modification type |
| [mod_code_to_name](../../R/const.R#L186) | `mod_code_to_name(code, rna_mode = FALSE)` | Resolve a mod-code token to its display name, DNA- or RNA-aware. |
| [mod_name_to_code](../../R/const.R#L200) | `mod_name_to_code(name)` | Resolve any user-facing name or raw code to its canonical code token. |
| [canonical_mod_names](../../R/const.R#L218) | `canonical_mod_names(mods, rna_mode = FALSE)` | Accepts canonical names ("5mC","6mA","m6A"), raw SAM/MM codes ("m","a", "21839") and registered synonyms ("PseU","inosine"), case-insensitively — a wrong-case token like "6ma" would otherwise filter out everything and render an empty plot. Unknown tokens warn (listing the valid names) and pass through unchanged. |
| [clean_chrom](../../R/const.R#L239) | `clean_chrom(x)` | Format chromosome names consistently |
| [chrom_factor](../../R/const.R#L248) | `chrom_factor(x)` | Sort chromosomes in natural order |
| [new_modcalls](../../R/const.R#L260) | `new_modcalls(df)` | Create a modcalls object |
| [new_modpos](../../R/const.R#L270) | `new_modpos(df)` | Create a modpos object |
| [%||%](../../R/const.R#L320) | `%\|\|%(x, y)` | Modification registry and S3 constructors |
| [default_labels](../../R/const.R#L323) | `default_labels(bam_paths)` | Modification registry and S3 constructors |
| [.onLoad](../../R/const.R#L351) | `.onLoad(libname, pkgname)` | Modification registry and S3 constructors |

## io-agbam.R

A/G conversion reader for 6mA chemistry. Infers molecule orientation from conversions and applies reference adenine/partner-thymine rules.

Source: [R/io-agbam.R](../../R/io-agbam.R)

Public API: [read_ag_bam](readers.md#read_ag_bam).

Direct package-call dependencies: `RcppExports.R`, `io-bam-core.R`.

| Internal function | Signature | Purpose / documented result |
|---|---|---|
| [parse_ag_bam_chunk](../../R/io-agbam.R#L28) | `parse_ag_bam_chunk(chunk, meth_thresh = 0.8, can_thresh = 0.8, min_qual = 0, mds = NULL)` | The adenines are located from the **reference** (an MD tag is decoded against the CIGAR for this) and the methylation state is read off the query base of the adenine the molecule actually carries. A-to-G conversion is the 6mA mirror of bisulfite C-to-T: an unconverted `A` on the read means 6mA, a converted `G` means canonical. The molecular class is decided once per read from the direction its conversions run (reference `A`->`G` vs reference `T`->`C`), because a non-directional library puts both molecule classes in the same BAM: a forward molecule carries its adenine at the reference `A` (`A` = modified, `G` = canonical), a reverse molecule at the reference `T` (`T` = modified, `C` = canonical). Calls land on the adenine they describe, so the forward class contributes `strand = "+"` calls at reference `A` and the reverse class `strand = "-"` calls at reference `T`. Reads without an MD tag yield no calls; query bases other than the two expected ones (SNP or sequencing error) are skipped. |

## io-annot.R

Built-in assembly catalogue and user-cache lifecycle. Explicit source/version/type selection distinguishes download, lookup and removal.

Source: [R/io-annot.R](../../R/io-annot.R)

Public API: [list_annotations](annotations.md#list_annotations), [install_annotation](annotations.md#install_annotation), [annotation_path](annotations.md#annotation_path), [remove_annotation](annotations.md#remove_annotation), [print_annotations](annotations.md#print_annotations).

Direct package-call dependencies: `const.R`, `io-gtf.R`.

| Internal function | Signature | Purpose / documented result |
|---|---|---|
| [annotation_cache_dir](../../R/io-annot.R#L26) | `annotation_cache_dir()` | Honours `GG_MOD_ANNOTATION_DIR` first (CI, shared installs), then the user-level cache dir from `tools::R_user_dir()` — never the package install, which is read-only and wiped on reinstall. |
| [annotation_registry](../../R/io-annot.R#L44) | `annotation_registry()` | One row per selectable annotation. GTFs come from GENCODE (human/mouse, the main long-read references) or Ensembl (everything else); `default` marks the entry a bare genome id resolves to. |
| [annotation_genomes](../../R/io-annot.R#L150) | `annotation_genomes()` | Built-in assembly catalogue and user-cache lifecycle |
| [.annotation_file](../../R/io-annot.R#L162) | `.annotation_file(row)` | Built-in assembly catalogue and user-cache lifecycle |
| [.annotation_row_dir](../../R/io-annot.R#L171) | `.annotation_row_dir(genome)` | Built-in assembly catalogue and user-cache lifecycle |
| [.annotation_cache_path](../../R/io-annot.R#L175) | `.annotation_cache_path(row)` | Cached path for one catalogue row (whether or not it exists) |
| [resolve_annotation_row](../../R/io-annot.R#L187) | `resolve_annotation_row(genome, source = NULL, version = NULL, type = "gtf")` | Pick the catalogue row matching a genome, optionally a source/version |

## io-bam-core.R

Shared indexed BAM scanning, tag normalisation, CIGAR depth and read-selection utilities. DNA/RNA readers share these helpers; coverage counts alignments rather than modification calls.

Source: [R/io-bam-core.R](../../R/io-bam-core.R)

Public API: [calculate_bam_coverage](readers.md#calculate_bam_coverage).

Direct package-call dependencies: `RcppExports.R`, `const.R`, `io-ctbam.R`, `pl-track-read.R`.

| Internal function | Signature | Purpose / documented result |
|---|---|---|
| [assert_bam_index](../../R/io-bam-core.R#L13) | `assert_bam_index(bam_path)` | Assert that a BAM index (.bai or .csi) exists, with alternate-path fallback |
| [empty_mod_data](../../R/io-bam-core.R#L34) | `empty_mod_data()` | Returns a zero-row data.frame with the standard mod-data column schema. |
| [mod_tag_fields](../../R/io-bam-core.R#L51) | `mod_tag_fields()` | SAM mod tags are case-sensitive: uppercase `MM`/`ML` (2021 spec draft, dorado/guppy default) and lowercase `Mm`/`Ml` (current SAM spec, samtools >= 1.13 rewrite output) are DISTINCT tags. Request both so either flavour parses; `coalesce_mod_tags` merges them. |
| [coalesce_mod_tags](../../R/io-bam-core.R#L65) | `coalesce_mod_tags(tag)` | scanBam tag matching is case-sensitive, so a BAM whose reads carry `Mm`/`Ml` (current SAM spec) yields an all-NA `MM` and the C parsers silently find no modifications. After requesting both variants (see `mod_tag_fields`), fold the lowercase flavour into the uppercase names when the uppercase one is entirely absent. |
| [assert_mod_tags](../../R/io-bam-core.R#L102) | `assert_mod_tags(chunk, bam_path = NULL, region = NULL)` | The MM/ML C parsers index the per-read tag vectors, so a chunk whose reads have no MM tag at all (a plain or bisulfite/EM-seq BAM passed as a nanopore modification BAM) dies deep in C with an unreadable "attempt access index 0/0 in STRING_ELT". This chunk-level check turns that into an actionable message naming the file. Read-level holes are fine: when some reads carry the tag and others do not, scanBam returns a full-length vector with `NA` at the untagged reads, which the C loop skips. |
| [subset_scanbam_chunk](../../R/io-bam-core.R#L135) | `subset_scanbam_chunk(chunk, keep)` | Keeps the `what` fields (qname, flag, pos, cigar, seq, qual, mapq, rname, ...) and every `tag` entry aligned. List-valued tags (e.g. ML) are subset with `lapply(x, `[`, keep)`. Used for strand-split and tag-based read filtering before the C batch calls. |
| [parse_region_bounds](../../R/io-bam-core.R#L164) | `parse_region_bounds(region)` | Accepts one or more "chr:start-end" strings (comma-separated in a single string or as a character vector; thousands separators like "chr17:43,042,295-43,127,364" are tolerated). Disjoint regions stay separate - the index is queried once per window, so calls between two windows on one chromosome are not pulled in. Overlapping windows collapse in `build_which_granges()` so the index does not return a read twice. |
| [build_which_granges](../../R/io-bam-core.R#L207) | `build_which_granges(chroms, region_parsed)` | `region` overrides `chroms` for a chromosome listed in both - the whole-chromosome `chroms` entry would otherwise widen the indexed scan back out. |
| [duplex_keep](../../R/io-bam-core.R#L246) | `duplex_keep(chunk, mode = c("all", "duplex", "simplex"))` | dx == 1 marks duplex reads; dx == -1/0 or a missing tag marks simplex (or non-duplex) reads. |
| [read_bams_stacked](../../R/io-bam-core.R#L278) | `read_bams_stacked(bam_paths, reader, ..., sample_labels = NULL, verbose = TRUE)` | Dispatches a single-file reader (read_mod_bam()/read_rna_bam()/ read_ct_bam()) over a vector of paths and stacks the frames with a `sample` factor column - the same convention combine_mod_data() established, so every multi-sample QC plot splits on it unchanged. Sample names come from the paths' names, falling back to the file basename (sans extension), de-duplicated via make.unique(). An explicit `sample_labels` vector overrides the name resolution entirely (named paths still win per-slot: naming a path is the most local statement). |
| [read_bam_chunked](../../R/io-bam-core.R#L367) | `read_bam_chunked(bam_path, sbp, max_reads, process_chunk, empty_result, empty_warn_msg, verbose = TRUE, scan_msg = "Scanning BAM file: ")` | Shared skeleton for read_mod_bam / read_rna_bam / read_ct_bam: opens the BAM with a yield size, repeatedly scanBam-chunks it, applies `process_chunk` to each chunk, and rbinds the non-empty results. `process_chunk(chunk)` must return a data.frame (possibly 0-row) or NULL; NULL/0-row chunks are skipped. `total_reads` counts every scanned chunk's reads (DNA/RNA semantics) and the `max_reads` cap bounds every chunk, so a region-restricted scan (`which` in `sbp`) is capped too. |
| [process_bam_chunk](../../R/io-bam-core.R#L466) | `process_bam_chunk(chunk, meth_thresh = 0.8, can_thresh = 0.8, ct_bam = FALSE, mods = NULL, keep_ambiguous = FALSE, duplex = c("all", "duplex", "simplex"), bam_path = NULL)` | Process a single chunk of BAM data |
| [parse_ml_tag](../../R/io-bam-core.R#L571) | `parse_ml_tag(ml_values)` | Parse ML tag into probability values |
| [deltas_to_positions](../../R/io-bam-core.R#L588) | `deltas_to_positions(seq, base, deltas, from_three_prime = FALSE)` | Convert delta values to read-position indices for a given base type |
| [parse_read_mods](../../R/io-bam-core.R#L605) | `parse_read_mods(seq, flag, mm_string, ml_values)` | Parse all modifications from a single BAM record |

## io-bed.R

BED/cytoband parsing, BED row packing and annotation layers. BED starts convert to 1-based genomic coordinates; the layer preserves genomic alignment.

Source: [R/io-bed.R](../../R/io-bed.R)

Public API: [read_bed_annotations](readers.md#read_bed_annotations), [read_cytoband](readers.md#read_cytoband), [pack_bed_annotations](readers.md#pack_bed_annotations), [layer_bed_annotations](readers.md#layer_bed_annotations).

Direct package-call dependencies: `RcppExports.R`.


## io-bedmethyl.R

Streams modkit extended bedMethyl with a per-process query cache. Aggregate valid coverage has different evidence and filtering semantics from per-read calls.

Source: [R/io-bedmethyl.R](../../R/io-bedmethyl.R)

Public API: [read_bedmethyl](readers.md#read_bedmethyl), [clear_bedmethyl_cache](readers.md#clear_bedmethyl_cache).

Direct package-call dependencies: `RcppExports.R`, `const.R`.

| Internal function | Signature | Purpose / documented result |
|---|---|---|
| [bedmethyl_mod_codes](../../R/io-bedmethyl.R#L10) | `bedmethyl_mod_codes(mods)` | Accepts any alias — DNA names ("5mC","6mA","4mC"), RNA names ("m6A","m5C", "Inosine","pseU","2OmeC"), or raw codes ("m","a","17802") — and returns the canonical code token used in bedMethyl column 4. Used to drive the mod filter. |
| [bedmethyl_past_region](../../R/io-bedmethyl.R#L37) | `bedmethyl_past_region(line, chrom, end)` | Streams modkit extended bedMethyl with a per-process query cache |
| [bedmethyl_read_raw](../../R/io-bedmethyl.R#L175) | `bedmethyl_read_raw(path, chrom, start, end, chunk_size = 100000L)` | Streams modkit extended bedMethyl with a per-process query cache |

## io-bigwig.R

Native bigWig reader and chromosome dictionary access. Reads one file/query at a time through the zlib C backend; rtracklayer is not required.

Source: [R/io-bigwig.R](../../R/io-bigwig.R)

Public API: [read_bigwig](readers.md#read_bigwig), [bigwig_chroms](readers.md#bigwig_chroms).

| Internal function | Signature | Purpose / documented result |
|---|---|---|
| [reconcile_chrom](../../R/io-bigwig.R#L77) | `reconcile_chrom(chrom, bw_file)` | Handles the common Ensembl (`"8"`) vs UCSC (`"chr8"`) style mismatch: if `chrom` is absent, tries toggling the `chr` prefix. Returns the best-matching name, or `chrom` unchanged when no file chromosomes are available or neither form matches (so `read_bigwig` emits its usual "not found" warning with the full list). |

## io-ctbam.R

C/T conversion reader. MD/CIGAR information identifies reference cytosines and molecule strand; calls are discrete converted/retained states.

Source: [R/io-ctbam.R](../../R/io-ctbam.R)

Public API: [read_ct_bam](readers.md#read_ct_bam).

Direct package-call dependencies: `RcppExports.R`, `io-bam-core.R`.

| Internal function | Signature | Purpose / documented result |
|---|---|---|
| [parse_ct_bam_chunk](../../R/io-ctbam.R#L30) | `parse_ct_bam_chunk(chunk, meth_thresh = 0.8, can_thresh = 0.8, min_qual = 0, mds = NULL)` | The cytosines are located from the **reference** — the aligned reference base must be `C` with a reference `G` immediately 3' of it (an MD tag is decoded against the CIGAR for this) — and the methylation state is read off the query base of the cytosine the molecule actually carries. Conversion hits the cytosines on the read's own strand, so the two molecule classes are read differently: a top-strand molecule carries its cytosine at the reference `C` (`C` = modified, `T` = canonical), a bottom-strand molecule at the complementary cytosine paired with the reference `G` (`G` = modified, `A` = canonical). Which class a read belongs to is decided once per read from the direction its conversions run (reference `C`->`T` vs reference `G`->`A`) — reading the reference `C` for every read would call every bottom-strand molecule "modified", pushing unmethylated CpG islands to ~0.5. Calls land on the cytosine they describe, so a CpG contributes calls at its `C` (`strand = "+"`) and at its `G` (`strand = "-"`). Reads without an MD tag yield no calls; query bases other than the two expected ones (SNP or sequencing error) are skipped. |

## io-dmr.R

Modkit region/single-site/segment result import. Normalises counts/effects while preserving source distinctions and score-ranking semantics.

Source: [R/io-dmr.R](../../R/io-dmr.R)

Public API: [read_modkit_dmr](readers.md#read_modkit_dmr), [read_modkit_segments](readers.md#read_modkit_segments).

Direct package-call dependencies: `const.R`.

| Internal function | Signature | Purpose / documented result |
|---|---|---|
| [parse_modkit_dmr_cols](../../R/io-dmr.R#L28) | `parse_modkit_dmr_cols(col_names)` | modkit dmr names its sample columns `{sample}_a_counts`, `{sample}_a_total`, `{sample}_a_pct_modified`, … The sample name itself may contain underscores, so the metric stem is matched from the RIGHT (longest stem first, so `a_pct_modified` is not eaten by a shorter stem). Per-sample sides are `a`/`b`; shared columns (`cohen_h` family, replicate columns) yield NA side. |

## io-dna-bam.R

MM/ML DNA reader. Builds indexed queries, streams chunks, dispatches batched C parsing and filters requested modifications.

Source: [R/io-dna-bam.R](../../R/io-dna-bam.R)

Public API: [read_mod_bam](readers.md#read_mod_bam).

Direct package-call dependencies: `io-bam-core.R`.


## io-extract.R

Streams modkit per-read extract into reads/meth locus lists and caches broad queries. Winning-state probabilities provide bounded competing-state evidence.

Source: [R/io-extract.R](../../R/io-extract.R)

Public API: [read_modkit_extract](readers.md#read_modkit_extract), [clear_extract_cache](readers.md#clear_extract_cache).

Direct package-call dependencies: `RcppExports.R`, `const.R`, `io-bedmethyl.R`, `pl-locus.R`.

| Internal function | Signature | Purpose / documented result |
|---|---|---|
| [extract_col_idx](../../R/io-extract.R#L16) | `extract_col_idx(header_line)` | Streams modkit per-read extract into reads/meth locus lists and caches broad queries |
| [extract_coverage](../../R/io-extract.R#L232) | `extract_coverage(reads_df, start, end, n_bins = 500L, log = FALSE, positions = NULL)` | Streams modkit per-read extract into reads/meth locus lists and caches broad queries |
| [extract_read_raw](../../R/io-extract.R#L283) | `extract_read_raw(path, chrom, start, end)` | Streams modkit per-read extract into reads/meth locus lists and caches broad queries |

## io-gtf.R

GTF/GFF normalisation, bgzip/tabix indexing, gene/transcript grouping and display-window gene clipping. May write converted/indexed support files.

Source: [R/io-gtf.R](../../R/io-gtf.R)

Public API: [load_gtf_genes](readers.md#load_gtf_genes).

Direct package-call dependencies: `RcppExports.R`, `const.R`.

| Internal function | Signature | Purpose / documented result |
|---|---|---|
| [parse_interval](../../R/io-gtf.R#L7) | `parse_interval(interval)` | Parse genomic interval string |
| [is_bgzf](../../R/io-gtf.R#L37) | `is_bgzf(path)` | Rsamtools tabix/random access requires BGZF; plain-gzip files lack the BC subfield and must be re-compressed before indexing. |
| [sort_gtf_lines](../../R/io-gtf.R#L53) | `sort_gtf_lines(lines)` | Ensembl/UCSC GTFs are usually coordinate-sorted, but filtered/extracted GTFs may not be. Tabix requires sorted positions. |
| [ensure_bgzf_gtf](../../R/io-gtf.R#L62) | `ensure_bgzf_gtf(gtf_file)` | Ensure a GTF is BGZF-compressed, re-compressing plain gzip if needed |
| [gtf_auto_index](../../R/io-gtf.R#L92) | `gtf_auto_index(gtf_file)` | Auto-index a GTF file with bgzip + tabix |
| [query_gene_coords](../../R/io-gtf.R#L117) | `query_gene_coords(gene_name, gtf_file = NULL, gtf_tag = "gene_name")` | Query gene coordinates from GTF annotation using C-based batch parser |
| [extract_intervals_df](../../R/io-gtf.R#L186) | `extract_intervals_df(df, i, cds = FALSE)` | GTF/GFF normalisation, bgzip/tabix indexing, gene/transcript grouping and display-window gene clipping |
| [reduce_interval_df](../../R/io-gtf.R#L203) | `reduce_interval_df(df)` | GTF/GFF normalisation, bgzip/tabix indexing, gene/transcript grouping and display-window gene clipping |

## io-modcalls.R

Per-call bgzip/tabix cache storage and random-access loading. Cache replay reconstructs call-derived layouts, not full original BAM records.

Source: [R/io-modcalls.R](../../R/io-modcalls.R)

Public API: [write_modcalls](readers.md#write_modcalls), [read_modcalls](readers.md#read_modcalls).

Direct package-call dependencies: `RcppExports.R`.

| Internal function | Signature | Purpose / documented result |
|---|---|---|
| [read_modcalls_region](../../R/io-modcalls.R#L123) | `read_modcalls_region(path, chrom, start, end, mods = NULL)` | Bridge from .modcalls (tabix-indexed mod calls) to the reads+meth data structure that plot_locus() expects. Read extents are derived from each read's call span. |

## io-modpos.R

Position/bin aggregation and aggregate-cache storage. n_mod/n_calls is methylation frequency; mod_fraction is a cross-mod call share.

Source: [R/io-modpos.R](../../R/io-modpos.R)

Public API: [summarize_mod_positions](readers.md#summarize_mod_positions), [write_modpos](readers.md#write_modpos), [read_modpos](readers.md#read_modpos).

Direct package-call dependencies: `RcppExports.R`.


## io-parse.R

Region and expression-table parsing plus batched text parser wrappers. Coordinate parsing is shared by plots and entry points.

Source: [R/io-parse.R](../../R/io-parse.R)

Public API: [read_expr_matrix](readers.md#read_expr_matrix).

Direct package-call dependencies: `RcppExports.R`.

| Internal function | Signature | Purpose / documented result |
|---|---|---|
| [parse_cigar](../../R/io-parse.R#L7) | `parse_cigar(cigar)` | Parse a CIGAR string into a data.frame of operations |
| [cigar_ref_span_batch](../../R/io-parse.R#L23) | `cigar_ref_span_batch(cigars)` | Uses a single C++ call (`C_cigar_ref_span_batch`), summing operations that consume reference bases (M, =, X, D, N). Avoids per-element R dispatch. |
| [read_to_ref_map](../../R/io-parse.R#L36) | `read_to_ref_map(cigar, ref_start, seq_length)` | Build a mapping from read positions to reference positions using CIGAR |

## io-rna-bam.R

RNA reader and shared-code renaming. Applies optional exon-union filtering; this mode assumes actual RNA input data.

Source: [R/io-rna-bam.R](../../R/io-rna-bam.R)

Public API: [read_rna_bam](readers.md#read_rna_bam).

Direct package-call dependencies: `RcppExports.R`, `const.R`, `io-bam-core.R`, `io-gtf.R`.

| Internal function | Signature | Purpose / documented result |
|---|---|---|
| [rna_mod_name](../../R/io-rna-bam.R#L21) | `rna_mod_name(code)` | Maps single-letter SAM mod codes to RNA modification names. Naming follows RNA community conventions (e.g. m6A, m5C, pseU). |
| [load_exon_regions](../../R/io-rna-bam.R#L180) | `load_exon_regions(gtf_file, chroms = NULL)` | Load exon regions from a GTF file using the package's C-based GTF parser |
| [filter_to_exons](../../R/io-rna-bam.R#L226) | `filter_to_exons(mod_data, exon_regions)` | Filter modification calls to exon regions using GenomicRanges overlap |

## io-vcf.R

Indexed VCF loading, variant type/shape/palette normalisation and read/variant overlap helpers. Variant/HP labels are displayed; phasing is not inferred.

Source: [R/io-vcf.R](../../R/io-vcf.R)

This module has no exported functions; it supports the interfaces above.

Direct package-call dependencies: `RcppExports.R`.

| Internal function | Signature | Purpose / documented result |
|---|---|---|
| [recycle_vcf_paths](../../R/io-vcf.R#L11) | `recycle_vcf_paths(vcf_file, n_samples)` | A single VCF applies to every sample; otherwise one VCF per sample is required. |
| [read_vcf_region](../../R/io-vcf.R#L36) | `read_vcf_region(vcf_file, chrom, start, end, variant_type = NULL, sv_pad = 250000)` | Parse a VCF file for variants in a genomic region |
| [check_variant](../../R/io-vcf.R#L134) | `check_variant(read_seq, cigar, ref_start, var_pos, ref_base, alt_base)` | Thin wrapper around `check_variant_reads_cpp()` for single-read queries. Prefer `check_variant_reads_cpp()` for batch classification. |
| [get_variant_reads](../../R/io-vcf.R#L153) | `get_variant_reads(bam_path, chrom, start, end, variants)` | Classify reads by variant allele |

## mcp-api.R

Flat function allow-list backing the ggmod_api_* tool family; schemas derive from formals and Rd help.

Source: [R/mcp-api.R](../../R/mcp-api.R)

This module has no exported functions; it supports the interfaces above.

Direct package-call dependencies: `const.R`, `io-annot.R`, `mcp-artifacts.R`, `mcp-protocol.R`, `mcp-registry.R`, `mcp-tools.R`, `mcp-validate.R`.

| Internal function | Signature | Purpose / documented result |
|---|---|---|
| [mcp_api_names](../../R/mcp-api.R#L6) | `mcp_api_names()` | Flat function allow-list backing the ggmod_api_* tool family; schemas derive from formals and Rd help |
| [mcp_api_exclusions](../../R/mcp-api.R#L49) | `mcp_api_exclusions()` | Flat function allow-list backing the ggmod_api_* tool family; schemas derive from formals and Rd help |
| [mcp_api_formals](../../R/mcp-api.R#L57) | `mcp_api_formals(name)` | Flat function allow-list backing the ggmod_api_* tool family; schemas derive from formals and Rd help |
| [mcp_api_help](../../R/mcp-api.R#L92) | `mcp_api_help(name)` | Flat function allow-list backing the ggmod_api_* tool family; schemas derive from formals and Rd help |
| [mcp_api_schema](../../R/mcp-api.R#L134) | `mcp_api_schema(name)` | Flat function allow-list backing the ggmod_api_* tool family; schemas derive from formals and Rd help |
| [mcp_api_tools](../../R/mcp-api.R#L181) | `mcp_api_tools()` | Flat function allow-list backing the ggmod_api_* tool family; schemas derive from formals and Rd help |
| [mcp_object_put](../../R/mcp-api.R#L202) | `mcp_object_put(value, session)` | Flat function allow-list backing the ggmod_api_* tool family; schemas derive from formals and Rd help |
| [mcp_object_entry](../../R/mcp-api.R#L217) | `mcp_object_entry(id, session)` | Flat function allow-list backing the ggmod_api_* tool family; schemas derive from formals and Rd help |
| [mcp_decode_value](../../R/mcp-api.R#L227) | `mcp_decode_value(value, session, depth = 0L)` | Flat function allow-list backing the ggmod_api_* tool family; schemas derive from formals and Rd help |
| [mcp_annotation_policy](../../R/mcp-api.R#L263) | `mcp_annotation_policy()` | Flat function allow-list backing the ggmod_api_* tool family; schemas derive from formals and Rd help |
| [mcp_validate_request_paths](../../R/mcp-api.R#L268) | `mcp_validate_request_paths(args, api = NULL)` | Flat function allow-list backing the ggmod_api_* tool family; schemas derive from formals and Rd help |
| [mcp_api_call](../../R/mcp-api.R#L308) | `mcp_api_call(name, args, session)` | Flat function allow-list backing the ggmod_api_* tool family; schemas derive from formals and Rd help |
| [mcp_api_result](../../R/mcp-api.R#L412) | `mcp_api_result(value, name, session, warnings = character())` | Flat function allow-list backing the ggmod_api_* tool family; schemas derive from formals and Rd help |
| [mcp_tool_compose](../../R/mcp-api.R#L459) | `mcp_tool_compose()` | Flat function allow-list backing the ggmod_api_* tool family; schemas derive from formals and Rd help |
| [mcp_tool_object_info](../../R/mcp-api.R#L480) | `mcp_tool_object_info()` | Flat function allow-list backing the ggmod_api_* tool family; schemas derive from formals and Rd help |

## mcp-artifacts.R

Per-process artifact sessions, bounded previews, plot/table output and controlled export destinations.

Source: [R/mcp-artifacts.R](../../R/mcp-artifacts.R)

This module has no exported functions; it supports the interfaces above.

Direct package-call dependencies: `cli.R`, `const.R`, `mcp-protocol.R`, `mcp-registry.R`, `mcp-validate.R`.

| Internal function | Signature | Purpose / documented result |
|---|---|---|
| [mcp_new_session](../../R/mcp-artifacts.R#L8) | `mcp_new_session()` | Per-process artifact sessions, bounded previews, plot/table output and controlled export destinations |
| [mcp_check_output_dir](../../R/mcp-artifacts.R#L44) | `mcp_check_output_dir(path, create = FALSE)` | Per-process artifact sessions, bounded previews, plot/table output and controlled export destinations |
| [mcp_next_path](../../R/mcp-artifacts.R#L59) | `mcp_next_path(session, stem, ext)` | Per-process artifact sessions, bounded previews, plot/table output and controlled export destinations |
| [mcp_public_path](../../R/mcp-artifacts.R#L73) | `mcp_public_path(session, path)` | Per-process artifact sessions, bounded previews, plot/table output and controlled export destinations |
| [mcp_manifest](../../R/mcp-artifacts.R#L79) | `mcp_manifest(kind, data = NULL, artifacts = list(), warnings = character(0), metadata = NULL)` | Per-process artifact sessions, bounded previews, plot/table output and controlled export destinations |
| [mcp_artifact_entry](../../R/mcp-artifacts.R#L90) | `mcp_artifact_entry(path, label, media_type = NULL)` | Per-process artifact sessions, bounded previews, plot/table output and controlled export destinations |
| [mcp_save_plot_artifact](../../R/mcp-artifacts.R#L109) | `mcp_save_plot_artifact(session, plot, stem, format = "png", label = NULL, embed = TRUE)` | Per-process artifact sessions, bounded previews, plot/table output and controlled export destinations |
| [mcp_save_table_artifact](../../R/mcp-artifacts.R#L132) | `mcp_save_table_artifact(session, df, stem, label = NULL, max_rows = NULL)` | Per-process artifact sessions, bounded previews, plot/table output and controlled export destinations |
| [mcp_df_preview](../../R/mcp-artifacts.R#L153) | `mcp_df_preview(df, max_rows = 20L, max_cols = 40L)` | Per-process artifact sessions, bounded previews, plot/table output and controlled export destinations |
| [mcp_save_text_artifact](../../R/mcp-artifacts.R#L165) | `mcp_save_text_artifact(session, text, stem, ext = "md", label = NULL)` | Per-process artifact sessions, bounded previews, plot/table output and controlled export destinations |

## mcp-discovery.R

Bounded file inventory and exact gene-to-region resolution. Discovery reads metadata/headers, skips hidden entries and directory symlinks, and does not fetch sequence bodies.

Source: [R/mcp-discovery.R](../../R/mcp-discovery.R)

This module has no exported functions; it supports the interfaces above.

Direct package-call dependencies: `const.R`, `io-annot.R`, `mcp-artifacts.R`, `mcp-registry.R`, `mcp-tools.R`, `mcp-validate.R`.

| Internal function | Signature | Purpose / documented result |
|---|---|---|
| [mcp_discovery_types](../../R/mcp-discovery.R#L2) | `mcp_discovery_types()` | Bounded file inventory and exact gene-to-region resolution |
| [mcp_discovery_type](../../R/mcp-discovery.R#L7) | `mcp_discovery_type(path)` | Bounded file inventory and exact gene-to-region resolution |
| [mcp_tool_find_inputs](../../R/mcp-discovery.R#L26) | `mcp_tool_find_inputs()` | Bounded file inventory and exact gene-to-region resolution |
| [mcp_gtf_attribute](../../R/mcp-discovery.R#L113) | `mcp_gtf_attribute(attrs, key)` | Bounded file inventory and exact gene-to-region resolution |
| [mcp_gene_candidates](../../R/mcp-discovery.R#L119) | `mcp_gene_candidates(gtf, gene, chrom = NULL)` | Bounded file inventory and exact gene-to-region resolution |
| [mcp_tool_resolve_region](../../R/mcp-discovery.R#L164) | `mcp_tool_resolve_region()` | Bounded file inventory and exact gene-to-region resolution |

## mcp-jobs.R

Background job lifecycle (submit/status/cancel) over the same schema guards, with bounded polling.

Source: [R/mcp-jobs.R](../../R/mcp-jobs.R)

This module has no exported functions; it supports the interfaces above.

Direct package-call dependencies: `const.R`, `mcp-artifacts.R`, `mcp-registry.R`, `mcp-validate.R`.

| Internal function | Signature | Purpose / documented result |
|---|---|---|
| [mcp_job_tools](../../R/mcp-jobs.R#L4) | `mcp_job_tools()` | Background job lifecycle (submit/status/cancel) over the same schema guards, with bounded polling |
| [mcp_job_get](../../R/mcp-jobs.R#L47) | `mcp_job_get(id, session)` | Background job lifecycle (submit/status/cancel) over the same schema guards, with bounded polling |
| [mcp_job_submit](../../R/mcp-jobs.R#L56) | `mcp_job_submit(args, session)` | Background job lifecycle (submit/status/cancel) over the same schema guards, with bounded polling |
| [mcp_job_status](../../R/mcp-jobs.R#L89) | `mcp_job_status(id, session)` | Background job lifecycle (submit/status/cancel) over the same schema guards, with bounded polling |
| [mcp_job_worker](../../R/mcp-jobs.R#L128) | `mcp_job_worker(request)` | Background job lifecycle (submit/status/cancel) over the same schema guards, with bounded polling |
| [mcp_stop_jobs](../../R/mcp-jobs.R#L146) | `mcp_stop_jobs()` | Background job lifecycle (submit/status/cancel) over the same schema guards, with bounded polling |
| [mcp_kill_worker](../../R/mcp-jobs.R#L154) | `mcp_kill_worker(process)` | Background job lifecycle (submit/status/cancel) over the same schema guards, with bounded polling |

## mcp-protocol.R

JSON-RPC framing, version negotiation, request/notification routing and the stdio server lifecycle.

Source: [R/mcp-protocol.R](../../R/mcp-protocol.R)

Public API: [run_mcp_server](themes-entrypoints.md#run_mcp_server).

Direct package-call dependencies: `const.R`, `mcp-artifacts.R`, `mcp-jobs.R`, `mcp-registry.R`, `mcp-validate.R`.

| Internal function | Signature | Purpose / documented result |
|---|---|---|
| [mcp_negotiate_version](../../R/mcp-protocol.R#L14) | `mcp_negotiate_version(client)` | JSON-RPC framing, version negotiation, request/notification routing and the stdio server lifecycle |
| [mcp_log](../../R/mcp-protocol.R#L37) | `mcp_log(...)` | JSON-RPC framing, version negotiation, request/notification routing and the stdio server lifecycle |
| [mcp_jsonrpc_error](../../R/mcp-protocol.R#L43) | `mcp_jsonrpc_error(code, message, id = NULL, data = NULL)` | JSON-RPC framing, version negotiation, request/notification routing and the stdio server lifecycle |
| [mcp_jsonrpc_result](../../R/mcp-protocol.R#L49) | `mcp_jsonrpc_result(id, result)` | JSON-RPC framing, version negotiation, request/notification routing and the stdio server lifecycle |
| [mcp_write_frame](../../R/mcp-protocol.R#L53) | `mcp_write_frame(msg, transport = "newline")` | JSON-RPC framing, version negotiation, request/notification routing and the stdio server lifecycle |
| [mcp_write_frame_to](../../R/mcp-protocol.R#L57) | `mcp_write_frame_to(msg, con = stdout(), transport = "content_length")` | JSON-RPC framing, version negotiation, request/notification routing and the stdio server lifecycle |
| [mcp_read_frame](../../R/mcp-protocol.R#L88) | `mcp_read_frame(con, transport = NULL)` | JSON-RPC framing, version negotiation, request/notification routing and the stdio server lifecycle |
| [mcp_is_request](../../R/mcp-protocol.R#L140) | `mcp_is_request(msg)` | JSON-RPC framing, version negotiation, request/notification routing and the stdio server lifecycle |
| [mcp_handle_message](../../R/mcp-protocol.R#L148) | `mcp_handle_message(msg, session)` | JSON-RPC framing, version negotiation, request/notification routing and the stdio server lifecycle |
| [mcp_dispatch_request](../../R/mcp-protocol.R#L172) | `mcp_dispatch_request(msg, session)` | JSON-RPC framing, version negotiation, request/notification routing and the stdio server lifecycle |
| [mcp_id_label](../../R/mcp-protocol.R#L196) | `mcp_id_label(id)` | JSON-RPC framing, version negotiation, request/notification routing and the stdio server lifecycle |
| [mcp_route](../../R/mcp-protocol.R#L200) | `mcp_route(method, params, id, session)` | JSON-RPC framing, version negotiation, request/notification routing and the stdio server lifecycle |
| [mcp_handle_notification](../../R/mcp-protocol.R#L229) | `mcp_handle_notification(msg, session)` | JSON-RPC framing, version negotiation, request/notification routing and the stdio server lifecycle |
| [mcp_server_instructions](../../R/mcp-protocol.R#L242) | `mcp_server_instructions()` | JSON-RPC framing, version negotiation, request/notification routing and the stdio server lifecycle |
| [mcp_serve_loop](../../R/mcp-protocol.R#L314) | `mcp_serve_loop(session)` | JSON-RPC framing, version negotiation, request/notification routing and the stdio server lifecycle |

## mcp-registry.R

Explicit MCP tool allow-list, schema publication, safe dispatch and success/error manifest builders.

Source: [R/mcp-registry.R](../../R/mcp-registry.R)

This module has no exported functions; it supports the interfaces above.

Direct package-call dependencies: `const.R`, `mcp-api.R`, `mcp-discovery.R`, `mcp-jobs.R`, `mcp-protocol.R`, `mcp-tools.R`, `mcp-validate.R`.

| Internal function | Signature | Purpose / documented result |
|---|---|---|
| [mcp_registry](../../R/mcp-registry.R#L9) | `mcp_registry()` | Explicit MCP tool allow-list, schema publication, safe dispatch and success/error manifest builders |
| [mcp_registry_definitions](../../R/mcp-registry.R#L47) | `mcp_registry_definitions()` | Explicit MCP tool allow-list, schema publication, safe dispatch and success/error manifest builders |
| [mcp_call_tool](../../R/mcp-registry.R#L60) | `mcp_call_tool(name, args, session, wire = FALSE)` | Explicit MCP tool allow-list, schema publication, safe dispatch and success/error manifest builders |
| [mcp_redact_result](../../R/mcp-registry.R#L109) | `mcp_redact_result(value, explicit_key = NULL)` | Explicit MCP tool allow-list, schema publication, safe dispatch and success/error manifest builders |
| [mcp_result_ok](../../R/mcp-registry.R#L123) | `mcp_result_ok(content, manifest)` | Explicit MCP tool allow-list, schema publication, safe dispatch and success/error manifest builders |
| [mcp_result_error](../../R/mcp-registry.R#L131) | `mcp_result_error(code, message, details = NULL)` | Explicit MCP tool allow-list, schema publication, safe dispatch and success/error manifest builders |
| [mcp_text_content](../../R/mcp-registry.R#L141) | `mcp_text_content(text)` | Explicit MCP tool allow-list, schema publication, safe dispatch and success/error manifest builders |
| [mcp_image_content](../../R/mcp-registry.R#L142) | `mcp_image_content(path)` | Explicit MCP tool allow-list, schema publication, safe dispatch and success/error manifest builders |
| [mcp_schema_str](../../R/mcp-registry.R#L157) | `mcp_schema_str(desc, enum = NULL)` | Explicit MCP tool allow-list, schema publication, safe dispatch and success/error manifest builders |
| [mcp_schema_num](../../R/mcp-registry.R#L162) | `mcp_schema_num(desc, min = NULL, max = NULL, dflt = NULL)` | Explicit MCP tool allow-list, schema publication, safe dispatch and success/error manifest builders |
| [mcp_schema_int](../../R/mcp-registry.R#L169) | `mcp_schema_int(desc, min = NULL, max = NULL, dflt = NULL)` | Explicit MCP tool allow-list, schema publication, safe dispatch and success/error manifest builders |
| [mcp_schema_bool](../../R/mcp-registry.R#L176) | `mcp_schema_bool(desc, dflt = NULL)` | Explicit MCP tool allow-list, schema publication, safe dispatch and success/error manifest builders |
| [mcp_schema_str_array](../../R/mcp-registry.R#L181) | `mcp_schema_str_array(desc, items_enum = NULL)` | Explicit MCP tool allow-list, schema publication, safe dispatch and success/error manifest builders |
| [mcp_schema_num_array](../../R/mcp-registry.R#L186) | `mcp_schema_num_array(desc, min = NULL, max = NULL)` | Explicit MCP tool allow-list, schema publication, safe dispatch and success/error manifest builders |
| [mcp_schema_required](../../R/mcp-registry.R#L192) | `mcp_schema_required(props, required)` | Explicit MCP tool allow-list, schema publication, safe dispatch and success/error manifest builders |
| [mcp_output_schema](../../R/mcp-registry.R#L199) | `mcp_output_schema()` | Explicit MCP tool allow-list, schema publication, safe dispatch and success/error manifest builders |

## mcp-tools.R

Schema-limited adapters from MCP requests to installed R APIs. Tool properties define a supported subset of each underlying function.

Source: [R/mcp-tools.R](../../R/mcp-tools.R)

This module has no exported functions; it supports the interfaces above.

Direct package-call dependencies: `calc-annotate.R`, `calc-enrich.R`, `calc-interpret.R`, `calc-recommend.R`, `calc-segmeth.R`, `calc-stats.R`, `calc-wgmeth.R`, `const.R`, `io-annot.R`, `io-bedmethyl.R`, `io-bigwig.R`, `io-dna-bam.R`, `io-extract.R`, `io-modcalls.R`, `io-modpos.R`, `io-rna-bam.R`, `mcp-api.R`, `mcp-artifacts.R`, `mcp-registry.R`, `mcp-validate.R`, `pl-bed.R`, `pl-bigwig.R`, `pl-dmr.R`, `pl-link.R`, `pl-locus.R`, `pl-metagene-heatmap.R`, `pl-motif.R`, `pl-qc.R`.

| Internal function | Signature | Purpose / documented result |
|---|---|---|
| [mcp_tool_capabilities](../../R/mcp-tools.R#L9) | `mcp_tool_capabilities()` | Schema-limited adapters from MCP requests to installed R APIs |
| [mcp_tool_inspect_inputs](../../R/mcp-tools.R#L50) | `mcp_tool_inspect_inputs()` | Schema-limited adapters from MCP requests to installed R APIs |
| [mcp_guess_input_type](../../R/mcp-tools.R#L95) | `mcp_guess_input_type(p)` | Schema-limited adapters from MCP requests to installed R APIs |
| [mcp_index_state](../../R/mcp-tools.R#L111) | `mcp_index_state(p)` | Schema-limited adapters from MCP requests to installed R APIs |
| [mcp_header_chroms](../../R/mcp-tools.R#L123) | `mcp_header_chroms(p)` | Schema-limited adapters from MCP requests to installed R APIs |
| [mcp_file_size](../../R/mcp-tools.R#L139) | `mcp_file_size(path)` | Schema-limited adapters from MCP requests to installed R APIs |
| [mcp_tool_plan_analysis](../../R/mcp-tools.R#L149) | `mcp_tool_plan_analysis()` | Schema-limited adapters from MCP requests to installed R APIs |
| [mcp_with_captured_warnings](../../R/mcp-tools.R#L215) | `mcp_with_captured_warnings(expr)` | Schema-limited adapters from MCP requests to installed R APIs |
| [mcp_tool_plot_locus](../../R/mcp-tools.R#L228) | `mcp_tool_plot_locus()` | Schema-limited adapters from MCP requests to installed R APIs |
| [mcp_opt_path](../../R/mcp-tools.R#L372) | `mcp_opt_path(args, name, what = name)` | Schema-limited adapters from MCP requests to installed R APIs |
| [mcp_tool_plot_bigwig](../../R/mcp-tools.R#L380) | `mcp_tool_plot_bigwig()` | Schema-limited adapters from MCP requests to installed R APIs |
| [mcp_arg_num_array_value](../../R/mcp-tools.R#L436) | `mcp_arg_num_array_value(args, name)` | Schema-limited adapters from MCP requests to installed R APIs |
| [mcp_tool_read_modifications](../../R/mcp-tools.R#L446) | `mcp_tool_read_modifications()` | Schema-limited adapters from MCP requests to installed R APIs |
| [mcp_tool_summarize_modifications](../../R/mcp-tools.R#L558) | `mcp_tool_summarize_modifications()` | Schema-limited adapters from MCP requests to installed R APIs |
| [mcp_tool_annotate_regions](../../R/mcp-tools.R#L623) | `mcp_tool_annotate_regions()` | Schema-limited adapters from MCP requests to installed R APIs |
| [mcp_tool_enrich_features](../../R/mcp-tools.R#L685) | `mcp_tool_enrich_features()` | Schema-limited adapters from MCP requests to installed R APIs |
| [mcp_read_artifact_tsv](../../R/mcp-tools.R#L725) | `mcp_read_artifact_tsv(path)` | Schema-limited adapters from MCP requests to installed R APIs |
| [mcp_tool_interpret_enrichment](../../R/mcp-tools.R#L734) | `mcp_tool_interpret_enrichment()` | Schema-limited adapters from MCP requests to installed R APIs |
| [mcp_tool_run_segmeth](../../R/mcp-tools.R#L777) | `mcp_tool_run_segmeth()` | Schema-limited adapters from MCP requests to installed R APIs |
| [mcp_tool_plot_metagene](../../R/mcp-tools.R#L833) | `mcp_tool_plot_metagene()` | Schema-limited adapters from MCP requests to installed R APIs |
| [mcp_tool_plot_qc](../../R/mcp-tools.R#L902) | `mcp_tool_plot_qc()` | Schema-limited adapters from MCP requests to installed R APIs |
| [mcp_tool_save_plot](../../R/mcp-tools.R#L991) | `mcp_tool_save_plot()` | Schema-limited adapters from MCP requests to installed R APIs |
| [mcp_tool_write_wgmeth](../../R/mcp-tools.R#L1035) | `mcp_tool_write_wgmeth()` | Schema-limited adapters from MCP requests to installed R APIs |
| [mcp_tool_plot_circos](../../R/mcp-tools.R#L1089) | `mcp_tool_plot_circos()` | Schema-limited adapters from MCP requests to installed R APIs |
| [mcp_tool_plot_bigwig_grid](../../R/mcp-tools.R#L1183) | `mcp_tool_plot_bigwig_grid()` | Schema-limited adapters from MCP requests to installed R APIs |
| [mcp_tool_plot_track](../../R/mcp-tools.R#L1254) | `mcp_tool_plot_track()` | Schema-limited adapters from MCP requests to installed R APIs |
| [mcp_read_segmeth_tsv](../../R/mcp-tools.R#L1321) | `mcp_read_segmeth_tsv(path)` | Schema-limited adapters from MCP requests to installed R APIs |
| [mcp_tool_test_ks](../../R/mcp-tools.R#L1327) | `mcp_tool_test_ks()` | Schema-limited adapters from MCP requests to installed R APIs |
| [mcp_tool_test_dmr](../../R/mcp-tools.R#L1376) | `mcp_tool_test_dmr()` | Schema-limited adapters from MCP requests to installed R APIs |
| [mcp_tool_enrich_ontology](../../R/mcp-tools.R#L1445) | `mcp_tool_enrich_ontology()` | Schema-limited adapters from MCP requests to installed R APIs |
| [mcp_tool_enrich_great](../../R/mcp-tools.R#L1511) | `mcp_tool_enrich_great()` | Schema-limited adapters from MCP requests to installed R APIs |
| [mcp_tool_plot_enrichment](../../R/mcp-tools.R#L1551) | `mcp_tool_plot_enrichment()` | Schema-limited adapters from MCP requests to installed R APIs |
| [mcp_tool_list_annotations](../../R/mcp-tools.R#L1618) | `mcp_tool_list_annotations()` | Schema-limited adapters from MCP requests to installed R APIs |
| [mcp_tool_install_annotation](../../R/mcp-tools.R#L1648) | `mcp_tool_install_annotation()` | Schema-limited adapters from MCP requests to installed R APIs |

## mcp-validate.R

JSON-schema argument checks, typed normalisation, region/file-count caps and canonical local-path root policy.

Source: [R/mcp-validate.R](../../R/mcp-validate.R)

This module has no exported functions; it supports the interfaces above.

Direct package-call dependencies: `const.R`, `mcp-protocol.R`.

| Internal function | Signature | Purpose / documented result |
|---|---|---|
| [mcp_limits](../../R/mcp-validate.R#L8) | `mcp_limits()` | JSON-schema argument checks, typed normalisation, region/file-count caps and canonical local-path root policy |
| [mcp_tool_error](../../R/mcp-validate.R#L23) | `mcp_tool_error(code, message, details = NULL)` | JSON-schema argument checks, typed normalisation, region/file-count caps and canonical local-path root policy |
| [mcp_tool_error_response](../../R/mcp-validate.R#L30) | `mcp_tool_error_response(e, id = NULL)` | JSON-schema argument checks, typed normalisation, region/file-count caps and canonical local-path root policy |
| [mcp_fail](../../R/mcp-validate.R#L37) | `mcp_fail(code, message, details = NULL)` | JSON-schema argument checks, typed normalisation, region/file-count caps and canonical local-path root policy |
| [mcp_denied](../../R/mcp-validate.R#L44) | `mcp_denied(message, details = NULL)` | JSON-schema argument checks, typed normalisation, region/file-count caps and canonical local-path root policy |
| [mcp_missing](../../R/mcp-validate.R#L45) | `mcp_missing(message, details = NULL)` | JSON-schema argument checks, typed normalisation, region/file-count caps and canonical local-path root policy |
| [mcp_bad](../../R/mcp-validate.R#L46) | `mcp_bad(message, details = NULL)` | JSON-schema argument checks, typed normalisation, region/file-count caps and canonical local-path root policy |
| [mcp_unsupported](../../R/mcp-validate.R#L47) | `mcp_unsupported(message, details = NULL)` | JSON-schema argument checks, typed normalisation, region/file-count caps and canonical local-path root policy |
| [mcp_path_allowed_chars](../../R/mcp-validate.R#L54) | `mcp_path_allowed_chars(p)` | JSON-schema argument checks, typed normalisation, region/file-count caps and canonical local-path root policy |
| [mcp_roots](../../R/mcp-validate.R#L58) | `mcp_roots()` | JSON-schema argument checks, typed normalisation, region/file-count caps and canonical local-path root policy |
| [mcp_within_roots](../../R/mcp-validate.R#L66) | `mcp_within_roots(path)` | JSON-schema argument checks, typed normalisation, region/file-count caps and canonical local-path root policy |
| [mcp_realpath](../../R/mcp-validate.R#L77) | `mcp_realpath(path)` | JSON-schema argument checks, typed normalisation, region/file-count caps and canonical local-path root policy |
| [mcp_check_input_path](../../R/mcp-validate.R#L106) | `mcp_check_input_path(p, what = "input file")` | JSON-schema argument checks, typed normalisation, region/file-count caps and canonical local-path root policy |
| [mcp_check_optional_input](../../R/mcp-validate.R#L130) | `mcp_check_optional_input(p, what = "input file")` | JSON-schema argument checks, typed normalisation, region/file-count caps and canonical local-path root policy |
| [mcp_check_input_paths](../../R/mcp-validate.R#L144) | `mcp_check_input_paths(paths, what = "input file")` | JSON-schema argument checks, typed normalisation, region/file-count caps and canonical local-path root policy |
| [mcp_check_output_path](../../R/mcp-validate.R#L155) | `mcp_check_output_path(p, what = "output", overwrite = FALSE)` | JSON-schema argument checks, typed normalisation, region/file-count caps and canonical local-path root policy |
| [mcp_arg_str](../../R/mcp-validate.R#L171) | `mcp_arg_str(args, name)` | JSON-schema argument checks, typed normalisation, region/file-count caps and canonical local-path root policy |
| [mcp_arg_str_opt](../../R/mcp-validate.R#L179) | `mcp_arg_str_opt(args, name)` | JSON-schema argument checks, typed normalisation, region/file-count caps and canonical local-path root policy |
| [mcp_decode_json_array](../../R/mcp-validate.R#L193) | `mcp_decode_json_array(s, name, strict = TRUE)` | JSON-schema argument checks, typed normalisation, region/file-count caps and canonical local-path root policy |
| [mcp_arg_maybe_decode](../../R/mcp-validate.R#L210) | `mcp_arg_maybe_decode(v, name, strict = TRUE)` | JSON-schema argument checks, typed normalisation, region/file-count caps and canonical local-path root policy |
| [mcp_arg_str_vec](../../R/mcp-validate.R#L217) | `mcp_arg_str_vec(args, name)` | JSON-schema argument checks, typed normalisation, region/file-count caps and canonical local-path root policy |
| [mcp_arg_num_opt_vec](../../R/mcp-validate.R#L226) | `mcp_arg_num_opt_vec(args, name)` | JSON-schema argument checks, typed normalisation, region/file-count caps and canonical local-path root policy |
| [mcp_arg_num_opt](../../R/mcp-validate.R#L235) | `mcp_arg_num_opt(args, name, min = -Inf, max = Inf)` | JSON-schema argument checks, typed normalisation, region/file-count caps and canonical local-path root policy |
| [mcp_arg_int_opt](../../R/mcp-validate.R#L245) | `mcp_arg_int_opt(args, name, min = -.Machine$integer.max, max = .Machine$integer.max)` | JSON-schema argument checks, typed normalisation, region/file-count caps and canonical local-path root policy |
| [mcp_arg_bool_opt](../../R/mcp-validate.R#L256) | `mcp_arg_bool_opt(args, name)` | JSON-schema argument checks, typed normalisation, region/file-count caps and canonical local-path root policy |
| [mcp_arg_enum_opt](../../R/mcp-validate.R#L272) | `mcp_arg_enum_opt(args, name, choices)` | JSON-schema argument checks, typed normalisation, region/file-count caps and canonical local-path root policy |
| [mcp_arg_region](../../R/mcp-validate.R#L283) | `mcp_arg_region(args, name = "region", allow_whole = FALSE)` | JSON-schema argument checks, typed normalisation, region/file-count caps and canonical local-path root policy |
| [mcp_arg_mods](../../R/mcp-validate.R#L310) | `mcp_arg_mods(args, name = "mods", rna = FALSE)` | JSON-schema argument checks, typed normalisation, region/file-count caps and canonical local-path root policy |
| [mcp_validate_schema](../../R/mcp-validate.R#L325) | `mcp_validate_schema(value, schema, path = "arguments", wire = FALSE)` | JSON-schema argument checks, typed normalisation, region/file-count caps and canonical local-path root policy |
| [mcp_validate_nested_regions](../../R/mcp-validate.R#L375) | `mcp_validate_nested_regions(args)` | JSON-schema argument checks, typed normalisation, region/file-count caps and canonical local-path root policy |
| [mcp_request_file_budget](../../R/mcp-validate.R#L393) | `mcp_request_file_budget(args)` | JSON-schema argument checks, typed normalisation, region/file-count caps and canonical local-path root policy |
| [mcp_with_tool_output](../../R/mcp-validate.R#L416) | `mcp_with_tool_output(fn)` | JSON-schema argument checks, typed normalisation, region/file-count caps and canonical local-path root policy |

## mod-classify.R

Modified/canonical/ambiguous classification, read-level filtering and chemistry-aware call processing before downstream summaries.

Source: [R/mod-classify.R](../../R/mod-classify.R)

This module has no exported functions; it supports the interfaces above.

Direct package-call dependencies: `RcppExports.R`.

| Internal function | Signature | Purpose / documented result |
|---|---|---|
| [classify_calls](../../R/mod-classify.R#L9) | `classify_calls(x, meth_thresh = 0.8, can_thresh = 0.8)` | Classify modification calls by dual-threshold |
| [filter_ambiguous](../../R/mod-classify.R#L19) | `filter_ambiguous(x)` | Remove ambiguous calls |
| [filter_by_read](../../R/mod-classify.R#L32) | `filter_by_read(x, min_calls = NULL, min_frac = NULL, max_frac = NULL)` | Filter reads by modification call count or fraction |

## mod-motif.R

IUPAC expansion, named motif resolution and indexed-reference context checks. Expansion is bounded to prevent combinatorial growth.

Source: [R/mod-motif.R](../../R/mod-motif.R)

Public API: [expand_motif](transforms.md#expand_motif), [resolve_motif](transforms.md#resolve_motif).

Direct package-call dependencies: `RcppExports.R`.

| Internal function | Signature | Purpose / documented result |
|---|---|---|
| [check_motif](../../R/mod-motif.R#L59) | `check_motif(ref_fa, chrom, positions, motif, motif_size = NULL, is_reverse = NULL)` | Verify modification sites against reference motif |
| [find_motif_sites](../../R/mod-motif.R#L112) | `find_motif_sites(seq, motifs)` | Find all motif positions in a DNA sequence |
| [find_motif_windows](../../R/mod-motif.R#L127) | `find_motif_windows(region_seq, motifs, region_start, max_windows = 500, min_motifs_per_window = 1)` | Create motif-normalized windows |

## mod-threshold.R

Automatic threshold estimation from call-probability distributions and low-level mixture-model support. Estimated thresholds depend on input distribution.

Source: [R/mod-threshold.R](../../R/mod-threshold.R)

This module has no exported functions; it supports the interfaces above.

| Internal function | Signature | Purpose / documented result |
|---|---|---|
| [auto_threshold](../../R/mod-threshold.R#L12) | `auto_threshold(x, method = "density", min_sep = 0.2)` | Uses kernel density estimation to find the antimode (valley) between the low-probability (canonical) and high-probability (modified) peaks. |

## pl-bed.R

Standalone linear BED-track figure using the shared reader, label ordering and interval packing.

Source: [R/pl-bed.R](../../R/pl-bed.R)

Public API: [plot_bed](browsers.md#plot_bed).

Direct package-call dependencies: `io-bed.R`, `io-gtf.R`, `pl-themes.R`.

| Internal function | Signature | Purpose / documented result |
|---|---|---|
| [build_bed_track_data](../../R/pl-bed.R#L21) | `build_bed_track_data(bed_files, bed_labels, bed_height, bed_space, chrom = NULL, region_start = NULL, region_end = NULL)` | Reads one or more BED files and assigns each interval a rectangle position on a per-file track row. Track `i` (top to bottom) is centred at `(i - 1) * (1 + bed_space) + 0.5`; `bed_height` is the rectangle height as a fraction of that row, so multiple files render as separate, evenly spaced tracks. |
| [bed_palette_names](../../R/pl-bed.R#L57) | `bed_palette_names()` | Standalone linear BED-track figure using the shared reader, label ordering and interval packing |
| [resolve_bed_colors](../../R/pl-bed.R#L68) | `resolve_bed_colors(bed_colors, n, default = "black")` | Standalone linear BED-track figure using the shared reader, label ordering and interval packing |
| [default_track_labels](../../R/pl-bed.R#L94) | `default_track_labels(inputs, n, prefix, pattern = NULL)` | Standalone linear BED-track figure using the shared reader, label ordering and interval packing |

## pl-bigwig.R

Multi-track signal browser and multi-window grids with genes, BED/link/motif tracks, side heatmaps and cytoband ideograms.

Source: [R/pl-bigwig.R](../../R/pl-bigwig.R)

Public API: [plot_bigwig](browsers.md#plot_bigwig), [plot_bigwig_grid](browsers.md#plot_bigwig_grid).

Direct package-call dependencies: `const.R`, `io-bed.R`, `io-bigwig.R`, `io-gtf.R`, `pl-bed.R`, `pl-link.R`, `pl-themes.R`, `pl-track-gene.R`.

| Internal function | Signature | Purpose / documented result |
|---|---|---|
| [cytoband_colors](../../R/pl-bigwig.R#L11) | `cytoband_colors(stains)` | `gneg` is white, `gposNN` greys interpolate the NN percent (gpos25 light ... gpos100 near-black; mouse assemblies use gpos33/66, human gpos25/50/75), `acen` is the centromere red, `stalk` and `gvar` are light structural greys. Unknown stains fall back to a neutral grey. |
| [build_chr_axis_panel](../../R/pl-bigwig.R#L65) | `build_chr_axis_panel(start, end, window = NULL, cytoband = NULL, chr_ticklabels_pos = c("below", "above", "none"), base_size = 10, frame_frac = c(0, 0))` | Draws a chromosome-level axis strip for the top of the track stack, independent of the signal panels' x-range. Shades the cytobands from `read_cytoband` and, when the assembly carries centromere (`acen`) bands, renders the p and q arms as two flat-ended blocks whose inner edges taper into inward-pointing centromere-red tips meeting at the centromere, with italic p/q letters on the side opposite the ticks so the viewed window's arm is readable at a glance. Assemblies whose cytoBand table carries no `acen` rows (mm10, zebrafish) have no centromere to place and render as one flat block. The axis spans the WHOLE chromosome and the viewed window is marked with a red frame (kept at a minimum visible width so narrow windows stay a box, not a hairline). Mb ticks with labels render below or above the bar per `chr_ticklabels_pos`; `"none"` draws neither ticks nor letters. |
| [normalize_ylim_windows](../../R/pl-bigwig.R#L287) | `normalize_ylim_windows(ylim, bw_labels, what = "ylim")` | Accepts the three user forms - a global numeric `c(min, max)` applied to every track, an unnamed list mapping positionally onto the tracks in display order, or a named list keyed by `bw_labels` (tracks left unnamed keep their free data-driven scale) - and returns a named list of `length(bw_labels)` whose elements are either a length-2 numeric window or NULL. |
| [parse_highlight_regions](../../R/pl-bigwig.R#L2431) | `parse_highlight_regions(x, default_color = "#FFE066", default_alpha = 0.25)` | Normalises `highlight_region` to a data.frame with columns `xmin`, `xmax`, `color`, `alpha`. |
| [build_bigwig_ht_panel](../../R/pl-bigwig.R#L2503) | `build_bigwig_ht_panel(ht_matrix, bw_labels, ht_color, ht_color_range, ht_scale, ht_pos, base_size)` | Renders `ht_matrix` as a tile heatmap with one row per bigwig sample (aligned with the signal track stack). Rows are preferred over columns as the sample axis; values are optionally z-scored per row (`ht_scale = "row"`), then clipped to `ht_color_range` on a gradient from `ht_color` (evenly spread unless colour and break counts match). |
| [read_motif_annotations](../../R/pl-bigwig.R#L2595) | `read_motif_annotations(path, chrom = NULL, region_start = NULL, region_end = NULL, strand_col = "strand")` | Multi-track signal browser and multi-window grids with genes, BED/link/motif tracks, side heatmaps and cytoband ideograms |
| [normalize_motif_input](../../R/pl-bigwig.R#L2646) | `normalize_motif_input(motif_files, chrom = NULL, region_start = NULL, region_end = NULL, strand_col = "strand")` | Multi-track signal browser and multi-window grids with genes, BED/link/motif tracks, side heatmaps and cytoband ideograms |
| [build_motif_track_data](../../R/pl-bigwig.R#L2695) | `build_motif_track_data(motif_items, motif_labels, strand_col, motif_height, motif_space, region_start = NULL, region_end = NULL, motif_colors = NULL)` | Multi-track signal browser and multi-window grids with genes, BED/link/motif tracks, side heatmaps and cytoband ideograms |

## pl-circular.R

Per-read and signal-ring circular figures, directional signal scaling, gene/BED rings and free-space label placement.

Source: [R/pl-circular.R](../../R/pl-circular.R)

Public API: [plot_circos](browsers.md#plot_circos), [plot_circos_bigwig](browsers.md#plot_circos_bigwig).

Direct package-call dependencies: `RcppExports.R`, `const.R`, `io-bam-core.R`, `io-bed.R`, `io-bigwig.R`, `io-gtf.R`, `io-parse.R`, `pl-themes.R`, `pl-track-read.R`.

| Internal function | Signature | Purpose / documented result |
|---|---|---|
| [circos_gtf_chrom](../../R/pl-circular.R#L352) | `circos_gtf_chrom(gtf_file, chrom, r_start, r_end, genes = NULL)` | UCSC-style tracks say "chrM" while Ensembl GTFs say "MT", and `load_gtf_genes` only toggles the chr prefix, so a chrM query would silently miss every MT record. Retry with the alternate name before giving up. Collapsed transcripts: the ring only reads merged exons. |
| [circos_gene_ring_layers](../../R/pl-circular.R#L381) | `circos_gene_ring_layers(gene_model, r_start, r_end, gy_bottom, gy_top, gene_colors = NULL, gene_label = TRUE, gene_label_size = 2.8, base_size = 10, min_label_span = 0, scale_max = gy_top + 2, panel_width_in = 8)` | Draws exon rects between `gy_bottom` and `gy_top` (one fill per gene via `gene_colors`, falling back to the historical single purple), thin gray intron connectors, the ring border, and gene-name labels outside the ring. Labels stay horizontal and DOCK dynamically: in polar space a horizontal text box extends along the tangent, so near the 3/9 o'clock directions its inner end dips into the ring by half the text width; each label is pushed outward by exactly that amount (plus a staggered level) so its whole box clears the figure. Returns a list with `layers` and `label_max` (outermost radius reached, for the caller's y-limit). Genes narrower than `min_label_span` bases skip their label. |

## pl-composite.R

TE-family consensus-position modification profiles using interval, reference and consensus inputs that are not in the curated local dataset.

Source: [R/pl-composite.R](../../R/pl-composite.R)

Public API: [plot_composite](summaries.md#plot_composite).

Direct package-call dependencies: `RcppExports.R`, `const.R`, `io-bam-core.R`, `mod-motif.R`, `pl-themes.R`, `xfm-modspace.R`, `xfm-smooth.R`.


## pl-dmr.R

Source-aware DMR volcano and annotation-category bar figures. Effect scales and significance availability follow imported result semantics.

Source: [R/pl-dmr.R](../../R/pl-dmr.R)

Public API: [plot_dmr_volcano](summaries.md#plot_dmr_volcano), [plot_dmr_heatmap](summaries.md#plot_dmr_heatmap), [plot_annotation_bar](summaries.md#plot_annotation_bar).

Direct package-call dependencies: `calc-annotate.R`, `const.R`, `pl-themes.R`.


## pl-enrich.R

Native enrichment dot/bar/lollipop and term-gene figures. Normalises supported result tables without manufacturing missing gene membership or p-values.

Source: [R/pl-enrich.R](../../R/pl-enrich.R)

Public API: [plot_enrich_dotplot](summaries.md#plot_enrich_dotplot), [plot_enrich_barplot](summaries.md#plot_enrich_barplot), [plot_enrich_lollipop](summaries.md#plot_enrich_lollipop), [plot_enrich_genes](summaries.md#plot_enrich_genes).

Direct package-call dependencies: `const.R`, `pl-themes.R`.

| Internal function | Signature | Purpose / documented result |
|---|---|---|
| [.enrich_gradient_colors](../../R/pl-enrich.R#L31) | `.enrich_gradient_colors(colors, n = 10)` | Native enrichment dot/bar/lollipop and term-gene figures |
| [.enrich_as_table](../../R/pl-enrich.R#L52) | `.enrich_as_table(x)` | One internal shape for all sources: `data.frame(ID, description, gene_ratio, count, fold, pvalue, padj)` where `gene_ratio` is the numeric k/n. clusterProfiler rows keep their GeneRatio string as the display form; GREAT/feature tables derive counts from their own columns. Adds a `.source` attribute naming the detected input kind. |
| [.enrich_select_terms](../../R/pl-enrich.R#L128) | `.enrich_select_terms(tab, terms, n_terms)` | `terms` matches against BOTH the ID and description columns (case-insensitive, exact or regex - an exact hit wins; no hit stops with the valid choices listed, mirroring how canonical_mod_names() behaves). NULL keeps the top `n_terms` by pvalue. |
| [.enrich_wrap_labels](../../R/pl-enrich.R#L159) | `.enrich_wrap_labels(x, width = 38)` | Long description labels: wrap at a width, keeping plots legible |
| [.enrich_p_scale](../../R/pl-enrich.R#L179) | `.enrich_p_scale(pal, color_by, aesthetics = "colour", vals = NULL)` | pvalue/padj columns span orders of magnitude (1e-9 ... 1e-2), so the gradient maps -log10(p): the colourbar reads plain numbers (3, 6, 9) where bigger always means more significant, and a term with p = 1e-3 sits exactly on the tick 3. Raw p on a linear scale printed meaningless 0.002/0.004 ticks while every strong term sat indistinguishably at the gradient's first colour; labelling the raw-p bar 1e-09 ... 1e-03 then made the numbers grow toward the weaker terms, reading backwards (gxh 26-11-30). Limits snap to enclosing integers so the decade ticks always fall inside the window. |
| [.enrich_x_values](../../R/pl-enrich.R#L207) | `.enrich_x_values(tab, x_metric)` | "fold" (fold enrichment, NA-free; falls back to -log10 p when the source carries no fold column - GREAT covers it) or "-log10(p)". |

## pl-haplotype.R

Compares two already constructed haplotype/sample interval tables for allele-specific methylation visualisation.

Source: [R/pl-haplotype.R](../../R/pl-haplotype.R)

Public API: [plot_haplotype](summaries.md#plot_haplotype).

Direct package-call dependencies: `calc-segmeth.R`, `pl-themes.R`.


## pl-heatmap.R

Interval-by-sample methylation heatmaps with coverage filters and optional row/column clustering.

Source: [R/pl-heatmap.R](../../R/pl-heatmap.R)

Public API: [plot_meth_heatmap](summaries.md#plot_meth_heatmap).

Direct package-call dependencies: `calc-segmeth.R`, `pl-themes.R`.


## pl-link.R

Standalone paired-anchor arcs with normalised apex height, per-file order and optional numeric colour gradients.

Source: [R/pl-link.R](../../R/pl-link.R)

Public API: [plot_link](browsers.md#plot_link).

Direct package-call dependencies: `io-gtf.R`, `pl-themes.R`.

| Internal function | Signature | Purpose / documented result |
|---|---|---|
| [read_link_annotations](../../R/pl-link.R#L7) | `read_link_annotations(path, chrom = NULL, region_start = NULL, region_end = NULL)` | Standalone paired-anchor arcs with normalised apex height, per-file order and optional numeric colour gradients |
| [normalize_link_input](../../R/pl-link.R#L77) | `normalize_link_input(link_files, chrom = NULL, region_start = NULL, region_end = NULL)` | Accepts file path(s), a data.frame, or a list of data.frames; each element becomes one link track. |
| [make_link_arcs](../../R/pl-link.R#L131) | `make_link_arcs(start, end, apex = 0.5, n = 60L, extra = NULL, orient = "down")` | geom_curve's apex height scales with x-span, so a fixed panel ylim clips wide loops (the loop-rendering bug). We instead emit half-ellipse points with a FIXED apex (`apex`) so every loop fits regardless of span. `extra` rows are carried per-link (e.g. group/color columns) so callers can facet/colour the resulting paths. Returns a data.frame with columns x, y, .id plus any `extra` columns. |
| [build_link_track_data](../../R/pl-link.R#L175) | `build_link_track_data(link_items, link_labels, link_color_col, link_arc_height, link_space, chrom = NULL, region_start = NULL, region_end = NULL, link_order = NULL, link_arc_orient = "down")` | Each link file/data.frame becomes one track row, laid out exactly like BED tracks: track `i` is centred at `(i - 1) * (1 + link_space) + 0.5` and arcs rise within that row to `link_arc_height` (as a fraction of the row height). |

## pl-locus.R

Locus input orchestration, read layout, band allocation and panel layer builders. Maintains the shared genomic/mod-space bridge and DNA/RNA defaults.

Source: [R/pl-locus.R](../../R/pl-locus.R)

Public API: [plot_locus](locus.md#plot_locus), [custom_mod_plot](locus.md#custom_mod_plot), [panel_mod_freq](locus.md#panel_mod_freq), [panel_smooth](locus.md#panel_smooth), [panel_raw_prob](locus.md#panel_raw_prob), [panel_mod_link](locus.md#panel_mod_link), [panel_coverage](locus.md#panel_coverage), [panel_genes](locus.md#panel_genes), [panel_reads](locus.md#panel_reads), [plot_locus_dna](locus.md#plot_locus_dna), [plot_locus_rna](locus.md#plot_locus_rna), [plot_locus_6ma](locus.md#plot_locus_6ma).

Direct package-call dependencies: `RcppExports.R`, `const.R`, `io-agbam.R`, `io-bam-core.R`, `io-bed.R`, `io-bedmethyl.R`, `io-ctbam.R`, `io-extract.R`, `io-gtf.R`, `io-modcalls.R`, `io-parse.R`, `io-rna-bam.R`, `io-vcf.R`, `mod-classify.R`, `mod-motif.R`, `pl-bigwig.R`, `pl-raster.R`, `pl-themes.R`, `pl-track-gene.R`, `pl-track-read.R`, `pl-track-smooth.R`, `proc-phasing.R`, `xfm-modspace.R`, `xfm-smooth.R`.

| Internal function | Signature | Purpose / documented result |
|---|---|---|
| [fmt_range](../../R/pl-locus.R#L4448) | `fmt_range(v)` | Locus input orchestration, read layout, band allocation and panel layer builders |
| [freq_bar_width](../../R/pl-locus.R#L4461) | `freq_bar_width(x, span)` | Locus input orchestration, read layout, band allocation and panel layer builders |
| [freq_site_bars](../../R/pl-locus.R#L4475) | `freq_site_bars(d, col, y0, x_col, span, alpha = 0.85, bar_w = NULL)` | Locus input orchestration, read layout, band allocation and panel layer builders |
| [freq_heatmap_cells](../../R/pl-locus.R#L4513) | `freq_heatmap_cells(d, x_col, xlim, min_tile = NULL)` | Locus input orchestration, read layout, band allocation and panel layer builders |
| [panel_phasediff](../../R/pl-locus.R#L4965) | `panel_phasediff(diff_data, r_start, r_end, yb, yt, phasediff_h, frame_xlim = NULL, hilites = NULL, highlight_alpha = 0.25, x_col = "genomic_pos", labels = NULL, colors = NULL, phased_linewidth = 1, phasediff_alpha = 0.85, ymin = 0, ymax = 1, gutter = NULL, track_labels = NULL, no_text = FALSE, panel_label_size = 3.5)` | Panel: phasediff - HP1 vs HP2 methylation difference curve One curve per HP-paired virtual-sample group: the pointwise difference of the two haplotypes' smoothed methylation curves, drawn with the pair's sample colour (overridden by `phase_colors` when given). Drawn below the smooth panel; the y window is the fraction range the caller maps the curve onto (the smooth panel's window, or a `phasediff_ylim` override). |
| [panel_variants](../../R/pl-locus.R#L5126) | `panel_variants(variants, r_start, r_end, yb, yt, variants_h, frame_xlim = NULL, hilites = NULL, highlight_alpha = 0.25, two_rows = FALSE, variant_size = 4, band_mm = NULL, gutter = NULL, track_labels = NULL, no_text = FALSE, panel_label_size = 3.5)` | Locus input orchestration, read layout, band allocation and panel layer builders |
| [strand_linetype](../../R/pl-locus.R#L5653) | `strand_linetype(label, base = "solid")` | Locus input orchestration, read layout, band allocation and panel layer builders |
| [resolve_variant_shape](../../R/pl-locus.R#L6951) | `resolve_variant_shape(val)` | Locus input orchestration, read layout, band allocation and panel layer builders |
| [parse_locus_highlights](../../R/pl-locus.R#L6966) | `parse_locus_highlights(highlight_regions = NULL, highlight_color = "#FFE066", chrom = NULL, r_start = NULL, r_end = NULL)` | Locus input orchestration, read layout, band allocation and panel layer builders |
| [build_locus_link_data](../../R/pl-locus.R#L7051) | `build_locus_link_data(mod_map, show_mod_link, y_modlink_base, modlink_h, GAP, r_start, r_end)` | Locus input orchestration, read layout, band allocation and panel layer builders |
| [coverage_to_mod_space](../../R/pl-locus.R#L7076) | `coverage_to_mod_space(cov_data, mod_map, max_rank, r_start, r_end)` | Locus input orchestration, read layout, band allocation and panel layer builders |
| [locus_gutter_x](../../R/pl-locus.R#L7100) | `locus_gutter_x(frac, frame_xlim = NULL, r_start, r_end)` | Locus input orchestration, read layout, band allocation and panel layer builders |
| [spread_track_labels](../../R/pl-locus.R#L7121) | `spread_track_labels(y, band, lab_in)` | Locus input orchestration, read layout, band allocation and panel layer builders |
| [clip_panels_to_xlim](../../R/pl-locus.R#L7143) | `clip_panels_to_xlim(x_axis_limits, eff_xlim, smooth_data, combined_meth, coverage_data, gene_model, diff_data = NULL)` | Locus input orchestration, read layout, band allocation and panel layer builders |
| [thresh_for](../../R/pl-locus.R#L7200) | `thresh_for(thresh, mod_name)` | Locus input orchestration, read layout, band allocation and panel layer builders |
| [loosest_meth_thresh](../../R/pl-locus.R#L7211) | `loosest_meth_thresh(thresh)` | Locus input orchestration, read layout, band allocation and panel layer builders |
| [loosest_can_thresh](../../R/pl-locus.R#L7216) | `loosest_can_thresh(thresh)` | Locus input orchestration, read layout, band allocation and panel layer builders |
| [recode_calls_by_mod](../../R/pl-locus.R#L7225) | `recode_calls_by_mod(md, meth_thresh, can_thresh, show_ambiguous)` | Locus input orchestration, read layout, band allocation and panel layer builders |
| [parse_cigar_ops](../../R/pl-locus.R#L7251) | `parse_cigar_ops(cigar)` | Locus input orchestration, read layout, band allocation and panel layer builders |
| [merge_mod_colors](../../R/pl-locus.R#L7262) | `merge_mod_colors(defaults, mod_colors)` | Locus input orchestration, read layout, band allocation and panel layer builders |

## pl-metagene-heatmap.R

Per-gene binned matrices, optional clustering and mean-profile/heatmap composition. max_rows bounds quadratic clustering cost.

Source: [R/pl-metagene-heatmap.R](../../R/pl-metagene-heatmap.R)

Public API: [plot_metagene_heatmap](summaries.md#plot_metagene_heatmap).

Direct package-call dependencies: `RcppExports.R`, `calc-annotate.R`, `const.R`, `io-modcalls.R`, `pl-themes.R`.

| Internal function | Signature | Purpose / documented result |
|---|---|---|
| [.metagene_heatmap_samples](../../R/pl-metagene-heatmap.R#L231) | `.metagene_heatmap_samples(mod_data, chrom)` | Normalise mod_data input to a named list of per-sample call tables |
| [.metagene_heatmap_genes](../../R/pl-metagene-heatmap.R#L277) | `.metagene_heatmap_genes(genes, gtf_file, chrom, samples, mod, upstream, downstream)` | Normalise the gene set to a labelled data.frame |
| [.metagene_heatmap_matrix](../../R/pl-metagene-heatmap.R#L330) | `.metagene_heatmap_matrix(d, gdf, upstream, downstream, n_bins, flank_bins, min_reads)` | One sample -> frac/n_mod/n_total matrices over the gene set |

## pl-metagene.R

Gene-body mean profiles with fixed-bp flanks and strand-aware orientation, distinct from relative positions along reads.

Source: [R/pl-metagene.R](../../R/pl-metagene.R)

Public API: [plot_metagene_genes](summaries.md#plot_metagene_genes).

Direct package-call dependencies: `RcppExports.R`, `const.R`, `pl-themes.R`.


## pl-motif.R

Standalone linear directional motif glyphs or rectangles, with strand splitting and per-file labels.

Source: [R/pl-motif.R](../../R/pl-motif.R)

Public API: [plot_motif](browsers.md#plot_motif).

Direct package-call dependencies: `const.R`, `io-gtf.R`, `pl-bed.R`, `pl-bigwig.R`, `pl-themes.R`.


## pl-multiomics.R

Composes matched-build signal and locus blocks with one frame/axis/highlight layout. Owns shared parameters; block lists carry per-plot settings.

Source: [R/pl-multiomics.R](../../R/pl-multiomics.R)

Public API: [plot_multiomics](browsers.md#plot_multiomics).

Direct package-call dependencies: `const.R`, `io-gtf.R`, `pl-locus.R`.

| Internal function | Signature | Purpose / documented result |
|---|---|---|
| [.compact_sample_labels](../../R/pl-multiomics.R#L411) | `.compact_sample_labels(paths)` | Composes matched-build signal and locus blocks with one frame/axis/highlight layout |

## pl-qc.R

Call composition, probability density, genomic/read-position summaries, co-occurrence and multi-sample QC composition. Count units differ among views.

Source: [R/pl-qc.R](../../R/pl-qc.R)

Public API: [combine_mod_data](summaries.md#combine_mod_data), [plot_mod_frequency](summaries.md#plot_mod_frequency), [plot_mod_density](summaries.md#plot_mod_density), [plot_mod_composition](summaries.md#plot_mod_composition), [plot_mod_landscape](summaries.md#plot_mod_landscape), [plot_genome_track](summaries.md#plot_genome_track), [plot_metagene](summaries.md#plot_metagene), [plot_cooccurrence](summaries.md#plot_cooccurrence), [plot_correlation](summaries.md#plot_correlation), [arrange_plots](summaries.md#arrange_plots), [plot_summary_composite](summaries.md#plot_summary_composite).

Direct package-call dependencies: `RcppExports.R`, `calc-segmeth.R`, `const.R`, `io-bam-core.R`, `pl-themes.R`.

| Internal function | Signature | Purpose / documented result |
|---|---|---|
| [qc_apply_sample_labels](../../R/pl-qc.R#L80) | `qc_apply_sample_labels(df, sample_labels = NULL)` | Call composition, probability density, genomic/read-position summaries, co-occurrence and multi-sample QC composition |
| [qc_sample_colors](../../R/pl-qc.R#L109) | `qc_sample_colors(df, sample_colors = NULL)` | Call composition, probability density, genomic/read-position summaries, co-occurrence and multi-sample QC composition |
| [qc_theme](../../R/pl-qc.R#L132) | `qc_theme(theme = "classic", base_size = 11)` | Call composition, probability density, genomic/read-position summaries, co-occurrence and multi-sample QC composition |
| [sample_scale_color](../../R/pl-qc.R#L165) | `sample_scale_color(sample_cols)` | Call composition, probability density, genomic/read-position summaries, co-occurrence and multi-sample QC composition |
| [qc_resolve_calls](../../R/pl-qc.R#L174) | `qc_resolve_calls(calls_show, have)` | Call composition, probability density, genomic/read-position summaries, co-occurrence and multi-sample QC composition |
| [qc_calls_ylabel](../../R/pl-qc.R#L208) | `qc_calls_ylabel(keep)` | Call composition, probability density, genomic/read-position summaries, co-occurrence and multi-sample QC composition |
| [qc_call_colors](../../R/pl-qc.R#L220) | `qc_call_colors(calls)` | Call composition, probability density, genomic/read-position summaries, co-occurrence and multi-sample QC composition |
| [qc_check_alpha](../../R/pl-qc.R#L229) | `qc_check_alpha(sample_alpha)` | Call composition, probability density, genomic/read-position summaries, co-occurrence and multi-sample QC composition |
| [qc_rename_mods](../../R/pl-qc.R#L241) | `qc_rename_mods(mods, RNA_mode = FALSE)` | Call composition, probability density, genomic/read-position summaries, co-occurrence and multi-sample QC composition |
| [qc_check_columns](../../R/pl-qc.R#L250) | `qc_check_columns(df, needed, what = "mod_data")` | Call composition, probability density, genomic/read-position summaries, co-occurrence and multi-sample QC composition |
| [qc_mod_palette](../../R/pl-qc.R#L262) | `qc_mod_palette()` | Call composition, probability density, genomic/read-position summaries, co-occurrence and multi-sample QC composition |
| [qc_mod_colors](../../R/pl-qc.R#L270) | `qc_mod_colors(mods, mod_colors = NULL)` | Call composition, probability density, genomic/read-position summaries, co-occurrence and multi-sample QC composition |
| [qc_region_assign](../../R/pl-qc.R#L281) | `qc_region_assign(df, regions)` | Call composition, probability density, genomic/read-position summaries, co-occurrence and multi-sample QC composition |
| [qc_check_mod_colors](../../R/pl-qc.R#L313) | `qc_check_mod_colors(mod_colors)` | Call composition, probability density, genomic/read-position summaries, co-occurrence and multi-sample QC composition |
| [qc_mod_order](../../R/pl-qc.R#L331) | `qc_mod_order(mods, mod_colors = NULL)` | Call composition, probability density, genomic/read-position summaries, co-occurrence and multi-sample QC composition |
| [qc_declutter](../../R/pl-qc.R#L347) | `qc_declutter(y, gap = 0.035, hi = 0.94)` | Call composition, probability density, genomic/read-position summaries, co-occurrence and multi-sample QC composition |
| [qc_outside_layers](../../R/pl-qc.R#L376) | `qc_outside_layers(outside, color = "#111111", size = 3.1)` | Call composition, probability density, genomic/read-position summaries, co-occurrence and multi-sample QC composition |
| [qc_comp_xlim](../../R/pl-qc.R#L402) | `qc_comp_xlim(chart_type)` | Call composition, probability density, genomic/read-position summaries, co-occurrence and multi-sample QC composition |

## pl-raster.R

Optional read-layer rasterisation and device-aware plot state. Rasterisation affects file representation, not analysis counts.

Source: [R/pl-raster.R](../../R/pl-raster.R)

This module has no exported functions; it supports the interfaces above.

| Internal function | Signature | Purpose / documented result |
|---|---|---|
| [rasterize_layer](../../R/pl-raster.R#L33) | `rasterize_layer(lay, raster_dpi = 300)` | Rasterise one ggplot2 layer (or pass anything else through) |
| [raster_state_reset](../../R/pl-raster.R#L58) | `raster_state_reset(x, y)` | A zero-area opaque fill. The base `pdf()` device only rewrites the PDF fill-opacity graphics state when an emitted fill's alpha differs from the current state; after a semi-transparent fill (highlight boxes, smooth ribbons, ...) the stale `ca` silently multiplies the next drawn RASTER image — with ggrastr-rasterised layers this washed out the whole reads panel. An (invisible) opaque fill forces the device to emit a ca=1 state before the image XObjects; on cairo_pdf/screen devices it is a harmless no-op grob. |

## pl-scatter.R

Two-sample interval-fraction scatter with optional DMR highlighting and density/trend overlays.

Source: [R/pl-scatter.R](../../R/pl-scatter.R)

Public API: [plot_meth_scatter](summaries.md#plot_meth_scatter), [plot_scatter](summaries.md#plot_scatter).

Direct package-call dependencies: `calc-segmeth.R`, `const.R`, `pl-themes.R`.


## pl-scoredist.R

BAM-derived probability density and threshold reference lines. n_sample is currently forwarded as a read cap.

Source: [R/pl-scoredist.R](../../R/pl-scoredist.R)

Public API: [plot_scoredist](summaries.md#plot_scoredist).

Direct package-call dependencies: `const.R`, `io-dna-bam.R`, `pl-themes.R`.


## pl-segplot.R

Interval methylation strip/violin/ridge/combined views, category labels and coverage filtering.

Source: [R/pl-segplot.R](../../R/pl-segplot.R)

Public API: [plot_segplot](summaries.md#plot_segplot).

Direct package-call dependencies: `calc-segmeth.R`, `const.R`, `pl-themes.R`.


## pl-themes.R

Standalone theme family and wrapper defaults. High-level plot functions can apply additional framing and layout rules.

Source: [R/pl-themes.R](../../R/pl-themes.R)

Public API: [theme_ggmod](themes-entrypoints.md#theme_ggmod), [theme_nanopre](themes-entrypoints.md#theme_nanopre), [theme_track](themes-entrypoints.md#theme_track), [theme_chrom](themes-entrypoints.md#theme_chrom).

| Internal function | Signature | Purpose / documented result |
|---|---|---|
| [resolve_theme_choice](../../R/pl-themes.R#L129) | `resolve_theme_choice(theme = c("bw", "classic", "minimal", "gray", "dark", "light", "void", "nanopre", "track", "chrom"), base_size = 11)` | Shared resolution for the `theme =` argument of the standalone plot functions (scatter, volcano, heatmap, ...). The default `"bw"` keeps the dark `panel.border` frame those figures are reviewed against; "nanopre" is the frameless house theme. |
| [resolve_colors](../../R/pl-themes.R#L165) | `resolve_colors(colors, keys, recycle = FALSE)` | The plot-level `colors =` arguments accept either a palette name (resolved through [palette_colors()]) or explicit colours (`#RRGGBB[AA]` hex or R colour names) - passing a hex vector used to fall through to the unknown palette-name path and silently render tab10 blue. |
| [palette_colors](../../R/pl-themes.R#L210) | `palette_colors(palette_name, n)` | Returns a character vector of `n` hex colours from a named palette (viridis, magma, mako, Blues, tab10, Set1) or an auto-generated ramp. |

## pl-track-coverage.R

Low-level coverage/frequency layers and binned data preparation. freq is calls per distinct read; meth_frac uses call classification.

Source: [R/pl-track-coverage.R](../../R/pl-track-coverage.R)

Public API: [layer_frequency_track](layers.md#layer_frequency_track), [layer_coverage](layers.md#layer_coverage), [create_frequency_data](layers.md#create_frequency_data).

Direct package-call dependencies: `RcppExports.R`.

| Internal function | Signature | Purpose / documented result |
|---|---|---|
| [.bin_meth_frac](../../R/pl-track-coverage.R#L112) | `.bin_meth_frac(mod_data, start, bin_width, bin_centres)` | Low-level coverage/frequency layers and binned data preparation |

## pl-track-gene.R

Genome-browser gene-model layers, CDS/UTR geometry, intron arrows, labels and transcript expansion/clipping.

Source: [R/pl-track-gene.R](../../R/pl-track-gene.R)

Public API: [layer_gene_model](layers.md#layer_gene_model).

Direct package-call dependencies: `const.R`, `pl-themes.R`.

| Internal function | Signature | Purpose / documented result |
|---|---|---|
| [clip_genes_to_view](../../R/pl-track-gene.R#L499) | `clip_genes_to_view(gene_model, view_start, view_end, min_overlap_frac = 0.05)` | Drops genes that lie (mostly) outside `[view_start, view_end]` and trims the exons / CDS of the remainder to the window, so gene structures don't stick out past the panel edges (relevant when the panel coord uses `clip = "off"`). Genes overlapping the window by less than `min_overlap_frac` of their own length (neighbours poking in at the edge) are dropped entirely. |

## pl-track-read.R

Read packing, call-mark layers and call-derived per-read preparation. Layout rows are display coordinates, not additional biological measurements.

Source: [R/pl-track-read.R](../../R/pl-track-read.R)

Public API: [layer_mod_marks](layers.md#layer_mod_marks), [layer_read_segments](layers.md#layer_read_segments), [prepare_per_read_data](layers.md#prepare_per_read_data).

Direct package-call dependencies: `RcppExports.R`, `const.R`.

| Internal function | Signature | Purpose / documented result |
|---|---|---|
| [pack_reads](../../R/pl-track-read.R#L12) | `pack_reads(read_df)` | Pack reads to avoid overlaps (assign y-positions) |
| [read_flag_keep](../../R/pl-track-read.R#L40) | `read_flag_keep(read_flags = "primary")` | `primary` means none of the duplicate/secondary/supplementary bits is set (a QC-fail flag alone stays primary); the other three classes match their bit independently, so a duplicate+secondary record is kept when either class is listed. |
| [pack_fragments](../../R/pl-track-read.R#L67) | `pack_fragments(reads, merge = TRUE)` | With `merge = TRUE`, alignment records sharing a query name first collapse into one fragment spanning min(start)..max(end); packing assigns rows to fragments and every record of a fragment inherits its fragment's row, so a pair draws all its backbone lines on one row instead of two. With `merge = FALSE` every alignment record packs on its own span. |

## pl-track-smooth.R

Low-level link, probability and smoothed-line/heatmap layers. These draw prepared values; they do not run a full analysis pipeline.

Source: [R/pl-track-smooth.R](../../R/pl-track-smooth.R)

Public API: [layer_mod_link](layers.md#layer_mod_link), [layer_smoothed_frequency](layers.md#layer_smoothed_frequency), [layer_raw_probability](layers.md#layer_raw_probability), [layer_smoothed_heatmap](layers.md#layer_smoothed_heatmap).


## proc-phasing.R

Scans pre-existing HP/PS tags and forms haplotype/phase-set sample groups. Missing/untagged reads follow explicit keep/drop rules.

Source: [R/proc-phasing.R](../../R/proc-phasing.R)

This module has no exported functions; it supports the interfaces above.

Direct package-call dependencies: `const.R`, `io-bam-core.R`.

| Internal function | Signature | Purpose / documented result |
|---|---|---|
| [scan_phased_bam](../../R/proc-phasing.R#L25) | `scan_phased_bam(bam_path, chrom, start, end, show_phaseset = FALSE, min_mapq = 0L)` | When reads carry HP (haplotype) tags, they can be grouped by parental origin. This module extracts HP/PS tags from BAM files and restructures the sample list so each haplotype group is plotted as a virtual sample. Scan a BAM region for HP/PS phasing tags plus full modification data |
| [build_haplotype_groups](../../R/proc-phasing.R#L92) | `build_haplotype_groups(hp_by_read, labels, colors, bam_paths, show_unphased = FALSE, phase_labels = NULL, ps_by_read = NULL)` | Given per-BAM HP maps, creates expanded sample lists where each haplotype group (HP1, HP2, ...) becomes a virtual sample with a suffixed label. Optionally includes unphased reads (HP=0). |
| [parse_phase_labels](../../R/proc-phasing.R#L190) | `parse_phase_labels(phase_labels)` | Accepts either form for every entry: • named vector: `c(HP1 = "Maternal", HP2 = "Paternal")` (also the older `"HP1=Maternal"` string spelling); • `"hp:name"` strings: `c("1:Father", "2:Mother")` - one entry per haplotype, or a single comma-separated string `"1:Father,2:Mother"`. Keys normalise to `HP1`/`HP2`/.../`unphased`; an unrecognised entry warns and is dropped. |
| [resolve_hp_filter](../../R/proc-phasing.R#L242) | `resolve_hp_filter(label, hp_label_map)` | Given a label like `"sample_HP1"`, `"sample_Maternal"` or (phase-set mode) `"sample_PS123_HP1"`, returns the grouping key: `"HP<n>"` (plain HP mode) or `"PS<ps>\|HP<n>"` (phase-set mode), or NULL if unresolvable. |
| [chunk_read_group_keys](../../R/proc-phasing.R#L286) | `chunk_read_group_keys(chunk, use_ps = FALSE)` | Computes the key each read is matched against when a phased virtual sample filters its chunk: `"HP<n>"` / `"unphased"` (plain HP mode) or `"PS<ps>\|HP<n>"` (phase-set mode, `show_phaseset = TRUE`). Reads without a PS tag in phase-set mode collapse to the plain `"HP<n>"` key so PS-less groups keep working. |

## proc-pipeline.R

Deprecated whole-BAM extraction wrapper. Explicit reader/cache calls are preferred so region limits and aggregate-fraction handling remain visible.

Source: [R/proc-pipeline.R](../../R/proc-pipeline.R)

Public API: [run_pipeline](transforms.md#run_pipeline).

Direct package-call dependencies: `io-dna-bam.R`, `io-modcalls.R`, `io-modpos.R`.


## RcppExports.R

Handwritten native .Call bridge despite the historical filename. These are R C API wrappers, with no Rcpp dependency.

Source: [R/RcppExports.R](../../R/RcppExports.R)

This module has no exported functions; it supports the interfaces above.

| Internal function | Signature | Purpose / documented result |
|---|---|---|
| [parse_cigar_cpp](../../R/RcppExports.R#L4) | `parse_cigar_cpp(cigar)` | Native-call adapter |
| [read_to_ref_map_cpp](../../R/RcppExports.R#L8) | `read_to_ref_map_cpp(cigar, ref_start, seq_length)` | Native-call adapter |
| [cigar_depth_at](../../R/RcppExports.R#L15) | `cigar_depth_at(cigars, starts, positions, win_start, win_end)` | Native-call adapter |
| [deltas_to_positions_cpp](../../R/RcppExports.R#L21) | `deltas_to_positions_cpp(seq, base, deltas, from_three_prime = FALSE)` | Native-call adapter |
| [parse_read_mods_cpp](../../R/RcppExports.R#L27) | `parse_read_mods_cpp(seq, flag, mm_string, ml_values)` | Native-call adapter |
| [generate_window_cpp](../../R/RcppExports.R#L33) | `generate_window_cpp(window_len, window = "hanning")` | Native-call adapter |
| [smooth_np_cpp](../../R/RcppExports.R#L38) | `smooth_np_cpp(x, window_len, window = "hanning")` | Native-call adapter |
| [pack_reads_cpp](../../R/RcppExports.R#L43) | `pack_reads_cpp(starts, ends)` | Native-call adapter |
| [pack_bed_annotations_cpp](../../R/RcppExports.R#L48) | `pack_bed_annotations_cpp(starts, ends, region_start)` | Native-call adapter |
| [slide_window_cover_cpp](../../R/RcppExports.R#L53) | `slide_window_cover_cpp(locs, covers, min_loc, max_loc, width, step)` | Native-call adapter |
| [to_mod_space_cpp](../../R/RcppExports.R#L59) | `to_mod_space_cpp(positions)` | Native-call adapter |
| [classify_calls_cpp](../../R/RcppExports.R#L63) | `classify_calls_cpp(probability, meth_thresh, can_thresh)` | Native-call adapter |
| [build_mod_space_map_cpp](../../R/RcppExports.R#L68) | `build_mod_space_map_cpp(positions)` | Native-call adapter |
| [filter_by_read_cpp](../../R/RcppExports.R#L72) | `filter_by_read_cpp(ids, calls, calls_str, min_calls, min_frac, max_frac)` | Native-call adapter |
| [calculate_bam_coverage_cpp](../../R/RcppExports.R#L78) | `calculate_bam_coverage_cpp(positions, start, end, binsize)` | Native-call adapter |
| [mixmodel_gmm_cpp](../../R/RcppExports.R#L83) | `mixmodel_gmm_cpp(fracs, reg_covar = 1e-04, max_iter = 500L, tol = 1e-04)` | Native-call adapter |
| [batch_predict_dmr_cpp](../../R/RcppExports.R#L92) | `batch_predict_dmr_cpp(fracs_list, interval_idx, minreads, minratio, maxoverlap, mindiff)` | Native-call adapter |
| [process_locus_chunk_full](../../R/RcppExports.R#L102) | `process_locus_chunk_full(qnames, seqs, flags, mm_tags, ml_tags, cigars, ref_starts, mods, meth_thresh, can_thresh, keep_ambiguous)` | Native-call adapter |
| [slide_window_cpp](../../R/RcppExports.R#L116) | `slide_window_cpp(locs, is_mod_cum, is_can_cum, centers, width, step)` | Native-call adapter |
| [parse_ct_read_chunk_cpp](../../R/RcppExports.R#L124) | `parse_ct_read_chunk_cpp(qnames, seqs, quals, cigars, ref_starts, flags, mds, meth_thresh, can_thresh, min_qual)` | Native-call adapter |
| [parse_ag_read_chunk_cpp](../../R/RcppExports.R#L134) | `parse_ag_read_chunk_cpp(qnames, seqs, quals, cigars, ref_starts, flags, mds, meth_thresh, can_thresh, min_qual)` | Native-call adapter |
| [mod_space_lookup](../../R/RcppExports.R#L147) | `mod_space_lookup(mod_space_pos, genomic_pos, keys)` | Native-call adapter |
| [detect_mod_names](../../R/RcppExports.R#L156) | `detect_mod_names(mm_tags)` | Native-call adapter |
| [find_motif_sites_cpp](../../R/RcppExports.R#L165) | `find_motif_sites_cpp(seq, motifs)` | Native-call adapter |
| [process_segmeth_batch](../../R/RcppExports.R#L177) | `process_segmeth_batch(seqs_list, flags_list, mm_tags_list, ml_tags_list, cigars_list, ref_starts_list, iv_starts, iv_ends, mods, meth_thresh, can_thresh, return_per_read = FALSE)` | Native-call adapter |
| [process_composite_batch](../../R/RcppExports.R#L195) | `process_composite_batch(seqs_list, flags_list, mm_list, ml_list, cigars_list, ref_starts_list, starts, ends, mods, meth_thresh, can_thresh)` | Native-call adapter |
| [aggregate_mod_counts_cpp](../../R/RcppExports.R#L211) | `aggregate_mod_counts_cpp(chr = NULL, pos, mod_name = NULL, probability = NULL, read_id = NULL, call = NULL, bin_width = 1L)` | Native-call adapter |
| [parse_vcf_lines_cpp](../../R/RcppExports.R#L227) | `parse_vcf_lines_cpp(lines, chrom = NULL, start, end)` | Native-call adapter |
| [parse_bed_lines_cpp](../../R/RcppExports.R#L237) | `parse_bed_lines_cpp(lines, chrom = NULL, region_start = NULL, region_end = NULL)` | Native-call adapter |
| [parse_gtf_lines_cpp](../../R/RcppExports.R#L249) | `parse_gtf_lines_cpp(lines, chrom, region_start, region_end, genes = NULL, gtf_tag = "gene_name")` | Native-call adapter |
| [merge_gtf_exons_cpp](../../R/RcppExports.R#L262) | `merge_gtf_exons_cpp(gtf_df)` | Native-call adapter |
| [group_gtf_transcripts_cpp](../../R/RcppExports.R#L267) | `group_gtf_transcripts_cpp(gtf_df)` | Native-call adapter |
| [check_variant_reads_cpp](../../R/RcppExports.R#L272) | `check_variant_reads_cpp(read_ids, read_seqs, cigars, ref_starts, var_pos, var_ref, var_alt)` | Native-call adapter |
| [find_motif_windows_cpp](../../R/RcppExports.R#L284) | `find_motif_windows_cpp(sites, region_start, region_seq_len, max_windows = 500L, min_motifs_per_window = 1L)` | Native-call adapter |
| [parse_modcalls_tsv](../../R/RcppExports.R#L296) | `parse_modcalls_tsv(lines)` | Native-call adapter |
| [parse_modpos_tsv](../../R/RcppExports.R#L304) | `parse_modpos_tsv(lines)` | Native-call adapter |
| [parse_bedmethyl_lines](../../R/RcppExports.R#L314) | `parse_bedmethyl_lines(lines, chrom_filter = NULL, region_start = NULL, region_end = NULL, mod_codes = NULL, min_cov = 1L)` | Native-call adapter |
| [parse_extract_calls_lines](../../R/RcppExports.R#L334) | `parse_extract_calls_lines(lines, col_idx, chrom_filter = NULL, region_start = NULL, region_end = NULL, mod_codes = NULL, canon_bases = NULL)` | Native-call adapter |
| [scan_extract_file](../../R/RcppExports.R#L353) | `scan_extract_file(path, field_names, chrom_filter = NULL, region_start = NULL, region_end = NULL, mod_codes = NULL, canon_bases = NULL)` | Native-call adapter |
| [mod_space_assign_cpp](../../R/RcppExports.R#L369) | `mod_space_assign_cpp(positions, min_calls = 0L)` | Native-call adapter |
| [bin_frequency_cpp](../../R/RcppExports.R#L377) | `bin_frequency_cpp(pos, read_id, start, end, bin_width, min_reads)` | Native-call adapter |
| [cooccurrence_counts_cpp](../../R/RcppExports.R#L385) | `cooccurrence_counts_cpp(read_id, mod_name)` | Native-call adapter |
| [read_mod_sets_cpp](../../R/RcppExports.R#L394) | `read_mod_sets_cpp(read_id, mod_name)` | Native-call adapter |
| [extract_methfrac_cpp](../../R/RcppExports.R#L401) | `extract_methfrac_cpp(df, samples, mod, min_calls)` | Native-call adapter |
| [prepare_per_read_data_cpp](../../R/RcppExports.R#L407) | `prepare_per_read_data_cpp(read_id, pos, strand, call, mod_name, probability, max_reads)` | Native-call adapter |
| [set_mod_mapping](../../R/RcppExports.R#L415) | `set_mod_mapping(codes, names)` | Native-call adapter |
| [assign_reads_to_intervals](../../R/RcppExports.R#L420) | `assign_reads_to_intervals(pos, cigar_span, iv_starts, iv_ends)` | Native-call adapter |
| [fisher_test_batch_cpp](../../R/RcppExports.R#L428) | `fisher_test_batch_cpp(a, b, c, d)` | Native-call adapter |
| [ks_test_cpp](../../R/RcppExports.R#L434) | `ks_test_cpp(x, y)` | Native-call adapter |
| [read_mod_summary_cpp](../../R/RcppExports.R#L439) | `read_mod_summary_cpp(read_id, call, mod_name)` | Native-call adapter |
| [metagene_bins_cpp](../../R/RcppExports.R#L445) | `metagene_bins_cpp(pos, call, gene_idx, starts, ends, strands, n_bins, flank_bins, up_bp, down_bp)` | Native-call adapter |
| [metagene_bins_matrix_cpp](../../R/RcppExports.R#L454) | `metagene_bins_matrix_cpp(pos, call, gene_idx, starts, ends, strands, n_bins, flank_bins, up_bp, down_bp)` | Native-call adapter |
| [meth_entropy_cpp](../../R/RcppExports.R#L464) | `meth_entropy_cpp(pos, read_id, call, k)` | Native-call adapter |

## xfm-modspace.R

Genomic-site ranks, inverse lookup, display-tick thinning and the rank-to-drawn-frame map. Tick density is separate from data aggregation.

Source: [R/xfm-modspace.R](../../R/xfm-modspace.R)

Public API: [to_mod_space](transforms.md#to_mod_space), [build_mod_space_map](transforms.md#build_mod_space_map), [mod_to_genomic](transforms.md#mod_to_genomic), [build_mod_space_link_data](transforms.md#build_mod_space_link_data), [mod_frame_x](transforms.md#mod_frame_x), [auto_mod_space](transforms.md#auto_mod_space), [subsample_mod_space](transforms.md#subsample_mod_space).

Direct package-call dependencies: `RcppExports.R`.


## xfm-smooth.R

Normalised kernels, convolution, sliding methylation windows, numeric masking and automatic site-count window sizing.

Source: [R/xfm-smooth.R](../../R/xfm-smooth.R)

Public API: [generate_window](transforms.md#generate_window), [smooth_np](transforms.md#smooth_np), [slide_window](transforms.md#slide_window), [mask_meth_frac](transforms.md#mask_meth_frac), [auto_smooth_window_size](transforms.md#auto_smooth_window_size).

Direct package-call dependencies: `RcppExports.R`.

| Internal function | Signature | Purpose / documented result |
|---|---|---|
| [smooth_position_counts](../../R/xfm-smooth.R#L53) | `smooth_position_counts(counts, window_size = NULL, step = 1L, window = "hanning", bin_size = 1L)` | Normalised kernels, convolution, sliding methylation windows, numeric masking and automatic site-count window sizing |
