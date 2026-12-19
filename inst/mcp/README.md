# ggMod MCP Server

A Model Context Protocol (MCP) server exposing ggMod's per-read modification analysis to local AI agents (Claude Desktop, Claude Code, Cursor, ...). The server speaks JSON-RPC 2.0 over standard newline-delimited stdio (with automatic support for legacy Content-Length framing), calls the **installed** ggMod R library in-process, and never evaluates arbitrary R code or function names from the client.

## Start

If you would rather run the agent inside an R session than configure an MCP client, use `ggmod_agent()` instead - see [agent mode](../../docs/agent.md).

The fastest path is to hand the setup to your agent: copy the prompt from [agent-prompt.md](agent-prompt.md) (also on the GitHub README with a one-click copy button) and paste it into Claude Code / Cursor - it checks R, installs ggMod, smoke-tests the server and writes the client config. Manual setup below.

```json
{
  "mcpServers": {
    "ggMod": {
      "command": "Rscript",
      "args": ["-e", "ggMod::run_mcp_server()"],
      "env": {
        "GG_MOD_MCP_ROOTS": "/path/to/project:/path/to/data"
      }
    }
  }
}
```

`Rscript` must resolve the installed ggMod (check with `Rscript -e 'library(ggMod)'`). When working from a source checkout, run `R CMD INSTALL .` first - the server never sources R files from the checkout.

## Tools

| Tool | What it does |
|------|--------------|
| `ggmod_capabilities` | version, tool list, input types, limits, path policy - call first |
| `ggmod_find_inputs` | find inputs/caches by directory, literal path substring and type, with bounded depth/results |
| `ggmod_resolve_region` | exact gene symbol/ID → strand-aware region from a custom GTF or cached genome annotation |
| `ggmod_inspect_inputs` | existence/type/index/chromosomes of input files (headers only) |
| `ggmod_plan_analysis` | analysis plan + runnable R script; `ai: false` (default) is fully offline |
| `ggmod_plot_locus` | per-read locus plot from BAM / `.modcalls` / modkit extract (+ bedMethyl) → PNG/PDF; supports reference-motif context filtering (`ref_fasta` + `motif`), a phased-VCF variant strip (`vcf_file`/`variant_type`/`variant_split`), haplotype blocks (`show_phased`), strand splitting, panel toggles and gene-model filters |
| `ggmod_plot_bigwig` | multi-track genome browser from bigWigs (+ GTF/BED/link/motif) → PNG/PDF |
| `ggmod_plot_bigwig_grid` | small-multiples bigWig grid over several regions or genes |
| `ggmod_plot_circos` | circos rings: `mode = "bigwig"` (signal + gene + BED motif rings) or `mode = "reads"` (per-read methylation arcs) |
| `ggmod_plot_track` | standalone linear track: motif site markers / BED intervals / paired-BED link arcs |
| `ggmod_read_modifications` | parse calls over a region (BAM / `.modcalls` / modkit extract / bedMethyl), cache as `.modcalls` / `.modpos` artifact, return summary |
| `ggmod_summarize_modifications` | per-position / per-read / entropy summaries → TSV |
| `ggmod_annotate_regions` | Region annotation vs GTF → TSV |
| `ggmod_enrich_features` | hypergeometric feature enrichment vs annotated background → TSV |
| `ggmod_enrich_ontology` | GO / KEGG gene-set enrichment via clusterProfiler (UNSUPPORTED when the optional deps are missing) |
| `ggmod_enrich_great` | GREAT-style region enrichment via rGREAT |
| `ggmod_plot_enrichment` | one-call region enrichment figure (dotplot/barplot/lollipop) |
| `ggmod_interpret_enrichment` | AI narrative of results (needs an API key; fails loudly without one) |
| `ggmod_run_segmeth` | per-interval methylation aggregation over BAMs (+ DMR prediction) → TSV |
| `ggmod_write_wgmeth` | windowed genome/region-wide methylation (bedMethyl/DSS) → TSV |
| `ggmod_test_ks` | two-sample KS test on methylation (segmeth TSV or raw fractions) |
| `ggmod_test_dmr` | per-interval DMR test (BH-adjusted) + optional volcano plot |
| `ggmod_plot_metagene` | Per-gene gene-body heatmap from `.modcalls` + GTF → PNG/PDF |
| `ggmod_plot_qc` | QC composite (composition / genomic) from a BAM region or `.modcalls` → PNG |
| `ggmod_save_plot` | copy a plot artifact of this session to a user path (same format) |
| `ggmod_list_annotations` | built-in genome annotation catalogue + install status |
| `ggmod_install_annotation` | download a catalogue annotation into the user cache for `ggmod_resolve_region(genome = ...)` |

Typical agent flow: `ggmod_find_inputs` → `ggmod_resolve_region` → `ggmod_inspect_inputs` → `ggmod_plan_analysis` (`ai: false`) → `ggmod_plot_locus` / `ggmod_read_modifications` + `ggmod_summarize_modifications` → `ggmod_annotate_regions` → `ggmod_enrich_features` → `ggmod_interpret_enrichment`; QC and gene-body views via `ggmod_plot_qc` / `ggmod_plot_metagene`, genome-wide views via `ggmod_plot_circos` / `ggmod_plot_bigwig_grid`, standalone tracks via `ggmod_plot_track`, two-sample statistics via `ggmod_run_segmeth` → `ggmod_test_ks` / `ggmod_test_dmr`, gene-set analysis via `ggmod_enrich_ontology` / `ggmod_enrich_great` / `ggmod_plot_enrichment`, figures kept via `ggmod_save_plot`.

## Find files and resolve genes

For “plot barcode13 at NF1 with 5 kb flanks”, call:

1. `ggmod_find_inputs(directory = "/path/to/project/test", query = "barcode13", types = ["bam"])`.
2. `ggmod_find_inputs(directory = "/path/to/project/test", types = ["gtf"])`, then select the matching genome annotation.
3. `ggmod_resolve_region(gene = "NF1", gtf_file = "<selected GTF>", upstream = 5000, downstream = 5000)`.
4. Pass `metadata.region`, the selected BAM path and `metadata.gtf_file` to `ggmod_plot_locus`.

These are tool argument examples, not R expressions. File discovery defaults to
three subdirectory levels, 10,000 examined entries and 50 results (maximum 200).
Hidden entries and directory symlinks are skipped; cache directories are returned
as one input. `truncated` and `depth_limited` indicate incomplete searches. BAM
indexes are reported separately and alongside their BAM; no BAM bodies are read.

Gene matching is exact and case-sensitive, against `gene_name` or `gene_id`.
Flanks extend the whole gene, upstream/downstream relative to its strand; starts
are clipped to 1. A unique match returns `status = "resolved"` and a plot-ready
1-based inclusive `region`. Ambiguous or missing matches return `region = null`
and `status = "ambiguous"` / `"not_found"`; choose a candidate's `gene_id` or
supply `chrom` to disambiguate. Custom GTF build identity is the caller's responsibility.
`genome = "hg38"` can replace `gtf_file` when that annotation is already cached;
no download or index creation is performed. Cached annotations must also be
inside `GG_MOD_MCP_ROOTS`. Gene lookup scans at most 10 million GTF lines and
returns at most 200 candidates; regions obey the same 50 Mb limit as plotting.

## Full R API and composable objects

The server exposes 160 tools: the 27 workflow tools above, 128 explicit
`ggmod_api_<R function>` adapters, `ggmod_compose`, `ggmod_object_info`, and
three background-job tools. `ggmod_capabilities` returns the complete API coverage
map, including the three launcher exclusions (`ggMod_cli`, `run_webui`, and
`run_mcp_server`). These launch separate interfaces; analysis is performed by their
corresponding MCP tools. The deprecated `run_pipeline` adapter remains callable
and preserves its deprecation warning; prefer the explicit read/write/summary chain.

Full API adapters use the exact R parameter names, including the complete locus,
bigWig, MultiOmics, statistics, QC, data I/O, annotation and enrichment interfaces.
`tools/list` is authoritative for accepted parameters. Current parameters forwarded
by locus aliases, bigWig grids and MultiOmics are included explicitly. Legacy
argument aliases and arbitrary `...` are not accepted; documented forwarding to
enrichment functions is exposed as explicit parameters. `.return_panels` is an
internal composition switch; use the public `panel_*` tools for custom composition.

Complex values are JSON envelopes, never R expressions or client-supplied RDS files:

| JSON value | R representation |
|------------|------------------|
| `{"$handle": "obj-..."}` | an object previously returned by this server session |
| `{"$table": {"pos": [101, 102], "probability": [0.9, 0.1]}}` | data frame with named, equally sized columns |
| `{"$matrix": [[1, 2], [3, 4]], "row_names": ["A", "B"], "column_names": ["x", "y"]}` | matrix, with optional dimension names |
| `{"$named": {"5mC": "#d62728", "6mA": "#1f77b4"}}` | named vector, e.g. a colour map |

JSON arrays of scalar values become R vectors; nested objects and arrays remain
lists. Standard JSON booleans and numeric values retain their types. Nullable or
polymorphic parameters defer their data-shape checks to the underlying R API;
missing parameters, unknown names and declared type/range violations are rejected
before execution. No string is parsed or evaluated as R code.

A typical full-API chain is:

1. `ggmod_api_read_mod_bam(bam_path=..., region=..., max_reads=500)` returns
   `metadata.handle`, a table preview and a complete TSV.
2. `ggmod_api_summarize_read_mods(mod_data={"$handle": "<handle>"})` returns a
   list handle. `ggmod_object_info(handle=..., member="reads")` selects its read table.
3. `ggmod_api_plot_mod_composition(mod_data={"$handle": "<handle>"})` returns
   both a plot handle and a PNG artifact.
4. `ggmod_api_theme_nanopre(base_size=10)` returns a theme handle.
   `ggmod_compose(plot="<plot handle>", components=["<theme handle>"])` applies it.
   The same mechanism adds `layer_*` results to a `custom_mod_plot` result.
   `ggmod_api_theme_ggmod(elements={"axis.text": {"$element": "text", "size": 9},
   "legend.position": "bottom"})` accepts controlled text/line/rect/blank element
   descriptions and primitive theme settings, without evaluating expressions.
5. `ggmod_api_save_plot(plot={"$handle": "<plot handle>"}, output="/path/result.pdf",
   width=8, height=5)` saves the composed plot with explicit device dimensions.

Handles belong to a running server session and reference server-created objects on
disk. They cannot be used across server restarts. Reuse the ordinary `.modcalls`,
`.modpos`, TSV and plot artifacts across restarts instead. There are at most 512
live handles; `ggmod_object_info(handle=..., release=true)` deletes an unneeded
stored object. `ggmod_object_info` also reports class, members and dimensions; `index=1` selects an unnamed list or vector element. Large vectors receive a complete TSV as well as their handle.

## Background analysis and cancellation

`ggmod_submit_job(tool="ggmod_api_write_wgmeth", arguments={...}, timeout_seconds=3600)`
starts an isolated R worker through the optional `processx` package. The server
continues answering requests. `ggmod_job_status(job_id=...)` returns state,
elapsed time and, once completed, the complete tool result. Result handles are
imported into the parent session on polling, and input handles can be passed to jobs.
`ggmod_cancel_job(job_id=...)` terminates the worker process tree. Recursive jobs
are rejected. At most two workers may run concurrently; completed job records can
be forgotten with `ggmod_job_status(job_id=..., release=true)` (artifacts remain).
History is limited to 64 retained jobs. Keep the MCP connection open while jobs run;
EOF stops outstanding workers.

Synchronous tools use a 300-second R time limit, which cannot interrupt every
native C operation. Background jobs provide process-level cancellation; their
wall-clock deadline is enforced when status is polled. Poll regularly. Process
termination can leave partial artifacts; only successful results should be reused.

## Result shape

Every tool returns MCP content plus a structured manifest:

```json
{
  "kind": "table|plot|markdown|plan|summary|job",
  "data": "one-line human summary",
  "artifacts": [{"path": "/abs/path/result.png", "mediaType": "image/png", "label": "locus plot", "sizeBytes": 12345}],
  "warnings": [],
  "metadata": {}
}
```

Large results are never inlined: tables carry a preview (≤ 200 rows, ≤ 40 columns, strings capped at 2,000 characters per cell) plus a complete TSV artifact path; plots carry a PNG artifact (images ≤ 5 MiB are also embedded inline); text is capped at 60,000 chars with the full file on disk.

## Configuration

| Variable | Meaning |
|----------|---------|
| `GG_MOD_MCP_ROOTS` | optional colon-separated (semicolon on Windows) allow-list of directory roots; when set, every input AND output path must canonicalize inside one of them |
| `GG_MOD_MCP_ARTIFACT_DIR` | override the default per-process artifact directory (`output/mcp/<timestamp>-<pid>` under the server's working directory; uses the first allowed root when roots are configured; without roots, falls back to a temp dir when the working directory is not writable) |
| `GG_MOD_MCP_API_TOOLS` | trim the flat `ggmod_api_*` tool layer for clients that only need the curated tools: `none` drops every api tool, otherwise a comma-separated name allow-list exposes just those names (unknown names are logged and ignored); unset or `all` keeps the full reviewed list |
| `GG_MOD_AI_PROVIDER` / `GG_MOD_AI_API_KEY` / `GG_MOD_AI_BASE_URL` / `GG_MOD_AI_MODEL` | AI provider config shared with `interpret_enrichment()` / `plan_analysis(ai = TRUE)`; falls back to the `ai.conf` written by `ggmod_ai_setup()` |

Limits are listed by `ggmod_capabilities`: region span 50 Mb, 12 distinct input
paths per request, 200 preview rows, 20k preview cells, 512 live handles and two
concurrent workers. `max_reads` is never applied unless explicitly passed: plots
and summaries consume every read in the requested window by default.
Genome-wide writers and APIs without a read-cap parameter may still scan whole
inputs; a limit on a plotted region does not bound sequencing depth. Use background
jobs for those operations. Artifact sizes are checked after writing (1 GiB); this
is not an operating-system memory or disk quota.

## Security posture

- Local trusted agents only. Remote exposure would need auth, TLS, tenant isolation and quotas on top - do **not** front this stdio server with a public HTTP listener.
- The tool registry is an explicit allow-list; arguments are validated against JSON Schemas (types, ranges, enums, mutual exclusion) before any ggMod call.
- URLs, shell metacharacters and paths outside `GG_MOD_MCP_ROOTS` (when set) are rejected with `ACCESS_DENIED`.
- Annotation install/remove tools obey the same root policy. Set `GG_MOD_ANNOTATION_DIR` inside an allowed root to use a shared annotation cache.
- AI tools send result summaries (annotation/enrichment tables, DMR digests) and file metadata (paths/sizes/assay labels) - never BAM/bigWig contents or raw sequence. MCP clients receive bounded table previews, markdown extracts, manifests and small embedded PNGs, so a hosted client's model provider sees those tool results. No API key is ever echoed back.

## Errors

Errors return MCP `isError: true` results with stable codes in the manifest and text: `UNKNOWN_TOOL`, `INVALID_INPUT` (bad argument), `FILE_NOT_FOUND`, `ACCESS_DENIED` (path policy), `UNSUPPORTED` (missing optional dependency), `INTERNAL`, `TIMEOUT`, and `WORKER_FAILED` (job result). The server keeps running after any tool failure.

## Offline smoke test

```sh
Rscript -e 'ggMod::run_mcp_server()' <<EOF
{"jsonrpc":"2.0","id":1,"method":"tools/call","params":{"name":"ggmod_capabilities","arguments":{}}}
EOF
```

Each request and response is one JSON line. Legacy clients sending Content-Length frames receive framed responses on that connection. An interactive stdio test lives in `tests/testthat/test-mcp-stdio.R`.

## Agent setup prompt

The full copy-paste prompt for having an agent do the install and registration lives in [`agent-prompt.md`](agent-prompt.md) and is reproduced verbatim on the GitHub README. Keep the two in sync when editing.
