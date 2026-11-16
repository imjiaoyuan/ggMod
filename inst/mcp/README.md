# ggMod MCP Server

A Model Context Protocol (MCP) server exposing ggMod's per-read modification analysis to local AI agents (Claude Desktop, Claude Code, Cursor, ...). The server speaks JSON-RPC 2.0 over standard newline-delimited stdio (with automatic support for legacy Content-Length framing), calls the **installed** ggMod R library in-process, and never evaluates arbitrary R code or function names from the client.

## Start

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
| `ggmod_annotate_regions` | region-annotation region annotation vs GTF → TSV |
| `ggmod_enrich_features` | hypergeometric feature enrichment vs annotated background → TSV |
| `ggmod_enrich_ontology` | GO / KEGG gene-set enrichment via clusterProfiler (UNSUPPORTED when the optional deps are missing) |
| `ggmod_enrich_great` | GREAT-style region enrichment via rGREAT |
| `ggmod_plot_enrichment` | one-call region enrichment figure (dotplot/barplot/lollipop) |
| `ggmod_interpret_enrichment` | AI narrative of results (needs an API key; fails loudly without one) |
| `ggmod_run_segmeth` | per-interval methylation aggregation over BAMs (+ DMR prediction) → TSV |
| `ggmod_write_wgmeth` | windowed genome/region-wide methylation (bedMethyl/DSS) → TSV |
| `ggmod_test_ks` | two-sample KS test on methylation (segmeth TSV or raw fractions) |
| `ggmod_test_dmr` | per-interval DMR test (BH-adjusted) + optional volcano plot |
| `ggmod_plot_metagene` | per-gene per-gene gene-body heatmap from `.modcalls` + GTF → PNG/PDF |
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

## Result shape

Every tool returns MCP content plus a structured manifest:

```json
{
  "kind": "table|plot|markdown|plan|summary",
  "data": "one-line human summary",
  "artifacts": [{"path": "/abs/path/result.png", "mediaType": "image/png", "label": "locus plot", "sizeBytes": 12345}],
  "warnings": [],
  "metadata": {}
}
```

Large results are never inlined: tables carry a preview (≤ 200 rows) plus a full TSV artifact path; plots carry a PNG artifact (images ≤ 5 MiB are also embedded inline); text is capped at 60,000 chars with the full file on disk.

## Configuration

| Variable | Meaning |
|----------|---------|
| `GG_MOD_MCP_ROOTS` | optional colon-separated (semicolon on Windows) allow-list of directory roots; when set, every input AND output path must canonicalize inside one of them |
| `GG_MOD_MCP_ARTIFACT_DIR` | override the default per-process artifact directory (`output/mcp/<timestamp>-<pid>` under the server's working directory; falls back to a temp dir when that is not writable) |
| `GG_MOD_AI_PROVIDER` / `GG_MOD_AI_API_KEY` / `GG_MOD_AI_BASE_URL` / `GG_MOD_AI_MODEL` | AI provider config shared with `interpret_enrichment()` / `plan_analysis(ai = TRUE)` |

Resource limits (per region span 50 Mb, 20k reads/file, 12 files/request, table preview 200 rows, 20k cells/artifact) are listed by `ggmod_capabilities`.

## Security posture

- Local trusted agents only. Remote exposure would need auth, TLS, tenant isolation and quotas on top - do **not** front this stdio server with a public HTTP listener.
- The tool registry is an explicit allow-list; arguments are validated against JSON Schemas (types, ranges, enums, mutual exclusion) before any ggMod call.
- URLs, shell metacharacters and paths outside `GG_MOD_MCP_ROOTS` (when set) are rejected with `ACCESS_DENIED`.
- AI tools send only file paths/sizes/assay labels and result summaries - never BAM contents or raw sequence. No API key is ever echoed back.

## Errors

Errors return MCP `isError: true` results with stable codes in the manifest and text: `UNKNOWN_TOOL`, `INVALID_INPUT` (bad argument), `FILE_NOT_FOUND`, `ACCESS_DENIED` (path policy), `UNSUPPORTED` (missing optional dependency), `INTERNAL`. The server keeps running after any tool failure.

## Offline smoke test

```sh
Rscript -e 'ggMod::run_mcp_server()' <<EOF
{"jsonrpc":"2.0","id":1,"method":"tools/call","params":{"name":"ggmod_capabilities","arguments":{}}}
EOF
```

Each request and response is one JSON line. Legacy clients sending Content-Length frames receive framed responses on that connection. An interactive stdio test lives in `tests/testthat/test-mcp-stdio.R`.

## Agent setup prompt

The full copy-paste prompt for having an agent do the install and registration lives in [`agent-prompt.md`](agent-prompt.md) and is reproduced verbatim on the GitHub README. Keep the two in sync when editing.
