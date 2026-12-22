# ggMod

[![release](https://img.shields.io/github/v/release/imjiaoyuan/ggMod)](https://github.com/imjiaoyuan/ggMod/releases/latest)
[![tests](https://img.shields.io/github/actions/workflow/status/imjiaoyuan/ggMod/R-CMD-check.yaml?label=tests)](https://github.com/imjiaoyuan/ggMod/actions/workflows/R-CMD-check.yaml)
[![license](https://img.shields.io/github/license/imjiaoyuan/ggMod)](LICENSE)
[![platform](https://img.shields.io/badge/platform-linux%20%7C%20macOS%20%7C%20Windows-0078d7)](#install)

<img src="docs/assets/ggmod-logo.svg" align="right" width="140" alt="ggMod logo">

ggMod renders **base-modification landscapes from nanopore long-read data**: per-read methylation locus plots, interval aggregation (DMR-style), genome-wide bedMethyl/DSS export, a multi-track bigWig browser and a QC suite, all built on ggplot2's layered grammar so every figure stays a normal `ggplot` object. Beyond DNA methylation it supports RNA-modification mode, modkit text inputs, VCF variant highlighting, haplotype/strand splitting and a composable layer API. The heavy loops (MM/ML parsing, CIGAR mapping, interval packing, aggregation, bigWig decoding) run in a C backend linked against R with **no Rcpp and no external C dependencies beyond zlib**.

## Pipeline

```
read_mod_bam()         <- MM/ML BAM         dorado/guppy DNA mod calls
read_rna_bam()         <- RNA BAM           m6A / m5C / pseU ...
read_ct_bam()          <- WGBS/EM-seq BAM   C/T substitution calls
read_ag_bam()          <- A/G conv. BAM    6mA substitution calls
read_bedmethyl()       <- modkit pileup     per-position aggregates
read_modkit_extract()  <- modkit extract    per-read text calls
        |
        v   one shared per-call data.frame:
            read_id, chr, pos, strand, mod_name, probability, call
        |
        v   write_modcalls() / write_modpos()
            .modcalls / .modpos (bgzip + tabix):
            extract once, re-plot many times, no BAM needed
        |
        +-> plot_locus()           per-read locus plots: phasing, RNA mode, variants
        +-> run_segmeth()          interval aggregation: segplot / scatter / heatmap / DMR
        +-> write_wgmeth()         genome-wide bedMethyl + DSS tables
        +-> plot_bigwig()          multi-track browser: genes, BED, links, motifs
        +-> QC suite               composition + genomic composites
        +-> plot_metagene_genes()  gene-body metagene heatmaps
        +-> custom_mod_plot()      composable layer_*() / panel_*() API

side inputs: bigWig - GTF/GFF - BED - VCF - cytoband (tracks and annotation)
```

## Install

From GitHub (R >= 4.1, a C compiler and zlib; the C backend compiles on install):

```r
pak::pak("imjiaoyuan/ggMod@*release")                    # latest tagged release (recommended)
pak::pak("imjiaoyuan/ggMod")                             # latest source (main)
pak::pak("imjiaoyuan/ggMod@v0.1.3")                      # a specific release tag

remotes::install_github("imjiaoyuan/ggMod@*release")      # same, without pak
remotes::install_github("imjiaoyuan/ggMod")               # latest source (main)
remotes::install_github("imjiaoyuan/ggMod@v0.1.3")        # a specific release tag
```

From a source checkout (in a local clone, or with your own changes):

```sh
git clone https://github.com/imjiaoyuan/ggMod.git
cd ggMod
rm -f src/*.o src/*.so src/symbols.rds   # clear stale objects after C changes
R CMD INSTALL --clean .
```

Past releases stay installable from their tags (any name works in place of `v0.1.3`) or the archived tarballs on the [releases page](https://github.com/imjiaoyuan/ggMod/releases). BAM files need an index (`.bai`, or `.csi` for large genomes, `samtools index --csi in.bam`). GTF/GFF are auto-bgzipped and tabix-indexed on first use. The install bundles the Shiny web interface (`run_webui()`); install its optional
runtime dependencies with `install.packages(c("shiny", "DT"))`. For the curated
local dataset, use [the runnable repository walkthrough](docs/test-data.md).
The `sample.bam` and `genes.gtf.gz` quick-start paths below are user-data placeholders.

## Quick start

The example data below is at https://doi.org/10.5281/zenodo.24818781.

```r
library(ggMod)

# per-read 5mC locus plot from a dorado MM/ML BAM
bam <- "sample.bam"
md  <- read_mod_bam(bam, region = "chr17:31278000-31338000", mods = "5mC",
                    verbose = FALSE)
p   <- plot_locus(bam_files = bam, region = "chr17:31278000-31338000",
                  gtf_file = "genes.gtf.gz")
save_plot(p, "locus.pdf")
```

The same plot from the command line:

```sh
Rscript ggMod.R sample.bam chr17:31278000-31338000 --gtf genes.gtf.gz \
  --mods 5mC --smooth-func hanning --output locus.pdf
```

For modkit pileup input, `smooth_window_size` also counts sites and
`smooth_func` applies the selected kernel. Optional bp binning uses
`smooth_bin_size` (`--smooth-bin-size`, default 1). Pileup retains the file's
valid-coverage denominator; its implicit canonical calls and read-level
filters cannot be reconstructed from aggregated counts. See
[input semantics](docs/input-data.md#modkit-bedmethyl-pileup) before comparing
frequencies across BAM, extract and pileup inputs.

And the same plot from the bundled web interface:

```sh
Rscript -e 'ggMod::run_webui()'   # Shiny workbench, port 8790
```

## Use with AI agents

Two ways to drive ggMod from natural language.

Inside an R session, `ggmod_agent()` runs a minimal agent loop against an OpenAI-compatible endpoint: it reads the request, locates the input files, calls the allow-listed ggMod functions and saves the figures. Store the endpoint once with `ggmod_ai_setup()` (writes `~/.config/R/ggMod/ai.conf`, or use `GG_MOD_AI_*` environment variables), then ask:

```r
library(ggMod)
ggmod_ai_setup(api_key = "sk-...", base_url = "https://api.deepseek.com/v1",
               model = "deepseek-chat")
res <- ggmod_agent("plot 5mC at chr17:31278000-31338000 for the BAMs under test/human/ont_dorado")
res$artifacts
ggmod_agent("export the same figure as PDF", resume = res)
```

Endpoint setup, arguments, resuming a run and limits: [agent mode](docs/agent.md).

From an external client, ggMod ships an MCP server (`ggMod::run_mcp_server()`, 160 tools: 27 workflow tools, 128 full R API adapters, object composition/inspection and background job management), so Claude, Cursor and other agents can drive the full analysis chain. Let your agent do the setup: copy the prompt below, paste it into the agent, and it will check R, install ggMod, smoke-test the server and register it with your client.

````text
You are setting up the ggMod MCP server (Model Context Protocol) on this machine so AI agents can run nanopore modification analysis through ggMod. Work through the steps below yourself, in order, and do not ask the user questions you can answer by checking the system. Report a final summary of what you did, or the exact failure and how to fix it.

1. Check that `Rscript` exists and prints R >= 4.1: `Rscript --version` (or `R --version` if Rscript is not on PATH; if neither exists, stop and tell the user to install R from https://cloud.r-project.org first).
2. Check whether ggMod is already installed and current: `Rscript -e 'cat(as.character(packageVersion("ggMod")))'`. If this errors or the version is older than 0.1.6, install it from GitHub: `Rscript -e 'install.packages("remotes", repos = "https://cloud.r-project.org"); remotes::install_github("imjiaoyuan/ggMod")'`. A C compiler and zlib headers are required (the package compiles its C backend on install).
3. Smoke-test the MCP server by piping one newline-delimited JSON-RPC ping to `Rscript -e 'ggMod::run_mcp_server()'`: send `{"jsonrpc":"2.0","id":1,"method":"ping"}` followed by a newline. A working server answers with `{"jsonrpc":"2.0","id":1,"result":{}}` followed by a newline on stdout and logs `[ggmod-mcp ...]` lines on stderr only. Do not add Content-Length headers for standard MCP clients.
4. Decide which MCP client to configure (ask the user only if you genuinely cannot tell), then register the server:
   - Claude Code: `claude mcp add ggMod -- Rscript -e "ggMod::run_mcp_server()"`.
   - Claude Desktop: merge an entry into the config file (`~/Library/Application Support/Claude/claude_desktop_config.json` on macOS, `%APPDATA%\Claude\claude_desktop_config.json` on Windows) under `mcpServers`. Keep the file's existing JSON intact; add only the new key.
   - Cursor: edit `~/.cursor/mcp.json` the same way (project scope: `.cursor/mcp.json` in the repo).
5. In the config entry set `env.GG_MOD_MCP_ROOTS` to a colon-separated (semicolon on Windows) list of the directories holding the user's sequencing data and projects (the current working directory plus any data roots you saw while exploring). Example entry:

   ```json
   {
     "mcpServers": {
       "ggMod": {
         "command": "Rscript",
         "args": ["-e", "ggMod::run_mcp_server()"],
         "env": { "GG_MOD_MCP_ROOTS": "/home/user/projects:/home/user/data" }
       }
     }
   }
   ```

   Leave `GG_MOD_MCP_ROOTS` out only if the user explicitly wants unrestricted local paths. Without it every local path is allowed; with it, inputs and outputs must resolve inside the listed roots.
6. Verify registration: restart the client (or reconnect the MCP session), list tools and confirm at least `ggmod_capabilities`, `ggmod_find_inputs`, `ggmod_resolve_region`, `ggmod_plot_locus` are present. If the client shows the server as failed, re-run step 3 and check the config JSON parses.
7. Final report: state the ggMod version, the client you configured, the config file path you edited, the roots you allowed, and one suggested first call (`ggmod_inspect_inputs` on one of the user's BAM/bigWig files).

Raw sequencing files (BAM/bigWig contents) stay on this machine. The server returns bounded previews, derived tables, figures and artifact paths to the client, and its AI tools send result summaries and file metadata - never raw sequence data - to the configured AI endpoint. Note that your MCP client (and its model provider) sees the tool results it receives.
````

### Register the MCP server

For Claude Code there is also a one-liner that skips the prompt entirely:

```sh
claude mcp add ggMod -- Rscript -e "ggMod::run_mcp_server()"
```

Manual configuration, the tool list, the path policy (`GG_MOD_MCP_ROOTS`) and artifact conventions are documented in [`inst/mcp/README.md`](inst/mcp/README.md).

## How To Use

Read the docs under [`docs/`](docs/):

* [Getting started](docs/get-started.md): what ggMod is for, and a figure-first tour of every core use case
* [Curated local test data](docs/test-data.md): real paths, shared setup, example windows and interval analysis
* [MultiOmics browser](docs/multiomics.md): integrated signal/read plots and per-block settings
* [Data requirements](docs/data-requirements.md): input files needed for each mode
* [Input data and readers](docs/input-data.md): supported formats, the reader API, `.modcalls`/`.modpos` intermediates, classification, motifs, mod-space transforms
* [Aggregation and statistics](docs/analysis.md): segmeth, DMR testing, KS tests, per-read summaries, methylation entropy, region annotation and enrichment
* [Locus plots](docs/locus-plots.md): `plot_locus()` in depth, every panel, phasing, RNA mode, the full parameter reference
* [bigWig browser](docs/bigwig-browser.md): `plot_bigwig()` tracks, heatmaps, BED/link/motif panels, ideogram axis, the full parameter reference
* [Other plots](docs/other-plots.md): interval analyses, QC composites, metagene, the composable layer API
* [Agent mode](docs/agent.md): `ggmod_agent()` — natural-language requests inside an R session, endpoint setup, resuming a run
* [Output formats and plot semantics](docs/formats-semantics.md): file formats, classification rules, performance notes
* [Modification types](docs/modifications.md): the mod registry, name spelling, dual-threshold classification, the "marks" counter
* [Function reference](docs/reference/README.md): every exported function, parameter/default, result, caveat and example
* [Source module reference](docs/reference/modules.md): all R modules, internal signatures and dependencies; [native backend](docs/reference/native.md)
* [CLI reference](docs/cli-reference.md): all 10 CLI modes, flag tables and defaults

Function-level help lives in R: `?plot_locus`, `?plot_bigwig`, `?run_segmeth`.
