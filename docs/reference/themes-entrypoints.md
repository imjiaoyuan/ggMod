# Themes, export and application entry points


Generated from source signatures and R help, with curated examples/caveats.
Run examples from the repository root after `source("docs/reference-data.R")`.
That setup reads a bounded local BAM window, creates interval/cache inputs under
`output/docs/reference/`, and defines the variables used below.
Example labels describe prerequisites, not a claim that optional services were tested.

## ggMod_cli

Run the ggMod CLI

Source: [R/cli.R](../../R/cli.R#L3081) · R help: `?ggMod_cli` · [Rd source](../../man/ggMod_cli.Rd)

```r
ggMod_cli(args = commandArgs(trailingOnly = TRUE))
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `args` | `commandArgs(trailingOnly = TRUE)` | Character vector of CLI arguments (default: commandArgs(TRUE)) |

### Return value

Invisibly returns NULL. Output is written to files.

### Use and limits

Programmatic CLI dispatcher. Use args as CLI tokens; direct library calls are clearer when building an R analysis script.

### Example (synthetic)

```r
ggMod_cli(c("--help"))
```

## ggmod_agent

Fills the gap between `plan_analysis` (which only writes a script) and the MCP server
(which needs an external client): one call sends the request to an OpenAI-compatible chat
endpoint and lets the model operate ggMod through four meta tools - `ggmod_catalog`,
`ggmod_help`, `ggmod_call` and `ggmod_find`. Schemas are loaded on demand, so only the
functions actually used enter the context; every execution goes through the same
allow-list, argument validation, object-handle and artifact code the MCP server uses.
There is no generic file read/write tool: the model sees input paths, types and sizes
only, and writes only through ggMod functions into `output_dir`.

Source: [R/agent.R](../../R/agent.R#L409) · R help: `?ggmod_agent` · [Rd source](../../man/ggmod_agent.Rd)

```r
ggmod_agent(
  goal,
  files = NULL,
  output_dir = NULL,
  api_key = NULL,
  base_url = NULL,
  model = NULL,
  max_steps = 15L,
  max_tokens = 4096L,
  timeout_sec = 180,
  verbose = TRUE,
  resume = NULL
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `goal` | `required` | Natural-language request, e.g. `"plot 5mC at chr17:31278000-31338000 for the three BAMs under test/human/ont_dorado"`. |
| `files` | `NULL` | Optional character vector of input paths to place in the prompt inventory. `NULL` (default) scans the working directory (3 levels deep, up to 30 files) with the same discovery rules the MCP tools use. |
| `output_dir` | `NULL` | Directory for plots, tables and text artifacts (`NULL` creates `output/agent/<timestamp>-<pid>`). |
| `api_key` | `NULL` | Overrides; environment/config fill the rest. |
| `base_url` | `NULL` | Overrides; environment/config fill the rest. |
| `model` | `NULL` | Overrides; environment/config fill the rest. |
| `max_steps` | `15L` | Maximum model turns (each may carry several tool calls). |
| `max_tokens` | `4096L` | Completion token cap per turn. |
| `timeout_sec` | `180` | Per-request timeout. |
| `verbose` | `TRUE` | Print one line per step. |
| `resume` | `NULL` | A previous `ggMod_agent_result` to continue from: its chat history, output directory, object handles, transcript and artifacts are kept, `goal` is appended as the next user message. Handles live for the current R process, so resuming in a fresh session can revisit the saved artifacts but not the in-memory objects. |

### Return value

A `ggMod_agent_result` list with `answer` (final model text), `artifacts` (saved
plot/table/text paths), `transcript` (per tool call: name, arguments, result text,
artifacts), `output_dir`, `messages` (full chat history), `steps`, `usage` and `ok`.

### Use and limits

Runs an OpenAI-compatible tool loop over four meta tools (catalog, help, call, find) that execute allow-listed ggMod functions through the MCP API path. Needs credentials via ggmod_ai_setup() or GG_MOD_AI_* env vars; plots/tables land in output_dir, and plot calls run headless (no blank graphics device). Only the endpoint, API key and paths leave the machine. Pass a previous result as resume = to continue the conversation with its context, object handles and artifacts (handles live for the current R process).

Additional R help details:

Endpoint and key resolve through `ai_config` (explicit arguments > `GG_MOD_AI_*`
environment variables > the file written by `ggmod_ai_setup`). Only the OpenAI-compatible
protocol is supported (OpenAI, DeepSeek, OpenRouter, vLLM, Ollama, ...), which is also
why the provider defaults to `"openai"` here.

Direct checks in this function (literal message parts; values may be appended):

- Error: goal is required: describe what to plot or analyse in one sentence
- Error: resume must be a ggMod_agent_result from an earlier ggmod_agent() call
- Error: ggmod_agent() needs an OpenAI-compatible endpoint: set provider "openai" ... (ggmod_ai_setup(..., provider = "openai"))
- Error: output_dir cannot change when resuming (handles belong to the ... previous output_dir): omit it or pass resume$output_dir

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (network)

```r
res <- ggmod_agent("plot 5mC at chr17:31278000-31338000 for the BAMs under test/human/ont_dorado", max_steps = 6)
```

## ggmod_ai_setup

Writes `provider` / `api_key` / `base_url` / `model` to `GG_MOD_AI_CONFIG` (default
`tools::R_user_dir("ggMod", "config")/ai.conf`, permissions 0600), which `ai_config()`
reads as the lowest-priority source - so every AI entry point (`ggmod_agent`,
`ai_complete`, `interpret_enrichment`, `plan_analysis`) picks the values up without
arguments or environment variables. Explicit arguments and environment variables still
win. Calling it again replaces the file.

Source: [R/calc-interpret.R](../../R/calc-interpret.R#L128) · R help: `?ggmod_ai_setup` · [Rd source](../../man/ggmod_ai_setup.Rd)

```r
ggmod_ai_setup(
  api_key,
  base_url = NULL,
  model = NULL,
  provider = "openai",
  path = ai_config_file()
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `api_key` | `required` | API key (required, non-empty). |
| `base_url` | `NULL` | OpenAI-compatible endpoint, e.g. `"https://api.deepseek.com/v1"`; `NULL` keeps the provider default. |
| `model` | `NULL` | Model name, e.g. `"deepseek-chat"`; required for a custom `base_url`. |
| `provider` | `"openai"` | `"openai"` (default; any OpenAI-compatible endpoint) or `"anthropic"`. |
| `path` | `ai_config_file()` | Config-file location; defaults to the user config path. |

### Return value

The config-file path, invisibly.

### Use and limits

Writes provider/api_key/base_url/model to the user-level ai.conf (chmod 0600) that ai_config() reads as its lowest-priority source. Explicit arguments and GG_MOD_AI_* environment variables still win. Replaces the file on each call.

Direct checks in this function (literal message parts; values may be appended):

- Error: api_key must be a non-empty string
- Error: provider must be "openai" or "anthropic"
- Error: cannot create config directory:

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (local)

```r
ggmod_ai_setup(api_key = "sk-...", base_url = "https://api.deepseek.com/v1", model = "deepseek-chat", path = tempfile(fileext = ".conf"))
```

## run_mcp_server

Starts a Model Context Protocol server speaking JSON-RPC 2.0 with newline-delimited
messages on stdin/stdout, exposing a curated allow-list of ggMod analysis tools (input
inspection, analysis planning, plotting, summarisation, annotation and enrichment).
Diagnostics go to stderr; the protocol stream on stdout stays clean. The server stops
outstanding background workers and exits at EOF. Signals use R's normal
interrupt/termination behavior. Legacy Content-Length framing is detected from the first
request and responses use the same transport for the lifetime of the connection.

Source: [R/mcp-protocol.R](../../R/mcp-protocol.R#L300) · R help: `?run_mcp_server` · [Rd source](../../man/run_mcp_server.Rd)

```r
run_mcp_server(...)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `...` | `forwarded arguments` | Reserved for future options; currently ignored |

### Return value

Called for its side effect; returns invisibly on EOF

### Use and limits

Reads JSON-RPC stdio until EOF. Run in a dedicated Rscript process; arbitrary R code evaluation is not an MCP operation.

Additional R help details:

Configuration via environment variables:

        • `GG_MOD_MCP_ROOTS` optional colon-separated allow-list of directory roots; when
          set, every input and output path must resolve inside one of them

        • `GG_MOD_MCP_API_TOOLS` trim the flat `ggmod_api_*` tool layer for clients that
          only need the curated tools: `none` drops every api tool, otherwise a
          comma-separated name allow-list exposes just those; unset or `all` keeps the
          full reviewed list

        • `GG_MOD_MCP_ARTIFACT_DIR` override the default `output/mcp/<timestamp>-<pid>`
          artifact session directory

        • `GG_MOD_ANNOTATION_DIR` annotation cache location; must be inside an allowed
          root for annotation installation/removal when roots are set

Workflow tools are complemented by `ggmod_api_<function>` tools using public R argument
names, including data readers, statistics, plots, layers, panels and themes. Complex
values use server-created object handles or inline JSON tables/matrices, never R
expressions. `ggmod_capabilities` reports the coverage map and limits. `ggmod_compose`
combines plot/layer/theme handles and `ggmod_object_info` selects list members or
releases handles.

With optional `processx`, `ggmod_submit_job`, `ggmod_job_status` and `ggmod_cancel_job`
run analyses in isolated workers while the server remains responsive. Polling enforces
worker wall-clock deadlines. Synchronous R time limits cannot interrupt all native
operations. Artifacts are retained; object handles and job IDs last only for the running
server session.

The server only executes the registered ggMod tools - it never evaluates arbitrary R code
or function names from the client.

Direct checks in this function (literal message parts; values may be appended):

- Error: run_mcp_server() needs the 'jsonlite' package

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (interactive)

```r
run_mcp_server()
```

## run_webui

Starts the Shiny app bundled inside the installed package, so no source checkout or file
paths are needed: after installing ggMod just call `run_webui()`. The app drives the
installed ggMod library in-process (reinstall the package before testing R changes
against it).

Source: [R/cli.R](../../R/cli.R#L3211) · R help: `?run_webui` · [Rd source](../../man/run_webui.Rd)

```r
run_webui(host = NULL, port = NULL, launch.browser = NULL)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `host` | `NULL` | Bind address. Defaults to `GG_MOD_WEBUI_HOST` or `127.0.0.1`. |
| `port` | `NULL` | First port to try; when already taken the next free port is used. Defaults to `GG_MOD_WEBUI_PORT` or 8790. |
| `launch.browser` | `NULL` | Whether to open a browser automatically. `NULL` (default) opens one in interactive sessions with a browser configured (RStudio qualifies); headless sessions stay quiet. |

### Return value

Called for its side effect; blocks the R session until the app is stopped.

### Use and limits

Requires shiny/DT. Starts a long-running app using the installed package and launch directory; stop it explicitly after interactive use.

Direct checks in this function (literal message parts; values may be appended):

- Error: run_webui() needs the 'shiny' package: install.packages("shiny")
- Error: the web interface needs the 'DT' package: install.packages("DT")
- Error: webui/ is missing from the installed ggMod; reinstall the package

Checks performed by called readers/helpers may produce additional diagnostics.

### Example (interactive)

```r
run_webui(launch.browser = FALSE)
```

## save_plot

Save a ggplot object using its width/height attributes

Source: [R/cli.R](../../R/cli.R#L279) · R help: `?save_plot` · [Rd source](../../man/save_plot.Rd)

```r
save_plot(plot, output, ...)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `plot` | `required` | A ggplot object with optional `width` and `height` attributes. |
| `output` | `required` | Output file path. |
| `...` | `forwarded arguments` | Additional arguments passed to `ggplot2::ggsave()`. |

### Return value

Invisibly returns the output path.

### Use and limits

Creates parent directories as needed and saves via the plot's supported device/dimensions. Returns the path invisibly; width/height/dpi can be passed through ....

### Example (local)

```r
save_plot(plot_mod_frequency(md), file.path(ref_output, "frequency.pdf"))
```

## theme_chrom

A single theme entry-point that covers all three ggMod plot contexts: `"nanopre"`
(general-purpose), `"track"` (track-level, no y-axis), and `"chrom"` (chromosome-level,
angled x-axis labels).

Source: [R/pl-themes.R](../../R/pl-themes.R#L113) · R help: `?theme_chrom` · [Rd source](../../man/theme_ggmod.Rd)

```r
theme_chrom(base_size = 11, base_family = "")
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `base_size` | `11` | Base font size (default 11 in theme_ggmod; standalone wrappers default to 12 for nanopre, 10 for track and 11 for chrom). |
| `base_family` | `""` | Base font family (default: `""`). |

### Return value

A ggplot2 theme object.

### Use and limits

Returns a ggplot theme, not a complete figure. Standalone theme wrappers have their own defaults; high-level figure themes/layouts can override elements.

### Example (synthetic)

```r
base_plot + theme_chrom()
```

## theme_ggmod

A single theme entry-point that covers all three ggMod plot contexts: `"nanopre"`
(general-purpose), `"track"` (track-level, no y-axis), and `"chrom"` (chromosome-level,
angled x-axis labels).

Source: [R/pl-themes.R](../../R/pl-themes.R#L19) · R help: `?theme_ggmod` · [Rd source](../../man/theme_ggmod.Rd)

```r
theme_ggmod(
  type = c("nanopre", "track", "chrom"),
  base_size = 11,
  base_family = "",
  grid = TRUE,
  base_color = "#374151",
  ...
)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `type` | `c("nanopre", "track", "chrom")` | Character: `"nanopre"` (default), `"track"`, or `"chrom"`. |
| `base_size` | `11` | Base font size (default 11 in theme_ggmod; standalone wrappers default to 12 for nanopre, 10 for track and 11 for chrom). |
| `base_family` | `""` | Base font family (default: `""`). |
| `grid` | `TRUE` | Logical; show panel grid lines? (default: `TRUE`). |
| `base_color` | `"#374151"` | Primary text/line colour applied to axis text, axis lines, and strip text (default: `"#374151"`). |
| `...` | `forwarded arguments` | Additional theme elements passed to `ggplot2::theme()`. |

### Return value

A ggplot2 theme object.

### Use and limits

Returns a ggplot theme, not a complete figure. Standalone theme wrappers have their own defaults; high-level figure themes/layouts can override elements.

### Example (synthetic)

```r
base_plot + theme_ggmod()
```

## theme_nanopre

A single theme entry-point that covers all three ggMod plot contexts: `"nanopre"`
(general-purpose), `"track"` (track-level, no y-axis), and `"chrom"` (chromosome-level,
angled x-axis labels).

Source: [R/pl-themes.R](../../R/pl-themes.R#L99) · R help: `?theme_nanopre` · [Rd source](../../man/theme_ggmod.Rd)

```r
theme_nanopre(base_size = 12, base_family = "", grid = TRUE)
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `base_size` | `12` | Base font size (default 11 in theme_ggmod; standalone wrappers default to 12 for nanopre, 10 for track and 11 for chrom). |
| `base_family` | `""` | Base font family (default: `""`). |
| `grid` | `TRUE` | Logical; show panel grid lines? (default: `TRUE`). |

### Return value

A ggplot2 theme object.

### Use and limits

Returns a ggplot theme, not a complete figure. Standalone theme wrappers have their own defaults; high-level figure themes/layouts can override elements.

### Example (synthetic)

```r
base_plot + theme_nanopre()
```

## theme_track

A single theme entry-point that covers all three ggMod plot contexts: `"nanopre"`
(general-purpose), `"track"` (track-level, no y-axis), and `"chrom"` (chromosome-level,
angled x-axis labels).

Source: [R/pl-themes.R](../../R/pl-themes.R#L106) · R help: `?theme_track` · [Rd source](../../man/theme_ggmod.Rd)

```r
theme_track(base_size = 10, base_family = "")
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `base_size` | `10` | Base font size (default 11 in theme_ggmod; standalone wrappers default to 12 for nanopre, 10 for track and 11 for chrom). |
| `base_family` | `""` | Base font family (default: `""`). |

### Return value

A ggplot2 theme object.

### Use and limits

Returns a ggplot theme, not a complete figure. Standalone theme wrappers have their own defaults; high-level figure themes/layouts can override elements.

### Example (synthetic)

```r
base_plot + theme_track()
```
