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
