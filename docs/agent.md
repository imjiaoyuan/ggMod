# Agent mode

`ggmod_agent()` turns one natural-language request plus local file paths into
ggMod calls inside the current R session: the model reads the request, looks up
which ggMod functions fit, runs them with validated arguments, and every figure
is saved to an output directory you can open. It is the in-session counterpart
of the [MCP server](../inst/mcp/README.md) (no client to configure) and the
executing counterpart of `plan_analysis()` (which only writes a script).

## Who this is for

- You work in an R session and want a figure or a table without remembering
  argument names: `ggmod_agent("plot 5mC at the walkthrough window for the ONT
  barcodes under test/human/ont_dorado")`.
- You already have a figure from a previous run and want a small change:
  `ggmod_agent("export the same figure as PDF", resume = res)`.
- You have an OpenAI-compatible endpoint and key, but do not want to install or
  register an MCP client.

Pick the entry point by what you already have:

| Entry point | Needs | Gives you |
|---|---|---|
| `ggmod_agent()` | R session + API key | executed calls, saved plots, resumable conversation |
| `run_mcp_server()` | an MCP client (Claude Desktop, Claude Code, Cursor) | the same API surface as MCP tools |
| `plan_analysis()` | API key (or `ai = FALSE` for offline) | a reviewed plan and a runnable script, nothing executed |
| `interpret_enrichment()` | API key | markdown interpretation of finished tables |

## Set up the endpoint

Store the key, endpoint and model once:

```r
library(ggMod)
ggmod_ai_setup(api_key = "sk-...", base_url = "https://api.deepseek.com/v1",
               model = "deepseek-chat")
```

`ggmod_ai_setup()` writes `provider`, `api_key`, `base_url` and `model` to
`~/.config/R/ggMod/ai.conf` (`tools::R_user_dir("ggMod", "config")/ai.conf`;
`GG_MOD_AI_CONFIG` overrides the path) with permissions 0600. Calling it again
replaces the file. The same file is read by every AI entry point
(`interpret_enrichment()`, `plan_analysis()`, `ai_complete()`), so this is the
only setup step.

Resolution order for all AI functions: explicit function argument >
environment variable (`GG_MOD_AI_API_KEY`, `GG_MOD_AI_BASE_URL`,
`GG_MOD_AI_MODEL`, `GG_MOD_AI_PROVIDER`) > `ai.conf` > default. The variables
still work exactly as described in
[configuring the AI endpoint](analysis.md#configuring-the-ai-endpoint).

`ggmod_agent()` speaks the OpenAI-compatible `/chat/completions` protocol only,
and resolves the provider to `"openai"` unless you or the environment say
otherwise. Any service with that protocol works — set the prefix before
`/chat/completions` as `base_url` and the provider's model name as `model`:

| Service | `base_url` | `model` example |
|---|---|---|
| DeepSeek | `https://api.deepseek.com/v1` | `deepseek-chat`, `deepseek-flash` |
| OpenAI | `https://api.openai.com/v1` | `gpt-4o` |
| OpenRouter | `https://openrouter.ai/api/v1` | `anthropic/claude-sonnet-4.5` |
| vLLM / Ollama (local) | `http://localhost:8000/v1` / `http://localhost:11434/v1` | the served model name |

A custom `base_url` has no safe default model, so `model` is required with it.
If the resolved provider is `"anthropic"`, `ggmod_agent()` stops and asks for
the OpenAI-compatible provider.

## Your first request

Run from the repository root on the curated local data:

```r
res <- ggmod_agent("plot 5mC at chr17:31278000-31338000 for the three barcodes under test/human/ont_dorado")
res$artifacts
```

`verbose = TRUE` (default) prints one line per step, so you can watch what the
model does:

```text
[ggmod_agent] step 1: model: I'll check which ggMod functions ...
[ggmod_agent] step 1: ggmod_catalog -> catalog (53 functions)
[ggmod_agent] step 2: ggmod_help -> help for read_mod_bam, plot_locus
[ggmod_agent] step 2: ggmod_call -> table: read_mod_bam completed; object handle: obj-...
...
[ggmod_agent] step 6: model: The figure is saved at ...
```

Requests are plain language; the model answers in the language you wrote in.
Paths can appear in the request text, or be left implicit: when `files = NULL`
the working directory is scanned (3 levels deep, up to 30 discovered inputs,
skipping hidden entries and directory symlinks) and the resulting list of
`type  path  (size)` lines is placed in the prompt. Pass `files = c(...)` when
you want to point at a specific set instead.

### What happens behind the request

The model never receives all of ggMod. It gets four fixed meta tools and loads
function signatures only for the functions it actually uses:

| Meta tool | Purpose |
|---|---|
| `ggmod_catalog` | lists the allow-listed ggMod functions by role (read, plot, stats, qc, annotate, enrich, interpret, io, cache, aggregate) |
| `ggmod_help` | prints the exact argument list (names, defaults, descriptions) of the functions it is about to call |
| `ggmod_call` | executes one allow-listed function with a JSON argument object |
| `ggmod_find` | searches a directory for input files; returns paths, types and sizes only |

`ggmod_call` runs the same code path as the MCP server's `ggmod_api_*` tools:
allow-list check, schema validation against the real function formals, path
checks, object handles and artifact saving. Large objects returned by one call
(for example the per-call table from `read_mod_bam()`) stay in R under a handle
id such as `obj-3f2a...`; the model passes `{"$handle": "obj-3f2a..."}` to a
later call instead of re-reading the file. Error messages (unknown function,
unknown argument, missing file, invalid region) are returned to the model as
text so it can correct the arguments itself.

### Read the result

`ggmod_agent()` returns a `ggMod_agent_result`, and `print()` gives a summary:

```r
res
# ggMod agent result
# goal:  plot 5mC at chr17:31278000-31338000 for the three barcodes under test/human/ont_dorado
# model: deepseek-flash | steps: 6 | ok: TRUE | output: .../output/agent/20260101-120000-4821
# artifacts:
#   [png] .../output/agent/20260101-120000-4821/plot_locus-02.png
# answer:
#   ...
```

| Field | Contents |
|---|---|
| `answer` | final model message |
| `artifacts` | saved files: plot PNGs, table TSVs, text/markdown extracts (`path`, `mediaType`, `label`, `sizeBytes`) |
| `transcript` | one entry per tool call: `step`, `tool`, `arguments`, `ok`, `text`, `artifacts` |
| `steps`, `ok` | model turns used, and whether a final answer was reached within `max_steps` |
| `output_dir` | directory holding all artifacts (`output/agent/<timestamp>-<pid>` by default) |
| `messages` | the full chat history sent to the endpoint |
| `usage`, `model`, `provider` | token usage per turn and the resolved endpoint |

Plots are saved as PNG automatically when a plotting function returns a ggplot.
For another format, ask the agent to export it (it calls `save_plot()` on the
plot handle it already holds) or save a ggplot object you built yourself with
`save_plot(p, "figure.pdf")`.

## Adjust a figure you already got

Pass the previous result as `resume =` to continue the same conversation with
its history, output directory, object handles, transcript and artifact list:

```r
res2 <- ggmod_agent("export the same figure as PDF", resume = res)
res2$artifacts     # the earlier PNG plus the new PDF
```

The model keeps the earlier ggplot handle, so it calls
`save_plot(plot = {"$handle": "..."}, output = ".../x.pdf")` instead of
re-reading the BAM. The same works for follow-up changes — add a highlight,
switch to 5hmC, add a motif track, mark a gene, or ask for a table from the
same parsed data.

Object handles live in the current R process. After restarting R, `resume =`
still carries the conversation, artifacts and `output_dir`, but old handles are
gone; the model will re-run the call that created the object (it can see the
original arguments in the history). Keep the `output_dir` the same when
resuming (leave the argument out, or pass `res$output_dir`).

## Arguments

| Argument | Default | Meaning |
|---|---|---|
| `goal` | *(required)* | natural-language request |
| `files` | `NULL` | input paths for the prompt inventory; `NULL` scans the working directory (3 levels, up to 30 files) |
| `output_dir` | `NULL` | artifact directory; `NULL` uses `output/agent/<timestamp>-<pid>` |
| `api_key`, `base_url`, `model` | `NULL` | overrides; environment variables and `ai.conf` fill the rest |
| `max_steps` | `15L` | model turns (each turn may carry several tool calls) |
| `max_tokens` | `4096L` | completion token cap per turn |
| `timeout_sec` | `180` | per-request timeout |
| `verbose` | `TRUE` | print one line per step |
| `resume` | `NULL` | an earlier `ggMod_agent_result` to continue from |

The agent and its meta tools are entry points, not MCP tools; the full R
signature is on the [reference card](reference/themes-entrypoints.md#ggmod_agent).

## Limits and safety

- **Fixed tool surface.** The model can only call the four meta tools, and
  `ggmod_call` only dispatches to the allow-listed ggMod functions. There is no
  R expression evaluation, no arbitrary function name and no generic
  read-file/write-file tool: file contents are read by ggMod readers, never
  returned as raw text, and outputs are written by ggMod functions into
  `output_dir`.
- **Paths are checked.** Input paths must exist and pass the same character and
  root policy as the MCP server; if `GG_MOD_MCP_ROOTS` is set in the
  environment, inputs and outputs must resolve inside those roots. `ggmod_find`
  returns names, types and sizes only.
- **What leaves the machine.** The goal text, file paths/types/sizes and tool
  results (table previews, plot paths, saved-object summaries) are sent to the
  configured endpoint. Raw BAM, bigWig or bedMethyl contents are never uploaded,
  and the API key is never echoed back.
- **Headless plots.** Plotting calls run on a null PDF device when no graphics
  device is open, so the run does not pop up an empty `R Graphics` window.
  Calling `plot_locus()` etc. directly in the console still opens R's default
  device (the plotting functions measure text widths there).
- **Bounded and single-threaded.** One conversation, at most `max_steps` turns.
  If the cap is reached, `ok` is `FALSE`; raise `max_steps` and resume from that
  result. There is no CLI mode or web interface for the agent.

## Troubleshooting

| Symptom | Cause and fix |
|---|---|
| `no AI API key found` | no key resolved; run `ggmod_ai_setup(...)` or set `GG_MOD_AI_API_KEY` |
| `ggmod_agent() needs an OpenAI-compatible endpoint` | `provider` resolved to `"anthropic"`; set `provider = "openai"` in `ggmod_ai_setup()` or `GG_MOD_AI_PROVIDER=openai` |
| HTTP 401/403 | wrong key, or `base_url` and key belong to different services |
| HTTP 404 | wrong model name or `base_url` (check the hint in the error, and that `base_url` omits `/chat/completions`) |
| `output_dir cannot change when resuming` | omit `output_dir` when passing `resume =` |
| a handle fails with "belongs to another session" | the run used a different `output_dir`; resume the result that owns the handle |
| the model stops after listing arguments | `max_steps` too low for the chain; raise it and resume |
