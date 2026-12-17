# ggMod MCP setup prompt

Copy the fenced prompt below, hand it to your AI agent (Claude Code, Cursor, a Claude Desktop session with file access, ...) and let it install, verify and register the ggMod MCP server for you. The same prompt also lives on the GitHub README with a one-click copy button.

The agent-facing instructions are kept verbatim in this file so the GitHub page and the installed package never drift apart. Edit both places together.

---

You are setting up the ggMod MCP server (Model Context Protocol) on this machine so AI agents can run nanopore modification analysis through ggMod. Work through the steps below yourself, in order, and do not ask the user questions you can answer by checking the system. Report a final summary of what you did, or the exact failure and how to fix it.

1. Check that `Rscript` exists and prints R >= 4.1: `Rscript --version` (or `R --version` if Rscript is not on PATH; if neither exists, stop and tell the user to install R from https://cloud.r-project.org first).
2. Check whether ggMod is already installed and current: `Rscript -e 'cat(as.character(packageVersion("ggMod")))'`. If this errors or the version is older than 0.1.5, install it from GitHub: `Rscript -e 'install.packages("remotes", repos = "https://cloud.r-project.org"); remotes::install_github("imjiaoyuan/ggMod")'`. A C compiler and zlib headers are required (the package compiles its C backend on install).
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
