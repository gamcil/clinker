# Draft local MCP server

This experimental stdio MCP server wraps the same persistent headless browser as the Clinker figure skill. It runs locally; GitHub Pages does not host or connect to it. Each MCP server process owns at most one figure session. Requests are serialized, so edits and previews see the same figure and undo history. Separate MCP calls are not atomic; `patch` can apply a supported atomic batch.

Install and build as described in [the skill setup](../../skills/clinker-figure/README.md), then configure an MCP client to launch:

```json
{
  "mcpServers": {
    "clinker": {
      "command": "node",
      "args": ["/absolute/path/to/clinker/web/mcp/figure-mcp.mjs"]
    }
  }
}
```

The configuration syntax varies by client. The server reads and writes local files with the permissions of the process that launches it; only connect clients you trust. Paths are resolved relative to that process's working directory, so use absolute paths. The installed checkout and its `web/node_modules`, `web/dist` and Playwright browser must remain available. It is a draft, not a hosted service or a live connection to an existing browser tab.

Tools:

- `figure_help`: read the session operation guide or bundled Clustermap schemas (`session`, `clustermap`, `tree`, `domains`, `features`, `annotations`) directly through MCP. Consult the session guide for edit parameters and the other topics for configuration and patch schemas.
- `start_figure`: provide either `files` (annotation paths) or `project` (a `.clinker` file). Analysis uses the app defaults.
- `inspect_figure`: search regions, loci, genes, groups, domains, links, tree nodes and settings. Use IDs from these results in edits. Link searches require a link ID, gene ID, or pair of cluster IDs.
- `edit_figure`: pass a `type` and a `parameters` object. For example, `{"type":"rename_group","parameters":{"group_id":"group-0","name":"PKS"}}`. For supported types and their parameters see [the session guide](figure-session.md); `patch` exposes the bundled Clustermap patch API.
- `show_similarity_tree`: show the calculated dendrogram.
- `preview_figure`: write a PNG and return its image content to the client. Some clients may not display image tool results. The specified path is overwritten.
- `save_figure`: write `figure.clinker` and `figure.svg` into a directory, overwriting existing files with those names. Save before ending.
- `end_figure`: close the current browser session. Unsaved edits and undo history are lost. A new figure can then be started in the same MCP process.

The process runs until its client disconnects. If it stops unexpectedly, start a new session from the last saved project; unsaved changes and undo history cannot be recovered. A PNG preview is scaled to fit by default and is not a substitute for the SVG export. For very large figures PNG and SVG export may use substantial memory.

To exercise the MCP integration, including analysis, editing, preview, save and reopening:

```sh
cd web && node --test tests/browser/figure-mcp.test.mjs
```
