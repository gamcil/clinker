# Experimental figure runner

This prototype edits an existing `.clinker` project through the local web app in a headless Chromium browser. Build the app with `web/build.sh` and install Playwright's Chromium (`cd web && npx playwright install chromium`) first.

```sh
node web/scripts/figure-runner.mjs input.clinker request.json output-directory
```

For example, `request.json` can contain:

```json
{
  "find": "synthase",
  "operations": [
    {"type": "anchor_gene", "gene_id": "gene-123", "flip_mismatched_loci": false},
    {"type": "trim_loci", "locus_ids": ["locus-1"]},
    {"type": "rename_region", "cluster_id": "cluster-4", "name": "New name"}
  ],
  "focus": {"clusters": ["cluster-4"]}
}
```

All fields are optional. Search returns matching genes with their IDs, loci and regions on standard output, with at most 100 results and a total count. Use those IDs for subsequent edits. Operations run in order; the runner creates `preview.png`, `figure.svg`, and `figure.clinker` in the output directory, replacing files of those names. The preview is a screenshot of the current app viewport; the SVG contains the figure. Each invocation opens a project anew, so use the output project as the input for the next edit.

This is an initial local prototype, not an MCP server. It does not yet run an analysis from raw input files or provide a persistent interactive session. Large figures can produce large SVG files.
