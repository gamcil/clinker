# Clinker MCP (draft)

A local MCP server for analysing annotated gene clusters and editing Clinker figures in a persistent headless browser. It includes the prebuilt Clinker web app, WebAssembly and Clustermap assets; users do not need the Clinker source tree or Rust.

Requires Node.js 24 or later and a Playwright-compatible Chromium. After installing the package, install the browser once:

```sh
npx --yes --package @gamcil/clinker-mcp@0.1.0 clinker-mcp install-browser
```

Add the server to a local MCP client; for example, in Codex `config.toml`:

```toml
[mcp_servers.clinker]
command = "npx"
args = ["--yes", "--package", "@gamcil/clinker-mcp@0.1.0", "clinker-mcp"]
```

The package name and version describe the intended release; this draft is not yet published. Clients must be able to run local stdio servers. Chromium installation may require additional system libraries on Linux; see Playwright's browser installation documentation. Do not write logs to standard output, which carries the MCP protocol.

Chromium is installed once into Playwright's browser cache and reused.

Use `start_figure` with local GenBank/GFF3+FASTA files or a `.clinker` project; `inspect_figure` to find IDs; `edit_figure` and `show_similarity_tree` to edit; `preview_figure` to see the result; and `save_figure` to produce `figure.clinker` and `figure.svg`. `figure_help` supplies the operation guide and matching Clustermap schemas. A server process maintains one figure until `end_figure` or client shutdown. Separate edits are not atomic; save before ending. Save and preview overwrite the named output files.

Paths are resolved relative to the MCP server process; use absolute paths. The process has the local user's file permissions. If interrupted, reopen the last saved project in a new session; unsaved work and undo history cannot be recovered. Large exports can use substantial memory. This is not a connection to the hosted app or a user's existing browser tab.

## Development and packaging

From the repository root, build the web app and install MCP dependencies:

```sh
sh web/build.sh
npm --prefix mcp ci
npm --prefix mcp test
npm --prefix mcp run package
cd mcp/.build/package && npm pack
```

The package builder copies the verified web build and matching Clustermap guides.
Before publishing, install the tarball in an empty directory and run the MCP
test against it:

```sh
npm install --prefix /path/to/test /absolute/path/to/package.tgz
CLINKER_MCP_ENTRY=/path/to/test/node_modules/@gamcil/clinker-mcp/scripts/cli.mjs \
  CLINKER_MCP_CWD=/tmp node --test mcp/tests/figure-mcp.test.mjs
```

Run the test from the repository root with Chromium installed. CI runs this
installed-package check as well as the source tests.
