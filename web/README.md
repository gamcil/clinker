# Browser app

Static GenBank and GFF3/FASTA comparison using the shared Rust core through
WASM and Web Workers. Input files stay in the browser. Clustermap supplies the
renderer and editor; no backend service is required.

## Build and preview

Requires Node/npm, rustup and wasm-pack. From the repository root:

```sh
rustup target add wasm32-unknown-unknown
cargo install wasm-pack --locked
sh web/build.sh
python3 -m http.server --directory web/dist
```

Open the reported HTTP URL. `build.sh` installs pinned npm dependencies and
uses rustup's toolchain. Build output is replaced on each run.

```sh
sh web/package.sh /tmp/clinker-web
```

This exports the built application for hosting. See [deployment](DEPLOYMENT.md)
and [features and data imports](../docs/features.md).

## Tests

```sh
npm --prefix web test
npm --prefix web run test:wasm
cd web
npx playwright install chromium
npm run test:browser
```

WASM and browser tests require a completed build. Set `CLINKER_TEST_BROWSER` to
`firefox` or `webkit` to use another installed engine. CI runs Chromium on normal
pushes and all three engines for manual runs and release tags.

## Sources and assets

- `src/app.js`: browser entry, operation orchestration and control availability.
- `src/run-inputs.mjs`: file selection, inspection, trimming and analysis settings.
- `src/analysis.mjs`: parsing and post-processing worker messages.
- `src/local.js`: native viewer entry; uses the CLI's project/similarity endpoints.
- `src/viewer/`: shared figure lifecycle, controls, project validation and tree helpers.
- `src/tree-*.mjs`, `src/annotation-import.mjs`: import and matching workflows.
- `scripts/`: build assembly, packaging and the shared vendor inventory.
- `.build/`: intermediate WASM and native viewer output; `dist/`: static app.

Builds preserve upstream vendor paths and add a content-derived version to app
asset URLs. `build.json` records the packaged file inventory and hashes.
After changing viewer source or dependencies, run `npm --prefix web run
sync:assets` and commit the generated CLI snapshot. `check:assets` verifies it.
Cargo builds use that snapshot and need no Node.js. See
[architecture](../docs/architecture.md) for the UI integration boundary.

## Agent figure workflow

The local [Clinker figure skill](../skills/clinker-figure/README.md) explains installation and use of the persistent headless figure session. An experimental [local MCP server](mcp/figure-mcp.md) exposes the same session to MCP clients. Both can analyse input files, inspect and edit a figure, produce PNG previews, and save a `.clinker` project and SVG.

To stage a distributable MCP package, run `sh web/build.sh` followed by `npm --prefix web run package:mcp`. Then run `npm pack` in `web/.build/mcp-package`. This copies the verified app build and matching Clustermap documentation; [package setup](mcp/README.md) describes the resulting package. Publish only after testing the packed artifact outside this repository.

For a local artifact check, install the resulting `.tgz` into an empty temporary directory using `npm install --prefix /path/to/test /absolute/path/to/package.tgz`. From `web/`, run the existing browser test with `CLINKER_MCP_ENTRY=/path/to/test/node_modules/@gamcil/clinker-mcp/scripts/cli.mjs CLINKER_MCP_CWD=/tmp node --test tests/browser/figure-mcp.test.mjs`. This tests the installed package rather than the source checkout; Node and the Playwright browser must already be installed.
