# Clinker figure skill

This skill guides an agent through creating and editing figures using Clinker's local headless session. The skill requires a Clinker source checkout: it uses the runner and Clustermap version in that checkout rather than bundling another copy.

## Setup

Install Node.js 24 and npm, and Rust through rustup. The build uses wasm-pack and the WebAssembly target. From the Clinker checkout, build the app and install the headless browser:

```sh
rustup target add wasm32-unknown-unknown
cargo install wasm-pack --locked
sh web/build.sh
npm --prefix web exec -- playwright install chromium
```

On Linux, Chromium may also need system packages; see Playwright's installation instructions for your distribution. The browser download requires network access.

For Codex, link the skill into its skills directory (set `CLINKER_REPO` to the absolute path of the checkout):

```sh
export CLINKER_REPO="$(pwd)"
mkdir -p "${CODEX_HOME:-$HOME/.codex}/skills"
ln -s "$CLINKER_REPO/skills/clinker-figure" "${CODEX_HOME:-$HOME/.codex}/skills/clinker-figure"
```

Run these commands from the checkout. Keep `CLINKER_REPO` in the environment that starts the agent if its workspace is elsewhere; for example, set it in your shell configuration or export it before launching Codex. Restart the agent if necessary for it to discover the skill. The link requires that checkout to remain in place. If a skill with that name already exists, inspect it before replacing it. Other agents may use different skill installation locations or not support skills; the session runner can also be used directly.

To check the installation, run the integration tests from the checkout:

```sh
(cd web && node --test tests/browser/agent-workflow.test.mjs tests/browser/figure-session.test.mjs)
```

The tests start a local server and headless browser. For the session protocol, supported edits, and file outputs, see [the session guide](../../web/mcp/figure-session.md). A running session keeps its figure and undo history in memory; save the project before exiting. For clients that support MCP, the optional [draft local MCP server](../../web/mcp/figure-mcp.md) wraps the same session; the skill and MCP are complementary and neither requires a hosted service.
