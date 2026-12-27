# clinker

Compare gene clusters from GenBank or GFF3/FASTA files, inspect homology links,
and create editable figures with SVG export. The web app processes files locally
in your browser; the native CLI uses the same Rust analysis core.

Use the [web app](https://gamcil.github.io/clinker/) or run the native CLI below.

<img src="images/figure.png" alt="bua cluster and homologues" width="700">

## Native CLI

Build from the repository root, then open the interactive viewer:

```sh
cargo build --locked --release -p clinker-cli
./target/release/clinker examples/*.gbk --plot
```

Use `--plot figure.html` for a portable figure, or `--project comparison.clinker`
for an editable project. Cargo builds include the viewer and require no Node.js.
See [CLI usage](docs/cli.md) for installation and other options.

## Web app and development

See [web/README.md](web/README.md) for build, preview and test commands.
[External apps](examples/integrations/postmessage/index.html) can hand browser
`File` objects to Clinker with `postMessage`.
[Architecture](docs/architecture.md) describes the three Rust crates and shared
viewer. Further documentation covers [features](docs/features.md),
[project formats](docs/project-format.md), [packaging](docs/packaging.md) and
[releases](docs/releasing.md).

For agent-assisted editing, see the [figure skill](skills/clinker-figure/README.md)
or the [local MCP server](mcp/README.md).

## Repository structure

- `crates/clinker-core`: parsing, comparison and figure data shared by both front ends.
- `crates/clinker-cli`: native CLI and its embedded viewer assets.
- `crates/clinker-wasm`: WebAssembly interface to the analysis core.
- `web`: browser application and shared viewer.
- `mcp`: local agent server, persistent figure session and npm distribution.
- `skills/clinker-figure`: instructions for agents using the figure session.
- `benchmarks`: the separate benchmark workflow and its image.
- `examples` and `docs`: example inputs and project documentation.

Rust development and Pages deployment remain on `rust-port`. The original Python
package is maintained on
[`python-maintenance`](https://github.com/gamcil/clinker/tree/python-maintenance);
see [Python releases](docs/python-maintenance.md).

## Citation

Gilchrist, C.L.M. and Chooi, Y.-H. (2021). *clinker & clustermap.js: Automatic
generation of gene cluster comparison figures.* Bioinformatics.
[doi:10.1093/bioinformatics/btab007](https://doi.org/10.1093/bioinformatics/btab007).
