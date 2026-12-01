# Saved projects and analysis sessions

A `.clinker` project is a ZIP archive containing the analysis and editable
figure. The web app streams it while saving; the native CLI reads and writes
the same format. Open it using **File → Open project** or
`clinker --open-project comparison.clinker`.

The archive contains JSON metadata and figure settings, a table of distinct
protein translations, and compressed binary columns for sequence matches and
gene memberships. Genes refer to the sequence table by index. Match columns
use little-endian 32-bit integers and float32 scores. Sparse figure edits refer
to stable directed gene pairs and are checked against the original match table.

`--session` reads and writes a separate `clinker-analysis` session for native
analysis continuation. `--project` writes an editable project. `--plot *.json`
contains figure data with factorised link columns; construct a clustermap
`FactorisedMatches` from those columns before rendering. `--plot *.html` writes
a portable renderer-only figure.
