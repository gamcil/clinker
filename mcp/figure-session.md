# Local figure session

The installed MCP package includes the app and runs this session internally. For a source checkout, build the app with `web/build.sh`, install dependencies with `npm --prefix mcp ci`, and install Chromium with `npm --prefix mcp exec -- playwright install chromium`. Run `node mcp/figure-session.mjs` from the repository root. Send one JSON object per stdin line and read one JSON response per line. Responses have `ok` and either `result` or `error`; requests are processed sequentially. The process hosts the built app on a temporary loopback port and keeps one headless browser alive.

Start with one of:

```json
{"action":"analyse","files":["path/to/one.gbk","path/to/two.gbk"]}
{"action":"open","path":"path/to/project.clinker"}
```

Inspect records using `{"action":"inspect","kind":"genes","query":"synthase"}`. Kinds are `regions`, `loci`, `genes`, `groups`, and `domains`; the query is optional and matches text case-insensitively. Responses include a total and up to 100 matches with IDs and relationships. Use `offset` to retrieve subsequent pages.

Edits operate on IDs returned by inspection:

```json
{"action":"edit","type":"anchor_gene","gene_id":"gene-1-0-4","position":"left","flip_mismatched_loci":false}
{"action":"edit","type":"flip_loci","locus_ids":["locus-0-0"]}
{"action":"edit","type":"trim_loci","locus_ids":["locus-0-0"]}
{"action":"edit","type":"trim_locus_to_genes","locus_id":"locus-0-0","left_gene_id":"gene-0-0-1","right_gene_id":"gene-0-0-4"}
{"action":"edit","type":"rename_group","group_id":"group-0","name":"PKS"}
{"action":"edit","type":"rename_region","region_id":"cluster-0","name":"Example"}
{"action":"edit","type":"rename_regions","regions":[{"id":"cluster-0","name":"Example"}]}
{"action":"similarity_tree"}
{"action":"edit","type":"ladderize_tree","direction":"descending"}
{"action":"edit","type":"ladderize_tree","node_id":"node-1","direction":"ascending"}
{"action":"edit","type":"config","config":{"tree":{"width":300},"cluster":{"hideLocusLabels":true},"gene":{"domains":{"show":true,"geneFill":"neutral","hiddenSources":["antiSMASH"]}}}}
{"action":"edit","type":"focus","ids":{"clusters":["cluster-0"]}}
```

`trim_loci` trims to the outermost displayed genes; explicit boundaries use the current displayed left-to-right order. Anchor position can be `left`, `centre` or `right`. Edits happen sequentially and are not atomic across requests.

`ladderize_tree` orders child clades recursively by descendant count. Use `ascending` for smaller clades first or `descending` for larger clades first. Omit `node_id` to ladderize the whole tree, or supply a tree node ID from `inspect` to ladderize one subtree.

```json
{"action":"preview","view":"figure","path":"output/preview.png"}
{"action":"preview","view":"viewport","path":"output/view.png"}
{"action":"save","directory":"output"}
{"action":"quit"}
```

Saving writes `figure.clinker` and `figure.svg`, replacing files of those names. Preview paths are also overwritten. The figure preview uses the scaled full-figure export; viewport captures the current view. Both accept `options` with `scale`, `maxWidth` and `maxHeight`; the full-figure export additionally accepts `padding` and `tileSize`. Full-figure previews fit within 1600 × 1600 by default, so their visual size can change when the figure dimensions change even if the gene scale is unchanged. Inspect `settings.plot.scaleFactor` to check the actual scale. Save before quitting. Analysis currently uses the app's default settings; start a new process to open or analyse a different dataset. Keep the process open between requests and previews; reopening a project creates a new session and discards undo history.

## Inspection and targeting

`inspect` supports `regions`, `loci`, `genes`, `groups`, `domains`, `features`, `tree_nodes`, and `annotations`. The result contains `total`, `offset` and at most 100 `items`; pass `visible: true` for the displayed region order. A text `query` searches returned record fields; gene results include `names`, label, coordinates, and membership, but do not promise all source qualifiers. Check exact group membership rather than assuming a substring match identifies a single group. Use exact `id`, `region_id`, `locus_id`, and `group_id` filters where applicable; combine them with `query`. Gene results include their region, locus and group IDs. Domain results include their parent IDs and index; tree node results include children and leaf cluster IDs. `inspect` kinds `settings`, `state`, `tree`, `selection`, `gene_label_scope`, `organization`, and `status` return the corresponding chart state. `bounds` returns figure bounds, or screen bounds for supplied `targets`. A tree may be absent. The session exposes regions and links from Clustermap's `visibleData()` through `visible: true` on those inspection kinds; other kinds inspect the underlying data.

## Gene labels

`inspect` with `kind: "highlight"` returns the currently highlighted gene IDs. Highlighting is transient and is not a saved project edit.

Use gene labels for gene information; SBOL position markers represent track features and are not attached to genes. Set the source and enable labels with `config`. Supported sources include `uid`, `name`, `label`, `group`, and other existing top-level gene metadata fields; missing values produce no label. Group labels follow group renames. Position, rotation, spacing and font settings are in `gene.label`.

```json
{"action":"edit","type":"config","config":{"gene":{"label":{"show":true,"name":"group","position":"top"}}}}
{"action":"edit","type":"label_genes","targets":{"clusters":["cluster-0"],"loci":[],"genes":[]}}
{"action":"inspect","kind":"gene_label_scope"}
{"action":"edit","type":"gene_label_scope","scope":{"mode":"all","clusters":[],"loci":[],"genes":[]}}
```

`label_genes` adds the specified cluster, locus and gene IDs to the selected scope and enables labels; when starting from `all` it starts a fresh selected scope. `gene_label_scope` sets scope fields; `mode: "selected"` displays labels for the union of targets, and an empty selected scope shows none. Both preserve the transient selection. Scope and source persist and support undo/redo. IDs must exist. Use selective labeling and spacing/rotation for crowded figures; do not invent SBOL features to label genes.

Links can be extremely numerous. Inspect them using `kind: "links"` with one of `id`, `gene_id`, or `cluster_ids: [left, right]`. Gene and cluster-pair queries return at most 100 records, with `offset` and `more`; they do not count or materialize the complete link set. `visible: true` uses the visible link view. For large figures, prefer a gene or cluster-pair query over traversing all links.

## Operations

In addition to the shortcuts above, these `edit` types expose Clustermap's public figure operations:

- `patch`, with `operations` and optional `options`: apply a validated atomic Clustermap patch. This covers gene, group, link, domain, feature, tree, and annotation-panel edits supported by the bundled Clustermap version. Consult the matching Clustermap `API.md`, `TREE_SCHEMA.md`, `GENE_DOMAINS.md`, `SBOL_FEATURES.md`, and `ANNOTATION_SCHEMA.md` for operation and field schemas (the MCP `figure_help` tool supplies these); do not invent IDs or assume all records support every operation.
- `gene_label_scope` with `scope`, and `label_genes` with `targets`, set and add label targets as described above. `config` can set any validated figure settings, including label source and domain display.
- `remove` or `keep`, with `ids: {clusters: [...], loci: [...]}`; `remove_regions` accepts `region_ids`. These exclude records from the plot without deleting source data. `restore_loci` takes `locus_ids` and restores trimmed bounds.
- `offsets` with `offsets: {clusters: [[id, value]], loci: [[id, value]]}`, `reorder_regions` with a complete `region_ids` array, `minimum_genes` with `value`, and `collapse_tree` with `height` (or `null` to expand all).
- `rotate_tree_node` with `node_id`, or `tree` with a normalized `tree` object or `null`. Tree replacement changes the order and clears undo history. Tree patch operations can style, collapse, and, where supported, reroot nodes.
- `organization` with `view` and `expand_group` with `group_id` and `expanded` expose transient organization views. `state` restores a full chart-state snapshot.
- `selection` with `selection: {kind: "loci"|"clusters", ids: [...]}`, `highlight` and `focus` with scoped `ids`, `camera` with `camera: {x, y, k}`, and `fit` with optional `options`. Selection, highlight, and camera are interactive state; do not rely on all of them persisting in the saved project.
- `undo` and `redo`. `scale_genes` multiplies the existing horizontal scale using `factor`.
- `preview_feature` with `value: {locusId, featureId, start, end}` previews an existing feature's position; `value: null` cancels it. `preview_tree_presentation` takes tree presentation `operations` and optional `options`; `operations: null` cancels. `preview_collapse_tree` takes `height` and optional `options`, while `preview_collapse_line` previews only the cut line; `height: null` cancels either. These are transient, do not create undo history and are not committed project edits. Full-figure PNG export renders committed data.
- `ui_appearance` with `mode: "light"|"dark"|"auto"` changes the chart UI theme; inspect `ui_appearance` to read it. `clear_history` clears undo and redo, so use it only when explicitly appropriate.

For example, a single atomic patch can rename a group and change its colour:

```json
{"action":"edit","type":"patch","operations":[{"type":"groups.update","ids":["group-0"],"changes":{"label":"PKS","colour":"#7755aa"}}]}
```

Each separate request commits independently. `anchor_gene` returns the affected genes, offsets and flipped loci; it anchors the chosen gene and its matches, not every member of a homology group. `preview` is a transient full figure or current viewport; `save` produces the Clinker project and SVG.

For domain occurrences, inspect `domains` first, then use `domains.update` with `geneId`, `index`, and `changes`, or `domains.recolour` with `targets: [{geneId, index}]` and `colour`. Domain update fields are `start`, `end`, `name`, `accession`, `source`, `colour`, and `hidden`; coordinates satisfy `0 <= start < end <= gene length`. For sequence features, inspect `features` and use `features.set` with `locusId` and `features`. This replaces that locus's entire feature array, so preserve the existing features when adding or editing one.

The public patch types include `genes.update`, `genes.delete`, `loci.update`, `clusters.update`, `links.update`, `links.delete`, `groups.update`, `groups.create`, `groups.delete`, `groups.merge`, `groups.assignGenes`, `groups.unassignGenes`, `groups.reorder`, `annotationPanels.create`, `annotationPanels.update`, `annotationPanels.updateRows`, `annotationPanels.delete`, `annotationPanels.reorder`, `tree.presentation.update`, `tree.presentation.reset`, `tree.reroot`, and `tree.reroot.reset`, as well as the domain and feature types above. Use undo to reverse a deletion; restore records used internally by history are not a substitute for inspected public inputs.

The public chart API also contains methods intended for embedding and interactive UI, not figure edits: mounting and data/project replacement (`data`, `loadProject`, `destroy`), callbacks (`on`), readiness (`whenReady`, `whenIdle`), and interactive sequence-feature placement. The session owns its chart and lifecycle; it waits for readiness and idleness, uses Clinker's project format, and does not expose these browser-specific methods. `locusSelection` and `clusterSelection` are convenience aliases of `selection`. `canUndo`, `canRedo`, `rendererStatus`, `rowVisibilityCounts` and camera inspection are included in `status`. `exportSvg`, project export and full/viewport PNG are provided by `save` and `preview`; direct Blob/object access is not part of this JSON protocol. Consult the bundled README and schemas for supported Clustermap configuration and patch operations, which are deliberately passed through rather than duplicated here.

For agents familiar with the chart API, these are the direct mappings:

| Clustermap API | Session operation |
| --- | --- |
| `anchorGene`, `flipLoci`, `trimLoci`, `trimLocusToGenes`, `restoreLoci` | `anchor_gene`, `flip_loci`, `trim_loci`, `trim_locus_to_genes`, `restore_loci` |
| `setOffsets`, `reorderClusters`, `minimumGenes` | `offsets`, `reorder_regions`, `minimum_genes` |
| `collapseTree`, `rotateTreeNode`, `tree` | `collapse_tree`, `rotate_tree_node`, `tree` |
| `organizationView`, `expandOrganizationGroup` | `organization`, `expand_group` |
| `geneLabelScope`, `labelGenes` | `gene_label_scope`, `label_genes` |
| `figureBounds`, `screenBounds` | inspect `bounds`, without or with `targets` |
| `visibleData` | inspect visible `regions` or `links` |
| `fitFigure` | `fit` |
| `exportProject`, `exportProjectBlob`, `exportSvg`, `exportPng`, `exportViewportPng` | `save` for the project and SVG; `preview` for full-figure or viewport PNG |
| `uiAppearance`, `clearHistory` | `ui_appearance`, `clear_history` |
| `previewSequenceFeature`, `previewCollapseTree`, `previewCollapseTreeLine`, `previewTreePresentation` | `preview_feature`, `preview_collapse_tree`, `preview_collapse_line`, `preview_tree_presentation` |
| `placeSequenceFeature` | Interactive DOM control; use `features.set` to commit a feature in a headless session. |

Methods whose names already match the session operation are `config`, `patch`, `remove`, `keep`, `state`, `camera`, `highlight`, `selection`, `focus`, `undo` and `redo`.
