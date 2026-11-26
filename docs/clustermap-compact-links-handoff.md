# Clinker integration: compact shared links and project memory

## Objective and status

Integrate clustermap.js's compact link store into Clinker so one canonical link
table can serve both the analysis and the figure, and persist that table once.
The clustermap-side API is implemented and ready for integration testing. This
is not yet an end-to-end memory fix: Clinker currently constructs and retains
separate analysis and plot link object graphs, and its project format saves both.

Use clustermap.js commit `6447020b47de7ef53fc51bfef29936ae710ea638` or a later
commit containing it. Confirm the actual checked-out and packaged revisions;
the commit's availability on the remote has not been verified. The inspected
Clinker working tree has uncommitted integration changes; preserve them.
Its `web/package.json` currently points at `2cf2b5e`, which predates the compact
input, editor and shared-base snapshot APIs. Refresh the dependency, lockfile,
web build and packaged viewer assets together using the repository's normal
build workflow. For a local trial, a package made from this checkout can be
used without leaving a machine-specific dependency path in the final lockfile.

## Evidence and goals

The inspected saved project has 2,592,111 figure links and the same number of
analysis links. Every corresponding pair had matching endpoints and scores and
the expected `link-N` figure ID; none had additional figure-link fields in that
particular file. The figure and analysis link arrays occupied about 355 MiB
and 363 MiB respectively in the 732 MiB JSON file. Do not assume this match
for all projects: figure links can be edited or deleted, and imported data can
have arbitrary IDs or metadata.

A save sampled in Firefox rose from about 3.24 GiB process RSS to 6.26 GiB,
then was about 4.71 GiB at the end of sampling. The user confirmed that the
result reopened correctly. Those samples do not attribute the increase to a
specific allocation. A separate fast-gzip experiment reduced that 732 MiB file
to about 95 MiB; compression changes file size, but does not by itself bound
save or load memory.

A Firefox Canvas benchmark with 2,592,111 **synthetic** links completed using
compact input. One run measured mount 2.7 s, best-only filter 3.7 s, a single
link edit 3.8 s, link deletion 7.1 s, row-order replacement 5.3 s, compact
figure save 96 ms, and load 7.3 s. Its figure-only snapshot was 171,838 bytes;
this excludes the canonical link table and is not the real GCF. These are
single, uncontrolled elapsed times, not peak-memory results. Headless Firefox
reported WebGPU unavailable and fell back to Canvas. Use the benchmarks below
and remeasure the actual dataset and target browser.

## clustermap API and ownership

Use the constructor from the **same bundle instance as the chart**. Clinker's
viewer currently creates charts through `globalThis.ClusterMap.ClusterMap()`;
use `globalThis.ClusterMap.CompactLinkStore` from that bundle. An instance made
by a separately loaded ESM bundle is a different class and fails the chart's
`instanceof` checks.

```js
const { CompactLinkStore } = globalThis.ClusterMap;
const base = CompactLinkStore.fromTransferred({
  genes,       // ordered array of gene UID strings
  query,       // Uint32Array of indexes into genes
  target,      // Uint32Array of indexes into genes
  identity,    // Float64Array, normalized [0, 1]
  similarity,  // Float64Array, finite values
});
// Keep the original unedited base for export and future reconstruction.
viewer.mount({ ...plotDataWithoutExpandedLinks, links: base }, { analysis });
```

All four columns have equal length, and indexes must be valid. `link-N` is
assigned from the original column position, starting at zero. Preserve exact
link order, endpoint mapping and double-precision score values, including ties.
The table accepts generated IDs and these canonical fields; arbitrary IDs,
extra endpoint/link metadata, or unsupported score values require the existing
object-array path until an explicit lossless representation exists.

`new CompactLinkStore(columns)` validates and copies the columns.
`fromTransferred(columns)` validates and transfers their underlying
`ArrayBuffer`s to the store; **all caller views of those buffers are detached**.
Do not use SharedArrayBuffer or reuse transferred arrays. Both forms own their
buffers. The immutable store can be shared between charts and host code in the
same JS realm, and chart link edits/deletions use chart-local copy-on-write
views. The original base must remain unedited for compact figure snapshots.

For compact input, `chart.data().links` and `visibleData().links` are lazy,
read-only array-shaped views. Indexing and iteration materialize individual
records; `.map`, `.filter`, spreading, `JSON.stringify`, or `chart.project()`
may expand the whole table. The proxy cannot be `structuredClone`d. Chart edits
must use `chart.patch(...)`. The editor pages link sets over 1,000 records;
search/sort cover all links and select-all applies to the current page.

The current store exposes record and column accessors such as `getAt`,
`queryAt`, `targetAt` and `identityAt`, but does **not** expose its underlying
raw typed buffers for direct serialization. `getAt()` returns a newly
materialized record. Plan the canonical analysis interface and serialization
accordingly; do not retain a second full object array merely to use existing
analysis consumers.

## Clinker changes

1. **Produce one canonical table.** `crates/clinker-core/src/plot_data.rs`
   currently derives figure links by enumerating analysis links; the WebAssembly
   post-processing result supplies both `plotData` and `analysisSession`.
   Change the producer/worker boundary so columns are produced without first
   retaining two full expanded JS arrays. Transfer column buffers where
   practical. If conversion starts from both old arrays, account for the
   temporary peak and release those arrays as soon as safe. Keep the exact gene
   dictionary order deterministic and preserve analysis link order, precision
   and the generated figure IDs. Verify correspondence rather than silently
   replacing edited or noncanonical figure data.
2. **Make analysis consumers use the shared representation.** In particular,
   `web/src/analysis.mjs` currently maps links into new objects for
   post-processing, `web/src/worker.js` and the WASM session APIs consume
   expanded data, and `web/src/viewer/viewer.mjs` retains an analysis session.
   Adapt these boundaries so analysis, figure, incremental runs, similarity
   matrix and project save do not each keep a full copy. A worker-resident
   canonical table is an option, but do not duplicate the full table on every
   request. Preserve cancellation and existing analysis behavior.
3. **Use the compact store when mounting a figure.** Retain the original
   unedited `base` alongside the viewer. Check that each `link-N` in the
   derived figure corresponds to the intended base record and preserve any
   edits as overlays. Keep the current array path for unsupported input and
   legacy data; do not discard changed IDs, colours, labels, hidden flags,
   edited identity, deleted links, or unknown metadata.
4. **Introduce a versioned Clinker project format.** Current project version 2
   in `web/src/viewer/project.mjs` requires expanded `data.links` and saves
   analysis links again. Save the canonical analysis/link table once, plus a
   clustermap compact figure snapshot and the existing analysis settings,
   active/inactive trees, tree source, dendrogram and extensions. Keep version 2
   imports working and explicitly define how noncanonical figures are stored.
   Compression may reduce file size; make it an explicitly identified format
   with compatible readers rather than relying only on a filename.
5. **Bound save and load peaks.** Clinker's current `createProjectBlob` joins a
   figure Blob with a separately serialized analysis object; `app.js` reads the
   whole file and `parseProject` calls `JSON.parse`, while `local.js` has a
   separate native-viewer import path. A compact figure alone does not make
   these operations bounded-memory. Design streaming/chunked I/O and parsing
   around one canonical table, account for browser support and output buffering,
   and maintain a consistent snapshot if work yields between chunks. Loading
   must not first parse or materialize both full object graphs. Handle errors
   atomically and retain the old project and chart if import fails.

## Compact figure snapshot contract

```js
// Only after mounting a chart whose links share this original, unedited base:
const figureBlob = chart.exportCompactProjectBlob({ base });
// Save figureBlob with the host's canonical table and project metadata.

// On load, reconstruct an unedited base with the exact same genes and columns.
const figure = JSON.parse(await figureBlob.text());
// A chart must already be mounted; restore atomically on a staged chart.
chart.loadCompactProject(figure, { base });
```

The figure Blob is JSON with `format: "clustermap-compact-figure"`, `version: 1`,
figure data **without** `data.links`, config, state and `linkEdits`. It preserves
committed tree presentation during a transient preview. `loadCompactProject`
validates before replacing the chart and clears history, as project loading does.
The exported edits include deleted source positions and sparse field changes,
including explicit undefined values. Do not hand-edit the encoding; use the
clustermap methods. The base must be unedited and must reconstruct the exact
ordered gene dictionary and columns. A deterministic checksum catches accidental
base mismatch; it is **not** a cryptographic integrity check. An export checks
that the chart's store shares the supplied base; matching values in a separate
store are insufficient for export. A reconstructed matching store is valid for
load. The figure snapshot does not contain the base and is not a standalone
Clinker project.

`chart.project()` remains an independent expanded object snapshot and can use
substantial memory. `chart.exportProjectBlob()` avoids a full figure clone but
still writes expanded links, and the existing Clinker `createProjectBlob`
expects that older Blob's exact JSON prefix. Do not splice a compact figure
Blob into that function: add a new versioned composition and loader.

## Integration and validation

- Test both the browser app (`web/src/app.js`) and native/local viewer
  (`web/src/local.js`), including the packaged CLI viewer assets. Verify the
  actual loaded bundle, requested/active renderer and fallback reason.
- Keep version 2 project import and existing export behavior available. Test a
  noncanonical/edited legacy project, invalid base/checksum, invalid edits,
  extra metadata and failed import without changing the existing figure.
- On compact projects test link visibility, threshold and best-only ties;
  link label/colour/identity/hidden edits; deletion, undo and redo; deleted
  genes with retained links; row removal/reorder and newly adjacent links;
  tree import, rotation and presentation preview; annotations; project
  save/reopen; analysis continuation; similarity export; SVG export; and the
  data editor's page, filter, sort and selection behavior.
- Exercise SVG and Canvas, plus native WebGPU on a device that actually has an
  adapter. Headless fallback does not validate the GPU path. Check low device
  limits and ensure fallback is surfaced rather than links being dropped.
- Use the same real large GCF and capture retained/adjacent/drawable link counts,
  renderer, browser and device. Measure load, save, reopen, peak and steady
  process memory, GC, best-only filtering, link edit/deletion, tree actions and
  row reorder. Compare under equivalent conditions. Include an external
  half-second process sampler if helpful, but note that short peaks may be
  missed and a single process excludes Firefox's other processes and GPU.
- Reproduce synthetic checks from clustermap.js with
  `node --expose-gc bench/compact-links.mjs 2592111 --transfer` and
  `node bench/compact-browser.mjs 2592111 canvas firefox`. They are useful for
  regressions but do not establish actual GCF or whole-browser peak memory.

The earlier handoff at `clinker/docs/clustermap-large-gcf-performance-handoff.md`
contains the original context and remains useful; this document reflects the
later compact-store and shared-snapshot work.
