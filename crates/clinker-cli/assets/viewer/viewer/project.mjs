import { MATCH_COLUMN_NAMES, MATCH_COLUMN_TYPES } from './match-columns.mjs?v=332849872e2a844c';
import { parseProjectStream } from './project-stream.mjs?v=332849872e2a844c';
import { validateTree } from './tree.mjs?v=332849872e2a844c';
const loadFflate = () => import(
  typeof process !== 'undefined' && process.versions?.node
    ? 'fflate' : new URL('../vendor/fflate/fflate.mjs?v=332849872e2a844c', import.meta.url).href,
);

export const PROJECT_FORMAT = 'clinker-project';
export const PROJECT_VERSION = 3;

export function displayedClusterOrder({ data, state }) {
  if (data.tree !== undefined) return validateTree(data.tree, new Set(data.clusters.map(cluster => cluster.uid)));
  return state?.clusterOrder?.length ? state.clusterOrder : data.clusters.map(cluster => cluster.uid);
}

function csvCell(value) {
  const text = String(value);
  return /[",\r\n]/.test(text) ? `"${text.replaceAll('"', '""')}"` : text;
}

export function similarityCsv(similarityMatrix, project) {
  const clusters = new Map(project.data.clusters.map(cluster => [cluster.uid, cluster]));
  const order = displayedClusterOrder(project);
  const displayed = order.map(uid => {
    const index = /^cluster-(0|[1-9]\d*)$/.test(uid) ? Number(uid.slice(8)) : -1;
    if (!clusters.has(uid) || index < 0 || index >= similarityMatrix.count) {
      throw new Error("Figure and analysis cluster IDs do not match.");
    }
    return { index, name: clusters.get(uid).name };
  });
  const plotPosition = new Map(displayed.map(({ index }, position) => [index, position + 1]));
  displayed.sort((a, b) => a.index - b.index);
  const rows = [[
    "query_plot_order",
    "query_cluster",
    "query_index",
    "target_plot_order",
    "target_cluster",
    "target_index",
    "query_to_target_coverage",
    "target_to_query_coverage",
    "containment_similarity",
    "distance",
  ]];
  for (let i = 0; i < displayed.length; i += 1) {
    const query = displayed[i];
    for (let j = i + 1; j < displayed.length; j += 1) {
      const target = displayed[j];
      const index = query.index * (2 * similarityMatrix.count - query.index - 1) / 2
        + target.index - query.index - 1;
      const queryCoverage = similarityMatrix.queryCoverage[index];
      const targetCoverage = similarityMatrix.targetCoverage[index];
      const similarity = Math.max(queryCoverage, targetCoverage);
      rows.push([
        plotPosition.get(query.index),
        query.name,
        query.index,
        plotPosition.get(target.index),
        target.name,
        target.index,
        queryCoverage,
        targetCoverage,
        similarity,
        1 - similarity,
      ]);
    }
  }
  return `${rows.map(row => row.map(csvCell).join(",")).join("\n")}\n`;
}

function uniqueId(record, ids, kind) {
  if (typeof record?.uid !== "string" || !record.uid || ids.has(record.uid)) {
    throw new Error(`every ${kind} needs a unique uid`);
  }
  ids.add(record.uid);
}

function validateSpan(record) {
  if (!Number.isFinite(record.start) || !Number.isFinite(record.end) || record.end < record.start) {
    throw new Error("sequence and gene coordinates must be finite and ordered");
  }
}

function validatePlotData(data, analysis) {
  if (!data || typeof data !== "object" || Array.isArray(data)) {
    throw new Error("the file must contain a plot-data object");
  }
  if (!Array.isArray(data.clusters) || !Array.isArray(data.groups) || Object.hasOwn(data, 'links')) {
    throw new Error("compact plot data must contain clusters and groups, without links");
  }
  const clusters = new Set();
  const loci = new Set();
  const genes = new Set();
  const groups = new Set();
  const sourceClusters = analysis?.analysis?.clusters;
  if (!Array.isArray(sourceClusters)) throw new Error("project is missing analysis clusters");
  const knownGenes = new Set();
  sourceClusters.forEach((cluster, c) => {
    if (!Array.isArray(cluster?.loci)) throw new Error("analysis clusters need loci arrays");
    cluster.loci.forEach((locus, l) => {
      if (!Array.isArray(locus?.genes)) throw new Error("analysis loci need genes arrays");
      locus.genes.forEach((_, g) => knownGenes.add(`gene-${c}-${l}-${g}`));
    });
  });
  for (const cluster of data.clusters) {
    if (!cluster || !Array.isArray(cluster.loci)) throw new Error("every cluster needs a loci array");
    uniqueId(cluster, clusters, "cluster");
    const index = /^cluster-(0|[1-9]\d*)$/.test(cluster.uid) ? Number(cluster.uid.slice(8)) : -1;
    const source = sourceClusters[index];
    if (!source || !Array.isArray(source.loci)) throw new Error("figure and analysis clusters do not match");
    const sourceLoci = new Map(source.loci.map((locus, i) => [`locus-${index}-${i}`, locus]));
    for (const locus of cluster.loci) {
      if (!locus || !Array.isArray(locus.genes)) throw new Error("every locus needs a genes array");
      uniqueId(locus, loci, "locus");
      validateSpan(locus);
      if (locus.bio) validateSpan(locus.bio);
      const sourceLocus = sourceLoci.get(locus.uid);
      if (!Array.isArray(sourceLocus?.genes)) throw new Error("figure and analysis loci do not match");
      const sourceGenes = new Set(sourceLocus.genes.map((_, i) => `gene-${locus.uid.slice(6)}-${i}`));
      for (const gene of locus.genes) {
        uniqueId(gene, genes, "gene");
        validateSpan(gene);
        if (gene.bio) validateSpan(gene.bio);
        if (!sourceGenes.has(gene.uid)) throw new Error("figure and analysis genes do not match");
      }
    }
  }
  for (const group of data.groups) {
    uniqueId(group, groups, "group");
    if (!group || !Array.isArray(group.genes) || group.genes.some(uid => !knownGenes.has(uid))) {
      throw new Error("every group must contain known gene IDs");
    }
  }
  return clusters;
}

export async function parseProjectFile(file, { signal } = {}) {
  signal?.throwIfAborted();
  const signature = new Uint8Array(await file.slice(0, 2).arrayBuffer());
  if (signature[0] !== 0x50 || signature[1] !== 0x4b) throw new Error('Select a .clinker project archive.');
  return readProjectArchive(file, { signal });
}

export async function parseProjectResponse(response, { signal } = {}) {
  if (!response.body) throw new Error("the selected file has no readable body");
  return validateProject(await parseProjectStream(response.body, { signal }));
}

export function validateProject(saved) {
  if (saved?.format !== PROJECT_FORMAT || saved.version !== PROJECT_VERSION) throw new Error("the file is not a clinker project");
  const figure = saved.figure;
  if (figure?.format === 'clustermap-compact-figure') figure.format = 'clinker-project';
  if (figure?.format !== 'clinker-project' || figure.version !== 1
      || !figure.data || !figure.linkEdits) throw new Error('invalid compact figure');
  if (!figure.config || typeof figure.config !== "object" || Array.isArray(figure.config)) {
    throw new Error("project appearance settings must be an object");
  }
  if (!saved.analysis) throw new Error("project is missing analysis data");
  const clusterIds = validatePlotData(figure.data, saved.analysis);
  const treeOrder = figure.data.tree === undefined ? null : validateTree(figure.data.tree, clusterIds);
  if (saved.inactiveTree !== undefined) {
    if (treeOrder && saved.treeSource !== "clustering") throw new Error("project cannot have both an active and inactive tree");
    validateTree(saved.inactiveTree, clusterIds);
  }
  if (saved.clusteringDendrogram !== undefined) validateTree(saved.clusteringDendrogram, clusterIds);
  if (saved.treeSource !== undefined && (saved.treeSource !== 'clustering' || !treeOrder || !saved.clusteringDendrogram)) {
    throw new Error('Invalid clustering tree source');
  }
  if (figure.state != null) {
    if (typeof figure.state !== "object" || Array.isArray(figure.state) || figure.state.version !== 2) {
      throw new Error("unsupported project layout state");
    }
    const order = figure.state.clusterOrder;
    if (!Array.isArray(order) || (order.length > 0
        && (order.length !== clusterIds.size || new Set(order).size !== order.length
          || order.some(uid => !clusterIds.has(uid))))) {
      throw new Error("project cluster order must contain each displayed cluster once");
    }
    if (treeOrder && order.length && order.some((uid, i) => uid !== treeOrder[i])) {
      throw new Error("project cluster order must agree with its tree child order");
    }
  }
  return saved;
}

function* jsonTokens(value, ancestors = new Set()) {
  if (value && typeof value === 'object') {
    if (ancestors.has(value)) throw new TypeError('Cannot serialize a circular project');
    ancestors.add(value);
    if (Array.isArray(value) || (ArrayBuffer.isView(value) && !(value instanceof DataView))) {
      yield '[';
      for (let i = 0; i < value.length; i++) {
        if (i) yield ',';
        const item = value[i];
        yield* jsonTokens(item === undefined || typeof item === 'function' || typeof item === 'symbol' ? null : item, ancestors);
      }
      yield ']';
    } else {
      yield '{';
      let first = true;
      for (const key of Object.keys(value)) {
        const item = value[key];
        if (item === undefined || typeof item === 'function' || typeof item === 'symbol') continue;
        if (!first) yield ',';
        first = false;
        yield JSON.stringify(key); yield ':';
        yield* jsonTokens(item, ancestors);
      }
      yield '}';
    }
    ancestors.delete(value);
  } else {
    yield JSON.stringify(value);
  }
}

function* jsonChunks(value) {
  let buffer = '';
  for (const token of jsonTokens(value)) {
    buffer += token;
    if (buffer.length >= 65536) { yield buffer; buffer = ''; }
  }
  if (buffer) yield buffer;
}

function serializeJson(value) {
  return new Blob([...jsonChunks(value)], { type: 'application/json;charset=utf-8' });
}

export function serializeAnalysis(analysis) { return serializeJson(analysis); }

export const archiveMarker = Symbol.for('clinker.project.archiveBase');
const crcTable = Uint32Array.from({ length: 256 }, (_, i) => {
  for (let n = 0; n < 8; n++) i = (i >>> 1) ^ (0xedb88320 & -(i & 1));
  return i >>> 0;
});

function sequenceTable(analysis) {
  const sequences = [], indices = new Map();
  const clusters = analysis.analysis.clusters.map(cluster => ({ ...cluster,
    loci: cluster.loci.map(locus => ({ ...locus, genes: locus.genes.map(gene => {
      let index = indices.get(gene.translation);
      if (index === undefined) { index = sequences.length; sequences.push(gene.translation); indices.set(gene.translation, index); }
      return { ...gene, translation: index };
    }) })) }));
  return { sequences, session: { ...analysis, analysis: { ...analysis.analysis, clusters, links: undefined } } };
}

export function createCompactProjectStream(figure, analysis, extensions = {}, base = null) {
  if (!base || !base.isUnedited) throw new Error('Project export requires the original compact link table');
  const { sequences, session } = sequenceTable(analysis);
  const fields = { ...extensions, analysis: session, proteinSequences: sequences };
  for (const key of ['format', 'version', 'data', 'config', 'state', 'figure']) delete fields[key];
  const encoder = new TextEncoder();
  const names = MATCH_COLUMN_NAMES;
  const lengths = base.columnLengths;
  if (!lengths || names.some(name => !Number.isSafeInteger(lengths[name]) || lengths[name] < 0 || lengths[name] * 4 >= 0xffffffff))
    throw new Error('Invalid project match columns');
  const manifest = { format: 'clinker-archive', version: 2, columns: lengths, linkBase: base.fingerprint };
  if (typeof manifest.linkBase !== 'string') throw new Error('Project match table has no fingerprint');
  async function* metadata() {
    yield encoder.encode('{"format":"clinker-project","version":3,"figure":');
    yield* figure.stream();
    for (const [key, value] of Object.entries(fields)) {
      if (value === undefined || typeof value === 'function' || typeof value === 'symbol') continue;
      yield encoder.encode(',' + JSON.stringify(key) + ':');
      for (const chunk of jsonChunks(value)) yield encoder.encode(chunk);
    }
    yield encoder.encode('}');
  }
  async function* archive() {
    const { Zip, ZipDeflate, ZipPassThrough, Inflate } = await loadFflate();
    const queue = [];
    const zip = new Zip((error, data) => { if (error) throw error; if (data.length) queue.push(data); });
    const entries = [
      ['manifest.json', [encoder.encode(JSON.stringify(manifest))]],
      ['project.json', metadata()],
      ...names.map(name => [`links/${name}.bin`, (function* () { yield* base.columnChunks(name); })()]),
    ];
    for (const [name, chunks] of entries) {
      // fflate's streaming deflater can emit references to its initial zeroed
      // history for sparse integer columns. Store these columns without deflate.
      const integerColumn = MATCH_COLUMN_NAMES.some(column => MATCH_COLUMN_TYPES[column] === Uint32Array && name === `links/${column}.bin`);
      const entry = integerColumn ? new ZipPassThrough(name) : new ZipDeflate(name, { level: 1 });
      zip.add(entry);
      if (!integerColumn) {
        // Never finish a download with a broken compressed entry.
        const emit = entry.ondata;
        const inflate = new Inflate(() => {});
        entry.ondata = (error, data, final) => {
          if (!error) {
            try { inflate.push(data, final); }
            catch (cause) { error = new Error('Could not compress project data safely.', { cause }); }
          }
          emit(error, data, final);
        };
      }
      while (queue.length) yield queue.shift();
      for await (const chunk of chunks) {
        entry.push(chunk);
        while (queue.length) yield queue.shift();
      }
      entry.push(new Uint8Array(), true);
      while (queue.length) yield queue.shift();
    }
    zip.end();
    while (queue.length) yield queue.shift();
  }
  const iterator = archive();
  return new ReadableStream({ async pull(controller) {
    try { const { value, done } = await iterator.next(); if (done) controller.close(); else controller.enqueue(value); }
    catch (error) { controller.error(error); }
  }, cancel() { return iterator.return(); } });
}

async function readProjectArchive(file, { signal } = {}) {
  const { Unzip, UnzipInflate } = await loadFflate();
  const tail = new Uint8Array(await file.slice(Math.max(0, file.size - 65557)).arrayBuffer());
  const tailView = new DataView(tail.buffer, tail.byteOffset, tail.byteLength);
  let end = -1;
  for (let i = tail.length - 22; i >= 0; i--) {
    if (tailView.getUint32(i, true) === 0x06054b50 && i + 22 + tailView.getUint16(i + 20, true) === tail.length) { end = i; break; }
  }
  if (end < 0 || tailView.getUint16(end + 10, true) !== 9 ||
      tailView.getUint32(end + 12, true) + tailView.getUint32(end + 16, true) !== file.size - tail.length + end)
    throw new Error('Incomplete project archive');
  const centralSize = tailView.getUint32(end + 12, true);
  const centralOffset = tailView.getUint32(end + 16, true);
  if (centralSize > 65536) throw new Error('Invalid project archive directory');
  const directory = new Uint8Array(await file.slice(centralOffset, centralOffset + centralSize).arrayBuffer());
  const central = new DataView(directory.buffer, directory.byteOffset, directory.byteLength);
  const checksums = new Map();
  for (let at = 0; at < directory.length;) {
    if (at + 46 > directory.length || central.getUint32(at, true) !== 0x02014b50) throw new Error('Invalid project archive directory');
    const nameLength = central.getUint16(at + 28, true), extraLength = central.getUint16(at + 30, true), commentLength = central.getUint16(at + 32, true);
    const next = at + 46 + nameLength + extraLength + commentLength;
    if (next > directory.length) throw new Error('Invalid project archive directory');
    const name = new TextDecoder().decode(directory.subarray(at + 46, at + 46 + nameLength));
    if (checksums.has(name)) throw new Error('Duplicate project archive entry');
    checksums.set(name, central.getUint32(at + 16, true));
    at = next;
  }
  if (checksums.size !== 9) throw new Error('Invalid project archive directory');
  const names = MATCH_COLUMN_NAMES;
  let manifest, metadata, failure;
  const files = new Set(), columns = {};
  const unzip = new Unzip(entry => {
    if (failure) return;
    if (files.has(entry.name)) { failure = new Error('Duplicate project archive entry'); return; }
    files.add(entry.name);
    const name = entry.name;
    const columnName = /^links\/(\w+)\.bin$/.exec(name)?.[1];
    const isColumn = Object.hasOwn(MATCH_COLUMN_TYPES, columnName);
    if (!isColumn && name !== 'manifest.json' && name !== 'project.json') { failure = new Error('Unexpected project archive entry'); return; }
    let parts = [], offset = 0, values, width, remainder = new Uint8Array(), crc = 0xffffffff;
    if (!checksums.has(name)) { failure = new Error('Invalid project archive entry'); return; }
    if (isColumn) {
      if (!manifest) { failure = new Error('Project manifest must precede link data'); return; }
      width = 4;
      const Type = MATCH_COLUMN_TYPES[columnName];
      values = new Type(manifest.columns[columnName]);
    }
    entry.ondata = (error, chunk, final) => {
      if (failure) return;
      if (error) { failure = new Error('Project archive is corrupted or incomplete (decompression failed).', { cause: error }); return; }
      for (const byte of chunk) crc = (crc >>> 8) ^ crcTable[(crc ^ byte) & 255];
      if (values) {
        let data = chunk;
        if (remainder.length) {
          data = new Uint8Array(remainder.length + chunk.length);
          data.set(remainder); data.set(chunk, remainder.length);
        }
        const whole = data.length - data.length % width;
        if (offset + whole / width > values.length) { failure = new Error('Project link column has invalid length'); return; }
        const view = new DataView(data.buffer, data.byteOffset, whole);
        for (let i = 0; i < whole; i += width) values[offset++] = values instanceof Float32Array ? view.getFloat32(i, true) : view.getUint32(i, true);
        remainder = data.slice(whole);
      } else parts.push(chunk);
      if (!final) return;
      if (((crc ^ 0xffffffff) >>> 0) !== checksums.get(name)) { failure = new Error('Project archive checksum mismatch'); return; }
      if (values) {
        if (offset !== values.length || remainder.length) { failure = new Error('Project link column has invalid length'); return; }
        columns[columnName] = values;
      } else if (name === 'manifest.json') {
        // Manifest is small; reconstruct it without retaining archive data.
        const length = parts.reduce((n, p) => n + p.length, 0), joined = new Uint8Array(length);
        let at = 0; for (const part of parts) { joined.set(part, at); at += part.length; }
        try { manifest = JSON.parse(new TextDecoder().decode(joined)); } catch { failure = new Error('Invalid project manifest'); return; }
        if (manifest.format !== 'clinker-archive' || manifest.version !== 2 || !manifest.columns || names.some(name => !Number.isSafeInteger(manifest.columns[name]) || manifest.columns[name] < 0 || manifest.columns[name] * 4 >= 0xffffffff) || typeof manifest.linkBase !== 'string') failure = new Error('Invalid project manifest');
      } else metadata = new Blob(parts, { type: 'application/json' });
      parts = [];
    };
    entry.start();
  });
  unzip.register(UnzipInflate);
  const reader = file.stream().getReader();
  try {
    for (;;) {
      signal?.throwIfAborted();
      const { value, done } = await reader.read();
      try {
        if (done) { unzip.push(new Uint8Array(), true); break; }
        unzip.push(value);
      } catch (error) {
        throw new Error('Project archive is corrupted or incomplete (decompression failed).', { cause: error });
      }
      if (failure) throw failure;
    }
  } finally { reader.releaseLock(); }
  if (failure) throw failure;
  if (!manifest || !metadata || names.some(name => !columns[name])) throw new Error('Incomplete project archive');
  signal?.throwIfAborted();
  let saved;
  try { saved = JSON.parse(await metadata.text()); }
  catch { throw new Error('Invalid project metadata'); }
  signal?.throwIfAborted();
  const sequences = saved.proteinSequences;
  if (!Array.isArray(sequences) || sequences.some(sequence => typeof sequence !== 'string')) throw new Error('Invalid protein sequence table');
  for (const cluster of saved.analysis.analysis.clusters) for (const locus of cluster.loci) for (const gene of locus.genes) {
    if (!Number.isInteger(gene.translation) || gene.translation < 0 || gene.translation >= sequences.length) throw new Error('Invalid protein sequence index');
    gene.translation = sequences[gene.translation];
  }
  delete saved.proteinSequences;
  const links = columns;
  saved.analysis.analysis.links = links;
  if (saved.figure?.linkEdits?.base !== manifest.linkBase) throw new Error('Project link edits do not match the archive');
  Object.defineProperty(saved, archiveMarker, { value: manifest.linkBase });
  return validateProject(saved);
}

export function downloadText(filename, text, type) {
  const url = URL.createObjectURL(text instanceof Blob ? text : new Blob([text], { type }));
  const download = document.createElement("a");
  download.href = url;
  download.download = filename;
  document.body.append(download);
  download.click();
  download.remove();
  setTimeout(() => URL.revokeObjectURL(url), 0);
}
