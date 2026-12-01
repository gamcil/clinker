import { FactorisedMatches } from 'clustermap.js';
import { parseTwoColumnCsv } from "../src/delimited.mjs";
import { parseAnnotationTable } from "../src/annotation-import.mjs";
import test from "node:test";
import assert from "node:assert/strict";
import { similarityCsv, validateProject, displayedClusterOrder, createCompactProjectStream } from "../src/viewer/project.mjs";

test("CSV follows edited names, order and deleted clusters while retaining analysis indices", () => {
  const matrix = { count: 3, queryCoverage: [0.8, 0.8, 0.8], targetCoverage: [0.6, 0.6, 0.6] };
  const project = { data: { clusters: ['A, one', 'B', 'C'].map((name, index) => ({ uid: `cluster-${index}`, name })) }, state: { clusterOrder: [] } };
  assert.deepEqual(displayedClusterOrder(project), ['cluster-0', 'cluster-1', 'cluster-2']);
  project.state.clusterOrder = ['cluster-2', 'cluster-0', 'cluster-1'];
  assert.equal(similarityCsv(matrix, project).split('\n')[1], '2,"A, one",0,3,B,1,0.8,0.6,0.8,0.19999999999999996');
  project.data.clusters.splice(1, 1);
  project.data.clusters[0].name = 'Renamed';
  project.state.clusterOrder.pop();
  const csv = similarityCsv(matrix, project).trim().split('\n');
  assert.equal(csv.length, 2);
  assert.equal(csv[1], '2,Renamed,0,1,C,2,0.8,0.6,0.8,0.19999999999999996');
  project.data.clusters[0].uid = 'missing';
  assert.throws(() => similarityCsv(matrix, project), /cluster IDs/);
});

function project() {
  const locus = { uid: 'locus-0-0', start: 0, end: 30, genes: [
    { uid: 'gene-0-0-0', start: 0, end: 9 },
    { uid: 'gene-0-0-1', start: 10, end: 20 },
  ] };
  return { format: 'clinker-project', version: 3,
    analysis: { analysis: { clusters: [{ loci: [{ genes: [{}, {}] }] }] } },
    figure: { format: 'clinker-project', version: 1,
      data: { clusters: [{ uid: 'cluster-0', loci: [locus] }], groups: [] }, config: {},
      state: { version: 2, clusterOrder: [] }, linkEdits: { version: 1, base: 'test', deleted: [], updates: [] } },
  };
}

test('compact project rejects invalid figures and coordinates', () => {
  const previous = project();
  previous.figure.format = 'clustermap-compact-figure';
  assert.equal(validateProject(previous).figure.format, 'clinker-project');
  const invalid = project();
  invalid.figure.data.clusters[0].loci[0].genes[0].end = -1;
  assert.throws(() => validateProject(invalid), /coordinates/);
  assert.throws(() => validateProject(null), /not a clinker project/);
  const old = project(); old.version = 2;
  assert.throws(() => validateProject(old), /not a clinker project/);
});

test("CSV imports share quoted-field parsing and retain their format validation", () => {
  const rows = '\uFEFF"gene,1","enzyme ""A"""\r\n"gene2","line1\nline2"\r\n';
  const expected = [["gene,1", 'enzyme "A"'], ["gene2", "line1\nline2"]];
  assert.deepEqual(parseTwoColumnCsv(rows, "Gene functions"), expected);
  assert.deepEqual(parseAnnotationTable(`source_file,label\r\n${rows.replace(/^\uFEFF/, "")}`, ",").records, expected);
  assert.throws(() => parseTwoColumnCsv('gene,"bad"text', "Gene functions"), /after a quoted field/);
  assert.throws(() => parseTwoColumnCsv("gene,", "Gene functions"), /two non-empty columns/);
  assert.throws(() => parseAnnotationTable("name,NAME\na,b", ","), /unique/);
});

test('project export streams bounded chunks and supports cancellation', async () => {
  const saved = project();
  saved.analysis.analysis.clusters[0].loci[0].genes.forEach(gene => { gene.translation = 'MST'; });
  let reads = 0;
  const columns = { geneClusterRanks: Uint32Array.of(0, 0), setOffsets: Uint32Array.of(0, 2),
    setGenes: Uint32Array.of(0, 1), querySet: Uint32Array.of(0), targetSet: Uint32Array.of(0),
    identity: Float32Array.of(0.75), similarity: Float32Array.of(0.8) };
  const source = new FactorisedMatches({ genes: ['gene-0-0-0', 'gene-0-0-1'], ...columns });
  saved.figure.linkEdits.base = source.fingerprint;
  const base = { isUnedited: true, fingerprint: source.fingerprint, columnLengths: source.columnLengths,
    columnChunks(name) { reads++; return source.columnChunks(name); } };
  const figure = new Blob([JSON.stringify(saved.figure)]);
  const stream = createCompactProjectStream(figure, saved.analysis, {}, base);
  const reader = stream.getReader();
  const chunks = [];
  for (;;) {
    const { value, done } = await reader.read();
    if (done) break;
    chunks.push(value);
  }
  assert.ok(chunks.length > 4);
  const { parseProjectFile } = await import('../src/viewer/project.mjs');
  const restored = await parseProjectFile(new Blob(chunks));
  assert.deepEqual([...restored.analysis.analysis.links.setGenes], [0, 1]);
  assert.ok(Math.abs(restored.analysis.analysis.links.similarity.at(-1) - 0.8) < 0.00001);
  assert.equal(restored.analysis.analysis.clusters[0].loci[0].genes[1].translation, 'MST');
  const archive = new Uint8Array(await new Blob(chunks).arrayBuffer());
  await assert.rejects(parseProjectFile(new Blob([archive.subarray(0, archive.length - 1)])), /Incomplete project archive/);
  const damaged = archive.slice(), view = new DataView(damaged.buffer);
  const directory = view.getUint32(damaged.length - 22 + 16, true);
  view.setUint32(directory + 16, view.getUint32(directory + 16, true) ^ 1, true);
  await assert.rejects(parseProjectFile(new Blob([damaged])), /checksum mismatch/);
  const brokenStream = archive.slice();
  const streamView = new DataView(brokenStream.buffer);
  let at = directory, found = false;
  while (streamView.getUint32(at, true) === 0x02014b50) {
    const nameLength = streamView.getUint16(at + 28, true);
    const extraLength = streamView.getUint16(at + 30, true);
    const commentLength = streamView.getUint16(at + 32, true);
    const name = new TextDecoder().decode(brokenStream.subarray(at + 46, at + 46 + nameLength));
    if (name === 'links/identity.bin') {
      const local = streamView.getUint32(at + 42, true);
      const dataStart = local + 30 + streamView.getUint16(local + 26, true) + streamView.getUint16(local + 28, true);
      brokenStream[dataStart] = 0xff;
      found = true;
      break;
    }
    at += 46 + nameLength + extraLength + commentLength;
  }
  assert.ok(found);
  await assert.rejects(parseProjectFile(new Blob([brokenStream])), /corrupted or incomplete/);
  reads = 0;
  const cancelled = createCompactProjectStream(figure, saved.analysis, {}, base).getReader();
  await cancelled.read();
  await cancelled.cancel();
  assert.ok(reads < 7);
});

test('project file input rejects JSON and gzip', async () => {
  const { parseProjectFile } = await import('../src/viewer/project.mjs');
  await assert.rejects(parseProjectFile(new Blob([JSON.stringify(project())])), /project archive/);
  await assert.rejects(parseProjectFile(new Blob([new Uint8Array([0x1f, 0x8b])])), /project archive/);
});
