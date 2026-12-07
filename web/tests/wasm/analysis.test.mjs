import { validateTree } from '../../src/viewer/tree.mjs';
import test from 'node:test';
import { FactorisedMatches } from 'clustermap.js';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { initSync, BrowserFileParser, AlignmentWorker, post_process as post_process_columns, open_session } from '../../dist/pkg/clinker_wasm.js';

initSync({ module: readFileSync(new URL('../../dist/pkg/clinker_wasm_bg.wasm', import.meta.url)) });
const fixture = name => readFileSync(new URL(`../../../crates/clinker-core/tests/fixtures/${name}`, import.meta.url));
const settings = { enabled: false, kmerSize: 5, minSharedKmers: 8, identityCutoff: 0.3, genbank: { ranges: [], asSeparateClusters: false, setOrigin: true } };
function post_process(layout, proteins, links, ...rest) {
  if (Array.isArray(links)) {
    const index = ref => proteins.findIndex(p => p.cluster === ref.cluster && p.locus === ref.locus && p.gene === ref.gene);
    links = { query: links.map(link => index(link.query)), target: links.map(link => index(link.target)),
      identity: links.map(link => link.identity), similarity: links.map(link => link.similarity) };
  }
  return post_process_columns(layout, proteins, links, undefined, ...rest);
}
const genbank = (name, translation, record = 'TEST') => ({ name, bytes: new TextEncoder().encode(`LOCUS       ${record.padEnd(26)}42 bp    DNA     linear   UNA 01-JAN-2000\nFEATURES             Location/Qualifiers\n     CDS             1..42\n                     /locus_tag="gene"\n                     /translation="${translation}"\nORIGIN\n        1 atgatgatgatgatgatgatgatgatgatgatgatgatgatg\n//\n`) });
function parse(files, options = settings) {
  const parser = new BrowserFileParser(options);
  try {
    for (const file of files) parser.parse_file(file);
    return parser.finish(() => {});
  } finally { parser.free(); }
}

function jsonSession(session) {
  return JSON.parse(JSON.stringify(session, (_key, value) => ArrayBuffer.isView(value) ? Array.from(value) : value));
}

function expandedLinks(session) {
  const genes = [];
  session.analysis.clusters.forEach((c, ci) => c.loci.forEach((l, li) => l.genes.forEach((_, gi) => genes.push(`gene-${ci}-${li}-${gi}`))));
  const base = new FactorisedMatches({ genes, ...session.analysis.links });
  const links = [];
  for (let i = 0; i < session.analysis.clusters.length; i++) for (let j = i + 1; j < session.analysis.clusters.length; j++) {
    for (const link of base.linksForClusters(i, j)) links.push([link.query.uid, link.target.uid, link.identity, link.similarity]);
  }
  return links.sort((a, b) => JSON.stringify(a).localeCompare(JSON.stringify(b)));
}

test('optional protein clustering combines near-identical sequences and records the setting', () => {
  const a = 'MSTAVKDLGYRQPEFNVWCMSTAVKDLGYRQPEFNVWC';
  const b = `${a.slice(0, 20)}A${a.slice(21)}`;
  const options = { ...settings, clusterSimilar: true };
  const parsed = parse([genbank('a.gbk', a), genbank('b.gbk', b)], options);
  assert.equal(parsed.alignmentCounts.distinctProteins, 2);
  assert.equal(parsed.alignmentCounts.representatives, 1);
  assert.equal(parsed.alignmentCounts.clusteringAlignments, 1);
  assert.deepEqual([...parsed.members.genes], [0, 1]);
  const links = { query: [0], target: [0], identity: [1], similarity: [1] };
  const result = post_process_columns(parsed.layout, parsed.proteins, links, parsed.members, [], options, true, () => {});
  assert.equal(result.analysisSession.alignment.cluster_similar, true);
  assert.equal(expandedLinks(result.analysisSession).length, 1);
  assert.doesNotThrow(() => open_session(jsonSession(result.analysisSession)));
  const stricter = { ...options, clusterIdentity: 99 };
  const parsed99 = parse([genbank('a.gbk', a), genbank('b.gbk', b)], stricter);
  assert.equal(parsed99.alignmentCounts.representatives, 2);
  const result99 = post_process_columns(parsed99.layout, parsed99.proteins,
    { query: [], target: [], identity: [], similarity: [] }, parsed99.members, [], stricter, true, () => {});
  assert.equal(result99.analysisSession.alignment.cluster_identity, 99);
  assert.doesNotThrow(() => open_session(jsonSession(result99.analysisSession)));
});

test('clustering reports incremental progress and final counts before filtering', () => {
  const a = 'MSTAVKDLGYRQPEFNVWCMSTAVKDLGYRQPEFNVWC';
  const b = `${a.slice(0, 20)}A${a.slice(21)}`;
  const parser = new BrowserFileParser({ ...settings, enabled: true, clusterSimilar: true });
  try {
    parser.parse_file(genbank('a.gbk', a));
    parser.parse_file(genbank('b.gbk', b));
    const events = [];
    parser.finish(event => events.push(event));
    const clustering = events.filter(event => event.stage === 'clustering');
    assert.deepEqual(clustering.map(event => event.completed), [0, 1, 2]);
    assert.deepEqual(clustering.at(-1), { stage: 'clustering', completed: 2, total: 2, representatives: 1, alignments: 1 });
    assert.ok(events.findIndex(event => event.stage === 'filter') > events.indexOf(clustering.at(-1)));
  } finally { parser.free(); }
});

test('incremental WASM parsing and post-processing preserve mixed-format input order', () => {
  const parsed = parse([
    { name: 'features.gff3', bytes: fixture('features.gff3') },
    genbank('last.gbk', 'MSTAVKDLGYRQAA'),
    { name: 'features.fna', bytes: fixture('features.fna') },
    { name: 'offset.gff3', bytes: new TextEncoder().encode('##sequence-region seq 5000000001 5000000009\nseq\t.\tCDS\t5000000001\t5000000009\t.\t+\t0\tID=large\n##FASTA\n>seq\nATGGCTTAA\n') },
  ]);
  assert.deepEqual(parsed.layout.clusters.map(c => c.source_file), ['features.gff3', 'last.gbk', 'offset.gff3']);
  const invalid = [{ query: { cluster: 0, locus: 99, gene: 0 }, target: { cluster: 1, locus: 0, gene: 0 }, identity: 1, similarity: 1 }];
  assert.throws(() => post_process(parsed.layout, parsed.proteins, invalid, [], settings, true, () => {}), /invalid browser links|invalid query protein index/);
  const result = post_process(parsed.layout, parsed.proteins, [], [], settings, true, () => {});
  assert.deepEqual(result.plotData.clusters.map(c => c.source_file), ['features.gff3', 'last.gbk', 'offset.gff3']);
  assert.equal('translation' in parsed.layout.clusters[0].loci[0].genes[0], false);
  assert.equal(result.plotData.clusters[2].loci[0].start, 5000000000);
  assert.equal(result.plotData.clusters[2].loci[0].genes[0].end, 5000000009);
  assert.deepEqual(result.analysisSession.alignment, { mode: 'aligned', prefilter: undefined });
  const skipped = post_process(parsed.layout, parsed.proteins, [], [], { ...settings, noAlign: true }, true, () => {});
  assert.equal(skipped.analysisSession.alignment.mode, 'skipped');
  const legacy = jsonSession(result.analysisSession);
  delete legacy.alignment;
  assert.deepEqual(open_session(legacy).similarityMatrix, result.similarityMatrix);
  const reopened = open_session(jsonSession(result.analysisSession));
  assert.deepEqual(reopened.similarityMatrix, result.similarityMatrix);
});

test('parsed batches preserve mixed-format input order when merged', () => {
  const gff = { name: 'features.gff3', bytes: fixture('features.gff3') };
  const fasta = { name: 'features.fna', bytes: fixture('features.fna') };
  const gbk = genbank('last.gbk', 'MSTAVKDLGYRQAA');
  const expected = parse([gff, gbk, fasta]);
  const coordinator = new BrowserFileParser(settings);
  try {
    for (const files of [[gff, fasta], [gbk]]) {
      const parser = new BrowserFileParser(settings);
      try {
        for (const file of files) parser.parse_file(file);
        coordinator.append_clusters(parser.take_clusters());
      } finally { parser.free(); }
    }
    const actual = coordinator.finish(() => {});
    const normalizedLayout = value => {
      const copy = structuredClone(value);
      for (const cluster of copy.clusters) for (const locus of cluster.loci) for (const gene of locus.genes) {
        gene.names.sort((a, b) => JSON.stringify(a).localeCompare(JSON.stringify(b)));
      }
      return copy;
    };
    assert.deepEqual(normalizedLayout(actual.layout), normalizedLayout(expected.layout));
    assert.deepEqual(actual.proteins, expected.proteins);
    assert.deepEqual(actual.alignmentCounts, expected.alignmentCounts);
  } finally { coordinator.free(); }
});

test('prefilter and alignment agree on case and unsupported amino acids', () => {
  const files = [genbank('one.gbk', 'MOUSTAVKDLGYRQ'), genbank('two.gbk', 'mxxstavkdlgyrq')];
  assert.throws(() => parse(files, { ...settings, enabled: true, kmerSize: 0 }), /prefilter requires/);
  for (const kmerSize of [5, 6, 7, 8]) {
    const filteredSettings = { ...settings, enabled: true, kmerSize, minSharedKmers: kmerSize === 5 ? 8 : 2 };
    const parsed = parse(files, filteredSettings);
    const result = post_process(parsed.layout, parsed.proteins, [], [], filteredSettings, true, () => {});
    assert.deepEqual(result.analysisSession.alignment, { mode: 'aligned', prefilter: { kmerSize, minSharedKmers: filteredSettings.minSharedKmers } });
    assert.deepEqual(parsed.candidatePairs, { query: Uint32Array.of(0), target: Uint32Array.of(0) });
    assert.deepEqual(parsed.members, { offsets: Uint32Array.of(0, 2), genes: Uint32Array.of(0, 1) });
    const worker = new AlignmentWorker();
    try {
      const matches = worker.analyse_batch(parsed.uniqueProteins, parsed.alignmentBatches[0], [{ queryIndex: 0, targetIndex: 0 }], 0.3, () => {});
      const expanded = post_process_columns(parsed.layout, parsed.proteins, matches.links, parsed.members, [], filteredSettings, true, () => {});
      assert.deepEqual(expandedLinks(expanded.analysisSession), [['gene-0-0-0', 'gene-1-0-0', 1, 1]]);
    } finally { worker.free(); }
  }
  const parsed = parse(files);
  const worker = new AlignmentWorker();
  try {
    const matches = worker.analyse_batch(parsed.uniqueProteins, parsed.alignmentBatches[0], [], 0.3, () => {});
    assert.equal(matches.links.query.length, 1);
    assert.deepEqual(matches.links, { query: [0], target: [0], identity: [1], similarity: [1] });
    const groups = [{ label: 'Shared function', genes: ['gene'], colour: '#123456' }];
    const result = post_process_columns(parsed.layout, parsed.proteins, matches.links, parsed.members, groups, settings, true, () => {});
    assert.equal(Object.hasOwn(result.plotData, "links"), false);
    assert.deepEqual(expandedLinks(result.analysisSession), [['gene-0-0-0', 'gene-1-0-0', 1, 1]]);
    assert.deepEqual(result.analysisSession.groupDefinitions, groups);
    assert.ok(result.plotData.groups.some(group => group.label === 'Shared function' && group.colour === '#123456'));
    assert.deepEqual(open_session(jsonSession(result.analysisSession)).similarityMatrix, result.similarityMatrix);
  } finally { worker.free(); }
});

test('deduplicated browser alignments expand to the same directed gene links', () => {
  const files = ['MNTNAIQPIAWN', 'MGARFTQWIAY', 'MNTNAIQPIAWN', 'MGARFTQWIAY']
    .map((seq, i) => genbank(`${i}.gbk`, seq));
  const filtered = { ...settings, enabled: true, kmerSize: 2, minSharedKmers: 1, identityCutoff: 0.2 };
  const parsed = parse(files, filtered);
  const worker = new AlignmentWorker();
  try {
    const pairs = Array.from(parsed.candidatePairs.query, (queryIndex, i) => ({ queryIndex, targetIndex: parsed.candidatePairs.target[i] }));
    const dedup = worker.analyse_batch(parsed.uniqueProteins, parsed.alignmentBatches[0], pairs, 0.2, () => {});
    const result = post_process_columns(parsed.layout, parsed.proteins, dedup.links, parsed.members, [], filtered, true, () => {});
    const baseline = parse(files, { ...filtered, enabled: false });
    const links = { query: [], target: [], identity: [], similarity: [] };
    for (const batch of baseline.alignmentBatches) {
      const matches = worker.analyse_batch(baseline.uniqueProteins, batch, [], 0.2, () => {}).links;
      for (const key of Object.keys(links)) links[key].push(...matches[key]);
    }
    const expected = post_process_columns(baseline.layout, baseline.proteins, links, baseline.members, [], { ...filtered, enabled: false }, true, () => {});
    assert.deepEqual(expandedLinks(result.analysisSession), expandedLinks(expected.analysisSession));
    assert.ok(pairs.length < baseline.alignmentCounts.plannedPairs);
  } finally { worker.free(); }
});

test('explicit circular trim retains original coordinates despite automatic rotation', () => {
  const parsed = parse([{ name: 'circular.gbk', bytes: fixture('circular.gbk') }], {
    ...settings, genbank: { ...settings.genbank, ranges: [{ record: 'CIRCULAR', start: 9, end: 18 }] },
  });
  const locus = parsed.layout.clusters[0].loci[0];
  assert.deepEqual([locus.start, locus.end], [9, 18]);
  assert.deepEqual(locus.genes.map(g => [g.label, g.start, g.end]), [['middle', 9, 18]]);
});

test('record splitting options reach the incremental parser', () => {
  const bytes = Buffer.concat([genbank('x', 'MSTAVKDLGYRQAA', 'FIRST').bytes, genbank('x', 'MSTAVKDLGYRQAA', 'SECOND').bytes]);
  const parsed = parse([{ name: 'records.gbk', bytes }], { ...settings, genbank: { ...settings.genbank, asSeparateClusters: true } });
  assert.deepEqual(parsed.layout.clusters.map(c => c.name), ['FIRST', 'SECOND']);
});

test('incremental parsing applies frame, split CDS phase and genetic code to derived proteins', () => {
  const gff = '##gff-version 3\nseq\t.\tCDS\t1\t1\t.\t+\t2\tID=split;transl_table=4\nseq\t.\tCDS\t2\t11\t.\t+\t1\tID=split;transl_table=4\n##FASTA\n>seq\nCCATGTGATAA\n';
  const parsed = parse([
    { name: 'translation.gbk', bytes: fixture('translation.gbk') },
    { name: 'partial.gff3', bytes: new TextEncoder().encode(gff) },
  ]);
  assert.deepEqual(parsed.proteins.map(p => p.translation), ['MW', 'MW', 'MW']);
  const result = post_process(parsed.layout, parsed.proteins, [], [], settings, true, () => {});
  assert.deepEqual(result.analysisSession.analysis.clusters.flatMap(c => c.loci.flatMap(l => l.genes.map(g => g.translation))), ['MW', 'MW', 'MW']);
});


test('post-processing retains a renderer dendrogram only when similarity ordering runs', () => {
  const parsed = parse([genbank('a.gbk', 'MSTAVKDLGYRQAA'), genbank('b.gbk', 'MSTAVKDLGYRQAA'), genbank('c.gbk', 'MSTAVKDLGYRQAA')]);
  const ref = cluster => ({ cluster, locus: 0, gene: 0 });
  const links = [{ query: ref(0), target: ref(1), identity: 0.95, similarity: 0.95 }, { query: ref(1), target: ref(2), identity: 0.7, similarity: 0.7 }];
  const result = post_process(parsed.layout, parsed.proteins, links, [], settings, false, () => {});
  const tree = result.clusteringDendrogram;
  assert.deepEqual(validateTree(tree, new Set(result.plotData.clusters.map(c => c.uid))), result.clusterOrder.map(index => `cluster-${index}`));
  assert.deepEqual(tree.distance, { kind: 'mergeHeight', label: 'Ward merge height' });
  assert.ok(tree.nodes.filter(node => node.uid !== tree.root).every(node => Number.isFinite(node.branchLength) && node.branchLength >= 0));
  assert.equal(post_process(parsed.layout, parsed.proteins, links, [], settings, true, () => {}).clusteringDendrogram, undefined);
});


test('alignment workers preserve identical matches in Cartesian and selected batches', () => {
  const worker = new AlignmentWorker();
  try {
    assert.throws(() => worker.analyse_batch([], { kind: 'selected', pairs: { start: 0, end: 0 } }, [], NaN, () => {}), /identity cutoff/);
    for (const length of [3, 100, 5]) {
      const protein = { cluster: 0, locus: 0, gene: 0, translation: 'MSTAVKLMDEFGH'.repeat(8).slice(0, length) };
      const target = { ...protein, cluster: 1 };
      const tile = worker.analyse_batch([protein, target], { kind: 'cartesian', query: { start: 0, end: 1 }, target: { start: 1, end: 2 } }, [], 0.3, () => {});
      const pairs = worker.analyse_batch([protein, target], { kind: 'selected', pairs: { start: 0, end: 1 } }, [{ queryIndex: 0, targetIndex: 1 }], 0.3, () => {});
      assert.deepEqual(pairs, tile);
      assert.equal(tile.alignmentCount, 0);
      assert.equal(tile.links.query.length, 1);
      assert.equal(tile.links.identity[0], 1);
    }
    const parsed = parse([genbank('a.gbk', 'MSTAVKLMDEFGH'), genbank('b.gbk', 'MSTAVKLMDEFGH')]);
    assert.deepEqual(parsed.alignmentBatches, [{ kind: 'cartesian', query: { start: 0, end: 1 }, target: { start: 0, end: 1 } }]);
    assert.deepEqual(parsed.alignmentCounts, { possiblePairs: 1, plannedPairs: 1, batchCount: 1, distinctProteins: 1, representatives: 1, clusteringAlignments: 0, filterPossiblePairs: 0, filterCandidatePairs: 0 });
    assert.throws(() => worker.analyse_batch(parsed.proteins, { kind: 'selected', pairs: { start: 0, end: 1 } }, [], 0.3, () => {}), /out of bounds/);
    const filtered = parse([genbank('a.gbk', 'MSTAVKLMDEFGH'), genbank('b.gbk', 'MSTAVKLMDEFGH')], { ...settings, enabled: true });
    assert.deepEqual(filtered.alignmentBatches, [{ kind: 'selected', pairs: { start: 0, end: 1 } }]);
    assert.deepEqual(filtered.alignmentCounts, { possiblePairs: 1, plannedPairs: 1, batchCount: 1, distinctProteins: 1, representatives: 1, clusteringAlignments: 0, filterPossiblePairs: 0, filterCandidatePairs: 0 });
    const rejected = parse([genbank('a.gbk', 'MSTAVKLMDEFGH'), genbank('b.gbk', 'QQQQQQQQQQQQQ')], { ...settings, enabled: true });
    assert.deepEqual(rejected.alignmentCounts, { possiblePairs: 1, plannedPairs: 0, batchCount: 0, distinctProteins: 2, representatives: 2, clusteringAlignments: 0, filterPossiblePairs: 1, filterCandidatePairs: 0 });
  } finally { worker.free(); }
});

test('saved analysis accepts typed compact columns', () => {
  const parsed = parse([genbank('one.gbk', 'MSTAVKDLGYRQAA'), genbank('two.gbk', 'MSTAVKDLGYRQAA')]);
  const ref = cluster => ({ cluster, locus: 0, gene: 0 });
  const result = post_process(parsed.layout, parsed.proteins,
    [{ query: ref(0), target: ref(1), identity: 0.75, similarity: 0.8 }], [], settings, true, () => {});
  const session = result.analysisSession, links = session.analysis.links;
  assert.deepEqual(open_session(session).similarityMatrix, result.similarityMatrix);
});

test('post-processing validates transferable link columns', () => {
  const parsed = parse([genbank('one.gbk', 'MSTAVKDLGYRQAA'), genbank('two.gbk', 'MSTAVKDLGYRQAA')]);
  const columns = { query: Uint32Array.of(0), target: Uint32Array.of(1),
    identity: Float32Array.of(0.75), similarity: Float32Array.of(0.8) };
  const result = post_process_columns(parsed.layout, parsed.proteins, columns, undefined, [], settings, true, () => {});
  assert.deepEqual(result.analysisSession.analysis.links.querySet, Uint32Array.of(0));
  assert.deepEqual(result.analysisSession.analysis.links.targetSet, Uint32Array.of(1));
  const badMembers = { offsets: Uint32Array.of(0, 2, 1), genes: Uint32Array.of(0) };
  assert.throws(() => post_process_columns(parsed.layout, parsed.proteins, columns, badMembers, [], settings, true, () => {}), /invalid sequence membership offsets/);
  assert.throws(() => post_process_columns(parsed.layout, parsed.proteins, { ...columns, target: new Uint32Array() }, undefined, [], settings, true, () => {}), /different lengths/);
  assert.throws(() => post_process_columns(parsed.layout, parsed.proteins, { ...columns, query: Uint32Array.of(9) }, undefined, [], settings, true, () => {}), /invalid sequence match index/);
});

test('post-processing rejects duplicate sequence members', () => {
  const parsed = parse([genbank('one.gbk', 'MSTAVKDLGYRQAA'), genbank('two.gbk', 'MSTAVKDLGYRQAA')]);
  const links = { query: Uint32Array.of(0), target: Uint32Array.of(1), identity: Float32Array.of(1), similarity: Float32Array.of(1) };
  const members = { offsets: Uint32Array.of(0, 2, 3), genes: Uint32Array.of(0, 0, 1) };
  assert.throws(() => post_process_columns(parsed.layout, parsed.proteins, links, members, [], settings, true, () => {}), /sorted and unique/);
});
