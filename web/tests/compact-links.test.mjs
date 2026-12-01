import test from 'node:test';
import assert from 'node:assert/strict';
import { FactorisedMatches } from 'clustermap.js';
import { takeFactorisedMatches } from '../src/viewer/compact-links.mjs';

test('factorised conversion preserves directed links and owns transferred buffers', () => {
  const links = { geneClusterRanks: Uint32Array.of(0, 1), setOffsets: Uint32Array.of(0, 2),
    setGenes: Uint32Array.of(0, 1), querySet: Uint32Array.of(0), targetSet: Uint32Array.of(0),
    identity: Float32Array.of(0.75), similarity: Float32Array.of(0.8) };
  const session = { analysis: { clusters: [{ loci: [{ genes: [{}] }] }, { loci: [{ genes: [{}] }] }], links } };
  const base = takeFactorisedMatches(session, FactorisedMatches);
  assert.deepEqual(base.genes, ['gene-0-0-0', 'gene-1-0-0']);
  assert.equal([...base.linksForClusters(0, 1)].length, 1);
  assert.equal(links.setGenes.byteLength, 0);
  session.analysis.links = { geneClusterRanks: [0, 1], setOffsets: [0, 2], setGenes: [0, 1],
    querySet: [0], targetSet: [0], identity: [2], similarity: [0.8] };
  assert.equal(takeFactorisedMatches(session, FactorisedMatches), null);
});
