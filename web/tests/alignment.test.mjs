import test from 'node:test';
import assert from 'node:assert/strict';
import { analyseTilesInWorkerPool } from '../src/alignment.mjs';

test('alignment batches preserve order and map local indices to global proteins', async () => {
  const controller = new AbortController();
  const workflow = {
    signal: controller.signal,
    worker() {
      return {
        postMessage(message) {
          const { taskIndex, indexes } = message;
          setTimeout(() => this.onmessage({ data: { type: 'tile-result', taskIndex,
            links: { query: Uint32Array.of(indexes[0]), target: Uint32Array.of(indexes[1]),
              identity: Float32Array.of(taskIndex ? 0.5 : 0.75), similarity: Float32Array.of(1) },
            alignmentCount: 1, pairCount: 1 } }), taskIndex ? 0 : 10);
        },
      };
    },
    releaseWorker() {},
  };
  const prepared = { proteins: [{}, {}, {}, {}], uniqueProteins: [{}, {}, {}, {}],
    candidatePairs: { query: Uint32Array.of(0, 3), target: Uint32Array.of(2, 1) },
    alignmentBatches: [
      { kind: 'selected', pairs: { start: 0, end: 1 } },
      { kind: 'selected', pairs: { start: 1, end: 2 } },
    ], alignmentCounts: { batchCount: 2, plannedPairs: 2 } };
  const result = await analyseTilesInWorkerPool(prepared, 0.3, null, () => {}, workflow, 2);
  assert.deepEqual([...result.links.query], [0, 3]);
  assert.deepEqual([...result.links.target], [2, 1]);
  assert.deepEqual([...result.links.identity], [0.75, 0.5]);
  assert.equal(result.alignmentCount, 2);
});

test('deduplicated candidates use unique sequence indices and report distinct work', async () => {
  const controller = new AbortController();
  const workflow = {
    signal: controller.signal,
    worker() {
      return {
        postMessage(message) {
          assert.deepEqual(message.pairs, [{ queryIndex: 0, targetIndex: 1 }, { queryIndex: 1, targetIndex: 0 }]);
          assert.deepEqual([...message.indexes], [1, 0]);
          queueMicrotask(() => this.onmessage({ data: { type: 'tile-result', taskIndex: message.taskIndex,
            links: { query: Uint32Array.of(1, 0), target: Uint32Array.of(0, 1), identity: Float32Array.of(0.5, 0.75), similarity: Float32Array.of(1, 1) },
            alignmentCount: 2, pairCount: 2 } }));
        },
      };
    },
    releaseWorker() {},
  };
  const prepared = { proteins: [{}, {}, {}, {}], uniqueProteins: [{}, {}],
    candidatePairs: { query: Uint32Array.of(1, 0), target: Uint32Array.of(0, 1) },
    alignmentBatches: [{ kind: 'selected', pairs: { start: 0, end: 2 } }],
    alignmentCounts: { batchCount: 1, plannedPairs: 12 } };
  const progress = [];
  const result = await analyseTilesInWorkerPool(prepared, 0.3, null, (...args) => progress.push(args), workflow, 1);
  assert.equal(result.alignmentCount, 2);
  assert.deepEqual([...result.links.query], [1, 0]);
  assert.deepEqual(progress.at(-1), [2, 2]);
});

test('unfiltered tiles skip pairs with no eligible cross-cluster genes', async () => {
  const controller = new AbortController();
  const workflow = {
    signal: controller.signal,
    worker() {
      return { postMessage(message) {
        assert.deepEqual(message.pairs, [{ queryIndex: 0, targetIndex: 3 }]);
        queueMicrotask(() => this.onmessage({ data: { type: 'tile-result', taskIndex: message.taskIndex,
          links: { query: Uint32Array.of(0), target: Uint32Array.of(1), identity: Float32Array.of(1), similarity: Float32Array.of(1) },
          alignmentCount: 1, pairCount: 1 } }));
      } };
    },
    releaseWorker() {},
  };
  const prepared = { proteins: [{ cluster: 0 }, { cluster: 1 }], uniqueProteins: [{}, {}], members: { offsets: Uint32Array.of(0, 1, 2), genes: Uint32Array.of(0, 1) },
    alignmentBatches: [{ kind: 'cartesian', query: { start: 0, end: 2 }, target: { start: 0, end: 2 } }],
    alignmentCounts: { batchCount: 1, plannedPairs: 1 } };
  const progress = [];
  const result = await analyseTilesInWorkerPool(prepared, 0.3, null, (...args) => progress.push(args), workflow, 1);
  assert.equal(result.alignmentCount, 1);
  assert.deepEqual(progress.at(-1), [4, 4]);
});
