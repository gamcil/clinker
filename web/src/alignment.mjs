const WORKER_URL = new URL("./worker.js", import.meta.url);

function workerCount(taskCount, requestedWorkers) {
  if (requestedWorkers !== undefined) {
    if (!Number.isInteger(requestedWorkers) || requestedWorkers < 1) throw new Error('Worker count must be a positive integer');
    return Math.min(taskCount, requestedWorkers);
  }
  // Each worker owns a separate Wasm instance and its alignment buffers. A
  // modest cap avoids making many large DP matrices resident at once.
  return Math.min(taskCount, Math.max(1, Math.min(navigator.hardwareConcurrency || 2, 4)));
}

// Rust plans the batches; JavaScript only packs their proteins for transfer.
function* alignmentTiles(proteins, candidatePairs, batches, members, genes) {
  for (const batch of batches) {
    if (batch.kind === "cartesian") {
      const query = proteins.slice(batch.query.start, batch.query.end);
      const target = proteins.slice(batch.target.start, batch.target.end);
      const pairs = [];
        for (let q = batch.query.start; q < batch.query.end; q++) {
          for (let t = batch.target.start; t < batch.target.end; t++) {
            if (genes[members.genes[members.offsets[q]]].cluster < genes[members.genes[members.offsets[t + 1] - 1]].cluster) {
              pairs.push({ queryIndex: q - batch.query.start, targetIndex: query.length + t - batch.target.start });
            }
          }
        }
        yield {
          proteins: [...query, ...target], pairs,
          indexes: Uint32Array.from([...Array.from({ length: query.length }, (_, i) => batch.query.start + i),
            ...Array.from({ length: target.length }, (_, i) => batch.target.start + i)]),
          batch: { kind: "selected", pairs: { start: 0, end: pairs.length } },
          skipped: query.length * target.length - pairs.length,
        };
    } else {
      const proteinIndexes = new Map();
      const tileProteins = [];
      const indexes = [];
      const localIndex = index => {
        if (!proteinIndexes.has(index)) {
          proteinIndexes.set(index, tileProteins.length);
          tileProteins.push(proteins[index]);
          indexes.push(index);
        }
        return proteinIndexes.get(index);
      };
      const pairs = [];
      for (let i = batch.pairs.start; i < batch.pairs.end; i++) {
        const query = candidatePairs.query[i];
        const target = candidatePairs.target[i];
        pairs.push({ queryIndex: localIndex(query), targetIndex: localIndex(target) });
      }
      yield { proteins: tileProteins, indexes: Uint32Array.from(indexes), pairs, batch: { kind: "selected", pairs: { start: 0, end: pairs.length } } };
    }
  }
}

function analyseTilesInWorkerPool(
  prepared,
  identity,
  wasmModule,
  onProgress,
  workflow,
  requestedWorkers,
) {
  const { candidatePairs, alignmentBatches: batches, alignmentCounts: counts } = prepared;
  const proteins = prepared.uniqueProteins;
  const totalTiles = counts.batchCount;
  if (totalTiles === 0) return Promise.resolve({ links: { query: new Uint32Array(), target: new Uint32Array(), identity: new Float32Array(), similarity: new Float32Array() }, alignmentCount: 0 });
  const tiles = alignmentTiles(proteins, candidatePairs, batches, prepared.members, prepared.proteins);
  const totalPairs = candidatePairs?.query?.length ?? batches.reduce((sum, b) => sum + (b.query.end - b.query.start) * (b.target.end - b.target.start), 0);
  const workers = Array.from(
    { length: workerCount(totalTiles, requestedWorkers) },
    () => workflow.worker(WORKER_URL),
  );
  const linksByTask = new Array(totalTiles);
  const alignmentCountsByTask = new Array(totalTiles).fill(0);
  const processedPairsByTask = new Array(totalTiles).fill(0);
  const skippedByTask = new Array(totalTiles).fill(0);
  let nextTask = 0;
  let completed = 0;
  let processedPairs = 0;
  let settled = false;

  return new Promise((resolve, reject) => {
    const finish = error => {
      if (settled) return;
      settled = true;
      workflow.signal.removeEventListener("abort", cancel);
      workers.forEach(worker => workflow.releaseWorker(worker));
      if (error) reject(error);
      else {
        const length = linksByTask.reduce((sum, batch) => sum + batch.query.length, 0);
        const links = { query: new Uint32Array(length), target: new Uint32Array(length),
          identity: new Float32Array(length), similarity: new Float32Array(length) };
        let offset = 0;
        for (const batch of linksByTask) {
          for (const key of Object.keys(links)) links[key].set(batch[key], offset);
          offset += batch.query.length;
        }
        resolve({
          links,
          alignmentCount: alignmentCountsByTask.reduce((sum, count) => sum + count, 0),
        });
      }
    };

    const cancel = () => finish(workflow.signal.reason);
    workflow.signal.addEventListener("abort", cancel, { once: true });
    const reportTaskProgress = (taskIndex, count) => {
      const next = Math.max(processedPairsByTask[taskIndex], count + skippedByTask[taskIndex]);
      processedPairs += next - processedPairsByTask[taskIndex];
      processedPairsByTask[taskIndex] = next;
      onProgress(processedPairs, totalPairs);
    };
    const dispatch = worker => {
      if (settled || nextTask === totalTiles) return;
      const taskIndex = nextTask++;
      try {
        const tile = tiles.next().value;
        processedPairsByTask[taskIndex] = 0;
        skippedByTask[taskIndex] = tile.skipped || 0;
        if (tile.skipped) reportTaskProgress(taskIndex, 0);
        worker.postMessage({ type: "analyse-batch", ...tile, identity, taskIndex, wasmModule }, [tile.indexes.buffer]);
      } catch (error) { finish(error); }
    };

    workers.forEach(worker => {
      worker.onmessage = ({ data }) => {
        if (settled) return;
        if (data.type === "error") {
          finish(new Error(data.message));
          return;
        }

        if (data.type === "tile-progress") {
          reportTaskProgress(data.taskIndex, data.processedPairs);
          return;
        }

        if (data.type !== "tile-result") return;
        linksByTask[data.taskIndex] = data.links;
        alignmentCountsByTask[data.taskIndex] = data.alignmentCount || 0;
        reportTaskProgress(
          data.taskIndex,
          data.pairCount ?? 0,
        );
        completed += 1;
        if (completed === totalTiles) finish();
        else dispatch(worker);
      };
      worker.onerror = event => finish(new Error(event.message || "Worker failed"));
      worker.onmessageerror = () => finish(new Error("Could not read the analysis worker response."));
      dispatch(worker);
    });
  });
}


export { analyseTilesInWorkerPool };
