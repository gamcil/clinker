import { isFastaFile, isGffFile, fileStem } from "./input-files.mjs";
const WORKER_URL = new URL("./worker.js", import.meta.url);
const PARSE_BATCH_SIZE = 16;

export function parseInputFiles(
  files,
  settings,
  { onProgress, onPrefilterStart, onPrefilterProgress, onClusteringProgress },
  workflow,
) {
  const fasta = new Map(files.filter(isFastaFile).map(file => [fileStem(file.name), file]));
  const paired = new Set();
  const units = files.filter(file => !isFastaFile(file)).map(file => {
    const companion = isGffFile(file) ? fasta.get(fileStem(file.name)) : null;
    if (companion) paired.add(companion);
    return companion ? [file, companion] : [file];
  });
  for (const file of files.filter(isFastaFile)) if (!paired.has(file)) units.push([file]);
  const batches = [];
  for (let index = 0; index < units.length; index += PARSE_BATCH_SIZE) batches.push(units.slice(index, index + PARSE_BATCH_SIZE).flat());
  const coordinator = workflow.worker(WORKER_URL);
  const workers = [coordinator];
  const results = new Array(batches.length);
  let next = 0, nextAppend = 0, completed = 0, finished = 0, settled = false;
  return new Promise((resolve, reject) => {
    const startupTimeout = setTimeout(() => finish(reject, new Error("The analysis worker did not start. Reload the page and try again.")), 30000);
    const finish = (callback, value) => {
      if (settled) return;
      settled = true;
      clearTimeout(startupTimeout);
      workflow.signal.removeEventListener("abort", cancel);
      workers.forEach(worker => workflow.releaseWorker(worker));
      callback(value);
    };
    const cancel = () => finish(reject, workflow.signal.reason);
    workflow.signal.addEventListener("abort", cancel, { once: true });
    let wasmModule;
    function dispatch(worker) {
      if (settled || next >= batches.length) return;
      const index = next++;
      const batch = batches[index];
      worker.postMessage({ type: "parse-batch", prefilter: settings, files: batch, index, wasmModule }, batch.filter(file => ArrayBuffer.isView(file.bytes)).map(file => file.bytes.buffer));
    }
    function receive(worker, data) {
      if (settled) return;
      try {
        if (data.type === "error") finish(reject, new Error(data.message));
        else if (data.type === "parse-ready") {
          clearTimeout(startupTimeout);
          wasmModule = data.wasmModule;
          const count = Math.min(batches.length, Math.max(1, Math.min(navigator.hardwareConcurrency || 2, 4)));
          while (workers.length < count) {
            const extra = workflow.worker(WORKER_URL);
            workers.push(extra);
            setup(extra);
          }
          workers.forEach(dispatch);
        } else if (data.type === "batch-parsed") {
          results[data.index] = data.clusters;
          while (nextAppend < results.length && results[nextAppend]) {
            const clusters = results[nextAppend];
            results[nextAppend++] = null;
            coordinator.postMessage({ type: "append-clusters", clusters }, [clusters.buffer]);
          }
          completed += data.count;
          onProgress(completed, files.length);
          finished++;
          if (finished === batches.length) {
            if (settings.enabled || settings.clusterSimilar) onPrefilterStart();
            coordinator.postMessage({ type: "parse-finish" });
          } else dispatch(worker);
        } else if (data.type === "clustering-progress") onClusteringProgress(data);
        else if (data.type === "filter-progress") onPrefilterProgress(data.completed, data.total);
        else if (data.type === "parsed") finish(resolve, { ...data.parsed, wasmModule: data.wasmModule });
      } catch (error) { finish(reject, error); }
    }
    function setup(worker) {
      worker.onmessage = ({ data }) => receive(worker, data);
      worker.onerror = event => finish(reject, new Error(event.message || "Worker failed"));
      worker.onmessageerror = () => finish(reject, new Error("Could not read the analysis worker response."));
    }
    setup(coordinator);
    try { coordinator.postMessage({ type: "parse-start", prefilter: settings }); }
    catch (error) { finish(reject, error); }
  });
}

export function openAnalysisProject(file, workflow, onProgress) {
  return workflow.request(WORKER_URL, { type: "open-session", file }, onProgress);
}

export function scoreAnalysisProject(file, workflow) {
  return workflow.request(WORKER_URL, { type: "score-session", file });
}

export function postProcess({ links, ...options }, onProgress, workflow) {
  const buffers = Object.values(links).map(column => column.buffer);
  if (options.members) buffers.push(options.members.offsets.buffer, options.members.genes.buffer);
  return workflow.request(WORKER_URL, {
    type: "post-process",
    ...options,
    reportProgress: true,
    links,
  }, onProgress, [...new Set(buffers)]);
}
