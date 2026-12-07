import init, {
  AlignmentWorker,
  BrowserFileParser,
  open_session,
  validate_session,
  post_process,
} from "./pkg/clinker_wasm.js";

const wasmUrl = new URL("./pkg/clinker_wasm_bg.wasm", import.meta.url);
let wasmModule = null;
let wasm = null;
let fileParser = null;
let alignmentWorker = null;

async function compileWasmModule() {
  const response = await fetch(wasmUrl);
  if (!response.ok) {
    throw new Error(`Could not load the analysis module (${response.status} ${response.statusText})`);
  }
  return WebAssembly.compile(await response.arrayBuffer());
}

function initializeWasm(module) {
  if (!wasm) {
    wasm = (async () => {
      wasmModule = module || await compileWasmModule();
      return init({ module_or_path: wasmModule });
    })();
  }
  return wasm;
}

function releaseFileParser() {
  if (!fileParser) return;
  fileParser.free();
  fileParser = null;
}

function transferAnalysisLinks(result) {
  const links = result.analysisSession.analysis.links;
  self.postMessage({ type: 'post-process', result },
    [...Object.values(links).map(column => column.buffer),
      result.similarityMatrix.queryCoverage.buffer, result.similarityMatrix.targetCoverage.buffer]);
}

self.onmessage = async ({ data }) => {
  try {
    await initializeWasm(data.wasmModule);
    if (data.type === "parse-start") {
      releaseFileParser();
      fileParser = new BrowserFileParser(data.prefilter);
      self.postMessage({ type: "parse-ready", wasmModule });
    } else if (data.type === "parse-batch") {
      const parser = new BrowserFileParser(data.prefilter);
      try {
        for (const file of data.files) {
          const input = ArrayBuffer.isView(file.bytes) ? file : { name: file.name, bytes: new Uint8Array(await file.arrayBuffer()) };
          parser.parse_file(input);
        }
        const clusters = parser.take_clusters();
        self.postMessage({ type: "batch-parsed", index: data.index, count: data.files.length, clusters }, [clusters.buffer]);
      } finally { parser.free(); }
    } else if (data.type === "append-clusters") {
      if (!fileParser) throw new Error("file parser has not been started");
      fileParser.append_clusters(data.clusters);
    } else if (data.type === "parse-file") {
      if (!fileParser) throw new Error("file parser has not been started");
      fileParser.parse_file(data.file);
      self.postMessage({ type: "file-parsed", fileIndex: data.fileIndex });
    } else if (data.type === "parse-finish") {
      if (!fileParser) throw new Error("file parser has not been started");
      const filterProgress = progress => self.postMessage({
        type: progress.stage === "clustering" ? "clustering-progress" : "filter-progress",
        ...progress,
      });
      const parsed = fileParser.finish(filterProgress);
      releaseFileParser();
      const candidateBuffers = parsed.candidatePairs?.query ? [parsed.candidatePairs.query.buffer, parsed.candidatePairs.target.buffer] : [];
      if (parsed.members) candidateBuffers.push(parsed.members.offsets.buffer, parsed.members.genes.buffer);
      self.postMessage({ type: "parsed", parsed, wasmModule }, candidateBuffers);
    } else if (data.type === "analyse-batch") {
      alignmentWorker ||= new AlignmentWorker();
      const progress = processedPairs => self.postMessage({
        type: "tile-progress",
        taskIndex: data.taskIndex,
        processedPairs,
      });
      const result = alignmentWorker.analyse_batch(data.proteins, data.batch, data.pairs, data.identity, progress);
      const links = result.links;
      const query = Uint32Array.from(links.query, index => data.indexes[index]);
      const target = Uint32Array.from(links.target, index => data.indexes[index]);
      const identity = Float32Array.from(links.identity);
      const similarity = Float32Array.from(links.similarity);
      self.postMessage({
        type: "tile-result",
        links: { query, target, identity, similarity },
        alignmentCount: result.alignmentCount,
        taskIndex: data.taskIndex,
        pairCount: result.pairCount,
      }, [query.buffer, target.buffer, identity.buffer, similarity.buffer]);
    } else if (data.type === "post-process") {
      const progress = data.reportProgress
        ? update => self.postMessage({ type: "post-process-progress", ...update })
        : () => {};
      const result = post_process(
        data.layout,
        data.proteins,
        data.links,
        data.members,
        data.groupDefinitions,
        data.settings,
        data.useFileOrder,
        progress,
      );
      transferAnalysisLinks(result);
    } else if (data.type === "open-session") {
      const { parseProjectFile, archiveMarker } = await import('./viewer/project.mjs');
      self.postMessage({ type: "post-process-progress", stage: "reading" });
      const saved = await parseProjectFile(data.file);
      self.postMessage({ type: "post-process-progress", stage: "validating" });
      validate_session(saved.analysis);
      const archiveBase = saved[archiveMarker] || null;
      const links = saved.analysis.analysis.links;
      const transfer = Object.values(links)
        .filter(ArrayBuffer.isView).map(column => column.buffer);
      self.postMessage({ type: "post-process", result: { saved, archiveBase } }, [...new Set(transfer)]);
    } else if (data.type === "score-session") {
      const { parseProjectFile } = await import('./viewer/project.mjs');
      const saved = await parseProjectFile(data.file);
      const result = open_session(saved.analysis);
      self.postMessage({ type: "post-process", result }, [result.similarityMatrix.queryCoverage.buffer, result.similarityMatrix.targetCoverage.buffer]);
    } else {
      throw new Error("Unsupported worker request. Reload the page and try again.");
    }
  } catch (error) {
    releaseFileParser();
    self.postMessage({ type: "error", message: String(error) });
  }
};
