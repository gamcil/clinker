import { mountRunInputs } from "./run-inputs.mjs";
import { parseInputFiles, postProcess, openAnalysisProject, scoreAnalysisProject } from "./analysis.mjs";
import { takeFactorisedMatches } from "./viewer/compact-links.mjs";
import { analyseTilesInWorkerPool } from "./alignment.mjs";
import { archiveMarker } from "./viewer/project.mjs";
import { Workflow } from "./workflow.mjs";
import { mountTreeImport } from "./tree-import.mjs";
import { mountAnnotationImport } from "./annotation-import.mjs";
import { bindInputTree } from "./viewer/tree.mjs";
import { createViewer } from "./viewer/viewer.mjs";
import { readThemePreference, mountViewerControls } from "./viewer/controls.mjs";
import { createPlotStatus } from "./viewer/status.mjs";
import { mountTour } from "./viewer/tour.mjs";

const analyseButton = document.querySelector("#analyse");
const exampleButton = document.querySelector("#load-example");
const matrixButton = document.querySelector("#download-matrix");
const svgButton = document.querySelector("#download-svg");
const projectButton = document.querySelector("#download-project");
const loadClinkerFileButton = document.querySelector("#load-clinker-file");
const openProjectStartButton = document.querySelector("#open-project-start");
const plotActions = document.querySelector("#plot-actions");
const clinkerFileInput = document.querySelector("#clinker-file");
const plotEditor = document.querySelector("#plot-editor");
const editPlotButton = document.querySelector("#edit-plot");
const annotationImportButton = document.querySelector("#import-annotations");
const addDataMenu = document.querySelector("#add-data-menu");
const treeButton = document.querySelector("#manage-tree");
const plotOrder = document.querySelector("#plot-order");
const runPanel = document.querySelector("#run-panel");
const newRunButton = document.querySelector("#new-run");
const cancelRunButton = document.querySelector("#cancel-run");
const runFeedback = document.querySelector("#run-feedback");
const runStepsElement = document.querySelector("#run-steps");
const runSteps = new Map([...document.querySelectorAll("[data-run-step]")].map(step => [
  step.dataset.runStep,
  {
    element: step,
    result: step.querySelector(".step-result"),
    progress: step.querySelector("progress"),
  },
]));
const runStatus = document.querySelector("#run-status");
const setPlotStatus = createPlotStatus(document.querySelector("#plot-status"));
const plotElement = document.querySelector("#plot");
const plotStage = document.querySelector(".plot-stage");
const viewer = createViewer({ plot: plotElement, stage: plotStage, editor: plotEditor, appearance: readThemePreference() });
const tour = mountTour({ viewer, onError: setPlotStatus });
let latestSimilarity = null;
let similaritySource = null;
let similarityPending = false;
let activeWorkflow = null;
let treeImport = null;
const runInputs = mountRunInputs(runPanel, {
  onChange: syncControls,
  onInputsChanged: () => treeImport?.inputsChanged(),
  onError: message => setRunStatus(message, { tone: "error" }),
});
const EXAMPLE_FILES = [
  "P. vexata CBS 129021.gbk",
  "A. versicolor CBS 583.65.gbk",
  "A. mulundensis DSM 5745.gbk",
  "A. burnettii MST-FP2249.gbk",
  "A. alliaceus CBS 536.65.gbk",
];

function syncControls() {
  const busy = activeWorkflow !== null;
  const hasPlot = Boolean(viewer.chart.data());
  runInputs.setDisabled(busy);
  analyseButton.disabled = busy || !runInputs.ready || !(treeImport?.runReady() ?? true);
  for (const button of [exampleButton, loadClinkerFileButton, openProjectStartButton, newRunButton]) button.disabled = busy;
  matrixButton.disabled = busy || similarityPending || !hasPlot || (!latestSimilarity && !similaritySource);
  svgButton.disabled = busy || !hasPlot;
  projectButton.disabled = busy || !hasPlot || !viewer.analysis;
  editPlotButton.disabled = busy || !hasPlot;
  treeButton.disabled = busy || !hasPlot;
  annotationImportButton.disabled = busy || !hasPlot;
  plotActions.hidden = !hasPlot;
  editPlotButton.hidden = !hasPlot;
  newRunButton.hidden = !hasPlot;
  newRunButton.setAttribute("aria-expanded", String(!runPanel.hidden));
  plotActions.inert = busy;
  plotOrder.inert = busy || !hasPlot;
  if (busy) { addDataMenu.open = false; plotOrder.open = false; }
  cancelRunButton.hidden = !busy && (!hasPlot || runPanel.hidden);
  cancelRunButton.textContent = busy ? "Cancel" : "Back to plot";
  document.querySelector(".run-card").classList.toggle("is-busy", busy);
}

async function runWorkflow(task, failureMessage) {
  if (activeWorkflow) return;
  treeImport.close();
  const workflow = new Workflow();
  const trigger = document.activeElement;
  openRunPanel();
  activeWorkflow = workflow;
  syncControls();
  cancelRunButton.focus();
  let completed = false;
  try {
    completed = await task(workflow) === true;
    workflow.throwIfCancelled();
  } catch (error) {
    const cancelled = workflow.signal.aborted;
    for (const step of runSteps.values()) {
      if (step.element.dataset.state !== "active") continue;
      step.element.dataset.state = cancelled ? "cancelled" : "error";
      step.progress.hidden = true;
    }
    setRunStatus(cancelled ? "Cancelled. You can change your settings and try again." : `${failureMessage}: ${error.message || String(error)}`, {
      tone: cancelled ? "" : "error",
      preserveSteps: true,
    });
    completed = false;
  } finally {
    workflow.dispose();
    activeWorkflow = null;
    syncControls();
    if (completed) {
      closeRunPanel();
      editPlotButton.focus();
      tour.offer();
    } else if (trigger instanceof HTMLElement && !trigger.disabled && trigger.getClientRects().length) {
      trigger.focus();
    }
  }
}

function resetRunSteps() {
  for (const step of runSteps.values()) {
    step.element.dataset.state = "waiting";
    step.result.textContent = "Waiting";
    step.progress.hidden = true;
    step.progress.value = 0;
  }
}

function showRunSteps({ includePrefilter = false, includeClustering = false } = {}) {
  resetRunSteps();
  runSteps.get("prefilter").element.hidden = !includePrefilter;
  runSteps.get("clustering").element.hidden = !includeClustering;
  let visibleIndex = 0;
  for (const step of runSteps.values()) {
    if (step.element.hidden) continue;
    visibleIndex += 1;
    step.element.querySelector(".step-marker").textContent = visibleIndex;
  }
  runFeedback.hidden = false;
  runStepsElement.hidden = false;
  runStatus.hidden = true;
  runStatus.textContent = "";
  delete runStatus.dataset.tone;
}

function setRunStep(name, state, result, { progress = null } = {}) {
  const step = runSteps.get(name);
  step.element.dataset.state = state;
  step.result.textContent = result;
  step.progress.hidden = progress === null;
  if (progress === "indeterminate") step.progress.removeAttribute("value");
  else if (progress !== null) step.progress.value = progress;
}

function setRunStatus(message, { tone = "", preserveSteps = false } = {}) {
  runFeedback.hidden = !message;
  if (!preserveSteps) runStepsElement.hidden = true;
  runStatus.hidden = !message;
  runStatus.textContent = message;
  if (tone) runStatus.dataset.tone = tone;
  else delete runStatus.dataset.tone;
}

function setContextStatus(message, options = {}) {
  if (runPanel.hidden) setPlotStatus(message, options);
  else setRunStatus(message, options);
}

mountViewerControls({
  viewer, editor: plotEditor,
  getTrees: () => treeImport.projectTrees(),
  getSimilarity: async () => {
    if (latestSimilarity || !similaritySource) return latestSimilarity;
    const source = similaritySource;
    const chart = viewer.chart;
    const workflow = new Workflow();
    similarityPending = true;
    syncControls();
    setPlotStatus("Calculating similarity scores for export…");
    try {
      const result = await scoreAnalysisProject(source, workflow);
      if (source !== similaritySource || chart !== viewer.chart) return null;
      latestSimilarity = result.similarityMatrix;
      setPlotStatus("Similarity scores ready.");
      return latestSimilarity;
    } finally {
      workflow.dispose();
      similarityPending = false;
      syncControls();
    }
  },
  onEditorOpen: closeRunPanel,
  onError: setContextStatus,
});

document.addEventListener("keydown", event => {
  if (event.key !== "Escape" || event.defaultPrevented) return;
  if (document.querySelector("dialog[open]")) return;
  if (!activeWorkflow && !runPanel.hidden && viewer.chart.data()) closeRunPanel();
});

function closeRunPanel() {
  if (activeWorkflow || !viewer.chart.data()) return;
  runPanel.hidden = true;
  syncControls();
}

function openRunPanel() {
  runPanel.hidden = false;
  setRunStatus("");
  viewer.closeEditor();
  syncControls();
}

if (new URLSearchParams(window.location.search).get("integration") === "postmessage" && window.opener) {
  const externalApp = window.opener;
  window.addEventListener("message", event => {
    const message = event.data;
    if (event.source !== externalApp || event.origin === "null" || message?.type !== "clinker:import-files") return;
    const result = runInputs.setFiles(message.files);
    if (result.ok) {
      openRunPanel();
      setRunStatus("Files received. Review the inputs, then choose Analyze.");
    } else {
      setContextStatus(result.error, { tone: "error" });
    }
    externalApp.postMessage({
      type: "clinker:files-received",
      requestId: message.requestId,
      ...result,
    }, event.origin);
  });
  externalApp.postMessage({ type: "clinker:ready" }, "*");
}

newRunButton.addEventListener("click", () => {
  runInputs.clear();
  openRunPanel();
  runInputs.focus();
});
cancelRunButton.addEventListener("click", () => {
  if (activeWorkflow) activeWorkflow.cancel();
  else closeRunPanel();
});

function progressPercent(completed, total) {
  if (total === 0) return 100;
  return Math.min(100, Math.floor((completed / total) * 100));
}

function prefilterResult(aligned, possible) {
  const skipped = Math.max(0, possible - aligned);
  const percentage = possible === 0 ? 0 : (skipped / possible) * 100;
  const formattedPercentage = percentage < 10 ? percentage.toFixed(1) : Math.round(percentage);
  return `Filtered out ${skipped.toLocaleString()} of ${possible.toLocaleString()} possible gene pairs (${formattedPercentage}%); selected ${aligned.toLocaleString()}.`;
}

function mountImportedPlot(saved) {
  treeImport.close();
  viewer.loadProject(saved);
  treeImport.bind();
  viewer.closeEditor();
}

loadClinkerFileButton.addEventListener("click", () => clinkerFileInput.click());
openProjectStartButton.addEventListener("click", () => clinkerFileInput.click());
clinkerFileInput.addEventListener("change", () => {
  const file = clinkerFileInput.files[0];
  clinkerFileInput.value = "";
  if (!file) return;
  runWorkflow(async workflow => {
    setRunStatus("Opening project…");
    const { saved, archiveBase } = await openAnalysisProject(file, workflow, ({ stage }) => {
      setRunStatus(stage === 'validating' ? 'Validating analysis…' : 'Reading project…');
    });
    if (archiveBase) Object.defineProperty(saved, archiveMarker, { value: archiveBase });
    workflow.throwIfCancelled();
    setRunStatus("Rendering figure…");
    await new Promise(resolve => requestAnimationFrame(() => requestAnimationFrame(resolve)));
    workflow.throwIfCancelled();
    mountImportedPlot(saved);
    treeImport.restoreTrees(saved);
    await workflow.wait(viewer.chart.whenReady());
    latestSimilarity = null;
    similaritySource = file;
    setPlotStatus("Loaded clinker project with its analysis data.");
    return true;
  }, "Could not open project");
});

async function analyseFiles(files, workflow) {
  const runTree = treeImport.runTree();
  const { settings, useFileOrder, groupDefinitions } = await runInputs.readOptions(workflow);
  workflow.throwIfCancelled();
  const identity = settings.identityCutoff;
  showRunSteps({ includePrefilter: settings.enabled, includeClustering: settings.clusterSimilar });
  setRunStep("parse", "active", `Parsing 0 of ${files.length} files…`, { progress: 0 });
  const parsed = await parseInputFiles(files, settings, {
    onProgress: (processed, total) => {
      setRunStep("parse", "active", `Parsed ${processed} of ${total} files…`, {
        progress: progressPercent(processed, total),
      });
    },
    onPrefilterStart: () => {
      setRunStep(
        "parse",
        "complete",
        `Parsed ${files.length} ${files.length === 1 ? "file" : "files"}`,
      );
      setRunStep(settings.clusterSimilar ? "clustering" : "prefilter", "active", settings.clusterSimilar ? "Clustering similar proteins…" : "Selecting candidate alignments…", {
        progress: settings.clusterSimilar ? "indeterminate" : 0,
      });
    },
    onClusteringProgress: ({ completed, total, representatives }) => {
      if (completed === total) {
        setRunStep("clustering", "complete", `Clustered ${total.toLocaleString()} proteins into ${representatives.toLocaleString()} representatives.`);
      } else {
        setRunStep("clustering", "active", `Clustered ${completed.toLocaleString()} of ${total.toLocaleString()} distinct proteins…`, {
          progress: progressPercent(completed, total),
        });
      }
    },
    onPrefilterProgress: (processed, total) => {
      const progress = progressPercent(processed, total);
      setRunStep(
        "prefilter",
        "active",
        `Examined ${processed.toLocaleString()} of ${total.toLocaleString()} ${settings.clusterSimilar ? 'representative pairs' : 'sequence pairs'}…`,
        { progress },
      );
    },
  }, workflow);
  workflow.throwIfCancelled();
  const resolvedRunTree = await treeImport.resolveRunTree(parsed.layout.clusters, runTree, settings.genbank.asSeparateClusters, workflow);
  workflow.throwIfCancelled();
  setRunStep(
    "parse",
    "complete",
    `Parsed ${files.length} ${files.length === 1 ? "file" : "files"} · ${parsed.proteins.length.toLocaleString()} genes`,
  );
  const { possiblePairs: possibleAlignments, plannedPairs: plannedAlignments } = parsed.alignmentCounts;
  if (settings.clusterSimilar) setRunStep("clustering", "complete",
    `Clustered ${parsed.alignmentCounts.distinctProteins.toLocaleString()} proteins into ${parsed.alignmentCounts.representatives.toLocaleString()} representatives.`);
  if (settings.enabled) setRunStep("prefilter", "complete", settings.clusterSimilar
    ? `Filtered out ${(parsed.alignmentCounts.filterPossiblePairs - parsed.alignmentCounts.filterCandidatePairs).toLocaleString()} of ${parsed.alignmentCounts.filterPossiblePairs.toLocaleString()} distinct representative pairs; retained ${parsed.alignmentCounts.filterCandidatePairs.toLocaleString()}.`
    : prefilterResult(plannedAlignments, possibleAlignments));
  setRunStep("align", "active", "Aligning genes… 0%", { progress: 0 });
  const alignmentResult = settings.noAlign
    ? { links: { query: new Uint32Array(), target: new Uint32Array(), identity: new Float32Array(), similarity: new Float32Array() }, alignmentCount: 0 }
    : await analyseTilesInWorkerPool(
      parsed,
      identity,
      parsed.wasmModule,
      (completedPairs, total) => {
        const progress = progressPercent(completedPairs, total);
        setRunStep("align", "active", `Aligning genes… ${progress}%`, { progress });
      },
      workflow,
    );
  const { links, alignmentCount } = alignmentResult;
  setRunStep(
    "align",
    "complete",
    settings.noAlign
      ? "Skipped protein alignment"
      : `Ran ${alignmentCount.toLocaleString()} ${parsed.members ? 'distinct sequence ' : ''}alignments`,
  );
  setRunStep("order", "active", "Scoring cluster pairs…", { progress: 0 });
  const result = await postProcess(
    { layout: parsed.layout, proteins: parsed.proteins, links, members: parsed.members, groupDefinitions,
      settings, useFileOrder, wasmModule: parsed.wasmModule },
    ({ stage, completed, total }) => {
      if (stage === "similarity") {
        setRunStep(
          "order",
          "active",
          `Scored ${completed.toLocaleString()} of ${total.toLocaleString()} cluster pairs…`,
          { progress: progressPercent(completed, total) },
        );
      } else if (stage === "ordering") {
        if (completed < total) {
          setRunStep(
            "order",
            "active",
            useFileOrder ? "Applying input file order…" : "Ordering clusters by similarity…",
          );
        } else {
          setRunStep(
            "order",
            "complete",
            useFileOrder
              ? `Kept ${total.toLocaleString()} clusters in input order`
              : `Ordered ${total.toLocaleString()} clusters by similarity`,
          );
        }
      } else if (stage === "groups") {
        if (completed >= total) {
          setRunStep("groups", "complete", "Built homology groups");
          return;
        }
        setRunStep(
          "groups",
          "active",
          `Grouping sequence matches: ${completed.toLocaleString()} of ${(total - 1).toLocaleString()}…`,
          { progress: progressPercent(completed, total) },
        );
      } else if (stage === "layout") {
        setRunStep(
          "layout",
          "active",
          completed >= total
            ? "Preparing figure data…"
            : `Arranged ${completed.toLocaleString()} of ${total.toLocaleString()} clusters…`,
          { progress: progressPercent(completed, total) },
        );
      }
    },
    workflow,
  );
  workflow.throwIfCancelled();
  const retainedLinkCount = result.retainedLinkCount;
  const plotData = result.plotData;
  if (resolvedRunTree) plotData.tree = bindInputTree(resolvedRunTree, plotData.clusters, settings.genbank.asSeparateClusters);
  const summary = `Analysis complete · ${plotData.clusters.length.toLocaleString()} clusters · ${result.retainedLinkCount.toLocaleString()} retained links${settings.clusterSimilar ? ' · approximate protein scores' : ''}`;
  setRunStep(
    "groups",
    "complete",
    `Built ${plotData.groups.length.toLocaleString()} homology groups from ${retainedLinkCount.toLocaleString()} links`,
  );
  const locusCount = plotData.clusters.reduce(
    (count, cluster) => count + cluster.loci.length,
    0,
  );
  setRunStep(
    "layout",
    "active",
    "Rendering figure…",
  );

  await new Promise(resolve => requestAnimationFrame(() => requestAnimationFrame(resolve)));
  workflow.throwIfCancelled();

  treeImport.close();
  const compactLinks = takeFactorisedMatches(result.analysisSession, globalThis.ClusterMap.FactorisedMatches);
  if (!compactLinks) throw new Error('Could not prepare compact analysis links.');
  plotData.links = compactLinks;
  viewer.mount(plotData, { analysis: result.analysisSession, base: compactLinks });
  latestSimilarity = result.similarityMatrix;
  similaritySource = null;
  treeImport.bind();
  treeImport.setDendrogram(result.clusteringDendrogram);
  viewer.refreshEditor();
  await workflow.wait(viewer.chart.whenReady());
  setRunStep(
    "layout",
    "complete",
    `Arranged ${plotData.clusters.length.toLocaleString()} clusters · ${locusCount.toLocaleString()} loci`,
  );
  setPlotStatus(summary);
  return true;
}

analyseButton.addEventListener("click", () => {
  const selected = runInputs.files;
  if (selected.length === 0) return;
  runWorkflow(async workflow => {
    setRunStatus("Preparing selected files…");
    const validation = await workflow.wait(runInputs.inspect());
    if (!validation.ready) throw new Error("Resolve the selected input-file problems before starting the analysis.");
    return analyseFiles(selected, workflow);
  }, "Analysis failed");
});

exampleButton.addEventListener("click", () => {
  runWorkflow(async workflow => {
    setRunStatus("Loading example files…");
    const files = await workflow.wait(Promise.all(EXAMPLE_FILES.map(async name => {
      const response = await fetch(`examples/${encodeURIComponent(name)}`, { signal: workflow.signal });
      if (!response.ok) throw new Error(`Could not load ${name} (${response.status})`);
      return { name, bytes: new Uint8Array(await response.arrayBuffer()) };
    })));
    workflow.throwIfCancelled();
    return analyseFiles(files, workflow);
  }, "Example analysis failed");
});

treeImport = mountTreeImport({
  button: treeButton,
  getChart: () => viewer.chart,
  getRunInputs: () => runInputs.treeInputs(),
  onRunChange: syncControls,
  onChange: (message, options) => {
    viewer.refreshEditor();
    setPlotStatus(message, options);
  },
});

mountAnnotationImport({
  button: annotationImportButton,
  getChart: () => viewer.chart,
  onImported: message => setPlotStatus(message),
});

syncControls();
