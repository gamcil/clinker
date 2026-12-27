import { mountPlotSelectionToolbar } from '../vendor/clustermap/editor-controls.mjs?v=eb64c71d46785f30';
import { ClusterMap, FactorisedMatches } from '../vendor/clustermap/clustermap.mjs?v=eb64c71d46785f30';
import { createCompactProjectStream, validateProject } from './project.mjs?v=eb64c71d46785f30';
import { takeFactorisedMatches } from './compact-links.mjs?v=eb64c71d46785f30';

const DEFAULT_CONFIG = {
  cluster: { spacing: 10 },
  link: { bestOnly: true },
  locus: { trimIndicators: { show: false } },
  plot: { renderer: 'webgpu' },
  legend: { columns: 4, position: 'bottom' },
  tree: { width: 250 },
};

// The host supplies elements and analysis results. This module never starts an
// analysis worker, reads a file, or decides which application controls to show.
export function createViewer({ plot, stage, editor, appearance = 'auto' }) {
  const makeChart = config => ClusterMap()
    .config(DEFAULT_CONFIG).config(config || {}).uiAppearance(appearance);
  let chart = makeChart();
  let analysis = null;
  let extensions = {};
  let compactBase = null;
  let disposeToolbar = null;
  let chartHost = null;
  editor.chart = chart;

  const editAnnotation = event => {
    if (event.detail?.chart !== chart || typeof editor.editAnnotations !== 'function') return;
    editor.open();
    editor.editAnnotations(event.detail.panelUid);
    event.preventDefault();
  };
  plot.addEventListener('clustermap:edit-annotation', editAnnotation);

  function configureMinimap(chart, keepEnabled) {
    const config = chart.config().plot;
    if (!['canvas', 'webgpu'].includes(config.renderer) || (keepEnabled && config.minimap.show)) return;
    const bounds = chart.figureBounds();
    if (!bounds) return;
    const width = bounds.maxX - bounds.minX;
    const height = bounds.maxY - bounds.minY;
    const viewport = plot.getBoundingClientRect();
    const camera = chart.state().camera;
    if (!viewport.width || !viewport.height) return;
    const left = bounds.minX * camera.k + camera.x;
    const top = bounds.minY * camera.k + camera.y;
    const show = left < -1 || top < -1
      || left + width * camera.k > viewport.width + 1
      || top + height * camera.k > viewport.height + 1;
    if (show !== config.minimap.show) {
      chart.config({ plot: { minimap: { show } } });
      chart.clearHistory();
    }
  }

  function mount(data, { config = chart.config(), state = null, analysis: session = null, keepMinimap = false, base = null, compactFigure = null } = {}) {
    for (const cluster of data.clusters) {
      for (const locus of cluster.loci) {
        for (const gene of locus.genes) {
          if (gene.names instanceof Map) gene.names = Object.fromEntries(gene.names);
        }
      }
    }
    const next = makeChart(config);
    const nextHost = plot.ownerDocument.createElement('div');
    nextHost.className = 'plot-chart';
    plot.append(nextHost);
    let nextToolbar = null;
    try {
      if (compactFigure) next.loadProject(compactFigure, { base, container: nextHost });
      else {
        next.mount(nextHost, data);
        if (state) next.state(state);
      }
      configureMinimap(next, keepMinimap);
      nextToolbar = mountPlotSelectionToolbar(next, stage);
      editor.chart = next;
    } catch (error) {
      nextToolbar?.();
      next.destroy();
      nextHost.remove();
      if (editor.chart !== chart) editor.chart = chart;
      throw error;
    }
    disposeToolbar?.();
    chart.destroy();
    chartHost?.remove();
    chart = next;
    chartHost = nextHost;
    disposeToolbar = nextToolbar;
    analysis = session && base ? { ...session, analysis: { ...session.analysis, links: undefined } } : session;
    compactBase = base;
    extensions = {};
    return chart;
  }

  return {
    get chart() { return chart; },
    get analysis() { return analysis; },
    get editorOpen() { return !editor.hidden; },
    mount,
    loadProject(saved) {
      saved = validateProject(saved);
      const base = takeFactorisedMatches(saved.analysis, FactorisedMatches);
      if (!base) throw new Error('Invalid compact analysis links');
      if (saved[Symbol.for('clinker.project.archiveBase')]) {
        if (saved.figure.linkEdits.base !== base.fingerprint) throw new Error('Project link table does not match its figure');
      }
      mount({ ...saved.figure.data, links: base }, { config: saved.figure.config,
        analysis: saved.analysis, keepMinimap: true, base, compactFigure: saved.figure });
      const { analysis: _analysis, figure: _figure, ...remaining } = saved;
      extensions = remaining;
    },
    setAppearance(preference) {
      appearance = preference;
      chart.uiAppearance(preference);
    },
    refreshEditor() { editor.chart = chart; },
    openEditor() { editor.open(); },
    closeEditor() { editor.close(); },
    openTreeAppearance() { return editor.openAppearance({ section: 'tree', focus: true }); },
    projectStream(trees = {}) {
      return createCompactProjectStream(chart.exportProjectBlob({ base: compactBase }), analysis, { ...extensions, ...trees }, compactBase);
    },
    projectBlob(trees = {}) {
      return new Response(this.projectStream(trees)).blob();
    },
    exportSvg() { return chart.exportSvg(); },
    destroy() {
      disposeToolbar?.();
      plot.removeEventListener('clustermap:edit-annotation', editAnnotation);
      editor.close();
      editor.chart = null;
      chart.destroy();
      chartHost?.remove();
    },
  };
}
