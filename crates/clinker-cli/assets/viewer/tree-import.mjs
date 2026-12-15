import { mountTreeInput } from './tree-input.mjs?v=5a2c707bed69b35e';
import { matchTreeLeaves, resolveTree, validateTree, identifyInputClusters } from './viewer/tree.mjs?v=5a2c707bed69b35e';

function frameTree(chart) {
  chart.fitFigure();
}

export function mountTreeImport({ button, getChart, getRunInputs, onRunChange = () => {}, onChange }) {
  const dialog = document.querySelector('#tree-dialog');
  const apply = dialog.querySelector('#apply-tree');
  const remove = document.querySelector('#remove-tree');
  const order = document.querySelector('#plot-order');
  let inactive = null;
  let dendrogram = null;
  let activeSource = "imported";
  let boundChart;
  let unsubscribe;
  let target;
  let targetData;
  let revision = 0;
  let targetRevision = 0;
  let replacingTree = false;
  let inspectionVersion = 0;
  let continuation = null;
  const runContainer = document.querySelector('#run-tree-fields');
  const runInput = runContainer ? mountTreeInput(runContainer, {
    inline: true,
    onChange: () => onRunChange(runInput.ready()),
    onFileChange: () => inputsChanged(),
  }) : null;
  const plotInput = mountTreeInput(document.querySelector('#dialog-tree-fields'), {
    onChange: () => { apply.disabled = !plotInput.snapshot() || !plotInput.ready(); },
    isCurrent: () => !!continuation || (target === getChart() && targetData?.clusters === target.data()?.clusters && targetRevision === revision),
  });
  const replaceTree = (chart, tree, source) => {
    const previous = chart.data()?.tree ? structuredClone(chart.data().tree) : null;
    const previousSource = activeSource;
    replacingTree = true;
    try { chart.tree(tree); }
    finally { replacingTree = false; }
    if (previous) {
      if (previousSource === 'clustering') dendrogram = previous;
      else inactive = previous;
    }
    activeSource = source;
  };
  const syncOrder = () => {
    const chart = getChart();
    const data = chart.data();
    if (!data) return;
    const clusterIds = new Set(data.clusters.map(cluster => cluster.uid));
    const compatible = tree => {
      if (!tree) return null;
      try { validateTree(tree, clusterIds); return tree; }
      catch { return null; }
    };
    inactive = compatible(inactive);
    dendrogram = compatible(activeSource === 'clustering' && data.tree ? data.tree : dendrogram);
    const displayed = chart.state().clusterOrder;
    const custom = displayed.length && displayed.some((uid, i) => uid !== data.clusters[i]?.uid);
    const selected = data.tree ? (activeSource === 'clustering' ? 'clustering' : 'tree') : custom ? 'manual' : 'computed';
    order.dataset.order = selected;
    const labels = { computed: 'Default', clustering: 'Similarity', tree: 'Tree', manual: 'Manual' };
    document.querySelector('#plot-order-label').textContent = labels[selected];
    for (const item of order.querySelectorAll('[data-order]')) item.setAttribute('aria-pressed', String(item.dataset.order === selected));
    const hasTree = (!!data.tree && activeSource !== 'clustering') || !!inactive;
    order.querySelector('[data-order="clustering"]').hidden = !dendrogram;
    order.querySelector('[data-order="tree"]').hidden = !hasTree;
    button.textContent = hasTree ? 'Replace tree (Newick)…' : 'Import tree (Newick)…';
    remove.hidden = !hasTree;
    remove.textContent = 'Remove imported tree';
  };
  const bind = () => {
    if (boundChart !== getChart()) {
      unsubscribe?.();
      inactive = null;
      dendrogram = null;
      activeSource = 'imported';
      boundChart = getChart();
      unsubscribe = boundChart.on('change', event => {
        // Camera, selection, renderer and history notifications cannot change
        // row order or tree compatibility. On large figures validating both
        // trees and serializing chart state for each of them is expensive.
        if (['data.apply', 'data.replace', 'tree.replace', 'state.change', 'state.replace', 'organization.change'].includes(event.type)) {
          revision++;
          if (!replacingTree) syncOrder();
        }
      });
    }
    syncOrder();
  };
  order.addEventListener('click', async event => {
    const selected = event.target.closest('button[data-order]')?.dataset.order;
    if (!selected) return;
    order.open = false;
    const chart = getChart();
    try {
      if (selected === 'tree' || selected === 'clustering') {
        const next = selected === 'clustering' ? dendrogram : inactive;
        if (!next || (chart.data().tree && activeSource === (selected === 'clustering' ? 'clustering' : 'imported'))) return;
        validateTree(next, new Set(chart.data().clusters.map(cluster => cluster.uid)));
        replaceTree(chart, next, selected === 'clustering' ? 'clustering' : 'imported');
        if (selected === 'tree') inactive = null;
        frameTree(chart);
        onChange(selected === 'clustering' ? 'Showing clustering dendrogram from gene-cluster similarity.' : 'Using imported tree order.');
      } else if (selected === 'computed') {
        const hadTree = Boolean(chart.data().tree);
        if (hadTree) {
          replaceTree(chart, null, activeSource);
        }
        chart.state({ ...chart.state(), clusterOrder: [] });
        onChange(hadTree ? 'Default order applied. Your tree is still available under Row order.' : 'Default order applied.');
      }
    } catch (error) { onChange(error.message || String(error), { tone: 'error' }); }
    syncOrder();
  });
  const inputsChanged = async () => {
    if (!runInput) return;
    if (!runInput.snapshot()) return;
    const version = ++inspectionVersion;
    runInput.setContext({ clusters: [], loading: true });
    try {
      const context = await getRunInputs();
      if (version === inspectionVersion) runInput.setContext(context);
    } catch (error) {
      if (version === inspectionVersion) runInput.setContext({ clusters: [], error: error.message });
    }
  };
  const open = (draft = null, clusters = null) => {
    target = getChart();
    targetData = target.data();
    targetRevision = revision;
    if (!clusters && !targetData) return;
    plotInput.reset(draft);
    plotInput.setContext({ clusters: clusters || targetData.clusters });
    dialog.querySelector('#tree-title').textContent = !clusters && (targetData.tree || inactive) ? 'Replace tree' : 'Import tree';
    dialog.querySelector('#tree-import-note').hidden = !!clusters;
    dialog.showModal();
  };
  button.addEventListener('click', () => { order.open = false; open(); });
  apply.addEventListener('click', () => {
    if (!plotInput.ready()) return;
    const { tree, clusters, assignments } = plotInput.resolve();
    try {
      if (!continuation && (target !== getChart() || targetData?.clusters !== target.data()?.clusters || targetRevision !== revision)) throw new Error('The figure changed. Reopen tree import before applying a tree.');
      const resolved = resolveTree(tree, clusters, assignments);
      if (continuation) {
        const waiting = continuation;
        continuation = null;
        runInput.reset(plotInput.snapshot());
        dialog.close();
        waiting.resolve(resolved);
      } else {
        replaceTree(target, resolved, 'imported');
        inactive = null;
        syncOrder();
        frameTree(target);
        onChange('Attached tree. Click an internal node to rotate its children; row dragging follows the tree.');
        dialog.close();
      }
    } catch (error) { onChange(error.message || String(error), { tone: 'error' }); }
  });
  remove.addEventListener('click', () => {
    button.closest('details').open = false;
    const chart = getChart();
    try {
      if (activeSource !== 'clustering' && chart.data().tree) {
        replaceTree(chart, null, activeSource);
        chart.state({ ...chart.state(), clusterOrder: [] });
      }
      inactive = null;
      syncOrder();
      onChange('Removed imported tree.');
    } catch (error) {
      onChange(error.message || String(error), { tone: 'error' });
    }
  });
  dialog.addEventListener('keydown', event => event.stopPropagation());
  dialog.addEventListener('close', () => {
    if (continuation) { const waiting = continuation; continuation = null; waiting.workflow.cancel(); }
    plotInput.reset();
    const trigger = button.closest('details');
    if (!trigger?.closest('[inert]')) trigger?.querySelector('summary').focus();
  });
  runInput?.reset();
  bind();
  return {
    close: () => { if (dialog.open) dialog.close(); },
    bind,
    projectTrees: () => ({
      inactiveTree: inactive ? structuredClone(inactive) : undefined,
      clusteringDendrogram: activeSource === 'clustering' && getChart().data()?.tree
        ? structuredClone(getChart().data().tree) : dendrogram ? structuredClone(dendrogram) : undefined,
      treeSource: getChart().data()?.tree && activeSource === 'clustering' ? 'clustering' : undefined,
    }),
    restoreTrees: saved => {
      inactive = saved.inactiveTree ? structuredClone(saved.inactiveTree) : null;
      dendrogram = saved.clusteringDendrogram ? structuredClone(saved.clusteringDendrogram) : null;
      activeSource = saved.treeSource || 'imported';
      syncOrder();
    },
    setDendrogram: tree => { dendrogram = tree || null; syncOrder(); },
    runTree: () => {
      if (!runInput) return null;
      if (!runInput.ready()) throw new Error('Resolve the tree input before starting analysis.');
      return runInput.snapshot();
    },
    runReady: () => !runInput || runInput.ready(),
    inputsChanged,
    resolveRunTree: async (clusters, draft, separateRecords, workflow) => {
      if (!draft) return null;
      const identified = identifyInputClusters(clusters, separateRecords);
      if (matchTreeLeaves(draft.tree, identified, draft.assignments).ready) return resolveTree(draft.tree, identified, draft.assignments);
      ++inspectionVersion;
      const pending = new Promise(resolve => {
        open(draft, identified);
        continuation = { resolve, workflow };
      });
      const abort = () => { continuation = null; if (dialog.open) dialog.close(); };
      workflow.signal.addEventListener('abort', abort, { once: true });
      try { return await workflow.wait(pending); }
      finally { workflow.signal.removeEventListener('abort', abort); }
    },
  };
}
