#!/usr/bin/env node
// One JSON request and response per line; keep the browser alive between requests.
import { createServer } from 'node:http';
import { readFile, writeFile, mkdir } from 'node:fs/promises';
import { extname, resolve } from 'node:path';
import { createInterface } from 'node:readline';
import { existsSync } from 'node:fs';
import { chromium } from 'playwright';

const packagedRoot = resolve(import.meta.dirname, '../dist');
const root = existsSync(resolve(packagedRoot, 'build.json')) ? packagedRoot : resolve(import.meta.dirname, '../web/dist');
const server = createServer(async (req, res) => {
  try {
    const path = resolve(root, '.' + decodeURIComponent(new URL(req.url, 'http://localhost').pathname).replace(/\/$/, '/index.html'));
    if (!path.startsWith(root + '/')) return res.writeHead(403).end();
    res.setHeader('Content-Type', { '.html': 'text/html', '.js': 'text/javascript', '.mjs': 'text/javascript', '.css': 'text/css', '.wasm': 'application/wasm' }[extname(path)] || 'application/octet-stream');
    res.end(await readFile(path));
  } catch { res.writeHead(404).end(); }
});
let browser;
const stdinIsTTY = Boolean(process.stdin.isTTY);
// Configure the JSONL input before any async startup work so early requests
// cannot hit the terminal's canonical-line limit while Chromium is launching.
const input = createInterface({ input: process.stdin, crlfDelay: Infinity, terminal: stdinIsTTY });
// Keep requests sent during browser startup until the consumer is ready.
input.pause();
try {
  await new Promise((ok, fail) => { server.once('error', fail); server.listen(0, '127.0.0.1', ok); });
  try { browser = await chromium.launch(); }
  catch (error) {
    if (/executable doesn't exist|browser.*not.*installed/i.test(error.message)) {
      throw new Error('Playwright Chromium is not installed. Run clinker-mcp install-browser (or npm --prefix mcp exec -- playwright install chromium in the checkout).', { cause: error });
    }
    throw error;
  }
  const page = await browser.newPage({ viewport: { width: 1400, height: 900 } });
  await page.goto(`http://127.0.0.1:${server.address().port}/`);
  let loaded = false;
  async function run(req) {
    if (req.action === 'open') {
      if (!req.path) throw new Error('open requires a project path');
      if (loaded) throw new Error('Start a new session to open another project');
      await page.locator('#clinker-file').setInputFiles(resolve(req.path));
      await page.waitForFunction(() => document.querySelector('#plot-status').textContent.includes('Loaded clinker project') || (!document.querySelector('#run-status').hidden && document.querySelector('#run-status').textContent.includes('Could not open project')), {}, { timeout: 120000 });
      if (await page.locator('#run-panel').isVisible()) throw new Error((await page.locator('#run-status').textContent()).trim());
      loaded = true;
    } else if (req.action === 'analyse') {
      if (!Array.isArray(req.files) || !req.files.length) throw new Error('analyse requires input file paths');
      if (loaded) throw new Error('Start a new session to analyse another dataset');
      await page.locator('#files').setInputFiles(req.files.map(file => resolve(file)));
      await page.waitForFunction(() => !document.querySelector('#analyse').disabled, {}, { timeout: 30000 });
      await page.locator('#analyse').click();
      await page.waitForFunction(() => document.querySelector('#run-panel').hidden || (!document.querySelector('#run-status').hidden && /failed|error/i.test(document.querySelector('#run-status').textContent)), {}, { timeout: 600000 });
      const failure = await page.locator('#run-status').textContent();
      if (await page.locator('#run-panel').isVisible()) throw new Error(failure);
      loaded = true;
    } else if (req.action === 'quit') return { quit: true };
    else if (!loaded) throw new Error('Open a project or analyse files first');
    if (req.action === 'open' || req.action === 'analyse') {
      return await page.evaluate(async () => { const c = document.querySelector('#plot-editor').chart; await c.whenReady(); return { regions: c.data().clusters.length, groups: c.data().groups.length }; });
    }
    if (req.action === 'similarity_tree') {
      const button = page.locator('[data-order="clustering"]');
      if (await button.evaluate(el => el.hidden || el.disabled)) throw new Error('Similarity dendrogram is not available');
      if (!await page.locator('#plot-order').evaluate(menu => menu.open)) await page.locator('#plot-order > summary').click();
      await button.click();
      await page.evaluate(() => document.querySelector('#plot-editor').chart.whenIdle());
      return { applied: 'similarity_tree' };
    }
    if (req.action === 'inspect') return await page.evaluate(({ kind, query = '', offset = 0, visible = false, id, gene_id, cluster_ids, region_id, locus_id, group_id, targets }) => {
      if (!Number.isInteger(offset) || offset < 0) throw new Error('offset must be a nonnegative integer');
      const chart = document.querySelector('#plot-editor').chart;
      const data = chart.data();
      if (kind === 'settings') return chart.config();
      if (kind === 'ui_appearance') return chart.uiAppearance();
      if (kind === 'state') return chart.state();
      if (kind === 'tree') return chart.tree();
      if (kind === 'organization') return chart.organizationView();
      if (kind === 'bounds') return targets ? chart.screenBounds(targets) : chart.figureBounds();
      if (kind === 'selection') return chart.selection();
      if (kind === 'highlight') return chart.highlight();
      if (kind === 'gene_label_scope') return chart.geneLabelScope();
      if (kind === 'status') return { renderer: chart.rendererStatus(), rows: chart.rowVisibilityCounts(), minimumGenes: chart.minimumGenes(), canUndo: chart.canUndo(), canRedo: chart.canRedo(), camera: chart.camera() };
      if (kind === 'links') {
        const links = (visible ? chart.visibleData() : data).links;
        if (id) { const link = links.get(id); return { items: link ? [link] : [], total: link ? 1 : 0, offset: 0 }; }
        let source;
        if (gene_id) source = links.forGene(gene_id);
        else if (Array.isArray(cluster_ids) && cluster_ids.length === 2) source = links.forClusters(...cluster_ids);
        else throw new Error('Link inspection requires id, gene_id, or two cluster_ids');
        const items = []; let matched = 0, more = false;
        for (const link of source) {
          if (query && !JSON.stringify(link).toLowerCase().includes(String(query).toLowerCase())) continue;
          if (matched++ < offset) continue;
          if (items.length === 100) { more = true; break; }
          items.push(link);
        }
        return { items, offset, more };
      }
      let items;
      if (kind === 'regions') {
        let clusters = (visible ? chart.visibleData() : data).clusters;
        if (visible) {
          const order = chart.organizationView()?.order || chart.state().clusterOrder;
          if (order.length) {
            const rank = new Map(order.map((id, index) => [id, index]));
            clusters = [...clusters].sort((a, b) => (rank.get(a.uid) ?? Infinity) - (rank.get(b.uid) ?? Infinity));
          }
        }
        items = clusters.map(c => ({ id: c.uid, name: c.name, loci: c.loci.map(l => l.uid) }));
      }
      else if (kind === 'loci') items = data.clusters.flatMap(c => c.loci.map(l => ({ id: l.uid, name: l.name, region: c.uid, genes: l.genes.map(g => g.uid) })));
      else if (kind === 'groups') items = data.groups.map(g => ({ id: g.uid, label: g.label, genes: g.genes.length }));
      else if (kind === 'domains') items = data.clusters.flatMap(c => c.loci.flatMap(l => l.genes.flatMap(g => (g.domains || []).map((domain, index) => ({ ...domain, index, gene: g.uid, locus: l.uid, region: c.uid })))));
      else if (kind === 'tree_nodes') items = chart.tree()?.nodes || [];
      else if (kind === 'annotations') items = data.annotationPanels || [];
      else if (kind === 'features') items = data.clusters.flatMap(c => c.loci.flatMap(l => (l.features || []).map(f => ({ ...f, locus: l.uid, region: c.uid }))));
      else if (kind === 'genes') {
        const memberships = new Map();
        for (const group of data.groups) for (const id of group.genes) {
          if (!memberships.has(id)) memberships.set(id, []);
          memberships.get(id).push(group.uid);
        }
        items = data.clusters.flatMap(c => c.loci.flatMap(l => l.genes.map(g => ({ id: g.uid, label: g.label, names: g.names, start: (g.bio || g).start, end: (g.bio || g).end, strand: (g.bio || g).strand, locus: l.uid, region: c.uid, groups: memberships.get(g.uid) || [] }))));
      } else throw new Error('Unknown inspection kind');
      const found = items.filter(x => (!id || (x.id ?? x.uid) === id) &&
        (!region_id || x.region === region_id || (kind === 'regions' && x.id === region_id)) &&
        (!locus_id || x.locus === locus_id || (kind === 'loci' && x.id === locus_id)) &&
        (!group_id || x.groups?.includes(group_id) || (kind === 'groups' && x.id === group_id)) &&
        JSON.stringify(x).toLowerCase().includes(String(query).toLowerCase()));
      return { total: found.length, offset, items: found.slice(offset, offset + 100) };
    }, req);
    if (req.action === 'edit') return await page.evaluate(async op => {
      const c = document.querySelector('#plot-editor').chart;
      if (op.type === 'flip_loci' || op.type === 'trim_loci') {
        const known = new Set(c.data().clusters.flatMap(region => region.loci.map(locus => locus.uid)));
        if (!Array.isArray(op.locus_ids) || !op.locus_ids.length || op.locus_ids.some(id => !known.has(id))) throw new Error('Provide known locus IDs');
      }
      let result;
      switch (op.type) {
        case 'anchor_gene': result = c.anchorGene(op.gene_id, { position: op.position || 'centre', flipMismatchedLoci: op.flip_mismatched_loci ?? false }); break;
        case 'flip_loci': c.flipLoci(op.locus_ids); break;
        case 'remove_regions': c.remove({ clusters: op.region_ids }); break;
        case 'remove': c.remove(op.ids); break;
        case 'keep': c.keep(op.ids); break;
        case 'trim_loci': c.trimLoci(op.locus_ids); break;
        case 'restore_loci': c.restoreLoci(op.locus_ids); break;
        case 'trim_locus_to_genes': c.trimLocusToGenes(op.locus_id, { left: op.left_gene_id, right: op.right_gene_id }); break;
        case 'rename_group': c.patch([{ type: 'groups.update', ids: [op.group_id], changes: { label: op.name } }]); break;
        case 'rename_region': c.patch([{ type: 'clusters.update', ids: [op.region_id], changes: { name: op.name } }]); break;
        case 'rename_regions': c.patch(op.regions.map(region => ({ type: 'clusters.update', ids: [region.id], changes: { name: region.name } }))); break;
        case 'config': c.config(op.config); break;
        case 'gene_label_scope': c.geneLabelScope(op.scope); break;
        case 'label_genes': c.labelGenes(op.targets); break;
        case 'scale_genes': c.config({ plot: { scaleFactor: c.config().plot.scaleFactor * op.factor } }); break;
        case 'patch': c.patch(op.operations, op.options); break;
        case 'preview_feature': {
          const value = op.value ?? null;
          if (value) {
            const locus = c.data().clusters.flatMap(cluster => cluster.loci).find(item => item.uid === value.locusId);
            if (!locus?.features?.some(feature => feature.uid === value.featureId)) throw new Error('Provide a known locus and feature ID');
            const bounds = locus.bio || locus;
            if (!Number.isFinite(value.start) || !Number.isFinite(value.end) || value.start < bounds.start || value.end > bounds.end || value.end < value.start) throw new Error('Feature preview coordinates are outside the locus');
          }
          c.previewSequenceFeature(value); break;
        }
        case 'preview_tree_presentation': c.previewTreePresentation(op.operations ?? null, op.options); break;
        case 'preview_collapse_tree': c.previewCollapseTree(op.height ?? null, op.options); break;
        case 'preview_collapse_line': c.previewCollapseTreeLine(op.height ?? null); break;
        case 'ui_appearance': c.uiAppearance(op.mode); break;
        case 'clear_history': c.clearHistory(); break;
        case 'offsets': c.setOffsets(op.offsets); break;
        case 'reorder_regions': c.reorderClusters(op.region_ids); break;
        case 'minimum_genes': c.minimumGenes(op.value); break;
        case 'collapse_tree': c.collapseTree(op.height ?? null); break;
        case 'rotate_tree_node': c.rotateTreeNode(op.node_id); break;
        case 'ladderize_tree': c.ladderizeTree({ ...(op.node_id === undefined ? {} : { nodeId: op.node_id }), direction: op.direction || 'ascending' }); break;
        case 'tree': c.tree(op.tree); break;
        case 'organization': c.organizationView(op.view); break;
        case 'expand_group': c.expandOrganizationGroup(op.group_id, op.expanded ?? true); break;
        case 'state': c.state(op.state); break;
        case 'selection': c.selection(op.selection); break;
        case 'highlight': c.highlight(op.ids); break;
        case 'camera': c.camera(op.camera); break;
        case 'fit': c.fitFigure(op.options); break;
        case 'undo': c.undo(); break;
        case 'redo': c.redo(); break;
        case 'focus': c.focus(op.ids); break;
        default: throw new Error(`Unknown edit: ${op.type}`);
      }
      await c.whenIdle(); return { applied: op.type, ...(result === undefined ? {} : { result }) };
    }, req);
    if (req.action === 'preview') {
      if (!req.path || !['figure', 'viewport'].includes(req.view)) throw new Error('preview requires path and view (figure or viewport)');
      const bytes = await page.evaluate(async ({ view, options }) => {
        const c = document.querySelector('#plot-editor').chart;
        const blob = await (view === 'figure' ? c.exportPng(options) : c.exportViewportPng(options));
        return Array.from(new Uint8Array(await blob.arrayBuffer()));
      }, { view: req.view, options: req.options });
      await mkdir(resolve(req.path, '..'), { recursive: true });
      await writeFile(resolve(req.path), Buffer.from(bytes)); return { path: resolve(req.path) };
    }
    if (req.action === 'save') {
      if (!req.directory) throw new Error('save requires an output directory');
      await mkdir(req.directory, { recursive: true });
      for (const [selector, name] of [['#download-svg', 'figure.svg'], ['#download-project', 'figure.clinker']]) {
        if (!await page.locator('#file-menu').evaluate(menu => menu.open)) await page.locator('#file-menu > summary').click();
        const pending = page.waitForEvent('download', { timeout: 120000 });
        await page.locator(selector).click();
        await (await pending).saveAs(resolve(req.directory, name));
      }
      return { project: resolve(req.directory, 'figure.clinker'), svg: resolve(req.directory, 'figure.svg') };
    }
    throw new Error(`Unknown action: ${req.action}`);
  }
  const requests = input[Symbol.asyncIterator]();
  input.resume();
  for await (const line of { [Symbol.asyncIterator]: () => requests }) {
    if (!line.trim()) continue;
    try { const result = await run(JSON.parse(line)); console.log(JSON.stringify({ ok: true, result })); if (result.quit) break; }
    catch (error) { console.log(JSON.stringify({ ok: false, error: error.message })); }
  }
  input.close();
  process.stdin.pause();
} finally {
  input?.close();
  await browser?.close();
  if (server.listening) {
    server.closeAllConnections();
    await new Promise(done => server.close(done));
  }
}
