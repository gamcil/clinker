#!/usr/bin/env node
// Experimental project-based figure editor. Build the web app before running.
import { createServer } from 'node:http';
import { readFile, writeFile, mkdir } from 'node:fs/promises';
import { extname, resolve } from 'node:path';
import { chromium } from 'playwright';

const [projectPath, requestPath, outputDir] = process.argv.slice(2);
if (!projectPath || !requestPath || !outputDir) {
  console.error('Usage: node scripts/figure-runner.mjs PROJECT.clinker REQUEST.json OUTPUT_DIRECTORY');
  process.exit(2);
}
const request = JSON.parse(await readFile(requestPath, 'utf8'));
const root = resolve(import.meta.dirname, '../dist');
const server = createServer(async (req, res) => {
  const file = resolve(root, '.' + decodeURIComponent(new URL(req.url, 'http://localhost').pathname).replace(/\/$/, '/index.html'));
  if (!file.startsWith(root + '/')) return res.writeHead(403).end();
  try {
    res.setHeader('Content-Type', { '.html': 'text/html', '.js': 'text/javascript', '.mjs': 'text/javascript', '.css': 'text/css', '.wasm': 'application/wasm' }[extname(file)] || 'application/octet-stream');
    res.end(await readFile(file));
  } catch { res.writeHead(404).end(); }
});
let browser;
try {
  await new Promise((done, reject) => { server.once('error', reject); server.listen(0, '127.0.0.1', done); });
  browser = await chromium.launch();
  const page = await browser.newPage({ viewport: { width: 1400, height: 900 } });
  await page.goto(`http://127.0.0.1:${server.address().port}/`);
  await page.locator('#clinker-file').setInputFiles(resolve(projectPath));
  await page.waitForFunction(() => document.querySelector('#plot-status').textContent.includes('Loaded clinker project'), {}, { timeout: 120000 });
  const result = await page.evaluate(async request => {
    const chart = document.querySelector('#plot-editor').chart;
    await chart.whenReady();
    const records = chart.data().clusters.flatMap(cluster => cluster.loci.flatMap(locus =>
      locus.genes.map(gene => ({ id: gene.uid, label: gene.label, names: gene.names, locus: locus.uid, cluster: cluster.uid, region: cluster.name }))));
    const query = String(request.find || '').toLowerCase();
    const matches = query ? records.filter(gene => JSON.stringify(gene).toLowerCase().includes(query)) : [];
    const completed = [];
    for (const op of request.operations || []) {
      if (op.type === 'anchor_gene') chart.anchorGene(op.gene_id, { position: op.position || 'centre', flipMismatchedLoci: Boolean(op.flip_mismatched_loci) });
      else if (op.type === 'trim_loci' && Array.isArray(op.locus_ids) && op.locus_ids.length) chart.trimLoci(op.locus_ids);
      else if (op.type === 'flip_loci' && Array.isArray(op.locus_ids) && op.locus_ids.length) chart.flipLoci(op.locus_ids);
      else if (op.type === 'trim_locus_to_genes') chart.trimLocusToGenes(op.locus_id, { left: op.left_gene_id, right: op.right_gene_id });
      else if (op.type === 'rename_group') chart.patch([{ type: 'groups.update', ids: [op.group_id], changes: { label: op.name } }]);
      else if (op.type === 'rename_region') chart.patch([{ type: 'clusters.update', ids: [op.cluster_id], changes: { name: op.name } }]);
      else throw new Error(`Unsupported operation: ${op.type}`);
      completed.push(op.type);
    }
    await chart.whenIdle();
    if (request.focus) { chart.focus(request.focus); await chart.whenIdle(); }
    return { matches: matches.slice(0, 100), match_count: matches.length, completed };
  }, request);
  await mkdir(outputDir, { recursive: true });
  const png = await page.evaluate(async () => Array.from(new Uint8Array(await (await document.querySelector('#plot-editor').chart.exportPng()).arrayBuffer())));
  await writeFile(resolve(outputDir, 'preview.png'), Buffer.from(png));
  async function save(selector, name) {
    await page.locator('#file-menu > summary').click();
    const pending = page.waitForEvent('download');
    await page.locator(selector).click();
    await (await pending).saveAs(resolve(outputDir, name));
  }
  await save('#download-svg', 'figure.svg');
  await save('#download-project', 'figure.clinker');
  console.log(JSON.stringify({ ...result, output: resolve(outputDir) }, null, 2));
} finally {
  await browser?.close();
  if (server.listening) await new Promise(done => server.close(done));
}
