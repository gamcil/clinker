#!/usr/bin/env node
// Draft local MCP adapter: one child process owns one persistent figure.
import { spawn } from 'node:child_process';
import { createInterface } from 'node:readline';
import { resolve } from 'node:path';
import { readFile } from 'node:fs/promises';
import { existsSync } from 'node:fs';
import { McpServer } from '@modelcontextprotocol/sdk/server/mcp.js';
import { StdioServerTransport } from '@modelcontextprotocol/sdk/server/stdio.js';
import { z } from 'zod';

const server = new McpServer({ name: 'clinker-figure', version: '0.1.0' }, {
  instructions: 'Use one session per figure. Call figure_help for supported operations and their parameters. Inspect IDs before edits; preview changes and save before ending. Separate calls are not atomic.'
});
let child, lines, sessionError = '', queue = Promise.resolve();
function serial(fn) {
  const result = queue.then(fn);
  queue = result.catch(() => {});
  return result;
}
function start() {
  if (child) throw new Error('A figure session is already active; save and end it first.');
  child = spawn(process.execPath, [resolve(import.meta.dirname, 'figure-session.mjs')], { stdio: ['pipe', 'pipe', 'pipe'] });
  sessionError = '';
  child.stderr.on('data', data => { sessionError = (sessionError + data).slice(-4000); process.stderr.write(data); });
  // A failed startup can close stdin before the process exit is observed.
  child.stdin.on('error', error => { if (error.code !== 'EPIPE') process.stderr.write(`Figure session input: ${error.message}\n`); });
  lines = createInterface({ input: child.stdout })[Symbol.asyncIterator]();
  child.on('error', error => process.stderr.write(`Figure session: ${error.message}\n`));
}
async function call(request) {
  if (!child) throw new Error('Start a figure session first.');
  if (child.exitCode !== null || child.signalCode !== null) throw new Error('The figure session has exited. End it and start a new session.');
  child.stdin.write(`${JSON.stringify(request)}\n`);
  const line = await lines.next();
  if (line.done) throw new Error(`The figure session exited unexpectedly.${sessionError.includes('Playwright Chromium is not installed') ? ' Install Chromium with: clinker-mcp install-browser' : ' Check the server logs for details.'}`);
  const response = JSON.parse(line.value);
  if (!response.ok) throw new Error(response.error);
  return response.result;
}
async function stop() {
  if (!child) return;
  const current = child;
  try { if (current.exitCode === null && current.signalCode === null) await call({ action: 'quit' }); }
  finally { current.stdin.end(); child = undefined; lines = undefined; }
}
const text = result => ({ content: [{ type: 'text', text: JSON.stringify(result) }] });
const tool = (name, config, fn) => server.registerTool(name, config, args => serial(async () => {
  try { return await fn(args); }
  catch (error) { return { isError: true, content: [{ type: 'text', text: error.message }] }; }
}));

const packagedGuides = resolve(import.meta.dirname, '../guides');
const guideRoot = existsSync(packagedGuides) ? packagedGuides : resolve(import.meta.dirname, '../web/node_modules/clustermap.js');
const guides = {
  session: resolve(import.meta.dirname, 'figure-session.md'),
  clustermap: resolve(guideRoot, 'API.md'),
  editor: resolve(guideRoot, 'EDITOR.md'),
  tree: resolve(guideRoot, 'TREE_SCHEMA.md'),
  domains: resolve(guideRoot, 'GENE_DOMAINS.md'),
  features: resolve(guideRoot, 'SBOL_FEATURES.md'),
  annotations: resolve(guideRoot, 'ANNOTATION_SCHEMA.md')
};
tool('figure_help', { description: 'Read the operation guide or bundled Clustermap configuration and patch schemas. Call this before edits when parameter names or supported actions are unclear.', inputSchema: {
  topic: z.enum(['session', 'clustermap', 'editor', 'tree', 'domains', 'features', 'annotations']).default('session')
} }, async ({ topic }) => ({ content: [{ type: 'text', text: await readFile(guides[topic], 'utf8') }] }));

tool('start_figure', { description: 'Start a persistent figure from a .clinker project OR analyse local annotation files.', inputSchema: {
  project: z.string().optional(), files: z.array(z.string()).min(1).optional()
} }, async ({ project, files }) => {
  if (Boolean(project) === Boolean(files)) throw new Error('Provide either project or files.');
  start();
  try { return text(await call(project ? { action: 'open', path: project } : { action: 'analyse', files })); }
  catch (error) { child?.kill(); child = undefined; lines = undefined; throw error; }
});
tool('inspect_figure', { description: 'Inspect figure data, IDs, settings or state. Link queries require a gene, link or cluster pair.', inputSchema: {
  kind: z.string(), query: z.string().optional(), offset: z.number().int().nonnegative().optional(), visible: z.boolean().optional(), id: z.string().optional(), gene_id: z.string().optional(), cluster_ids: z.array(z.string()).length(2).optional(), region_id: z.string().optional(), locus_id: z.string().optional(), group_id: z.string().optional(), targets: z.record(z.string(), z.unknown()).optional()
} }, async args => text(await call({ action: 'inspect', ...args })));
tool('edit_figure', { description: 'Apply one figure edit; call figure_help with topic session for parameters and examples. Use patch for atomic batches of gene, group, link, tree, domain, feature and annotation edits; config changes appearance.', inputSchema: {
  type: z.enum(['anchor_gene', 'flip_loci', 'remove_regions', 'remove', 'keep', 'trim_loci', 'restore_loci', 'trim_locus_to_genes', 'rename_group', 'rename_region', 'rename_regions', 'config', 'gene_label_scope', 'label_genes', 'scale_genes', 'patch', 'preview_feature', 'preview_tree_presentation', 'preview_collapse_tree', 'preview_collapse_line', 'ui_appearance', 'clear_history', 'offsets', 'reorder_regions', 'minimum_genes', 'collapse_tree', 'rotate_tree_node', 'ladderize_tree', 'tree', 'organization', 'expand_group', 'state', 'selection', 'highlight', 'camera', 'fit', 'undo', 'redo', 'focus']), parameters: z.record(z.string(), z.unknown()).optional()
} }, async ({ type, parameters = {} }) => text(await call({ ...parameters, action: 'edit', type })));
tool('show_similarity_tree', { description: 'Show the calculated similarity dendrogram.', inputSchema: {} }, async () => text(await call({ action: 'similarity_tree' })));
tool('preview_figure', { description: 'Save a PNG preview and return it as an image. The specified file is overwritten.', inputSchema: {
  path: z.string(), view: z.enum(['figure', 'viewport']).default('figure'), options: z.record(z.string(), z.unknown()).optional()
} }, async args => {
  const result = await call({ action: 'preview', ...args });
  const png = await readFile(result.path);
  return { content: [{ type: 'text', text: JSON.stringify(result) }, { type: 'image', mimeType: 'image/png', data: png.toString('base64') }] };
});
tool('save_figure', { description: 'Save figure.clinker and figure.svg in a directory; existing files with those names are overwritten.', inputSchema: { directory: z.string() } }, async args => text(await call({ action: 'save', ...args })));
tool('end_figure', { description: 'Close the active session. Save first; unsaved edits and undo history are lost.', inputSchema: {} }, async () => { await stop(); return text({ ended: true }); });

process.on('SIGTERM', () => { child?.kill(); process.exit(0); });
process.on('SIGINT', () => { child?.kill(); process.exit(0); });
process.stdin.on('end', () => { child?.kill(); });
await server.connect(new StdioServerTransport());
