import { cp, mkdir, mkdtemp, readFile, rm } from 'node:fs/promises';
import { spawnSync } from 'node:child_process';
import { resolve } from 'node:path';
import { tmpdir } from 'node:os';

const root = resolve(import.meta.dirname, '..');
const output = resolve(root, '.build/mcp-package');
const docs = ['README.md', 'TREE_SCHEMA.md', 'GENE_DOMAINS.md', 'SBOL_FEATURES.md', 'ANNOTATION_SCHEMA.md'];
const manifest = JSON.parse(await readFile(resolve(root, 'dist/build.json'), 'utf8'));
const webPackage = JSON.parse(await readFile(resolve(root, 'package.json'), 'utf8'));
const mcpPackage = JSON.parse(await readFile(resolve(root, 'mcp/package.json'), 'utf8'));
for (const name of ['@modelcontextprotocol/sdk', 'zod', 'playwright']) {
  if (mcpPackage.dependencies[name] !== (webPackage.dependencies[name] || webPackage.devDependencies[name])) throw new Error(`MCP and web dependency versions differ for ${name}`);
}
if (manifest.format !== 'clinker-web-build') throw new Error('Build the web app first with sh web/build.sh');
await rm(output, { recursive: true, force: true });
await mkdir(output, { recursive: true });
// The existing packager checks the build manifest and every asset hash.
const temp = await mkdtemp(resolve(tmpdir(), 'clinker-mcp-assets-'));
try {
  const result = spawnSync(process.execPath, [resolve(root, 'scripts/package.mjs'), resolve(temp, 'dist')], { stdio: 'inherit' });
  if (result.status !== 0) throw result.error || new Error('Could not package web assets');
  await cp(resolve(temp, 'dist'), resolve(output, 'dist'), { recursive: true });
  // wasm-pack's nested .gitignore excludes its entire output from npm pack.
  await rm(resolve(output, 'dist/pkg/.gitignore'), { force: true });
} finally { await rm(temp, { recursive: true, force: true }); }
await mkdir(resolve(output, 'scripts'));
await mkdir(resolve(output, 'guides'));
for (const name of ['figure-mcp.mjs', 'figure-session.mjs', 'figure-session.md']) await cp(resolve(root, 'mcp', name), resolve(output, 'scripts', name));
for (const name of docs) await cp(resolve(root, 'node_modules/clustermap.js', name), resolve(output, 'guides', name));
await cp(resolve(root, 'mcp/cli.mjs'), resolve(output, 'scripts/cli.mjs'));
await cp(resolve(root, 'mcp/package.json'), resolve(output, 'package.json'));
await cp(resolve(root, 'mcp/README.md'), resolve(output, 'README.md'));
await cp(resolve(root, '../LICENSE'), resolve(output, 'LICENSE'));
console.log(`MCP package staged at ${output}. Run npm pack there to create a tarball.`);
