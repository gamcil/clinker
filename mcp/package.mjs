import { cp, mkdir, mkdtemp, readFile, rm, writeFile } from 'node:fs/promises';
import { spawnSync } from 'node:child_process';
import { resolve } from 'node:path';
import { tmpdir } from 'node:os';
import { createHash } from 'node:crypto';

const root = resolve(import.meta.dirname, '..');
const web = resolve(root, 'web');
const output = resolve(import.meta.dirname, '.build/package');
const docs = ['API.md', 'EDITOR.md', 'TREE_SCHEMA.md', 'GENE_DOMAINS.md', 'SBOL_FEATURES.md', 'ANNOTATION_SCHEMA.md'];
const manifest = JSON.parse(await readFile(resolve(web, 'dist/build.json'), 'utf8'));
if (manifest.format !== 'clinker-web-build') throw new Error('Build the web app first with sh web/build.sh');
const vendor = await readFile(resolve(web, 'node_modules/clustermap.js/dist/clustermap.mjs'));
if (createHash('sha256').update(vendor).digest('hex') !== manifest.files['vendor/clustermap/clustermap.mjs']) {
  throw new Error('Clustermap documentation does not match the web build. Rebuild the web app first.');
}
await rm(output, { recursive: true, force: true });
await mkdir(output, { recursive: true });
// The existing packager checks the build manifest and every asset hash.
const temp = await mkdtemp(resolve(tmpdir(), 'clinker-mcp-assets-'));
try {
  const result = spawnSync(process.execPath, [resolve(web, 'scripts/package.mjs'), resolve(temp, 'dist')], { stdio: 'inherit' });
  if (result.status !== 0) throw result.error || new Error('Could not package web assets');
  await cp(resolve(temp, 'dist'), resolve(output, 'dist'), { recursive: true });
  // wasm-pack's nested .gitignore excludes its entire output from npm pack.
  await rm(resolve(output, 'dist/pkg/.gitignore'), { force: true });
} finally { await rm(temp, { recursive: true, force: true }); }
await mkdir(resolve(output, 'scripts'));
await mkdir(resolve(output, 'guides'));
for (const name of ['figure-mcp.mjs', 'figure-session.mjs', 'figure-session.md']) await cp(resolve(import.meta.dirname, name), resolve(output, 'scripts', name));
for (const name of docs) await cp(resolve(web, 'node_modules/clustermap.js', name), resolve(output, 'guides', name));
await cp(resolve(root, 'mcp/cli.mjs'), resolve(output, 'scripts/cli.mjs'));
const packageJson = JSON.parse(await readFile(resolve(import.meta.dirname, 'package.json'), 'utf8'));
delete packageJson.scripts;
await writeFile(resolve(output, 'package.json'), `${JSON.stringify(packageJson, null, 2)}\n`);
await cp(resolve(root, 'mcp/README.md'), resolve(output, 'README.md'));
await cp(resolve(root, 'LICENSE'), resolve(output, 'LICENSE'));
console.log(`MCP package staged at ${output}. Run npm pack there to create a tarball.`);
