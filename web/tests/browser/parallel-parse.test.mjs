import test from 'node:test';
import assert from 'node:assert/strict';
import { readFile } from 'node:fs/promises';
import { resolve } from 'node:path';
import { openApp, root } from './helpers.mjs';

test('parallel parsing preserves input order across batches', { timeout: 60000 }, async t => {
  const { page, url } = await openApp(t);
  await page.addInitScript(() => {
    const NativeWorker = window.Worker;
    window.parseWorkers = new Set();
    window.inspectionReads = 0;
    const readAsText = FileReader.prototype.readAsText;
    FileReader.prototype.readAsText = function (...args) { window.inspectionReads++; return readAsText.apply(this, args); };
    window.Worker = class extends NativeWorker {
      postMessage(message, ...args) {
        if (message.type === 'parse-batch') window.parseWorkers.add(this);
        super.postMessage(message, ...args);
      }
    };
  });
  await page.goto(url);
  const buffer = await readFile(resolve(root, 'examples/A. versicolor CBS 583.65.gbk'));
  const files = Array.from({ length: 40 }, (_, i) => ({ name: `cluster-${String(i).padStart(2, '0')}.gbk`, mimeType: 'text/plain', buffer }));
  await page.locator('#files').setInputFiles(files);
  await page.waitForFunction(() => !document.querySelector('#analyse').disabled);
  assert.equal(await page.evaluate(() => window.inspectionReads), 0);
  await page.locator('.run-other-settings summary').click();
  await page.locator('#no-align').check();
  await page.locator('#analyse').click();
  await page.waitForFunction(() => document.querySelector('#run-panel').hidden, {}, { timeout: 60000 });
  const actual = await page.evaluate(() => ({
    names: document.querySelector('#plot-editor').chart.data().clusters.map(cluster => cluster.source_file),
    workers: window.parseWorkers.size,
    cores: navigator.hardwareConcurrency,
  }));
  assert.deepEqual(actual.names, files.map(file => file.name));
  if (actual.cores > 1) assert.ok(actual.workers > 1);
});

test('lazy trimming checks other files for duplicate record names', { timeout: 60000 }, async t => {
  const { page, url } = await openApp(t);
  await page.goto(url);
  const buffer = await readFile(resolve(root, 'examples/A. versicolor CBS 583.65.gbk'));
  await page.locator('#files').setInputFiles(['first.gbk', 'second.gbk'].map(name => ({ name, mimeType: 'text/plain', buffer })));
  await page.waitForFunction(() => !document.querySelector('#analyse').disabled);
  await page.getByRole('button', { name: 'Trim first.gbk', exact: true }).click();
  const first = page.locator('[data-record-range][data-file="first.gbk"]');
  await first.locator('[data-range-coordinate="start"]').fill('100');
  await page.locator('#analyse').click();
  await page.waitForFunction(() => document.querySelector('#run-status').textContent.includes('occurs in multiple files'));
  await page.getByRole('button', { name: 'Trim second.gbk', exact: true }).click();
  const second = page.locator('[data-record-range][data-file="second.gbk"]');
  await second.locator('[data-range-coordinate="start"]').fill('100');
  await page.locator('#analyse').click();
  await page.waitForFunction(() => document.querySelector('#run-panel').hidden, {}, { timeout: 60000 });
});

test('parallel batches keep GFF and FASTA together across input positions', { timeout: 60000 }, async t => {
  const { page, url } = await openApp(t);
  await page.goto(url);
  const genbank = await readFile(resolve(root, 'examples/A. versicolor CBS 583.65.gbk'));
  const gff = await readFile(new URL('../../../crates/clinker-core/tests/fixtures/features.gff3', import.meta.url));
  const fasta = await readFile(new URL('../../../crates/clinker-core/tests/fixtures/features.fna', import.meta.url));
  const files = Array.from({ length: 34 }, (_, i) => ({ name: `cluster-${String(i).padStart(2, '0')}.gbk`, mimeType: 'text/plain', buffer: genbank }));
  files.splice(2, 0, { name: 'paired.fna', mimeType: 'text/plain', buffer: fasta });
  files.splice(25, 0, { name: 'paired.gff3', mimeType: 'text/plain', buffer: gff });
  await page.locator('#files').setInputFiles(files);
  await page.waitForFunction(() => !document.querySelector('#analyse').disabled);
  await page.locator('.run-other-settings summary').click();
  await page.locator('#no-align').check();
  await page.locator('#analyse').click();
  await page.waitForFunction(() => document.querySelector('#run-panel').hidden, {}, { timeout: 60000 });
  const names = await page.evaluate(() => document.querySelector('#plot-editor').chart.data().clusters.map(cluster => cluster.source_file));
  assert.deepEqual(names, files.filter(file => !file.name.endsWith('.fna')).map(file => file.name));
});
