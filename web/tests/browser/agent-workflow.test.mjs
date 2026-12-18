import test from 'node:test';
import assert from 'node:assert/strict';
import { readFile } from 'node:fs/promises';
import { openApp, root } from './helpers.mjs';
import { resolve } from 'node:path';

test('an agent can analyse, edit, preview and reopen a figure', { timeout: 120000 }, async t => {
  const { page, url } = await openApp(t, { viewport: { width: 1280, height: 800 } });
  const errors = [];
  page.on('pageerror', error => errors.push(error.message));
  await page.goto(url);
  await page.locator('#files').setInputFiles([
    resolve(root, 'examples/A. versicolor CBS 583.65.gbk'),
    resolve(root, 'examples/A. burnettii MST-FP2249.gbk'),
  ]);
  await page.waitForFunction(() => !document.querySelector('#analyse').disabled);
  await page.locator('#analyse').click();
  await page.waitForFunction(() => document.querySelector('#run-panel').hidden, {}, { timeout: 90000 });

  const edit = await page.evaluate(async () => {
    const chart = document.querySelector('#plot-editor').chart;
    await chart.whenReady();
    const clusters = chart.data().clusters;
    const first = clusters[0];
    const gene = first.loci.flatMap(locus => locus.genes).find(item => item.group != null)
      || first.loci[0].genes[0];
    const anchor = chart.anchorGene(gene.uid);
    chart.trimLoci(first.loci.map(locus => locus.uid));
    chart.patch([{ type: 'clusters.update', ids: [first.uid], changes: { name: 'Agent edited region' } }]);
    await chart.whenIdle();
    chart.focus({ clusters: [first.uid] });
    await chart.whenIdle();
    return { clusterId: first.uid, geneId: gene.uid, anchor: Boolean(anchor), name: first.name };
  });
  assert.ok(edit.geneId);
  assert.ok(edit.anchor);
  assert.equal(edit.name, 'Agent edited region');
  const preview = await page.screenshot();
  assert.deepEqual([...preview.subarray(0, 8)], [137, 80, 78, 71, 13, 10, 26, 10]);

  async function download(id) {
    await page.locator('#file-menu > summary').click();
    const pending = page.waitForEvent('download');
    await page.locator(id).click();
    return readFile(await (await pending).path());
  }
  const svg = (await download('#download-svg')).toString();
  assert.match(svg, /Agent edited region/);
  const project = await download('#download-project');
  await page.locator('#clinker-file').setInputFiles({ name: 'agent-edited.clinker', mimeType: 'application/zip', buffer: project });
  await page.waitForFunction(() => document.querySelector('#plot-status').textContent.includes('Loaded clinker project'), {}, { timeout: 60000 });
  const restored = await page.evaluate(async clusterId => {
    const chart = document.querySelector('#plot-editor').chart;
    await chart.whenReady();
    return { name: chart.data().clusters.find(cluster => cluster.uid === clusterId)?.name, state: chart.state() };
  }, edit.clusterId);
  assert.equal(restored.name, 'Agent edited region');
  assert.ok(restored.state);
  assert.deepEqual(errors, []);
});
