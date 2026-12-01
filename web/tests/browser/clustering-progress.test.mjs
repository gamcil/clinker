import test from 'node:test';
import assert from 'node:assert/strict';
import { resolve } from 'node:path';
import { openApp, root } from './helpers.mjs';

for (const prefilter of [true, false]) {
  test(`clustering has its own completed step with prefilter ${prefilter ? 'on' : 'off'}`, async t => {
    const { page, url } = await openApp(t);
    await page.goto(url);
    await page.locator('#files').setInputFiles([
      resolve(root, 'examples/A. versicolor CBS 583.65.gbk'),
      resolve(root, 'examples/P. vexata CBS 129021.gbk'),
    ]);
    await page.waitForFunction(() => !document.querySelector('#analyse').disabled);
    await page.locator('.run-other-settings summary').click();
    await page.locator('#cluster-similar').check();
    if (!prefilter) await page.locator('#prefilter').uncheck();
    await page.locator('#analyse').click();
    await page.waitForFunction(() => document.querySelector('#run-panel').hidden, {}, { timeout: 60000 });
    const clustering = page.locator('[data-run-step="clustering"]');
    assert.equal(await clustering.getAttribute('data-state'), 'complete');
    assert.match(await clustering.locator('.step-result').textContent(), /representatives.*verification alignments/);
    const filtering = page.locator('[data-run-step="prefilter"]');
    assert.equal(await filtering.getAttribute('hidden') !== null, !prefilter);
    if (prefilter) assert.match(await filtering.locator('.step-result').textContent(), /directed representative comparisons/);
  });
}
