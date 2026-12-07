import test from 'node:test';
import assert from 'node:assert/strict';
import { resolve } from 'node:path';
import { openApp, root } from './helpers.mjs';

for (const prefilter of [true, false]) {
  test(`clustering has its own completed step with prefilter ${prefilter ? 'on' : 'off'}`, async t => {
    const { page, url } = await openApp(t);
    if (prefilter) await page.addInitScript(() => {
      const NativeWorker = window.Worker;
      window.filterEvents = [];
      window.releaseFilterEvents = null;
      window.filterReleased = false;
      window.Worker = class extends NativeWorker {
        set onmessage(handler) {
          super.onmessage = event => {
            if (!window.filterReleased && (event.data.type === 'filter-progress' || (event.data.type === 'parsed' && window.filterEvents.length))) {
              window.filterEvents.push(event);
              window.releaseFilterEvents = () => {
                window.filterReleased = true;
                const pending = window.filterEvents.splice(0);
                for (const item of pending) handler(item);
              };
            } else {
              handler(event);
              if (event.data.type === 'clustering-progress' && event.data.completed > 0 && event.data.completed < event.data.total && !window.clusteringProgressSnapshot) {
                const step = document.querySelector('[data-run-step="clustering"]');
                window.clusteringProgressSnapshot = {
                  state: step.dataset.state,
                  value: step.querySelector('progress').value,
                  text: step.querySelector('.step-result').textContent,
                };
              }
            }
          };
        }
      };
    });
    await page.goto(url);
    await page.locator('#files').setInputFiles([
      resolve(root, 'examples/A. versicolor CBS 583.65.gbk'),
      resolve(root, 'examples/P. vexata CBS 129021.gbk'),
    ]);
    await page.waitForFunction(() => !document.querySelector('#analyse').disabled);
    assert.equal(await page.locator('#cluster-identity').isDisabled(), true);
    await page.locator('#cluster-similar').check();
    assert.equal(await page.locator('#cluster-identity').isEnabled(), true);
    await page.locator('#cluster-identity').fill('99');
    if (!prefilter) await page.locator('#prefilter').uncheck();
    await page.locator('#analyse').click();
    if (prefilter) {
      await page.waitForFunction(() => window.filterEvents.length > 0);
      const progress = await page.evaluate(() => window.clusteringProgressSnapshot);
      assert.equal(progress.state, 'active');
      assert.ok(progress.value > 0 && progress.value < 100);
      assert.match(progress.text, /distinct proteins/);
      const clustering = page.locator('[data-run-step="clustering"]');
      assert.equal(await clustering.getAttribute('data-state'), 'complete');
      assert.match(await clustering.locator('.step-result').textContent(), /proteins into .* representatives/);
      await page.evaluate(() => window.releaseFilterEvents());
    }
    await page.waitForFunction(() => document.querySelector('#run-panel').hidden, {}, { timeout: 60000 });
    const clustering = page.locator('[data-run-step="clustering"]');
    assert.equal(await clustering.getAttribute('data-state'), 'complete');
    assert.match(await clustering.locator('.step-result').textContent(), /proteins into .* representatives/);
    const filtering = page.locator('[data-run-step="prefilter"]');
    assert.equal(await filtering.getAttribute('hidden') !== null, !prefilter);
    if (prefilter) assert.match(await filtering.locator('.step-result').textContent(), /Filtered out .* distinct representative pairs; retained/);
  });
}
