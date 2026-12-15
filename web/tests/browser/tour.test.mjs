import test from 'node:test';
import assert from 'node:assert/strict';
import { openApp } from './helpers.mjs';

test('the quick tour is optional and can be reopened from help', { timeout: 90000 }, async t => {
  const { page, url } = await openApp(t);
  await page.goto(url);
  assert.equal(await page.locator('#kmer-size').isVisible(), false);
  await page.locator('.run-other-settings > summary').click();
  assert.equal(await page.locator('#kmer-size').isVisible(), true);
  await page.locator('#prefilter').uncheck();
  assert.equal(await page.locator('#kmer-size').isVisible(), false);
  await page.locator('#prefilter').check();
  assert.equal(await page.locator('#kmer-size').isVisible(), true);
  await page.locator('.run-other-settings > summary').click();
  await page.locator('#load-example').click();
  await page.locator('#tour-prompt').waitFor({ state: 'visible' });
  const original = await page.evaluate(() => {
    const chart = document.querySelector('#plot-editor').chart;
    chart.patch([{ type: 'groups.update', ids: [chart.data().groups[0].uid], changes: { label: 'Edited group' } }]);
    window.originalTourChart = chart;
    return { state: chart.state(), data: chart.data(), selection: chart.selection(), canUndo: chart.canUndo(), canRedo: chart.canRedo() };
  });
  await page.getByRole('button', { name: 'Quick tour', exact: true }).first().click();
  await page.locator('.driver-popover-title').getByText('Explore', { exact: true }).waitFor();
  for (const title of ['Select and arrange', 'Figure editor', 'Add data and order', 'Tree and legend', 'Save and export']) {
    await page.locator('.driver-popover-next-btn').click();
    await page.locator('.driver-popover-title').getByText(title, { exact: true }).waitFor();
    if (title === 'Select and arrange') {
      assert.equal(await page.locator('.tour-locus-target').count(), 1);
      assert.notEqual(await page.locator('.driver-overlay').evaluate(el => getComputedStyle(el).opacity), '0');
      assert.ok(await page.locator('.driver-popover kbd').count() >= 3);
      assert.equal(await page.evaluate(() => {
        const chart = document.querySelector('#plot-editor').chart;
        const ids = chart.visibleData().clusters.flatMap(cluster => cluster.loci.map(locus => locus.uid));
        const bounds = chart.screenBounds({ loci: ids });
        const target = document.querySelector('.tour-locus-target').getBoundingClientRect();
        const viewport = document.querySelector('#plot').getBoundingClientRect();
        return Math.abs(target.top - Math.max(bounds.top, viewport.top)) < 1 &&
          Math.abs(target.bottom - Math.min(bounds.bottom, viewport.bottom)) < 1;
      }), true);
      const { uid, target } = await page.evaluate(() => {
        const chart = document.querySelector('#plot-editor').chart;
        const uid = chart.visibleData().clusters[0].loci[0].uid;
        return { uid, target: chart.screenBounds({ loci: [uid] }) };
      });
      await page.keyboard.down('Shift');
      await page.mouse.click(target.left + target.width * 0.25, target.top + target.height / 2);
      await page.keyboard.up('Shift');
      await page.waitForFunction(id => document.querySelector('#plot-editor').chart.selection().ids.includes(id), uid);
      const toolbar = page.locator('.tour-example-toolbar');
      await toolbar.waitFor({ state: 'visible' });
      await page.waitForFunction(() => document.querySelector('.tour-example-toolbar').classList.contains('driver-allowed-element'));
      await toolbar.getByRole('button', { name: 'Clear', exact: true }).click();
      assert.deepEqual(await page.evaluate(() => document.querySelector('#plot-editor').chart.selection().ids), []);
      const gene = await page.evaluate(() => {
        const chart = document.querySelector('#plot-editor').chart;
        return chart.screenBounds({ genes: [chart.visibleData().clusters[0].loci[0].genes[0].uid] });
      });
      await page.mouse.click(gene.left + gene.width / 2, gene.top + gene.height / 2, { button: 'right' });
      const geneMenu = page.locator('.tour-example .tooltip');
      await geneMenu.getByText('Edit label', { exact: true }).waitFor({ state: 'visible' });
      assert.equal(await geneMenu.evaluate(el => el.classList.contains('driver-allowed-element')), true);
      assert.ok(await geneMenu.evaluate(el => Number(getComputedStyle(el).zIndex)) >
        await page.locator('.driver-overlay').evaluate(el => Number(getComputedStyle(el).zIndex)));
      await geneMenu.locator('input[type="text"]').first().fill('Tour gene');
      await page.evaluate(() => { document.documentElement.dataset.theme = 'dark'; });
      assert.equal(await page.locator('.driver-popover').evaluate(el => getComputedStyle(el).backgroundColor), 'rgb(35, 42, 53)');
      assert.equal(await page.locator('.driver-popover kbd').first().evaluate(el => getComputedStyle(el).color), 'rgb(229, 234, 241)');
      await page.evaluate(() => { document.documentElement.dataset.theme = 'light'; });
    }
    if (title === 'Tree and legend') {
      assert.equal(await page.locator('.tour-region-target[data-region="tree"]').count(), 1);
      const node = await page.evaluate(() => document.querySelector('#plot-editor').chart.screenBounds({ treeNodes: ['clustering-5'] }));
      await page.mouse.click(node.left + node.width / 2, node.top + node.height / 2, { button: 'right' });
      const menu = page.locator('.tour-example .tooltip');
      await menu.getByRole('button', { name: 'Rotate branches' }).waitFor({ state: 'visible' });
      assert.ok(await menu.evaluate(el => Number(getComputedStyle(el).zIndex)) >
        await page.locator('.driver-overlay').evaluate(el => Number(getComputedStyle(el).zIndex)));
    }
    if (title === 'Figure editor') assert.equal(await page.locator('.tour-region-target').count(), 0);
    if (title === 'Figure editor') assert.equal(await page.locator('#plot-editor').isVisible(), true);
    if (title === 'Add data and order') assert.equal(await page.locator('#plot-editor').isHidden(), true);
  }
  await page.locator('.driver-popover-close-btn').click();
  assert.equal(await page.locator('#tour-prompt').isHidden(), true);
  assert.deepEqual(await page.evaluate(() => {
    const chart = document.querySelector('#plot-editor').chart;
    return { state: chart.state(), data: chart.data(), selection: chart.selection(), canUndo: chart.canUndo(), canRedo: chart.canRedo() };
  }), original);
  assert.equal(await page.evaluate(() => document.querySelector('#plot-editor').chart === window.originalTourChart), true);
  assert.equal(original.canUndo, true);
  assert.equal(await page.locator('.tour-example').count(), 0);
  await page.locator('#plot-help').click();
  await page.locator('#help-tour').click();
  await page.locator('.driver-popover-title').getByText('Explore', { exact: true }).waitFor();
  for (const title of ['Select and arrange']) {
    await page.locator('.driver-popover-next-btn').click();
    await page.locator('.driver-popover-title').getByText(title, { exact: true }).waitFor();
  }
  await page.locator('.driver-popover-title').getByText('Select and arrange', { exact: true }).waitFor();
  assert.equal(await page.locator('.tour-locus-target').count(), 1);
  await page.locator('.driver-popover-close-btn').click();
  assert.equal(await page.locator('.tour-locus-target').count(), 0);
  assert.deepEqual(await page.evaluate(() => document.querySelector('#plot-editor').chart.state().camera), original.state.camera);
  await page.setViewportSize({ width: 390, height: 844 });
  await page.evaluate(() => {
    const chart = document.querySelector('#plot-editor').chart;
    chart.config({ plot: { renderer: 'canvas', minimap: { show: true } } });
    chart.selection({ kind: 'loci', ids: [chart.visibleData().clusters[0].loci[0].uid] });
  });
  await page.waitForFunction(() => {
    const toolbar = document.querySelector('.cm-plot-selection-toolbar');
    const minimap = document.querySelector('canvas.clusterMapMinimap');
    if (!toolbar || toolbar.hidden || !minimap) return false;
    const a = toolbar.getBoundingClientRect(), b = minimap.getBoundingClientRect();
    return a.right <= b.left || a.left >= b.right || a.bottom <= b.top || a.top >= b.bottom;
  });
  await page.locator('#plot-help').click();
  await page.locator('#help-tour').click();
  await page.locator('.driver-popover-title').getByText('Explore', { exact: true }).waitFor();
  await page.evaluate(() => { document.querySelector('#plot-editor').chart.screenBounds = () => null; });
  const fallbackCamera = await page.evaluate(() => document.querySelector('#plot-editor').chart.state().camera);
  for (const title of ['Select and arrange']) {
    await page.locator('.driver-popover-next-btn').click();
    await page.locator('.driver-popover-title').getByText(title, { exact: true }).waitFor();
  }
  assert.equal(await page.locator('.tour-locus-target').count(), 0);
  assert.deepEqual(await page.evaluate(() => document.querySelector('#plot-editor').chart.state().camera), fallbackCamera);
  await page.locator('.driver-popover-close-btn').click();
  assert.equal(await page.locator('.tour-locus-target').count(), 0);
});
