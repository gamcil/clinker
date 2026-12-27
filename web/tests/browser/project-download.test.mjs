import test from 'node:test';
import assert from 'node:assert/strict';
import { createServer } from 'node:http';
import { readFile } from 'node:fs/promises';
import { fileURLToPath } from 'node:url';
import { chromium, firefox, webkit } from 'playwright';

const source = fileURLToPath(new URL('../../src/', import.meta.url));

test('project download retries without an iframe when Firefox bypasses the worker', {
  skip: (process.env.CLINKER_TEST_BROWSER || 'chromium') !== 'firefox',
}, async t => {
  const downloadModule = await readFile(`${source}/viewer/project-download.mjs`);
  const worker = (await readFile(`${source}/project-download-worker.js`, 'utf8'))
    .replace('  const url = new URL(event.request.url);',
      "  if (event.request.destination === 'iframe') return;\n  const url = new URL(event.request.url);");
  const requests = [];
  const server = createServer((request, response) => {
    requests.push(request.url);
    if (request.url === '/') response.writeHead(200, { 'Content-Type': 'text/html' }).end('<!doctype html>');
    else if (request.url === '/viewer/project-download.mjs') response.writeHead(200, { 'Content-Type': 'text/javascript' }).end(downloadModule);
    else if (request.url === '/project-download-worker.js') response.writeHead(200, { 'Content-Type': 'text/javascript' }).end(worker);
    else response.writeHead(404, { 'Content-Type': 'text/html' }).end('Not found');
  });
  await new Promise(resolve => server.listen(0, '127.0.0.1', resolve));
  t.after(() => { server.closeAllConnections(); return new Promise(resolve => server.close(resolve)); });
  const browser = await ({ chromium, firefox, webkit }[process.env.CLINKER_TEST_BROWSER || 'chromium']).launch();
  t.after(() => browser.close());
  const page = await browser.newPage();
  await page.goto(`http://127.0.0.1:${server.address().port}/`);
  const downloadPromise = page.waitForEvent('download');
  const completed = page.evaluate(async () => {
    const { downloadProjectStream } = await import('/viewer/project-download.mjs');
    return downloadProjectStream(new ReadableStream({
      start(controller) { controller.enqueue(new Uint8Array([1, 2, 3])); controller.close(); },
    }));
  });
  const download = await Promise.race([downloadPromise, completed.then(success => {
    assert.equal(success, true, 'project download worker did not start');
    return downloadPromise;
  })]);
  assert.equal(await completed, true);
  assert.equal(download.suggestedFilename(), 'clinker-project.clinker');
  const chunks = [];
  for await (const chunk of await download.createReadStream()) chunks.push(chunk);
  assert.deepEqual(Buffer.concat(chunks), Buffer.from([1, 2, 3]));
  assert.equal(requests.filter(path => path.startsWith('/__clinker_project_download__/')).length, 1);
});

test('project download works under a deployed subdirectory', async t => {
  const downloadModule = await readFile(`${source}/viewer/project-download.mjs`);
  const worker = await readFile(`${source}/project-download-worker.js`);
  const server = createServer((request, response) => {
    if (request.url === '/clinker/') response.writeHead(200, { 'Content-Type': 'text/html' }).end('<!doctype html>');
    else if (request.url === '/clinker/viewer/project-download.mjs') response.writeHead(200, { 'Content-Type': 'text/javascript' }).end(downloadModule);
    else if (request.url === '/clinker/project-download-worker.js') response.writeHead(200, { 'Content-Type': 'text/javascript' }).end(worker);
    else response.writeHead(404, { 'Content-Type': 'text/html' }).end('Not found');
  });
  await new Promise(resolve => server.listen(0, '127.0.0.1', resolve));
  t.after(() => { server.closeAllConnections(); return new Promise(resolve => server.close(resolve)); });
  const browser = await ({ chromium, firefox, webkit }[process.env.CLINKER_TEST_BROWSER || 'chromium']).launch();
  t.after(() => browser.close());
  const page = await browser.newPage();
  const base = `http://127.0.0.1:${server.address().port}/clinker/`;
  await page.goto(base);
  const downloadPromise = page.waitForEvent('download');
  const completed = page.evaluate(async () => {
    const { downloadProjectStream } = await import('/clinker/viewer/project-download.mjs');
    return downloadProjectStream(new ReadableStream({
      start(controller) { controller.enqueue(new Uint8Array([1, 2, 3])); controller.close(); },
    }));
  });
  const download = await Promise.race([downloadPromise, completed.then(success => {
    assert.equal(success, true, 'project download worker did not start');
    return downloadPromise;
  })]);
  assert.equal(await completed, true);
  assert.equal(await page.evaluate(async () => (await navigator.serviceWorker.ready).scope), base);
  const chunks = [];
  for await (const chunk of await download.createReadStream()) chunks.push(chunk);
  assert.deepEqual(Buffer.concat(chunks), Buffer.from([1, 2, 3]));
});
