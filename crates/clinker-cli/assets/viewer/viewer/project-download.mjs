export async function downloadProjectStream(stream) {
  if (!navigator.serviceWorker || !globalThis.isSecureContext) return false;
  const workerUrl = new URL('../project-download-worker.js?v=28d767504ccea70b', import.meta.url);
  try {
    await navigator.serviceWorker.register(workerUrl, { scope: new URL('../', import.meta.url).href });
    let timer;
    try {
      await Promise.race([
        navigator.serviceWorker.ready,
        new Promise((_, reject) => { timer = setTimeout(() => reject(new Error('Worker activation timed out')), 10000); }),
      ]);
    } finally { clearTimeout(timer); }
  } catch {
    return false;
  }
  if (!navigator.serviceWorker.controller || navigator.serviceWorker.controller.scriptURL !== workerUrl.href) {
    try {
      await new Promise((resolve, reject) => {
      const timer = setTimeout(() => { navigator.serviceWorker.removeEventListener('controllerchange', changed); reject(new Error('Project download worker did not start')); }, 10000);
      function changed() {
        if (navigator.serviceWorker.controller?.scriptURL !== workerUrl.href) return;
        clearTimeout(timer);
        navigator.serviceWorker.removeEventListener('controllerchange', changed);
        resolve();
      }
      navigator.serviceWorker.addEventListener('controllerchange', changed);
      changed();
      });
    } catch {
      return false;
    }
  }
  const worker = navigator.serviceWorker.controller;
  const identity = new MessageChannel();
  const clientId = await new Promise((resolve, reject) => {
    const timer = setTimeout(() => reject(new Error('Project download worker did not respond')), 10000);
    identity.port1.onmessage = ({ data }) => { clearTimeout(timer); identity.port1.close(); resolve(data.clientId); };
    worker.postMessage({ type: 'identify-client' }, [identity.port2]);
  });
  if (!clientId) throw new Error('Could not identify the project page for download');
  const id = crypto.randomUUID();
  const reader = stream.getReader();
  let finish, fail;
  let started = false;
  const completed = new Promise((resolve, reject) => { finish = resolve; fail = reject; });
  const timer = setTimeout(() => fail(new Error('Project download did not start')), 30000);
  const start = event => {
    if (event.data?.type !== 'start-project-download' || event.data.id !== id || !event.ports[0]) return;
    started = true;
    clearTimeout(timer);
    navigator.serviceWorker.removeEventListener('message', start);
    const port = event.ports[0];
    port.onmessage = async ({ data }) => {
      if (data.type === 'pull') {
        try {
          const { value, done } = await reader.read();
          if (done) { port.postMessage({ type: 'end' }); port.close(); finish(); }
          else {
            const chunk = value.slice();
            port.postMessage({ type: 'chunk', chunk }, [chunk.buffer]);
          }
        } catch (error) {
          port.postMessage({ type: 'error', message: error.message || String(error) });
          port.close();
          fail(error);
        }
      } else if (data.type === 'cancel') {
        await reader.cancel();
        port.close();
        finish();
      }
    };
  };
  navigator.serviceWorker.addEventListener('message', start);
  const frame = document.createElement('iframe');
  frame.hidden = true;
  const url = new URL(`../__clinker_project_download__/${id}`, import.meta.url);
  url.searchParams.set('client', clientId);
  frame.src = url.href;
  frame.addEventListener('load', () => {
    try {
      if (!started && frame.contentWindow.location.pathname === url.pathname) {
        const message = frame.contentDocument?.body?.textContent?.trim();
        if (message === 'The project page is no longer open.') {
          fail(new Error(message));
          return;
        }
        // Firefox can bypass a newly installed worker for iframe navigations.
        // A separate top-level navigation avoids that iframe-specific failure.
        const link = document.createElement('a');
        link.href = url.href;
        link.download = 'clinker-project.clinker';
        document.body.append(link);
        link.click();
        link.remove();
      }
    } catch { /* Download response is not accessible as a document. */ }
  });
  document.body.append(frame);
  try { await completed; } finally {
    clearTimeout(timer);
    navigator.serviceWorker.removeEventListener('message', start);
    reader.cancel().catch(() => {});
    frame.remove();
  }
  return true;
}
