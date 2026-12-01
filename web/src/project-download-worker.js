self.addEventListener('install', () => self.skipWaiting());
self.addEventListener('activate', event => event.waitUntil(self.clients.claim()));
self.addEventListener('message', event => {
  if (event.data?.type === 'identify-client' && event.ports[0]) {
    event.ports[0].postMessage({ clientId: event.source?.id });
  }
});
self.addEventListener('fetch', event => {
  const url = new URL(event.request.url);
  const match = url.pathname.match(/\/__clinker_project_download__\/([^/]+)$/);
  if (!match) return;
  event.respondWith((async () => {
    const client = await self.clients.get(url.searchParams.get('client'));
    if (!client) return new Response('The project page is no longer open.', { status: 410 });
    const channel = new MessageChannel();
    const port = channel.port1;
    let controller;
    let resolvePull;
    port.onmessage = ({ data }) => {
      if (data.type === 'chunk') controller.enqueue(data.chunk);
      else if (data.type === 'end') { controller.close(); port.close(); }
      else if (data.type === 'error') { controller.error(new Error(data.message)); port.close(); }
      resolvePull?.();
      resolvePull = null;
    };
    const body = new ReadableStream({
      start(value) { controller = value; },
      pull() { return new Promise(resolve => { resolvePull = resolve; port.postMessage({ type: 'pull' }); }); },
      cancel() { port.postMessage({ type: 'cancel' }); port.close(); },
    });
    client.postMessage({ type: 'start-project-download', id: match[1] }, [channel.port2]);
    return new Response(body, { headers: {
      'Content-Type': 'application/zip',
      'Content-Disposition': 'attachment; filename="clinker-project.clinker"',
      'Cache-Control': 'no-store',
    } });
  })());
});
