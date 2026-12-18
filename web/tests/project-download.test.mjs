import test from 'node:test';
import assert from 'node:assert/strict';
import { downloadProjectStream } from '../src/viewer/project-download.mjs';

test('a blocked service worker allows the normal download fallback', async t => {
  const originalNavigator = Object.getOwnPropertyDescriptor(globalThis, 'navigator');
  const originalSecureContext = Object.getOwnPropertyDescriptor(globalThis, 'isSecureContext');
  t.after(() => {
    for (const [name, descriptor] of [['navigator', originalNavigator], ['isSecureContext', originalSecureContext]]) {
      if (descriptor) Object.defineProperty(globalThis, name, descriptor);
      else delete globalThis[name];
    }
  });
  Object.defineProperty(globalThis, 'isSecureContext', { configurable: true, value: true });
  Object.defineProperty(globalThis, 'navigator', { configurable: true, value: {
    serviceWorker: { register: async () => { throw new Error('Registration blocked'); } },
  } });
  assert.equal(await downloadProjectStream(new ReadableStream()), false);
});
