import test from 'node:test';
import assert from 'node:assert/strict';
import { parseProjectStream } from '../src/viewer/project-stream.mjs';

function stream(text, size = 7) {
  const bytes = new TextEncoder().encode(text); let offset = 0;
  return new ReadableStream({ pull(controller) {
    if (offset === bytes.length) return controller.close();
    controller.enqueue(bytes.subarray(offset, offset += size));
    offset = Math.min(offset, bytes.length);
  } });
}
function plain(value) {
  if (ArrayBuffer.isView(value)) return [...value];
  if (Array.isArray(value)) return value.map(plain);
  if (value && typeof value === 'object') return Object.fromEntries(Object.entries(value).map(([key, child]) => [key, plain(child)]));
  return value;
}
const sample = { format: 'clinker-project', version: 3, text: '🧬 line\n" \\ ending',
  figure: { data: { clusters: [{ uid: 'x', tags: [true, null, -4.2e-4] }] } },
  analysis: { analysis: { links: { querySet: [0, 1, 2], targetSet: [2, 1, 0], identity: [1, 0.5, 0], similarity: [1, 0.75, 0.5] } } } };
for (const size of [1, 7, 64, 65536]) test(`streaming JSON matches normal parsing at ${size}-byte boundaries`, async () => {
  const result = await parseProjectStream(stream(JSON.stringify(sample), size));
  assert.deepEqual(plain(result), sample);
  assert.ok(result.analysis.analysis.links.querySet instanceof Uint32Array);
  assert.ok(result.analysis.analysis.links.identity instanceof Float32Array);
});
for (const text of ['', '{', '{}{}', '[1,]', '{"a":1,}', '{"a" 2}', '{"a":}', '[true false]', '01', '1x', '"unterminated', '[1,,2]']) {
  test(`rejects invalid JSON ${JSON.stringify(text)}`, async () => assert.rejects(parseProjectStream(stream(text, 2)), SyntaxError));
}
test('rejects invalid compact column values', async () => {
  for (const value of ['-1', '1.2', '4294967296', 'null', 'true', '{}']) {
    const text = `{"analysis":{"analysis":{"links":{"querySet":[${value}]}}}}`;
    await assert.rejects(parseProjectStream(stream(text)), SyntaxError);
  }
});
test('handles duplicate keys and __proto__ as ordinary JSON keys', async () => {
  const text = '{"__proto__":{"polluted":true},"a":1,"a":2}';
  assert.deepEqual(await parseProjectStream(stream(text)), JSON.parse(text));
  assert.equal({}.polluted, undefined);
});
test('can be cancelled without reading the rest of the stream', async () => {
  const controller = new AbortController(); controller.abort();
  await assert.rejects(parseProjectStream(stream(JSON.stringify(sample)), { signal: controller.signal }), /abort/i);
});
