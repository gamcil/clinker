// Incremental JSON parser for Clinker projects. Numeric columns are
// accumulated in typed chunks; other values use ordinary JSON objects.
const columns = new Map([
  ["analysis.analysis.links.geneClusterRanks", Uint32Array], ["analysis.analysis.links.setOffsets", Uint32Array],
  ["analysis.analysis.links.setGenes", Uint32Array], ["analysis.analysis.links.querySet", Uint32Array],
  ["analysis.analysis.links.targetSet", Uint32Array],
  ["analysis.analysis.links.identity", Float32Array], ["analysis.analysis.links.similarity", Float32Array],
]);
const PAGE_SIZE = 65536;
const fail = () => { throw new SyntaxError("the selected file is not valid JSON"); };

class NumericColumn {
  constructor(type, name) { this.type = type; this.name = name; this.pages = []; this.length = 0; }
  push(value) {
    if (typeof value !== "number" || !Number.isFinite(value) ||
        (this.type === Uint32Array && (!Number.isInteger(value) || value < 0 || value > 0xffffffff)) ||
        (this.name === "identity" && (value < 0 || value > 1)) ||
        (this.type === Float32Array && !Number.isFinite(Math.fround(value)))) fail();
    if (this.length >= 0xffffffff) throw new RangeError("project link column is too large");
    const index = this.length++;
    if ((index % PAGE_SIZE) === 0) this.pages.push(new this.type(PAGE_SIZE));
    this.pages[this.pages.length - 1][index % PAGE_SIZE] = value;
  }
  finish() {
    const result = new this.type(this.length);
    for (let i = 0, offset = 0; i < this.pages.length; i++, offset += PAGE_SIZE) {
      result.set(this.pages[i].subarray(0, Math.min(PAGE_SIZE, this.length - offset)), offset);
      this.pages[i] = null;
    }
    this.pages = [];
    return result;
  }
}

class ProjectParser {
  constructor() { this.stack = []; this.root = undefined; this.rootDone = false; this.buffer = ""; }
  valuePath() {
    const parent = this.stack.at(-1);
    if (!parent) return "";
    return parent.kind === "object" ? (parent.path ? `${parent.path}.${parent.key}` : parent.key) : `${parent.path}.*`;
  }
  attach(value) {
    const parent = this.stack.at(-1);
    if (!parent) { if (this.rootDone) fail(); this.root = value; this.rootDone = true; return; }
    if (parent.kind === "object") {
      if (parent.state !== "value") fail();
      Object.defineProperty(parent.value, parent.key, { value, writable: true, enumerable: true, configurable: true });
      parent.state = "comma";
    } else {
      if (parent.state !== "first" && parent.state !== "value") fail();
      parent.value.push(value); parent.state = "comma";
    }
  }
  token(kind, value) {
    const frame = this.stack.at(-1);
    if (kind === "}") {
      if (!frame || frame.kind !== "object" || !["first", "comma"].includes(frame.state)) fail();
      this.stack.pop(); return;
    }
    if (kind === "]") {
      if (!frame || frame.kind !== "array" || !["first", "comma"].includes(frame.state)) fail();
      this.stack.pop();
      if (frame.column) {
        const parent = this.stack.at(-1);
        if (!parent || parent.kind !== "object") fail();
        Object.defineProperty(parent.value, frame.parentKey, { value: frame.value.finish(), writable: true, enumerable: true, configurable: true });
      }
      return;
    }
    if (kind === ",") {
      if (!frame || frame.state !== "comma") fail();
      frame.state = frame.kind === "object" ? "key" : "value"; return;
    }
    if (kind === ":") {
      if (!frame || frame.kind !== "object" || frame.state !== "colon") fail();
      frame.state = "value"; return;
    }
    if (frame?.kind === "object" && ["first", "key"].includes(frame.state)) {
      if (kind !== "string") fail();
      frame.key = value; frame.state = "colon"; return;
    }
    if (kind === "{" || kind === "[") {
      if (frame?.column) fail();
      const path = this.valuePath();
      const Column = kind === "[" ? columns.get(path) : null;
      const parentKey = frame?.key;
      const value = Column ? new NumericColumn(Column, parentKey) : kind === "{" ? {} : [];
      this.attach(value);
      this.stack.push({ kind: kind === "{" ? "object" : "array", value, path, parentKey,
        column: Boolean(Column), state: "first", key: null });
      return;
    }
    if (kind !== "string" && kind !== "literal") fail();
    this.attach(value);
  }
  push(chunk, final = false) {
    this.buffer += chunk;
    const input = this.buffer;
    let i = 0;
    while (i < input.length) {
      const c = input[i];
      if (c === " " || c === "\t" || c === "\r" || c === "\n") { i++; continue; }
      if ("{}[]:,".includes(c)) { this.token(c); i++; continue; }
      if (c === '"') {
        let j = i + 1, escaped = false;
        for (; j < input.length; j++) {
          const next = input[j];
          if (escaped) escaped = false;
          else if (next === "\\") escaped = true;
          else if (next === '"') break;
        }
        if (j === input.length) { if (final) fail(); break; }
        let value; try { value = JSON.parse(input.slice(i, j + 1)); } catch { fail(); }
        this.token("string", value); i = j + 1; continue;
      }
      let j = i;
      while (j < input.length && !"{}[]:, \t\r\n".includes(input[j])) j++;
      if (j === input.length && !final) break;
      let value; try { value = JSON.parse(input.slice(i, j)); } catch { fail(); }
      if (value && typeof value === "object") fail();
      this.token("literal", value); i = j;
    }
    this.buffer = input.slice(i);
    if (final && (this.buffer.length || this.stack.length || !this.rootDone)) fail();
  }
}

export async function parseProjectStream(stream, { signal } = {}) {
  const reader = stream.getReader(), decoder = new TextDecoder(), parser = new ProjectParser();
  const abort = () => reader.cancel(signal.reason).catch(() => {});
  signal?.addEventListener("abort", abort, { once: true });
  try {
    while (true) {
      signal?.throwIfAborted();
      const { done, value } = await reader.read();
      signal?.throwIfAborted();
      if (done) break;
      parser.push(decoder.decode(value, { stream: true }));
    }
    parser.push(decoder.decode(), true);
    return parser.root;
  } catch (error) {
    await reader.cancel(error).catch(() => {});
    throw error;
  } finally {
    signal?.removeEventListener("abort", abort);
    reader.releaseLock();
  }
}
