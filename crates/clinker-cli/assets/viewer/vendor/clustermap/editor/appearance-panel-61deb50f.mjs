import { k as color, m as mountComponent, c as createTemplate, f as uiAppearanceStyles, l as lightControlStyles, T as TRIM_INDICATOR_DEFAULTS, i as defineSearchField, n as defineViewSwitcher, j as createActionRunner, u as upgradeProperty, a as applyEditorTheme, o as classifyControl, h as colourHex, e as editorThemeStyles } from './trimIndicators-44f1c5f6.mjs';

const TREE_COLOURING_DEFAULTS = {
  mode: "none",
  cutHeight: "auto",
  palette: ["#267c9e", "#d7752d", "#5c8f39", "#9963a5", "#c34d61", "#9e8433"],
  showCutLine: false,
};
const metricsCache = new WeakMap();
const stylesCache = new WeakMap();
const fail = (message) => { throw new TypeError(`Invalid tree presentation: ${message}`); };
const object = (value) => value && typeof value === "object" && !Array.isArray(value);
const own = (value, key) => Object.prototype.hasOwnProperty.call(value, key);
function fields(value, allowed, where) {
  if (!object(value)) fail(`${where} must be an object.`);
  for (const key of Object.keys(value)) if (!allowed.includes(key)) fail(`${where}.${key} is unsupported.`);
}
function colour(value, where) {
  if (typeof value !== "string" || !color(value)) fail(`${where} must be a valid colour.`);
}
function positive(value, where) {
  if (!Number.isFinite(value) || value <= 0) fail(`${where} must be finite and positive.`);
}
function validateTreeColouring(policy) {
  if (policy === undefined) return;
  fields(policy, ["mode", "cutHeight", "palette", "showCutLine"], "colouring");
  if (own(policy, "mode") && !["none", "cutHeight"].includes(policy.mode)) fail("colouring.mode must be none or cutHeight.");
  if (own(policy, "cutHeight") && policy.cutHeight !== "auto" && (!Number.isFinite(policy.cutHeight) || policy.cutHeight < 0)) {
    fail('colouring.cutHeight must be "auto" or a finite non-negative number.');
  }
  if (own(policy, "showCutLine") && typeof policy.showCutLine !== "boolean") fail("colouring.showCutLine must be boolean.");
  if (own(policy, "palette")) {
    if (!Array.isArray(policy.palette) || !policy.palette.length) fail("colouring.palette must be a non-empty colour array.");
    policy.palette.forEach((entry) => colour(entry, "colouring.palette"));
  }
}

/** Biological distances and canonical ID order survive child rotation unchanged. */
function treeMetrics(tree) {
  if (metricsCache.has(tree)) return metricsCache.get(tree);
  const nodes = new Map(tree.nodes.map((node) => [node.uid, node]));
  const parents = new Map();
  const distances = new Map([[tree.root, 0]]), depths = new Map([[tree.root, 0]]);
  let completeLengths = true, nonNegative = true;
  const visit = (uid) => {
    for (const child of nodes.get(uid).children || []) {
      const length = nodes.get(child).branchLength;
      const finite = Number.isFinite(length);
      if (!finite) completeLengths = false;
      if (length < 0) nonNegative = false;
      parents.set(child, uid);
      distances.set(child, distances.get(uid) + (finite ? length : 0));
      depths.set(child, depths.get(uid) + 1);
      visit(child);
    }
  };
  visit(tree.root);
  const tips = tree.nodes.filter((node) => !node.children);
  const height = Math.max(0, ...tips.map((node) => distances.get(node.uid)));
  // Absolute 1e-12 plus relative 1e-9 tolerance, measured in input distance units.
  const tolerance = 1e-12 + 1e-9 * height;
  const ultrametric = completeLengths && nonNegative && tips.every((node) => Math.abs(distances.get(node.uid) - height) <= tolerance);
  const result = {
    nodes, parents, distances, depths, maxDepth: Math.max(...depths.values()), height, completeLengths, ultrametric,
    canonical: [...tree.nodes].sort((a, b) => a.uid < b.uid ? -1 : a.uid > b.uid ? 1 : 0),
  };
  metricsCache.set(tree, result);
  return result;
}

function validateBranch(style, where) {
  fields(style, ["colour", "width"], where);
  if (own(style, "colour")) colour(style.colour, `${where}.colour`);
  if (own(style, "width")) positive(style.width, `${where}.width`);
}

/** Validate optional data fields and the effective tree/config colouring policy. */
function validateTreePresentation(tree, config = {}) {
  validateTreeColouring(config.colouring);
  if (!tree) return;
  if (tree.distance !== undefined) {
    fields(tree.distance, ["kind", "label"], "distance");
    if (tree.distance.kind !== "mergeHeight") fail("distance.kind must be mergeHeight.");
    if (own(tree.distance, "label") && typeof tree.distance.label !== "string") fail("distance.label must be text.");
  }
  const presentation = tree.presentation;
  if (presentation !== undefined) {
    fields(presentation, ["colouring", "collapseCut", "subtrees", "nodes"], "presentation");
    validateTreeColouring(presentation.colouring);
    if (presentation.collapseCut !== undefined) {
      fields(presentation.collapseCut, ["height", "showLine"], "collapseCut");
      const cut = presentation.collapseCut;
      if (cut.height !== undefined && (!Number.isFinite(cut.height) || cut.height < 0)) fail("collapseCut.height must be non-negative.");
      if (cut.showLine !== undefined && typeof cut.showLine !== "boolean") fail("collapseCut.showLine must be boolean.");
    }
    const nodes = treeMetrics(tree).nodes;
    for (const scope of ["subtrees", "nodes"]) {
      if (presentation[scope] === undefined) continue;
      if (!object(presentation[scope])) fail(`presentation.${scope} must be a node-ID dictionary.`);
      for (const [uid, record] of Object.entries(presentation[scope])) {
        const node = nodes.get(uid);
        if (!node) fail(`presentation.${scope} refers to unknown node '${uid}'.`);
        fields(record, scope === "subtrees" ? ["branch", "collapsed", "rowsCollapsed", "rowRepresentative"] : ["branch", "label"], `${scope}.${uid}`);
        if (scope === "subtrees" && !node.children) fail(`subtree '${uid}' must be an internal node.`);
        if (record.collapsed !== undefined && typeof record.collapsed !== "boolean") fail(`subtrees.${uid}.collapsed must be boolean.`);
        if (record.rowsCollapsed !== undefined && typeof record.rowsCollapsed !== "boolean") fail(`subtrees.${uid}.rowsCollapsed must be boolean.`);
        if (record.rowRepresentative !== undefined) {
          const contains = (id) => {
            const current = nodes.get(id);
            return current.children ? current.children.some(contains) : current.cluster === record.rowRepresentative;
          };
          if (!contains(uid)) fail(`subtrees.${uid}.rowRepresentative must be a descendant cluster.`);
        }
        if (record.branch !== undefined) {
          if (scope === "nodes" && uid === tree.root) fail("the display root has no incoming edge to style.");
          validateBranch(record.branch, `${scope}.${uid}.branch`);
        }
        if (record.label !== undefined) {
          if (!node.children) fail(`annotation '${uid}' must belong to an internal node.`);
          const label = record.label;
          fields(label, ["text", "colour", "fontSize", "fontWeight", "fontStyle"], `nodes.${uid}.label`);
          if (own(label, "text") && typeof label.text !== "string") fail(`annotation '${uid}' text must be a string.`);
          if (own(label, "colour")) colour(label.colour, `annotation '${uid}' colour`);
          if (own(label, "fontSize")) positive(label.fontSize, `annotation '${uid}' fontSize`);
          if (own(label, "fontWeight") && ![400, 700].includes(label.fontWeight)) fail("annotation fontWeight must be 400 or 700.");
          if (own(label, "fontStyle") && !["normal", "italic"].includes(label.fontStyle)) fail("annotation fontStyle must be normal or italic.");
        }
      }
    }
  }
  const policy = { ...TREE_COLOURING_DEFAULTS, ...config.colouring, ...presentation?.colouring };
  if (policy.mode === "cutHeight") {
    if (tree.distance?.kind !== "mergeHeight") fail("cutHeight colouring requires distance.kind = mergeHeight.");
    if (!treeMetrics(tree).ultrametric) fail("cutHeight colouring requires complete lengths and equal root-to-tip distances (absolute 1e-12 + relative 1e-9 tolerance).");
  }
}

/** Maximal internal clades below a merge-height cut, in stable order. */
function treeCladesBelowHeight(tree, threshold) {
  const metrics = treeMetrics(tree);
  if (tree.distance?.kind !== "mergeHeight" || !metrics.ultrametric) {
    throw new TypeError("Tree height cuts require an ultrametric merge-height tree.");
  }
  if (!Number.isFinite(threshold) || threshold < 0) throw new TypeError("Cut height must be a finite non-negative number.");
  if (!threshold) return [];
  const heightFor = (uid) => Math.max(0, metrics.height - metrics.distances.get(uid));
  return metrics.canonical.filter((node) => {
    if (!node.children || heightFor(node.uid) >= threshold) return false;
    const parent = metrics.parents.get(node.uid);
    return parent === undefined || heightFor(parent) >= threshold;
  }).map((node) => node.uid);
}

/** Resolve properties once per presentation/config revision, never per tween. */
function resolveTreePresentation(tree, config = {}) {
  const defaults = { ...TREE_COLOURING_DEFAULTS, ...config.colouring };
  const signature = JSON.stringify([config.branch?.colour, config.branch?.width, config.textColour, defaults]);
  const cached = stylesCache.get(tree);
  if (cached && cached.presentation === tree.presentation && cached.signature === signature) return cached.value;
  validateTreePresentation(tree, config);
  const metrics = treeMetrics(tree);
  const policy = { ...defaults, ...tree.presentation?.colouring };
  const threshold = policy.cutHeight === "auto" ? metrics.height * 0.7 : policy.cutHeight;
  const groups = new Map();
  if (policy.mode === "cutHeight" && threshold > 0) {
    for (const uid of treeCladesBelowHeight(tree, threshold)) {
      groups.set(uid, policy.palette[groups.size % policy.palette.length]);
    }
  }
  const base = { colour: config.branch?.colour || "#555", width: Number(config.branch?.width) || 1.5 };
  const branches = new Map();
  const stems = new Map();
  const annotations = new Map();
  const visit = (uid, inherited = {}, groupColour = null) => {
    const node = metrics.nodes.get(uid);
    const automatic = groups.get(uid) || groupColour;
    const subtree = { ...inherited, ...tree.presentation?.subtrees?.[uid]?.branch };
    const mergeStyle = { ...base, ...(automatic ? { colour: automatic } : {}), ...subtree };
    if (node.children) stems.set(uid, mergeStyle);
    const label = tree.presentation?.nodes?.[uid]?.label;
    if (label?.text) annotations.set(uid, { colour: config.textColour || "#333", fontSize: 10, fontWeight: 400, fontStyle: "normal", ...label });
    for (const child of node.children || []) {
      branches.set(child, { ...mergeStyle, ...tree.presentation?.nodes?.[child]?.branch });
      visit(child, subtree, automatic);
    }
  };
  visit(tree.root);
  const value = { base, branches, stems, annotations, policy, height: metrics.height, threshold, metric: policy.mode === "cutHeight" };
  stylesCache.set(tree, { presentation: tree.presentation, signature, value });
  return value;
}

const COLLAPSE_SLIDER_STEPS = 1000;

/** A linear height scale with a fully expanded position at zero. */
function collapseSliderScale(tree, mode = "linear") {
  if (mode !== "linear") throw new TypeError("Only the linear collapse slider scale is supported.");
  if (!tree || tree.distance?.kind !== "mergeHeight") return null;
  const metrics = treeMetrics(tree);
  if (!metrics.ultrametric || !tree.nodes.some((node) => node.children?.length)) return null;
  const height = metrics.height;
  if (!Number.isFinite(height)) return null;
  if (height === 0) return { mode: "linear", min: Number.MIN_VALUE, max: Number.MIN_VALUE };
  const max = height * 1.001;
  if (!Number.isFinite(max) || max <= height) return null;
  return { mode: "linear", min: 0, max };
}

function collapseHeightAtPosition(scale, position) {
  if (!scale || position <= 0) return 0;
  if (scale.max === Number.MIN_VALUE) return scale.max;
  return scale.max * Math.min(position, COLLAPSE_SLIDER_STEPS) / COLLAPSE_SLIDER_STEPS;
}

function collapseSliderPosition(scale, height) {
  if (!scale || !(height > 0)) return 0;
  return Math.max(0, Math.min(COLLAPSE_SLIDER_STEPS, Math.round(height / scale.max * COLLAPSE_SLIDER_STEPS)));
}

function isPlainObject(value) {
  if (!value || typeof value !== "object") return false;
  const prototype = Object.getPrototypeOf(value);
  return prototype === Object.prototype || prototype === null;
}

/** Clone arrays and plain records while retaining primitive and class leaves. */
function clonePlainValue(value) {
  if (Array.isArray(value)) return value.map(clonePlainValue);
  if (!isPlainObject(value)) return value;
  const result = {};
  for (const key of Object.keys(value)) {
    const child = clonePlainValue(value[key]);
    if (key === "__proto__") Object.defineProperty(result, key, { value: child, enumerable: true, writable: true, configurable: true });
    else result[key] = child;
  }
  return result;
}

function canRerootTree(tree) {
  return Boolean(tree && tree.distance?.kind !== "mergeHeight" &&
    (tree.rooting || tree.nodes.find((node) => node.uid === tree.root)?.children?.length > 1));
}

const [markup$1, css$1] = await Promise.all([
  "<fieldset hidden>\n  <legend>Clade colouring</legend>\n  <label><span>Colour clades</span><input type=\"checkbox\" data-enabled aria-label=\"Colour clades\"></label>\n  <div data-options hidden>\n    <label><span>Cut height</span><input type=\"number\" min=\"0\" step=\"any\" data-height aria-label=\"Cut height\"><button type=\"button\" data-auto title=\"Use automatic cut height (70%)\">Auto</button></label>\n    <input type=\"range\" min=\"0\" aria-label=\"Preview cut height\">\n    <label><span>Palette</span><select aria-label=\"Clade palette\"><option value=\"custom\" hidden>Custom</option><option value=\"muted\">Muted</option><option value=\"accessible\">Colorblind friendly</option></select></label>\n    <label><span>Show cut line</span><input type=\"checkbox\" data-line aria-label=\"Show cut line\"></label>\n  </div>\n</fieldset>\n<fieldset data-ladderize>\n  <legend>Ladderize tree</legend>\n  <div class=\"ladder-actions\"><button type=\"button\" data-ladder-ascending title=\"Order smaller descendant clades first\">Small first</button><button type=\"button\" data-ladder-descending title=\"Order larger descendant clades first\">Large first</button></div>\n</fieldset>\n<fieldset data-collapse hidden>\n  <legend>Collapse rows</legend>\n  <div data-collapse-options>\n    <label class=\"collapse-target\"><span>Collapse cut height</span><input type=\"range\" min=\"0\" data-collapse-slider aria-label=\"Collapse cut height slider\"></label>\n    <label><span>Exact cut height</span><input type=\"number\" min=\"0\" step=\"any\" data-collapse-height aria-label=\"Exact collapse cut height\"></label>\n    <label><span>Show cut line</span><input type=\"checkbox\" data-collapse-line aria-label=\"Show collapse cut line\"></label>\n  </div>\n  <div class=\"collapse-actions\"><small data-collapse-count></small>\n  <button type=\"button\" data-expand>Expand all</button></div>\n</fieldset>\n<button type=\"button\" data-reset title=\"Clear manual tree styles and labels; keep automatic clade colouring.\" disabled>Reset all manual styles</button>\n<button type=\"button\" data-reset-root hidden disabled>Reset rooting</button>\n<p role=\"status\" hidden></p>\n",
  ":host { display: block; min-width: 0; color: inherit; font: inherit; }\nfieldset { min-width: 0; margin: 0 0 10px; padding: 8px; border: 1px solid var(--cm-border,var(--_cm-border, #cbd3de)); border-radius: 6px; }\nlegend { padding: 0 4px; font-weight: 600; }\nlabel { display: flex; align-items: center; gap: 6px; margin: 6px 0; }\nlabel > span { flex: 1; min-width: 0; }\ninput[type=number] { width: 100px; min-width: 0; }\ninput[type=range] { width: 100%; }\n.collapse-target { display:block; }\n.collapse-target > span { display:block; margin-bottom:4px; }\nselect { width: 132px; min-width: 0; }\nbutton[aria-pressed=true] { font-weight: 600; }\np { color: var(--cm-danger,var(--_cm-danger, #b42318)); margin: 6px 0 0; }\n:host([data-plot-popover]) fieldset { margin:0 0 8px; padding:8px 0 0; border:0; border-top:1px solid var(--cm-border,var(--_cm-border, #e5e9ef)); border-radius:0; }\n:host([data-plot-popover]) legend { padding:0 6px 0 0; }\n\n.collapse-actions { display:flex; align-items:center; justify-content:space-between; gap:8px; margin-top:8px; }\n\n.ladder-actions { display:flex; gap:8px; }\n",
]);
const template$1 = createTemplate(markup$1);
const palettes = { muted: TREE_COLOURING_DEFAULTS.palette, accessible: ["#0072b2", "#e69f00", "#009e73", "#cc79a7", "#d55e00", "#56b4e9"] };
const HTMLElementBase$1 = globalThis.HTMLElement || class {};

function formatCollapseHeight(height) { return Number.isFinite(height) ? String(Number(height.toPrecision(3))) : "0"; }

class TreeAppearance extends HTMLElementBase$1 {
  #state;
  #height;
  #slider;
  #previewing = false;
  #cancelled = false;
  #collapseHeight = 0;
  #collapseOriginalHeight = 0;
  #collapsePreview = false;
  #collapseLinePreviewApplied = false;
  #collapseCancelled = false;
  #collapseKeyActive = false;

  constructor() {
    super();
    const root = mountComponent(this, template$1, css$1);
    this.#height = root.querySelector("[data-height]"); this.#slider = root.querySelector('[type="range"]');
    root.querySelector("[data-enabled]").onchange = (event) => this.#change({ mode: event.target.checked ? "cutHeight" : "none" });
    this.#height.onchange = () => { if (this.#height.reportValidity()) this.#change({ cutHeight: Number(this.#height.value) }); };
    root.querySelector("[data-auto]").onclick = () => this.#change({ cutHeight: "auto" });
    root.querySelector("select").onchange = (event) => this.#change({ palette: palettes[event.target.value] || this.#state.policy.palette });
    root.querySelector("[data-line]").onchange = (event) => this.#change({ showCutLine: event.target.checked });
    const collapseHeight = root.querySelector("[data-collapse-height]"), collapseSlider = root.querySelector("[data-collapse-slider]");
    collapseSlider.oninput = () => {
      this.#collapseCancelled = false;
      if (!this.#collapsePreview) this.#collapseOriginalHeight = this.#collapseHeight;
      const stops = this.#state.collapseStops;
      this.#collapseHeight = collapseHeightAtPosition(stops, Number(collapseSlider.value));
      collapseHeight.value = formatCollapseHeight(this.#collapseHeight);
      this.#collapsePreview = true;
      if (!this.#emit("collapse-line-preview", this.#collapseHeight)) { this.#cancelCollapsePreview(); return; }
      this.#collapseLinePreviewApplied = true;
    };
    collapseSlider.onkeydown = (event) => {
      if (["ArrowLeft", "ArrowRight", "ArrowUp", "ArrowDown", "PageUp", "PageDown", "Home", "End"].includes(event.key)) this.#collapseKeyActive = true;
      if (event.key === "Escape" && this.#collapsePreview) { this.#collapseCancelled = true; this.#cancelCollapsePreview(); event.preventDefault(); }
    };
    collapseSlider.onpointercancel = () => { this.#collapseCancelled = true; this.#cancelCollapsePreview(); };
    collapseSlider.onblur = () => { this.#collapseKeyActive = false; if (this.#collapsePreview) this.#cancelCollapsePreview(); };
    root.querySelector("[data-collapse-line]").onchange = (event) => {
      if (!this.#emit("collapse-line", event.target.checked)) this.#sync();
    };
    const commitCollapse = (height) => {
      const previous = this.#collapseHeight;
      this.#collapseHeight = height; this.#collapseOriginalHeight = height;
      this.#collapsePreview = false; this.#collapseLinePreviewApplied = false;
      if (!this.#emit("collapse-height", this.#collapseHeight)) this.#collapseHeight = this.#collapseOriginalHeight = previous;
      this.#sync();
    };
    collapseSlider.onchange = () => { if (!this.#collapseKeyActive && !this.#collapseCancelled) commitCollapse(this.#collapseHeight); };
    collapseSlider.onkeyup = (event) => {
      if (!this.#collapseKeyActive || !["ArrowLeft", "ArrowRight", "ArrowUp", "ArrowDown", "PageUp", "PageDown", "Home", "End"].includes(event.key)) return;
      this.#collapseKeyActive = false;
      if (this.#collapsePreview && !this.#collapseCancelled) commitCollapse(this.#collapseHeight);
      this.#collapseCancelled = false;
    };
    collapseHeight.onchange = () => { if (collapseHeight.reportValidity()) commitCollapse(Number(collapseHeight.value)); };
    root.querySelector("[data-expand]").onclick = () => {
      this.#collapsePreview = false; this.#collapseLinePreviewApplied = false;
      const previous = this.#collapseHeight; this.#collapseHeight = 0;
      this.#collapseOriginalHeight = 0;
      if (!this.#emit("collapse-height", null)) this.#collapseHeight = this.#collapseOriginalHeight = previous;
      this.#sync();
    };
    root.querySelector("[data-ladder-ascending]").onclick = () => this.#emit("ladderize", "ascending");
    root.querySelector("[data-ladder-descending]").onclick = () => this.#emit("ladderize", "descending");
    root.querySelector("[data-reset]").onclick = () => this.#emit("reset-styles");
    root.querySelector("[data-reset-root]").onclick = () => this.#emit("reset-rooting");
    this.#slider.oninput = () => {
      this.#cancelled = false; this.#previewing = true; this.#height.value = this.#slider.value;
      if (!this.#emit("colouring-preview", { cutHeight: Number(this.#slider.value) })) this.#cancelPreview();
    };
    this.#slider.onchange = () => { if (!this.#cancelled) this.#change({ cutHeight: Number(this.#slider.value) }); };
    this.#slider.onkeydown = (event) => { if (event.key === "Escape") { this.#cancelPreview(); event.preventDefault(); } };
    this.#slider.onpointercancel = () => this.#cancelPreview();
  }

  set state({ tree, config, visibleRows }) {
    if (!tree) { if (this.#previewing) this.#cancelPreview(); this.#state = null; return; }
    const { policy, height } = resolveTreePresentation(tree, config);
    let compatible = tree.distance?.kind === "mergeHeight";
    try { validateTreePresentation({ ...tree, presentation: { ...tree.presentation, colouring: { ...policy, mode: "cutHeight" } } }, config); }
    catch { compatible = false; }
    if (!this.#collapsePreview) this.#collapseHeight = this.#collapseOriginalHeight = tree.presentation?.collapseCut?.height ?? 0;
    const collapseLine = this.#collapsePreview ? this.#state?.collapseLine : tree.presentation?.collapseCut?.showLine !== false;
    this.#state = { policy, height, compatible, visibleRows, canLadderize: Boolean(tree.nodes.find((node) => node.uid === tree.root)?.children), collapseStops: collapseSliderScale(tree), collapseLine, canRoot: canRerootTree(tree), canResetRoot: Boolean(tree.rooting),
      hasCollapsedRows: Object.values(tree.presentation?.subtrees || {}).some((entry) => entry.rowsCollapsed),
      canReset: Boolean(Object.keys(tree.presentation?.nodes || {}).length || Object.keys(tree.presentation?.subtrees || {}).length) };
    this.#previewing = false; this.#sync();
  }
  set error(message) { const status = this.shadowRoot.querySelector("p"); status.textContent = message; status.hidden = !message; }
  disconnectedCallback() {
    if (this.#previewing) this.#cancelPreview();
    if (this.#collapsePreview) this.#cancelCollapsePreview();
  }
  #cancelCollapsePreview() {
    if (!this.#collapsePreview) return;
    const lineApplied = this.#collapseLinePreviewApplied;
    this.#collapsePreview = false;
    this.#collapseLinePreviewApplied = false;
    if (lineApplied) this.#emit("collapse-line-preview", null);
    this.#collapseHeight = this.#collapseOriginalHeight;
    this.#sync();
  }

  #emit(type, detail) { return this.dispatchEvent(new CustomEvent(type, { detail, bubbles: true, composed: true, cancelable: true })); }
  #change(changes) { if (!this.#emit("colouring-change", changes)) this.#cancelPreview(); }
  #cancelPreview() {
    this.#cancelled = true; this.#previewing = false; this.#emit("colouring-preview", null); this.#sync();
  }
  #sync() {
    if (!this.#state) return;
    const { policy, height, compatible, visibleRows, canReset, canRoot, canResetRoot } = this.#state, root = this.shadowRoot;
    root.querySelector("fieldset").hidden = !compatible;
    for (const button of root.querySelectorAll("[data-ladder-ascending], [data-ladder-descending]")) button.disabled = !this.#state.canLadderize;
    root.querySelector("[data-collapse]").hidden = false;
    root.querySelector("[data-collapse-options]").hidden = !compatible;
    const collapseHeight = root.querySelector("[data-collapse-height]"), collapseSlider = root.querySelector("[data-collapse-slider]");
    if (root.activeElement !== collapseHeight) collapseHeight.value = formatCollapseHeight(this.#collapseHeight);
    const stops = this.#state.collapseStops;
    Object.assign(collapseSlider, { min: "0", max: String(COLLAPSE_SLIDER_STEPS), step: "1", value: String(collapseSliderPosition(stops, this.#collapseHeight)), disabled: !stops });
    root.querySelector("[data-collapse-line]").checked = this.#state.collapseLine;
    root.querySelector("[data-collapse-count]").textContent = `${visibleRows ?? 0} visible rows`;
    root.querySelector("[data-expand]").disabled = !this.#state.hasCollapsedRows;
    root.querySelector("[data-enabled]").checked = policy.mode === "cutHeight";
    root.querySelector("[data-options]").hidden = policy.mode !== "cutHeight";
    const actual = policy.cutHeight === "auto" ? height * 0.7 : policy.cutHeight;
    this.#height.value = actual;
    Object.assign(this.#slider, { max: String(Math.max(height, actual) || 1), step: String(height / 1000 || 0.001), value: actual });
    root.querySelector("[data-auto]").setAttribute("aria-pressed", String(policy.cutHeight === "auto"));
    const palette = Object.keys(palettes).find((key) => JSON.stringify(palettes[key]) === JSON.stringify(policy.palette)) || "custom";
    root.querySelector('[value="custom"]').hidden = palette !== "custom";
    root.querySelector("select").value = palette;
    root.querySelector("[data-line]").checked = policy.showCutLine;
    root.querySelector("[data-reset]").disabled = !canReset;
    root.querySelector("[data-reset-root]").disabled = !canResetRoot;
    root.querySelector("[data-reset-root]").hidden = !canRoot;
  }
}

function defineTreeAppearance() {
  if (!customElements.get("clinker-tree-appearance")) customElements.define("clinker-tree-appearance", TreeAppearance);
}

uiAppearanceStyles(":where(.cm-chart,.cm-ui)") + lightControlStyles +
  ".cm-chart { background:var(--cm-background,var(--_cm-background)); }\n.cm-chart > :is(svg.clusterMap,canvas.clusterMapCanvas,canvas.clusterMapWebGpuOverlay) { z-index:1; background:transparent; color-scheme:light; }\n.cm-chart > .clusterMapFigureSurface { z-index:0; box-shadow:0 2px 12px rgba(0,0,0,.2); outline:1px solid var(--cm-border,var(--_cm-border)); }\n.cm-chart > .clusterMapFigureDimensions { z-index:2; color:var(--cm-muted,var(--_cm-muted)); font:var(--cm-font,var(--_cm-font)); line-height:20px; white-space:nowrap; }\n.cm-chart > canvas.clusterMapMinimap { color-scheme:light; }\n\n.cm-chart > :is(svg.clusterMap,canvas.clusterMapCanvas) { position:relative; }\n.cm-chart > :is(canvas.clusterMapCanvas,canvas.clusterMapWebGpuOverlay) { display:block; width:100%; height:100%; }\n.cm-chart > canvas.clusterMapCanvas { outline:none; cursor:grab; }\n.cm-chart > canvas.clusterMapWebGpuOverlay { position:absolute; inset:0; pointer-events:none; }\n.cm-chart > canvas.clusterMapCollapseLine { position:absolute; z-index:2; pointer-events:none; }\n.cm-chart > canvas.clusterMapMinimap { position:absolute; z-index:2; display:block; box-sizing:border-box; background:white; box-shadow:0 1px 4px rgba(0,0,0,.25); cursor:grab; touch-action:none; }\n.cm-chart > :is(.clusterMapFigureSurface,.clusterMapFigureDimensions) { position:absolute; left:0; top:0; pointer-events:none; }\n.cm-chart > .clusterMapFigureSurface { transform-origin:0 0; }\n.cm-chart > .clusterMapFigureSurface--frameless { outline:none; box-shadow:none; }\n.cm-chart > input.colourPicker { position:absolute; opacity:0; }\n.cm-chart > div.tooltip:popover-open { inset:auto; margin:0; }\n.cm-chart > div.tooltip { position:absolute; max-height:calc(100vh - 16px); overflow-y:auto; pointer-events:none; z-index:1000; --_cm-control-height:26px; --_cm-control-padding:3px 7px; --_cm-control-radius:4px; }\n.cm-chart .tooltip-contents { display:flex; flex-direction:column; gap:6px; width:260px; max-width:calc(100vw - 40px); }\n.cm-chart .tooltip-contents.cm-gene-tooltip { width:310px; }\n.cm-chart .tooltip-contents :is(input:not([type=color]),select) { box-sizing:border-box; width:100%; }\n.cm-chart .cm-gene-anchor { display:flex; flex-wrap:wrap; align-items:center; gap:6px; }\n.cm-chart .cm-gene-anchor > span { white-space:nowrap; }\n.cm-chart .cm-gene-anchor-buttons { display:flex; flex:0 0 auto; min-width:max-content; margin-left:auto; }\n.cm-chart .cm-gene-anchor-buttons button { flex:0 0 auto; min-width:max-content; padding-inline:3px; border-radius:0; white-space:nowrap; }\n.cm-chart .cm-gene-anchor-buttons button + button { margin-left:-1px; }\n.cm-chart .cm-gene-anchor-buttons button:first-child { border-radius:4px 0 0 4px; }\n.cm-chart .cm-gene-anchor-buttons button:last-child { border-radius:0 4px 4px 0; }\n/* Compact, explicit labels keep tree actions understandable without a legend. */\n.cm-chart > .cm-tree-node-actions { position:absolute; z-index:5; display:flex; gap:1px; padding:2px; border:1px solid #cbd2d9; border-radius:4px; background:#fff; box-shadow:0 1px 3px #0002; }\n.cm-chart > .cm-tree-node-actions[hidden] { display:none; }\n.cm-tree-node-actions button { min-height:26px; padding:2px 8px; cursor:pointer; font:500 12px/1 system-ui,sans-serif; color:#344250; background:transparent; border:0; border-radius:3px; white-space:nowrap; }\n.cm-tree-node-actions button + button { border-left:1px solid #e4e8ed; border-radius:0 3px 3px 0; }\n.cm-tree-node-actions button:hover, .cm-tree-node-actions button:focus-visible { background:#edf3f8; outline:1px solid #8aaccd; }\n.cm-chart > .cm-plot-settings-toolbar { position:absolute; z-index:3; inset:0; pointer-events:none; }\n.cm-chart > .cm-plot-settings-toolbar[hidden] { display:none; }\n.cm-plot-settings-toolbar button { position:absolute; min-height:26px; padding:3px 9px; border:1px solid var(--cm-border,var(--_cm-border,#cbd3de)); border-radius:4px; background:var(--cm-surface,var(--_cm-surface,#fff)); box-shadow:0 1px 4px #0002; color:var(--cm-foreground,var(--_cm-foreground,#273444)); font:500 12px system-ui,sans-serif; cursor:pointer; opacity:0; pointer-events:none; }\n.cm-plot-settings-toolbar button[data-revealed], .cm-plot-settings-toolbar button:focus-visible { opacity:1; pointer-events:auto; }\n.cm-plot-settings-toolbar button[hidden] { display:none; }\n.cm-plot-settings-toolbar button:hover, .cm-plot-settings-toolbar button:focus-visible { background:var(--cm-hover,var(--_cm-hover,#e3ecf8)); outline:1px solid var(--cm-focus-ring,var(--_cm-focus-ring,#1677ff)); }\n.cm-chart > .cm-organization-controls { position:absolute; inset:0; z-index:3; pointer-events:none; }\n.cm-organization-controls button { position:absolute; width:20px; height:20px; padding:0; border:1px solid var(--cm-border,var(--_cm-border,#cbd3de)); border-radius:4px; background:var(--cm-surface,var(--_cm-surface,#fff)); color:var(--cm-foreground,var(--_cm-foreground,#273444)); font:14px/1 system-ui,sans-serif; cursor:pointer; pointer-events:auto; }\n.cm-organization-controls button:hover, .cm-organization-controls button:focus-visible { background:var(--cm-hover,var(--_cm-hover,#e3ecf8)); outline:2px solid var(--cm-focus-ring,var(--_cm-focus-ring,#1677ff)); }\n\n.cm-chart .cm-domain-help { color:var(--cm-muted,var(--_cm-muted,#687586)); }\n.cm-chart .cm-gene-domains { display:grid; grid-template-columns:minmax(0,1fr); gap:4px; max-height:220px; overflow-y:auto; overflow-x:hidden; }\n.cm-chart .cm-gene-domain-card { position:relative; min-width:0; border:1px solid var(--cm-border,var(--_cm-border,#cbd3de)); border-radius:4px; }\n.cm-chart .cm-gene-domain > summary { display:flex; align-items:center; gap:5px; min-width:0; padding:5px 34px 5px 7px; cursor:pointer; list-style:none; }\n.cm-chart .cm-gene-domain > summary::-webkit-details-marker { display:none; }\n.cm-chart .cm-gene-domain > summary::before { content:\"▸\"; flex:none; }\n.cm-chart .cm-gene-domain[open] > summary::before { content:\"▾\"; }\n.cm-chart .cm-domain-visibility { position:absolute; top:2px; right:3px; display:grid; place-items:center; width:24px; height:24px; min-height:0; padding:3px; border:0; background:transparent; color:inherit; cursor:pointer; }\n.cm-chart .cm-domain-visibility svg { width:16px; height:16px; fill:none; stroke:currentColor; stroke-width:1.7; stroke-linecap:round; stroke-linejoin:round; }\n.cm-chart .cm-domain-hidden > .cm-gene-domain > summary { opacity:.6; }\n.cm-chart .cm-domain-swatch { flex:0 0 14px; width:14px; height:14px; margin:0; border:1px solid var(--cm-border,var(--_cm-border,#cbd3de)); box-sizing:border-box; }\n.cm-chart .cm-domain-title { flex:1; min-width:0; overflow:hidden; text-overflow:ellipsis; white-space:nowrap; }\n.cm-chart .cm-gene-property { display:flex; align-items:center; justify-content:space-between; gap:8px; }\n.cm-chart .cm-gene-domain-fields { display:grid; gap:5px; padding:6px 8px 8px; }\n.cm-chart .cm-gene-domain-fields label { display:grid; grid-template-columns:75px minmax(0,1fr); gap:6px; align-items:center; }\n.cm-chart .cm-gene-domain-fields input[type=color] { width:30px; }\n.cm-chart .cm-domain-error { color:var(--cm-danger,var(--_cm-danger,#b42318)); }\n";

/** Figure colours are independent of the interface/system theme. */
function figureConfig(config) {
  if (config.figureStyle) return config;
  const theme = { background: config.plot?.background ?? "#ffffff", foreground: "#000000",
    outline: "#000000", branch: "#555555", guide: "#999999",
    muted: "#687586", missing: "#eeeeee" };
  return { ...config, figureStyle: theme,
    tree: { ...config.tree, textColour: theme.foreground,
      branch: { ...config.tree?.branch, colour: config.tree?.branch?.colour ?? theme.branch },
      leafGuide: { ...config.tree?.leafGuide, colour: config.tree?.leafGuide?.colour ?? theme.guide } },
    gene: { ...config.gene, shape: { ...config.gene?.shape, stroke: config.gene?.shape?.stroke ?? theme.outline } },
    locus: { ...config.locus, trackBar: { ...config.locus?.trackBar, colour: config.locus?.trackBar?.colour ?? theme.outline } },
    legend: { ...config.legend, symbolBorderColour: config.legend?.symbolBorderColour ?? theme.outline,
      domains: { ...config.legend?.domains, symbolBorderColour: config.legend?.domains?.symbolBorderColour ?? theme.outline } },
    scaleBar: { ...config.scaleBar, colour: config.scaleBar?.colour ?? theme.foreground },
  };
}

function getGenePolygonCoordinates(gene, { scaleX, shape }) {
  const start = scaleX(gene.start), end = scaleX(gene.end);
  const forward = gene.strand === 1;
  const tail = forward ? start : end;
  const tip = forward ? end : start;
  const shaft = end - start < shape.tipLength ? tail
    : tip + (forward ? -shape.tipLength : shape.tipLength);
  const bottom = shape.tipHeight * 2 + shape.bodyHeight;
  return [
    tail, shape.tipHeight,
    shaft, shape.tipHeight,
    shaft, 0,
    tip, bottom / 2,
    shaft, bottom,
    shaft, shape.tipHeight + shape.bodyHeight,
    tail, shape.tipHeight + shape.bodyHeight,
  ];
}

// Each leaf declares the earliest stage affected by changes to that setting.
const field = (value, effect, validation = {}) => ({ value, effect, ...validation });
const configSchema = {
  // Optional row-aligned metadata panels. Synteny remains the default view.
  annotations: { enabled: field(false, "geometry"), rowCountBar: field(false, "geometry") },
  tree: {
    show: field(true, "presentation"),
    colouring: {
      mode: field(TREE_COLOURING_DEFAULTS.mode, "presentation", { external: true }),
      cutHeight: field(TREE_COLOURING_DEFAULTS.cutHeight, "presentation", { external: true }),
      palette: field(TREE_COLOURING_DEFAULTS.palette, "presentation", { external: true }),
      showCutLine: field(TREE_COLOURING_DEFAULTS.showCutLine, "presentation", { external: true }),
    },
    width: field(100, "presentation", { positive: true }),
    useBranchLengths: field(true, "presentation"),
    node: { show: field(true, "presentation") },
    rootStem: { show: field(false, "presentation") },
    branch: { width: field(1.5, "presentation", { positive: true }), colour: field(null, "presentation") },
    support: { show: field(true, "presentation"), fontSize: field(9, "presentation", { positive: true }), precision: field(1, "presentation", { integer: true, range: [0, 100] }) },
    scaleBar: { show: field(true, "presentation"), label: field("", "presentation", { empty: true }) },
    leafGuide: { show: field(false, "presentation"), colour: field(null, "presentation"), width: field(1, "presentation", { positive: true }), dash: field("4 3", "presentation", { kind: "dash" }) },
  },
  plot: {
    // Figure appearance is stable across interface and system themes.
    background: field("#ffffff", "geometry", { kind: "colour" }),
    showFigureFrame: field(true, "geometry"),
    transitionDuration: field(250, "geometry"),
    renderer: field("svg", "geometry", { kind: "renderer" }),
    // Canvas may reduce resolution during motion and at small zoom scales.
    // Disable for fixed-resolution output or renderer comparisons.
    adaptiveResolution: field(true, "geometry"),
    minZoom: field(0, "geometry"),
    maxZoom: field(8, "geometry", { positive: true }),
    minimap: {
      show: field(false, "presentation"),
      width: field(220, "presentation", { positive: true }),
      height: field(160, "presentation", { positive: true }),
      margin: field(12, "presentation"),
      showLinks: field(false, "presentation"),
    },
    scaleFactor: field(15, "geometry", { positive: true }),
    scaleGenes: field(true, "geometry"),
    fontFamily:
      field('system-ui, -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Ubuntu, "Helvetica Neue", Oxygen, Cantarell, sans-serif', "geometry"),
  },
  legend: {
    symbol: field("arrow", "geometry", { choices: ["circle", "square", "arrow"] }),
    symbolScale: field(1, "geometry", { positive: true }),
    symbolBorderWidth: field(1, "geometry"),
    symbolBorderColour: field(null, "geometry"),
    columns: field(1, "geometry", { positive: true, integer: true }),
    columnWidth: field(160, "geometry", { positive: true }),
    entryHeight: field(18, "geometry", { positive: true }),
    fontSize: field(14, "geometry", { positive: true }),
    subtitleFontSize: field(10, "geometry", { positive: true }),
    groupSettings: { show: field(true, "geometry") },
    domains: {
      show: field(true, "geometry"),
      showSource: field(true, "geometry"),
      columns: field(1, "geometry", { positive: true, integer: true }),
      columnWidth: field(160, "geometry", { positive: true }),
      entryHeight: field(18, "geometry", { positive: true }),
      fontSize: field(14, "geometry", { positive: true }),
      symbol: field("rectangle", "geometry", { choices: ["circle", "square", "rectangle", "arrow"] }),
      symbolScale: field(1, "geometry", { positive: true }),
      symbolBorderWidth: field(1, "geometry"),
      symbolBorderColour: field(null, "geometry"),
    },
    onClickSymbol: field(null, "geometry", { kind: "callback" }),
    onClickText: field(null, "geometry", { kind: "callback" }),
    // Optional hook exposed as a deliberate action in the group context menu.
    // Consumers can use it to reveal a group in an adjacent inspector.
    onReveal: field(null, "geometry", { kind: "callback" }),
    // "right" keeps the historical layout. "bottom" places the legend
    // below the chart's content bounds, aligned with its left edge.
    position: field("right", "geometry", { choices: ["right", "bottom"] }),
    show: field(true, "geometry"),
    marginLeft: field(20, "geometry", { signed: true }),
    marginTop: field(20, "geometry", { signed: true }),
  },
  colourBar: {
    fontSize: field(10, "geometry", { positive: true }),
    height: field(12, "geometry", { positive: true }),
    show: field(true, "geometry"),
    width: field(150, "geometry", { positive: true }),
    marginTop: field(20, "geometry", { signed: true }),
    minColour: field("#ffffff", "geometry", { kind: "colour" }),
    maxColour: field("#000000", "geometry", { kind: "colour" }),
    // Bounds describe the colour mapping only; link.threshold remains the
    // separate visibility filter. "data" resolves against all link records.
    domain: {
      min: field(0, "geometry", { range: [0, 1] }),
      max: field(1, "geometry", { range: [0, 1] }),
      minMode: field("fixed", "geometry", { choices: ["fixed", "data"] }),
      maxMode: field("fixed", "geometry", { choices: ["fixed", "data"] }),
    },
  },
  scaleBar: {
    colour: field(null, "geometry"),
    fontSize: field(10, "geometry", { positive: true }),
    height: field(12, "geometry", { positive: true }),
    basePair: field(2500, "geometry", { positive: true }),
    show: field(true, "geometry"),
    stroke: field(1, "geometry"),
    marginTop: field(20, "geometry", { signed: true }),
  },
  link: {
    show: field(true, "geometry"),
    asLine: field(false, "geometry"),
    anchor: field("centre", "geometry", { choices: ["centre", "edge"] }),
    padding: field(0, "geometry"),
    straight: field(false, "geometry"),
    threshold: field(0, "linkFilter", { range: [0, 1] }),
    strokeWidth: field(0.5, "geometry"),
    groupColour: field(false, "geometry"),
    bestOnly: field(false, "linkFilter"),
    label: {
      show: field(false, "geometry"),
      fontSize: field(10, "geometry", { positive: true }),
      background: field(true, "geometry"),
      position: field(0.5, "geometry", { range: [0, 1] }),
    },
  },
  cluster: {
    nameFontSize: field(12, "geometry", { positive: true }),
    lociFontSize: field(10, "geometry", { positive: true }),
    hideLocusLabels: field(false, "geometry"),
    hideLocusCoordinates: field(false, "geometry"),
    spacing: field(40, "geometry"),
    alignLabels: field(true, "clusterLabels"),
    labelAlignment: field("right", "clusterLabels", { choices: ["left", "right"] }),
  },
  locus: {
    trimIndicators: {
      show: field(TRIM_INDICATOR_DEFAULTS.show, "geometry"),
      fontSize: field(TRIM_INDICATOR_DEFAULTS.fontSize, "geometry", { positive: true, range: [6, 48] }),
      fontWeight: field(TRIM_INDICATOR_DEFAULTS.fontWeight, "geometry", { range: [100, 900] }),
      borderWidth: field(TRIM_INDICATOR_DEFAULTS.borderWidth, "geometry", { range: [0, 12] }),
      borderOpacity: field(TRIM_INDICATOR_DEFAULTS.borderOpacity, "geometry", { range: [0, 1] }),
    },
    trackBar: {
      colour: field(null, "geometry"),
      stroke: field(1, "geometry"),
    },
    spacing: field(50, "geometry"),
  },
  feature: { size: field(1, "geometry", { positive: true }) },
  gene: {
    domains: { show: field(false, "geometry"), hiddenSources: field([], "geometry", { kind: "domainSources" }), style: field("inset", "geometry", { choices: ["inset", "overlay"] }), height: field(1, "geometry", { range: [0.1, 4] }), borderWidth: field(1, "geometry", { range: [0, 5] }), borderColour: field("#30343b", "geometry"), geneFill: field("neutral", "geometry", { choices: ["group", "neutral", "mixed"] }) },
    shape: {
      bodyHeight: field(12, "geometry"),
      tipHeight: field(5, "geometry"),
      tipLength: field(12, "geometry"),
      onClick: field(null, "geometry", { kind: "callback" }),
      // Optional hook exposed as a deliberate action in the gene context menu.
      // It intentionally does not replace the normal click-to-anchor behaviour.
      onReveal: field(null, "geometry", { kind: "callback" }),
      stroke: field(null, "geometry"),
      strokeWidth: field(1, "geometry"),
    },
    label: {
      anchor: field("start", "geometry", { choices: ["start", "middle", "end"] }),
      fontSize: field(10, "geometry", { positive: true }),
      rotation: field(25, "geometry", { signed: true }),
      position: field("top", "geometry", { choices: ["top", "middle", "bottom"] }),
      spacing: field(2, "geometry", { signed: true }),
      show: field(false, "geometry"),
      start: field(0.5, "geometry", { range: [0, 1] }),
      name: field("uid", "geometry"),
      scope: { mode: field("all", "geometry", { choices: ["all", "selected"] }),
        clusters: field([], "geometry", { kind: "recordIds" }), loci: field([], "geometry", { kind: "recordIds" }), genes: field([], "geometry", { kind: "recordIds" }) },
    },
  },
};

function schemaDefaults(schema) {
  return Object.fromEntries(Object.entries(schema).map(([key, entry]) => [key,
    Object.hasOwn(entry, "effect") ? clonePlainValue(entry.value) : schemaDefaults(entry),
  ]));
}
schemaDefaults(configSchema);

const [markup, css] = await Promise.all([
  "<div class=\"toolbar\" part=\"toolbar\"><clinker-search-field data-appearance-filter label=\"Find an appearance setting\" placeholder=\"Find a setting\"></clinker-search-field></div>\n<div class=\"settings\" part=\"settings\">\n  <fieldset data-appearance-section=\"plot\">\n    <legend>Figure</legend>\n    <div class=\"gene-settings-group\" data-settings-group>\n      <strong>Figure</strong>\n      <label><span>Show editor frame &amp; dimensions</span><input type=\"checkbox\" data-config=\"plot.showFigureFrame\" aria-label=\"Show editor frame and dimensions\"></label>\n      <label><span>Background</span><input type=\"color\" data-config=\"plot.background\" aria-label=\"Figure background\"></label>\n      <label><span>Font family</span><input type=\"text\" data-config=\"plot.fontFamily\" aria-label=\"Font family\"></label>\n      <label><span>Enable annotation panels</span><input type=\"checkbox\" data-config=\"annotations.enabled\" aria-label=\"Enable annotation panels\"></label>\n    </div>\n  </fieldset>\n  <fieldset data-appearance-section=\"legend\">\n    <legend>Legend</legend>\n    <div class=\"gene-settings-group\" data-settings-group>\n      <strong>Legend</strong>\n      <label><span>Show legend</span><input type=\"checkbox\" data-config=\"legend.show\" aria-label=\"Show legend\"></label>\n      <label><span>Position</span><select data-config=\"legend.position\" aria-label=\"Position\"><option value=\"right\">Right</option><option value=\"bottom\">Bottom</option></select></label>\n    </div>\n    <div class=\"gene-settings-group\" data-settings-group>\n      <strong>Symbols</strong>\n      <label><span>Show groups</span><input type=\"checkbox\" data-config=\"legend.groupSettings.show\" aria-label=\"Show group legend\"></label>\n      <label><span>Show domains</span><input type=\"checkbox\" data-config=\"legend.domains.show\" aria-label=\"Show domain legend\"></label>\n      <label><span>Show source</span><input type=\"checkbox\" data-config=\"legend.domains.showSource\" aria-label=\"Show domain source in legend\"></label>\n      <label><span>Symbol</span><select data-config=\"legend.symbol\" aria-label=\"Legend symbol\"><option value=\"circle\">Circle</option><option value=\"square\">Square</option><option value=\"arrow\">Gene arrow</option></select></label>\n      <label><span>Symbol</span><select data-config=\"legend.domains.symbol\" aria-label=\"Domain legend symbol\"><option value=\"circle\">Circle</option><option value=\"square\">Square</option><option value=\"rectangle\">Rectangle</option><option value=\"arrow\">Gene arrow</option></select></label>\n      <label><span>Symbol scale</span><input type=\"number\" min=\"0\" step=\"any\" data-config=\"legend.symbolScale\" aria-label=\"Legend symbol scale\"></label>\n      <label><span>Symbol scale</span><input type=\"number\" min=\"0\" step=\"any\" data-config=\"legend.domains.symbolScale\" aria-label=\"Domain legend symbol scale\"></label>\n      <div class=\"gene-settings-pair\">\n        <label><span>Border width</span><input type=\"number\" min=\"0\" step=\"any\" data-config=\"legend.symbolBorderWidth\" aria-label=\"Legend symbol border width\"></label>\n        <label><span>Colour</span><input type=\"color\" data-config=\"legend.symbolBorderColour\" aria-label=\"Legend symbol border colour\"></label>\n        <label><span>Border width</span><input type=\"number\" min=\"0\" step=\"any\" data-config=\"legend.domains.symbolBorderWidth\" aria-label=\"Domain legend symbol border width\"></label>\n        <label><span>Colour</span><input type=\"color\" data-config=\"legend.domains.symbolBorderColour\" aria-label=\"Domain legend symbol border colour\"></label>\n      </div>\n    </div>\n    <div class=\"gene-settings-group\" data-settings-group>\n      <strong>Layout and text</strong>\n      <label><span>Columns</span><input type=\"number\" step=\"any\" data-config=\"legend.columns\" aria-label=\"Columns\"></label>\n      <label><span>Columns</span><input type=\"number\" min=\"0\" step=\"1\" data-config=\"legend.domains.columns\" aria-label=\"Domain legend columns\"></label>\n      <div class=\"gene-settings-pair\">\n        <label><span>Column width</span><input type=\"number\" step=\"any\" data-config=\"legend.columnWidth\" aria-label=\"Column width\"></label>\n        <label><span>Entry height</span><input type=\"number\" step=\"any\" data-config=\"legend.entryHeight\" aria-label=\"Entry height\"></label>\n        <label><span>Column width</span><input type=\"number\" min=\"0\" step=\"any\" data-config=\"legend.domains.columnWidth\" aria-label=\"Domain legend column width\"></label>\n        <label><span>Entry height</span><input type=\"number\" min=\"0\" step=\"any\" data-config=\"legend.domains.entryHeight\" aria-label=\"Domain legend entry height\"></label>\n      </div>\n      <div class=\"gene-settings-pair\">\n        <label><span>Font size</span><input type=\"number\" step=\"any\" data-config=\"legend.fontSize\" aria-label=\"Font size\"></label>\n        <label><span>Subtitle size</span><input type=\"number\" step=\"any\" data-config=\"legend.subtitleFontSize\" aria-label=\"Subtitle size\"></label>\n        <label><span>Font size</span><input type=\"number\" min=\"0\" step=\"any\" data-config=\"legend.domains.fontSize\" aria-label=\"Domain legend font size\"></label>\n      </div>\n    </div>\n    <div class=\"gene-settings-group\" data-settings-group>\n      <strong>Legend margins</strong>\n      <div class=\"gene-settings-pair\">\n        <label><span>Left</span><input type=\"number\" step=\"any\" data-config=\"legend.marginLeft\" aria-label=\"Left margin\"></label>\n        <label><span>Top</span><input type=\"number\" step=\"any\" data-config=\"legend.marginTop\" aria-label=\"Top margin\"></label>\n      </div>\n    </div>\n  </fieldset>\n  <fieldset data-appearance-section=\"links\">\n    <legend>Links</legend>\n    <div class=\"gene-settings-group\" data-settings-group>\n      <strong>Filtering</strong>\n      <label><span>Best match only</span><input type=\"checkbox\" data-config=\"link.bestOnly\" aria-label=\"Best match only\"></label>\n      <label><span>Minimum identity</span><input type=\"number\" step=\"any\" data-config=\"link.threshold\" aria-label=\"Minimum identity\" aria-describedby=\"link-threshold-help\"><small id=\"link-threshold-help\" class=\"setting-help\" role=\"tooltip\">Hide links below this identity.</small></label>\n    </div>\n    <div class=\"gene-settings-group\" data-settings-group>\n      <strong>Appearance</strong>\n      <label><span>Show links</span><input type=\"checkbox\" data-config=\"link.show\" aria-label=\"Show links\"></label>\n      <label><span>Shape</span><select data-config=\"link.asLine\" aria-label=\"Link shape\"><option value=\"false\">Ribbons</option><option value=\"true\">Lines</option></select></label>\n      <label><span>Path</span><select data-config=\"link.straight\" aria-label=\"Link path\"><option value=\"false\">Curved</option><option value=\"true\">Straight</option></select></label>\n      <label><span>Endpoints</span><select data-config=\"link.anchor\" aria-label=\"Link endpoints\"><option value=\"centre\">Centre</option><option value=\"edge\">Outside</option></select></label>\n      <label><span>Padding</span><input type=\"number\" min=\"0\" step=\"any\" data-config=\"link.padding\" aria-label=\"Link padding\"></label>\n      <label><span>Use group colour</span><input type=\"checkbox\" data-config=\"link.groupColour\" aria-label=\"Use group colour\"></label>\n      <label><span>Stroke width</span><input type=\"number\" step=\"any\" data-config=\"link.strokeWidth\" aria-label=\"Stroke width\"></label>\n    </div>\n  </fieldset>\n  <fieldset data-appearance-section=\"link-labels\">\n    <legend>Link labels</legend>\n    <label><span>Show link labels</span><input type=\"checkbox\" data-config=\"link.label.show\" aria-label=\"Show link labels\"></label>\n    <details data-appearance-section=\"link-labels\">\n      <summary>Advanced</summary>\n      <label><span>Label background</span><input type=\"checkbox\" data-config=\"link.label.background\" aria-label=\"Label background\"></label>\n      <label><span>Font size</span><input type=\"number\" step=\"any\" data-config=\"link.label.fontSize\" aria-label=\"Font size\"></label>\n      <label><span>Position</span><input type=\"number\" step=\"any\" data-config=\"link.label.position\" aria-label=\"Position\"></label>\n    </details>\n  </fieldset>\n  <fieldset data-appearance-section=\"tree\">\n    <legend>Tree</legend>\n    <label><span>Show tree</span><input type=\"checkbox\" data-config=\"tree.show\" aria-label=\"Show tree\"></label>\n    <label><span>Show tree nodes</span><input type=\"checkbox\" data-config=\"tree.node.show\" aria-label=\"Show tree nodes\"></label>\n    <label><span>Show root stem</span><input type=\"checkbox\" data-config=\"tree.rootStem.show\" aria-label=\"Show root stem\"></label>\n    <label><span>Tree width</span><input type=\"number\" step=\"any\" data-config=\"tree.width\" aria-label=\"Tree width\"></label>\n    <label><span>Use branch lengths</span><input type=\"checkbox\" data-config=\"tree.useBranchLengths\" aria-label=\"Use branch lengths\"></label>\n    <label><span>Branch stroke width</span><input type=\"number\" step=\"any\" data-config=\"tree.branch.width\" aria-label=\"Branch stroke width\"></label>\n    <label><span>Branch colour</span><input type=\"color\" data-config=\"tree.branch.colour\" aria-label=\"Branch colour\"></label>\n    <label><span>Show support values</span><input type=\"checkbox\" data-config=\"tree.support.show\" aria-label=\"Show support values\"></label>\n    <label><span>Show tree scale bar</span><input type=\"checkbox\" data-config=\"tree.scaleBar.show\" aria-label=\"Show tree scale bar\"></label>\n    <label><span>Show dashed leaf guides</span><input type=\"checkbox\" data-config=\"tree.leafGuide.show\" aria-label=\"Show dashed leaf guides\"></label>\n    <details data-appearance-section=\"tree\">\n      <summary>Advanced</summary>\n      <label><span>Support font size</span><input type=\"number\" step=\"any\" data-config=\"tree.support.fontSize\" aria-label=\"Support font size\"></label>\n      <label><span>Support precision</span><input type=\"number\" step=\"any\" data-config=\"tree.support.precision\" aria-label=\"Support precision\"></label>\n      <label><span>Leaf guide colour</span><input type=\"color\" data-config=\"tree.leafGuide.colour\" aria-label=\"Leaf guide colour\"></label>\n      <label><span>Leaf guide width</span><input type=\"number\" step=\"any\" data-config=\"tree.leafGuide.width\" aria-label=\"Leaf guide width\"></label>\n      <label><span>Leaf guide dash pattern</span><input type=\"text\" data-config=\"tree.leafGuide.dash\" aria-label=\"Leaf guide dash pattern\"></label>\n    </details>\n  </fieldset>\n  <fieldset data-appearance-section=\"clusters-loci\">\n    <legend>Clusters &amp; loci</legend>\n    <div class=\"gene-settings-group\" data-settings-group>\n      <strong>Rows</strong>\n      <label><span>Minimum genes</span><input type=\"number\" min=\"0\" step=\"1\" data-minimum-genes aria-label=\"Minimum genes\"></label>\n      <small data-row-visibility></small>\n      <label><span>Show represented-row count bar</span><input type=\"checkbox\" data-config=\"annotations.rowCountBar\" aria-label=\"Show represented-row count bar\"></label>\n    </div>\n    <div class=\"gene-settings-group\" data-settings-group>\n      <strong>Spacing</strong>\n      <div class=\"gene-settings-pair\">\n        <label><span>Cluster</span><input type=\"number\" step=\"any\" data-config=\"cluster.spacing\" aria-label=\"Cluster spacing\"></label>\n        <label><span>Locus</span><input type=\"number\" step=\"any\" data-config=\"locus.spacing\" aria-label=\"Locus spacing\"></label>\n      </div>\n    </div>\n    <div class=\"gene-settings-group\" data-settings-group>\n      <strong>Labels</strong>\n      <label><span>Align cluster labels</span><input type=\"checkbox\" data-config=\"cluster.alignLabels\" aria-label=\"Align cluster labels\"></label>\n      <label><span>Label alignment</span><select data-config=\"cluster.labelAlignment\" aria-label=\"Label alignment\"><option value=\"left\">Left</option><option value=\"right\">Right</option></select></label>\n      <label><span>Hide locus labels</span><input type=\"checkbox\" data-config=\"cluster.hideLocusLabels\" aria-label=\"Hide locus labels\"></label>\n      <label><span>Hide locus coordinates</span><input type=\"checkbox\" data-config=\"cluster.hideLocusCoordinates\" aria-label=\"Hide locus coordinates\"></label>\n      <div class=\"gene-settings-pair\">\n        <label><span>Cluster size</span><input type=\"number\" step=\"any\" data-config=\"cluster.nameFontSize\" aria-label=\"Cluster name size\"></label>\n        <label><span>Locus size</span><input type=\"number\" step=\"any\" data-config=\"cluster.lociFontSize\" aria-label=\"Locus label size\"></label>\n      </div>\n    </div>\n    <div class=\"gene-settings-group\" data-settings-group>\n      <strong>Locus tracks</strong>\n      <div class=\"gene-settings-pair\">\n        <label><span>Stroke width</span><input type=\"number\" step=\"any\" data-config=\"locus.trackBar.stroke\" aria-label=\"Track stroke\"></label>\n        <label><span>Colour</span><input type=\"color\" data-config=\"locus.trackBar.colour\" aria-label=\"Track colour\"></label>\n      </div>\n    </div>\n    <div class=\"gene-settings-group\" data-settings-group>\n      <strong>Trim indicators</strong>\n      <label><span>Show trim indicators</span><input type=\"checkbox\" data-config=\"locus.trimIndicators.show\" aria-label=\"Show trim indicators\"></label>\n      <div class=\"gene-settings-pair\">\n        <label><span>Size</span><input type=\"number\" step=\"any\" data-config=\"locus.trimIndicators.fontSize\" aria-label=\"Trim indicator size\"></label>\n        <label><span>Weight</span><input type=\"number\" step=\"any\" data-config=\"locus.trimIndicators.fontWeight\" aria-label=\"Trim indicator weight\"></label>\n      </div>\n      <div class=\"gene-settings-pair\">\n        <label><span>Border</span><input type=\"number\" step=\"any\" data-config=\"locus.trimIndicators.borderWidth\" aria-label=\"Trim indicator border\"></label>\n        <label><span>Opacity</span><input type=\"number\" step=\"any\" data-config=\"locus.trimIndicators.borderOpacity\" aria-label=\"Trim indicator border opacity\"></label>\n      </div>\n    </div>\n  </fieldset>\n  <fieldset data-appearance-section=\"genes\">\n    <legend>Genes</legend>\n    <div class=\"gene-settings-group\" data-gene-group>\n      <strong>Gene arrows</strong>\n      <div class=\"gene-shape-diagram\">\n        <svg class=\"gene-shape-preview\" data-gene-preview role=\"img\" aria-label=\"Gene arrow shape preview\"><g data-diagram><polygon></polygon><path data-guide=\"body\"></path><path data-guide=\"tip-height\"></path><path data-guide=\"tip-length\"></path></g></svg>\n        <label class=\"gene-shape-body\"><span>Body height</span><input type=\"number\" step=\"any\" data-config=\"gene.shape.bodyHeight\" aria-label=\"Body height\"></label>\n        <label class=\"gene-shape-tip-height\"><span>Tip height</span><input type=\"number\" step=\"any\" data-config=\"gene.shape.tipHeight\" aria-label=\"Tip height\"></label>\n        <label class=\"gene-shape-tip-length\"><span>Tip length</span><input type=\"number\" step=\"any\" data-config=\"gene.shape.tipLength\" aria-label=\"Tip length\"></label>\n      </div>\n      <div class=\"gene-shape-stroke\">\n        <label><span>Stroke width</span><input type=\"number\" step=\"any\" data-config=\"gene.shape.strokeWidth\" aria-label=\"Stroke width\"></label>\n        <label><span>Stroke colour</span><input type=\"color\" data-config=\"gene.shape.stroke\" aria-label=\"Stroke colour\"></label>\n      </div>\n    </div>\n    <div class=\"gene-settings-group\" data-gene-group>\n      <strong>Gene labels</strong>\n      <label><span>Show labels</span><input type=\"checkbox\" data-config=\"gene.label.show\" aria-label=\"Show gene labels\"></label>\n      <label><span>Field</span><select data-config=\"gene.label.name\" aria-label=\"Label field\"><option value=\"uid\">uid</option><option value=\"name\">name</option><option value=\"label\">label</option><option value=\"group\">Homology group</option></select></label>\n      <label><span>Scope</span><select data-config=\"gene.label.scope.mode\" aria-label=\"Gene label scope\"><option value=\"all\">All genes</option><option value=\"selected\">Selected targets</option></select></label>\n      <div data-label-scope-row><small data-label-scope></small> <button type=\"button\" data-clear-label-scope>Clear targets</button></div>\n      <label><span>Position</span><select data-config=\"gene.label.position\" aria-label=\"Label position\"><option value=\"top\">top</option><option value=\"middle\">middle</option><option value=\"bottom\">bottom</option></select></label>\n      <label><span>Anchor</span><select data-config=\"gene.label.anchor\" aria-label=\"Label anchor\"><option value=\"start\">start</option><option value=\"middle\">middle</option><option value=\"end\">end</option></select></label>\n      <div class=\"gene-settings-pair\">\n        <label><span>Size</span><input type=\"number\" step=\"any\" data-config=\"gene.label.fontSize\" aria-label=\"Label size\"></label>\n        <label><span>Rotation</span><input type=\"number\" step=\"any\" data-config=\"gene.label.rotation\" aria-label=\"Label rotation\"></label>\n      </div>\n      <div class=\"gene-settings-pair\">\n        <label><span>Spacing</span><input type=\"number\" step=\"any\" data-config=\"gene.label.spacing\" aria-label=\"Label spacing\"></label>\n        <label><span>Start</span><input type=\"number\" step=\"any\" data-config=\"gene.label.start\" aria-label=\"Label start\"></label>\n      </div>\n    </div>\n    <div class=\"gene-settings-group\" data-gene-group>\n      <strong>Domains</strong>\n      <label><span>Show domains</span><input type=\"checkbox\" data-config=\"gene.domains.show\" aria-label=\"Show gene domains\"></label>\n      <label><span>Style</span><select data-config=\"gene.domains.style\" aria-label=\"Domain style\"><option value=\"overlay\">Overlaid</option><option value=\"inset\">Inset</option></select></label>\n      <label><span>Gene fill</span><select data-config=\"gene.domains.geneFill\" aria-label=\"Gene fill with domains\" aria-describedby=\"domain-fill-help\"><option value=\"group\">Group</option><option value=\"neutral\">Neutral</option><option value=\"mixed\">Mixed</option></select><small id=\"domain-fill-help\" class=\"setting-help\" role=\"tooltip\">Neutral applies to every gene. Mixed uses neutral only for genes with visible domains.</small></label>\n      <label><span>Height</span><input type=\"number\" min=\"0.1\" max=\"4\" step=\"0.1\" data-config=\"gene.domains.height\" aria-label=\"Domain height relative to gene arrow\"></label>\n      <div class=\"gene-settings-pair\">\n        <label><span>Border width</span><input type=\"number\" min=\"0\" max=\"5\" step=\"0.1\" data-config=\"gene.domains.borderWidth\" aria-label=\"Domain border width\"></label>\n        <label><span>Border colour</span><input type=\"color\" data-config=\"gene.domains.borderColour\" aria-label=\"Domain border colour\"></label>\n      </div>\n    </div>\n    <div class=\"gene-settings-group\" data-gene-group>\n      <strong>Sequence features</strong>\n      <label><span>SBOL symbol size</span><input type=\"number\" step=\"0.1\" data-config=\"feature.size\" aria-label=\"SBOL symbol size\"></label>\n      <small data-no-features>No sequence features in this plot.</small>\n    </div>\n  </fieldset>\n  <fieldset data-appearance-section=\"scale-bars\">\n    <legend>Scale bars</legend>\n    <div class=\"gene-settings-group\" data-settings-group>\n      <strong>Scale bar</strong>\n      <label><span>Show scale bar</span><input type=\"checkbox\" data-config=\"scaleBar.show\" aria-label=\"Show scale bar\"></label>\n      <label><span>Length (bp)</span><input type=\"number\" step=\"any\" data-config=\"scaleBar.basePair\" aria-label=\"Base pairs\"></label>\n    </div>\n    <div class=\"gene-settings-group\" data-settings-group>\n      <strong>Appearance</strong>\n      <div class=\"gene-settings-pair\">\n        <label><span>Height</span><input type=\"number\" step=\"any\" data-config=\"scaleBar.height\" aria-label=\"Height\"></label>\n        <label><span>Font size</span><input type=\"number\" step=\"any\" data-config=\"scaleBar.fontSize\" aria-label=\"Font size\"></label>\n        <label><span>Stroke width</span><input type=\"number\" step=\"any\" data-config=\"scaleBar.stroke\" aria-label=\"Stroke\"></label>\n        <label><span>Colour</span><input type=\"color\" data-config=\"scaleBar.colour\" aria-label=\"Colour\"></label>\n      </div>\n      <label><span>Top margin</span><input type=\"number\" step=\"any\" data-config=\"scaleBar.marginTop\" aria-label=\"Scale margin\"></label>\n    </div>\n    <div class=\"gene-settings-group\" data-settings-group>\n      <strong>Identity scale</strong>\n      <label><span>Show identity bar</span><input type=\"checkbox\" data-config=\"colourBar.show\" aria-label=\"Show identity bar\"></label>\n      <div class=\"gene-settings-pair\">\n        <label><span>Minimum colour</span><input type=\"color\" data-config=\"colourBar.minColour\" aria-label=\"Minimum colour\"></label>\n        <label><span>Maximum colour</span><input type=\"color\" data-config=\"colourBar.maxColour\" aria-label=\"Maximum colour\"></label>\n      </div>\n    </div>\n    <div class=\"gene-settings-group\" data-settings-group>\n      <strong>Range</strong>\n      <label><span>Minimum</span><select data-config=\"colourBar.domain.minMode\" aria-label=\"Minimum source\"><option value=\"fixed\">Custom</option><option value=\"data\">Data</option></select></label>\n      <label><span>Value (0–1)</span><input type=\"number\" step=\"any\" data-config=\"colourBar.domain.min\" aria-label=\"Minimum identity\"><small class=\"setting-help\" role=\"tooltip\">Set the low end of the colour scale; links are not filtered.</small></label>\n      <label><span>Maximum</span><select data-config=\"colourBar.domain.maxMode\" aria-label=\"Maximum source\"><option value=\"fixed\">Custom</option><option value=\"data\">Data</option></select></label>\n      <label><span>Value (0–1)</span><input type=\"number\" step=\"any\" data-config=\"colourBar.domain.max\" aria-label=\"Maximum identity\"><small class=\"setting-help\" role=\"tooltip\">Set the high end of the colour scale; links are not filtered.</small></label>\n      <small class=\"settings-hint\" data-identity-hint>Controls the colour scale; links are filtered separately.</small>\n    </div>\n    <div class=\"gene-settings-group\" data-settings-group>\n      <strong>Appearance</strong>\n      <div class=\"gene-settings-pair\">\n        <label><span>Width</span><input type=\"number\" step=\"any\" data-config=\"colourBar.width\" aria-label=\"Identity width\"></label>\n        <label><span>Height</span><input type=\"number\" step=\"any\" data-config=\"colourBar.height\" aria-label=\"Identity height\"></label>\n        <label><span>Font size</span><input type=\"number\" step=\"any\" data-config=\"colourBar.fontSize\" aria-label=\"Identity font size\"></label>\n        <label><span>Top margin</span><input type=\"number\" step=\"any\" data-config=\"colourBar.marginTop\" aria-label=\"Identity margin\"></label>\n      </div>\n    </div>\n  </fieldset>\n  <fieldset data-appearance-section=\"plot-navigation\">\n    <legend>Plot &amp; navigation</legend>\n    <div class=\"gene-settings-group\" data-settings-group>\n      <strong>Horizontal scale</strong>\n      <label><span>Gene layout</span><select data-config=\"plot.scaleGenes\" aria-label=\"Gene layout\"><option value=\"true\">To scale</option><option value=\"false\">Equal width</option></select></label>\n      <label><span data-scale-label>Width per 1 kb</span><span class=\"number-with-unit\"><input type=\"number\" step=\"any\" data-config=\"plot.scaleFactor\" aria-label=\"Horizontal scale width\"><span>px</span></span><small class=\"setting-help\" role=\"tooltip\">Changes figure geometry. Zoom changes the view.</small></label>\n      <small data-packed-hint hidden>Equal-width layout hides the scale bar and coordinate-based annotations.</small>\n    </div>\n    <div class=\"gene-settings-group\" data-settings-group>\n      <strong>Navigation</strong>\n      <label><span>Renderer</span><select data-config=\"plot.renderer\" aria-label=\"Renderer\"><option value=\"svg\">svg</option><option value=\"canvas\">canvas</option><option value=\"webgpu\">webgpu</option></select></label>\n      <div class=\"gene-settings-pair\">\n        <label><span>Min zoom</span><input type=\"number\" step=\"any\" data-config=\"plot.minZoom\" aria-label=\"Minimum zoom\"></label>\n        <label><span>Max zoom</span><input type=\"number\" step=\"any\" data-config=\"plot.maxZoom\" aria-label=\"Maximum zoom\"></label>\n      </div>\n      <label><span>Transition (ms)</span><input type=\"number\" step=\"any\" data-config=\"plot.transitionDuration\" aria-label=\"Transition (ms)\"></label>\n    </div>\n    <div class=\"gene-settings-group\" data-settings-group>\n      <strong>Minimap</strong>\n      <label><span>Show minimap</span><input type=\"checkbox\" data-config=\"plot.minimap.show\" aria-label=\"Show minimap\"></label>\n      <label><span>Show links</span><input type=\"checkbox\" data-config=\"plot.minimap.showLinks\" aria-label=\"Minimap links\"></label>\n      <div class=\"gene-settings-pair\">\n        <label><span>Width</span><input type=\"number\" step=\"any\" data-config=\"plot.minimap.width\" aria-label=\"Minimap width\"></label>\n        <label><span>Height</span><input type=\"number\" step=\"any\" data-config=\"plot.minimap.height\" aria-label=\"Minimap height\"></label>\n      </div>\n      <label><span>Margin</span><input type=\"number\" step=\"any\" data-config=\"plot.minimap.margin\" aria-label=\"Minimap margin\"></label>\n    </div>\n  </fieldset>\n  <p class=\"empty\" hidden></p>\n  <clinker-tree-appearance hidden></clinker-tree-appearance>\n  <p class=\"error\" role=\"alert\" hidden></p>\n</div>\n",
  ":host { display: flex; flex: 1; flex-direction: column; min-width: 0; min-height: 0; gap: 8px; }\n.toolbar { display: flex; flex-shrink: 0; }\n.settings { display: grid; grid-template-columns: repeat(auto-fit, minmax(min(100%, 210px), 1fr)); gap: 10px 20px; align-content: start; overflow: auto; padding: 4px 0; min-height: 0; }\nfieldset { min-width: 0; margin: 0; padding: 8px; border: 1px solid var(--cm-border,var(--_cm-border, #cbd3de)); border-radius: 6px; }\n.cm-appearance-highlight { animation: cm-appearance-highlight 1.8s ease-out; }\n.cm-appearance-match { background: var(--cm-hover,var(--_cm-hover,#e7f0ff)); border-radius: 3px; }\n@keyframes cm-appearance-highlight { 0%, 35% { box-shadow: 0 0 0 2px var(--cm-focus-ring,#85b7ff); } 100% { box-shadow: none; } }\n@media (prefers-reduced-motion: reduce) { .cm-appearance-highlight { animation-duration: .01ms; } }\nlegend { padding: 0 4px; font-weight: 600; }\nlabel { display: flex; align-items: center; gap: 6px; margin: 6px 0; }\nlabel > span { min-width: 0; flex: 1; }\nlabel > .number-with-unit { display:flex; align-items:center; gap:5px; flex:0 0 auto; }\n.number-with-unit input:not([type=checkbox]):not([type=color]), :host([data-plot-popover]) .number-with-unit input:not([type=checkbox]):not([type=color]) { width:72px; max-width:none; }\n[data-packed-hint] { display:block; color:var(--cm-muted,var(--_cm-muted,#687586)); font-size:11px; line-height:1.35; }\n[data-packed-hint][hidden] { display:none; }\nlabel:has(.setting-help) { position:relative; }\n.setting-help { display:none; position:absolute; z-index:5; right:0; bottom:calc(100% + 4px); width:max-content; max-width:min(260px, 100%); box-sizing:border-box; padding:6px 8px; border:1px solid var(--cm-border,var(--_cm-border,#cbd3de)); border-radius:4px; background:var(--cm-surface,var(--_cm-surface,#fff)); color:var(--cm-foreground,var(--_cm-foreground,#273444)); box-shadow:0 2px 8px #0003; font-size:11px; line-height:1.35; pointer-events:none; }\nlabel:hover .setting-help, label:focus-within .setting-help { display: block; }\nselect, input:not([type=checkbox]):not([type=color]) { width: 88px; min-width: 0; }\ndetails { margin-top: 8px; border-top: 1px solid var(--cm-border,var(--_cm-border, #e5e9ef)); }\n.empty { grid-column: 1 / -1; padding: 16px; color: var(--cm-muted,var(--_cm-muted, #667386)); text-align: center; }\n.error { grid-column: 1 / -1; color: var(--cm-danger,var(--_cm-danger, #b42318)); margin: 0; }\n/* In a floating menu the dialog already supplies the section heading. */\n:host([data-plot-popover]) .settings { display:block; overflow:visible; padding:0; }\n:host([data-plot-popover]) fieldset { border:0; border-radius:0; padding:0; }\n:host([data-plot-popover]:not([data-multi-section])) fieldset > legend { position:absolute; width:1px; height:1px; padding:0; overflow:hidden; clip-path:inset(50%); white-space:nowrap; }\n:host([data-plot-popover]) label { min-height:28px; margin:4px 0; }\n:host([data-plot-popover]) select { width:132px; max-width:55%; }\n:host([data-plot-popover]) input:not([type=checkbox]):not([type=color]) { width:88px; max-width:55%; }\n:host([data-plot-popover]) clinker-view-switcher[data-config-path=\"cluster.labelAlignment\"] { width:110px; flex-basis:110px; }\n:host([data-plot-popover]) label:has(clinker-view-switcher[data-config-path=\"cluster.labelAlignment\"]) > span { white-space:nowrap; }\n:host([data-plot-popover]) clinker-tree-appearance { margin-top:8px; }\n\n.gene-settings-group { margin-top:9px; padding-top:0; border-top:0; }\n.gene-settings-group:first-of-type { margin-top:0; padding-top:0; border-top:0; }\n.gene-settings-group[hidden] { display:none; }\n.gene-settings-group > strong { display:flex; align-items:center; gap:6px; margin-bottom:3px; font-weight:600; }\n.gene-settings-group > strong::after { content:\"\"; flex:1; min-width:0; border-top:1px solid var(--cm-border,var(--_cm-border,#e5e9ef)); }\n:host(:not([data-plot-popover])) [data-appearance-section=\"plot\"] [data-settings-group] > strong { display:none; }\n:host([data-plot-popover]:not([data-multi-section])) [data-appearance-section=\"clusters-loci\"] .gene-settings-group { margin-top:0; padding-top:0; border-top:0; }\n.gene-shape-diagram { display:grid; grid-template-columns:repeat(3,minmax(0,80px)); justify-content:center; align-items:center; gap:0 6px; margin:0; }\n.gene-shape-diagram label { display:flex; flex-direction:column; align-items:center; gap:2px; margin:0; font-size:11px; white-space:nowrap; }\n.gene-shape-diagram label > span { flex:none; }\n.gene-shape-diagram input:not([type=checkbox]):not([type=color]), :host([data-plot-popover]) .gene-shape-diagram input:not([type=checkbox]):not([type=color]) { width:70px; max-width:100%; }\n.gene-shape-stroke { display:grid; grid-template-columns:repeat(2,minmax(0,80px)); justify-content:center; gap:6px; margin-top:5px; }\n.gene-shape-stroke label { display:flex; flex-direction:column; align-items:center; gap:2px; margin:0; font-size:11px; white-space:nowrap; }\n:host([data-plot-popover]) :is(.gene-shape-diagram,.gene-shape-stroke) label { min-height:0; margin:0; }\n.gene-shape-stroke label > span { flex:none; }\n.gene-shape-stroke input:not([type=checkbox]):not([type=color]), :host([data-plot-popover]) .gene-shape-stroke input:not([type=checkbox]):not([type=color]) { width:70px; max-width:100%; }\n.gene-shape-stroke input[type=color] { width:70px; max-width:100%; height:var(--cm-control-height,var(--_cm-control-height,28px)); }\n.gene-shape-stroke:not(:has(> label:not([hidden]))) { display:none; }\n.gene-shape-preview { display:block; width:100%; height:50px; grid-column:1 / -1; grid-row:1; overflow:visible; }\n.gene-shape-preview polygon { fill:var(--cm-muted,var(--_cm-muted,#98a6b8)); stroke-linejoin:round; }\n.gene-shape-preview path { fill:none; stroke:var(--cm-muted,var(--_cm-muted,#687586)); stroke-width:1.25; vector-effect:non-scaling-stroke; }\n.gene-shape-diagram:has(.gene-shape-body:is(:hover,:focus-within)) [data-guide=\"body\"],\n.gene-shape-diagram:has(.gene-shape-tip-height:is(:hover,:focus-within)) [data-guide=\"tip-height\"],\n.gene-shape-diagram:has(.gene-shape-tip-length:is(:hover,:focus-within)) [data-guide=\"tip-length\"] { stroke:var(--cm-accent,var(--_cm-accent,#1677ff)); stroke-width:2; }\n[data-no-features] { color:var(--cm-muted,var(--_cm-muted,#687586)); font-size:11px; }\n.gene-settings-pair { display:grid; grid-template-columns:repeat(2,minmax(0,1fr)); gap:10px; }\n.gene-settings-pair:has(> label:not([hidden])) { display:grid; }\n.gene-settings-pair:not(:has(> label:not([hidden]))) { display:none; }\n.gene-settings-pair label { min-width:0; }\n.gene-settings-pair input:not([type=checkbox]):not([type=color]), :host([data-plot-popover]) .gene-settings-pair input:not([type=checkbox]):not([type=color]) { width:72px; max-width:52%; }\n:host([data-plot-popover]:not([data-multi-section])) [data-appearance-section=\"clusters-loci\"] .gene-settings-pair input:not([type=checkbox]):not([type=color]) { width:55px; max-width:45%; }\n:host([data-plot-popover]:not([data-multi-section])) [data-appearance-section=\"clusters-loci\"] .gene-settings-pair label > span { white-space:nowrap; }\n\n:host([data-plot-popover][data-multi-section]) fieldset { margin:0 0 10px; padding:6px 0 0; border-top:1px solid var(--cm-border,var(--_cm-border,#e5e9ef)); }\n:host([data-plot-popover][data-multi-section]) fieldset:is([data-appearance-section=\"plot\"],[data-appearance-section=\"genes\"],[data-appearance-section=\"clusters-loci\"],[data-appearance-section=\"links\"],[data-appearance-section=\"plot-navigation\"]) { padding-top:0; border-top:0; }\n:host([data-plot-popover][data-multi-section]) fieldset > legend { padding:0 6px 0 0; }\n:host([data-plot-popover][data-multi-section]) fieldset:is([data-appearance-section=\"plot\"],[data-appearance-section=\"genes\"],[data-appearance-section=\"clusters-loci\"],[data-appearance-section=\"links\"],[data-appearance-section=\"plot-navigation\"]) > legend { position:absolute; width:1px; height:1px; padding:0; overflow:hidden; clip-path:inset(50%); white-space:nowrap; }\n:host([data-plot-popover][data-multi-section]) fieldset[data-appearance-section=\"plot\"] { margin-bottom:0; }\n:host([data-plot-popover][data-multi-section]) fieldset[data-appearance-section=\"plot-navigation\"] { margin-top:0; padding-top:0; border-top:0; }\n:host([data-plot-popover][data-multi-section]) fieldset[data-appearance-section=\"plot-navigation\"] > .gene-settings-group:first-of-type { margin-top:9px; }\n\n:host([data-plot-popover]) .cm-popover-advanced-group { margin:8px 0; }\n:host([data-plot-popover]) .cm-popover-advanced-group > strong { display:block; color:var(--cm-muted,var(--_cm-muted,#687586)); font-size:11px; }\n\n.cm-popover-categories { display:flex; flex-wrap:wrap; gap:4px; margin:0 0 8px; }\n.cm-popover-categories button { padding:5px 8px; border:1px solid transparent; border-radius:5px; background:transparent; color:inherit; cursor:pointer; }\n.cm-popover-categories button[aria-pressed=\"true\"] { background:var(--cm-hover,var(--_cm-hover,#e7f0ff)); border-color:var(--cm-border,var(--_cm-border,#cbd3de)); font-weight:600; }\n.cm-popover-categories button:focus-visible { outline:2px solid var(--cm-focus-ring,#85b7ff); outline-offset:2px; }\n\n[data-legend-tabs] { display:block; margin:8px 0; }\n[data-legend-tabs][hidden] { display:none; }\n\n.settings-hint { display:block; color:var(--cm-muted,var(--_cm-muted,#687586)); font-size:11px; line-height:1.35; }\n\n/* Keep each setting intact; stack paired controls when their container is narrow. */\n[data-appearance-section=\"legend\"] .gene-settings-pair,\n[data-appearance-section=\"scale-bars\"] .gene-settings-pair { grid-template-columns:repeat(auto-fit, minmax(min(100%, 155px), 1fr)); }\n[data-appearance-section=\"legend\"] .gene-settings-pair label > span,\n[data-appearance-section=\"scale-bars\"] .gene-settings-pair label > span { white-space:nowrap; }\n",
]);
const template = createTemplate(markup);
const HTMLElementBase = globalThis.HTMLElement || class {};

class ClinkerAppearancePanelElement extends HTMLElementBase {
  static observedAttributes = ["hidden"];
  #chart = null;
  #unsubscribe = null;
  #config;
  #tree;
  #runEdit;
  #hasTree = false;
  #hasFeatures = false;
  #hasDomains = false;
  #legendTab = "groups";
  #filter = "";
  #section = null;
  #scopePrefix = null;
  #scopeSections = null;
  #scopePaths = null;
  #expanded = new Set();
  #sections;
  #navigation = 0;
  #popoverAdvanced = null;
  #popoverCategory = "general";

  constructor() {
    super();
    const root = mountComponent(this, template, editorThemeStyles + css);
    this.#tree = root.querySelector("clinker-tree-appearance");
    this.#runEdit = createActionRunner((message) => {
      const status = root.querySelector(".error"); status.textContent = message; status.hidden = !message;
    });
    const runTreeEdit = createActionRunner((message) => { this.#tree.error = message; });
    root.querySelector("[data-minimum-genes]").onchange = (event) => {
      if (event.target.reportValidity()) this.#runEdit(() => this.#chart.minimumGenes(Number(event.target.value)));
      this.#render();
    };
    const runPreview = createActionRunner((message) => { if (message) this.#tree.error = message; });
    const colouring = (changes) => [{ type: "tree.presentation.update", scope: "tree", changes: { colouring: changes } }];
    this.#tree.addEventListener("colouring-change", (event) => { if (!runTreeEdit(() => this.#chart.patch(colouring(event.detail)))) event.preventDefault(); });
    this.#tree.addEventListener("colouring-preview", (event) => { if (!runPreview(() => this.#chart?.previewTreePresentation(event.detail ? colouring(event.detail) : null))) event.preventDefault(); });
    this.#tree.addEventListener("collapse-line-preview", (event) => { if (!runPreview(() => this.#chart.previewCollapseTree(event.detail, { debounce: 120, showLine: true }))) event.preventDefault(); });
    this.#tree.addEventListener("collapse-line", (event) => { if (!runTreeEdit(() => this.#chart.patch([{ type: "tree.presentation.update", scope: "tree", changes: { collapseCut: { showLine: event.detail } } }]))) event.preventDefault(); });
    this.#tree.addEventListener("collapse-height", (event) => { if (!runTreeEdit(() => this.#chart.collapseTree(event.detail))) event.preventDefault(); });
    this.#tree.addEventListener("reset-styles", (event) => { if (!runTreeEdit(() => this.#chart.patch([{ type: "tree.presentation.reset", scope: "manual" }]))) event.preventDefault(); });
    this.#tree.addEventListener("ladderize", (event) => { if (!runTreeEdit(() => this.#chart.ladderizeTree({ direction: event.detail }))) event.preventDefault(); });
    this.#tree.addEventListener("reset-rooting", (event) => { if (!runTreeEdit(() => this.#chart.patch([{ type: "tree.reroot.reset" }]))) event.preventDefault(); });
    this.#sections = [...root.querySelectorAll("fieldset")].map((box) => ({ box, key: box.dataset.appearanceSection, details: box.querySelector("details"),
      fields: [...box.querySelectorAll("[data-config]")].map((control) => ({ control, row: control.closest("label"), advanced: Boolean(control.closest("details")),
        search: `${box.querySelector("legend").textContent} ${control.getAttribute("aria-label")} ${control.dataset.config}`.toLowerCase() })) }));
    const segmentedPaths = new Set(["legend.position", "link.asLine", "link.straight", "link.anchor", "cluster.labelAlignment", "gene.domains.style", "gene.domains.geneFill", "plot.scaleGenes", "colourBar.domain.minMode", "colourBar.domain.maxMode"]);
    for (const select of root.querySelectorAll("select[data-config]")) {
      if (!segmentedPaths.has(select.dataset.config)) continue;
      const switcher = this.ownerDocument.createElement("clinker-view-switcher");
      switcher.setAttribute("compact", ""); switcher.setAttribute("label", select.getAttribute("aria-label"));
      switcher.dataset.configPath = select.dataset.config;
      for (const option of select.options) switcher.append(option.cloneNode(true));
      switcher.addEventListener("value-change", (event) => {
        select.value = event.detail.value;
        select.dispatchEvent(new Event("change", { bubbles: true }));
      });
      select.hidden = true; select.after(switcher);
    }
    for (const input of root.querySelectorAll('input[type="number"][data-config]')) {
      const schema = input.dataset.config.split(".").reduce((current, key) => current?.[key], configSchema);
      if (!schema || typeof schema.value !== "number") continue;
      const minimum = schema.range?.[0] ?? (schema.signed ? null : schema.positive ? Number.MIN_VALUE : 0);
      const maximum = schema.range?.[1];
      if (minimum !== null) input.min = String(minimum);
      if (maximum !== undefined) input.max = String(maximum);
      if (schema.integer) input.step = "1";
    }
    const legend = root.querySelector('[data-appearance-section="legend"]');
    const position = legend.querySelector('[data-config="legend.position"]').closest("label");
    const show = legend.querySelector('[data-config="legend.show"]').closest("label");
    show.after(position);
    const tabs = this.ownerDocument.createElement("clinker-view-switcher");
    tabs.setAttribute("label", "Legend section"); tabs.setAttribute("value", "groups"); tabs.dataset.legendTabs = "";
    for (const [value, text] of [["groups", "Groups"], ["domains", "Domains"]]) {
      const option = this.ownerDocument.createElement("option"); option.value = value; option.textContent = text; tabs.append(option);
    }
    position.after(tabs);
    tabs.addEventListener("value-change", (event) => { this.#legendTab = event.detail.value; this.#sync(); });
    const search = root.querySelector("clinker-search-field");
    search.addEventListener("input", () => { this.#filter = search.value.trim().toLowerCase(); this.#sync(); });
    root.querySelector("[data-clear-label-scope]").addEventListener("click", () => this.#runEdit(() => this.#chart.geneLabelScope({ mode: "selected", clusters: [], loci: [], genes: [] })));
    root.addEventListener("click", (event) => {
      const details = event.target.closest("summary")?.parentElement;
      if (!details || event.defaultPrevented || this.#filter) return;
      const key = details.dataset.appearanceSection;
      if (!key) return;
      if (details.open) this.#expanded.delete(key); else this.#expanded.add(key);
    });
    root.addEventListener("change", (event) => {
      const input = event.target;
      if (!input.matches("[data-config]")) return;
      if (!input.reportValidity()) return;
      const schema = input.dataset.config.split(".").reduce((current, key) => current?.[key], configSchema);
      const value = input.type === "checkbox" ? input.checked : input.type === "number" ? Number(input.value) :
        input.tagName === "SELECT" && typeof schema?.value === "boolean" ? input.value === "true" : input.value;
      const config = input.dataset.config.split(".").reduceRight((value, key) => ({ [key]: value }), value);
      if (!this.#runEdit(() => this.#chart.config(config))) this.#syncField(input, true);
    });
    upgradeProperty(this, "chart");
    upgradeProperty(this, "section");
    upgradeProperty(this, "scopePrefix");
    upgradeProperty(this, "scopeSections");
    upgradeProperty(this, "scopePaths");
  }

  get chart() { return this.#chart; }
  get sections() { return this.#sections.map(({ key }) => key); }
  get section() { return this.#section; }
  set section(value) {
    if (value !== null && !this.#sections.some(({ key }) => key === value)) throw new TypeError(`Unknown appearance section: ${value}`);
    this.#section = value; this.#render();
  }

  get scopePrefix() { return this.#scopePrefix; }
  set scopePrefix(value) { this.#scopePrefix = value || null; this.#render(); }

  get scopeSections() { return this.#scopeSections; }
  set scopeSections(value) { this.#scopeSections = value?.length ? [...value] : null; this.#render(); }
  get scopePaths() { return this.#scopePaths; }
  set scopePaths(value) { this.#scopePaths = value?.length ? [...value] : null; this.#render(); }

  async openSection(section = null, { focus = true } = {}) {
    const target = section === null ? this.#sections[0] : this.#sections.find(({ key }) => key === section);
    if (!target || !this.isConnected || !this.#chart) return false;
    const navigation = ++this.#navigation;
    this.hidden = false;
    this.#filter = "";
    this.shadowRoot.querySelector("clinker-search-field").value = "";
    if (target.details) this.#expanded.add(target.details.dataset.appearanceSection);
    this.#render();
    await new Promise((resolve) => this.ownerDocument.defaultView.requestAnimationFrame(resolve));
    // A later navigation, close or tab switch must not steal focus back.
    if (navigation !== this.#navigation || !this.isConnected || !target.box.getClientRects().length) return false;
    const control = target.fields.find(({ control }) => !control.disabled)?.control;
    (control || target.box).scrollIntoView({ block: "nearest" });
    target.box.classList.remove("cm-appearance-highlight");
    void target.box.offsetWidth;
    target.box.classList.add("cm-appearance-highlight");
    if (focus) control?.focus({ preventScroll: true });
    return true;
  }
  set chart(value) {
    if (value === this.#chart) return;
    this.#navigation++;
    this.#chart?.previewTreePresentation?.(null);
    this.#unsubscribe?.(); this.#unsubscribe = null;
    this.#chart = value || null;
    applyEditorTheme(this, this.#chart);
    this.#subscribe(); this.#render();
  }
  connectedCallback() {
    this.#preparePlotPopover();
    this.#tree.toggleAttribute("data-plot-popover", this.hasAttribute("data-plot-popover"));
    this.classList.add("cm-ui", "cm-data-ui");
    applyEditorTheme(this, this.#chart);
    this.#subscribe(); this.#render();
  }
  #preparePlotPopover() {
    if (!this.hasAttribute("data-multi-section") || this.#popoverAdvanced || !this.#scopeSections) return;
    const root = this.shadowRoot, settings = root.querySelector(".settings"), empty = root.querySelector(".empty");
    const details = this.ownerDocument.createElement("details"), summary = this.ownerDocument.createElement("summary");
    details.className = "cm-popover-advanced"; summary.textContent = "Advanced"; classifyControl(summary); details.append(summary);
    const categories = [["general", "General"], ["clusters-loci", "Clusters & loci"], ["genes", "Genes"], ["links", "Links"]];
    const navigation = this.ownerDocument.createElement("nav");
    navigation.className = "cm-popover-categories";
    navigation.setAttribute("aria-label", "Plot settings categories");
    const buttons = categories.map(([key, label]) => {
      const button = this.ownerDocument.createElement("button");
      button.type = "button"; button.textContent = label;
      button.addEventListener("click", () => { this.#popoverCategory = key; details.open = false; this.#sync(); });
      navigation.append(button); return { key, button };
    });
    settings.insertBefore(navigation, empty);
    const groups = [];
    for (const key of this.#scopeSections) {
      const section = this.#sections.find((entry) => entry.key === key);
      if (!section) continue;
      settings.insertBefore(section.box, empty);
      const group = this.ownerDocument.createElement("div"), heading = this.ownerDocument.createElement("strong");
      group.className = "cm-popover-advanced-group";
      heading.textContent = section.box.querySelector("legend").textContent; group.append(heading);
      const fields = [];
      for (const field of section.fields) {
        if (field.advanced) {
          group.append(field.row); field.advanced = true; fields.push(field);
        }
      }
      if (fields.length) { details.append(group); groups.push({ group, fields, key }); }
    }
    settings.insertBefore(details, empty);
    this.#popoverAdvanced = { details, groups, buttons };
  }

  disconnectedCallback() {
    this.#navigation++;
    this.#chart?.previewTreePresentation?.(null);
    this.#unsubscribe?.(); this.#unsubscribe = null;
  }
  attributeChangedCallback() { if (this.isConnected && !this.hidden) this.#render(); }
  #subscribe() {
    if (this.#unsubscribe || !this.isConnected || !this.#chart?.on) return;
    this.#unsubscribe = this.#chart.on("change", (change) => {
      if (change.type === "theme.change") applyEditorTheme(this, this.#chart);
      else if (["config.change", "data.replace", "data.apply", "state.replace", "tree.replace", "tree.preview"].includes(change.type)) this.#render();
    });
  }
  #render() {
    if (!this.isConnected) return;
    const config = this.#chart?.config?.();
    this.shadowRoot.querySelector(".toolbar").hidden = !config || Boolean(this.#section || this.#scopeSections);
    this.shadowRoot.querySelector(".settings").hidden = !config;
    if (!config) { this.#config = null; this.#hasTree = false; this.#tree.state = { tree: null }; return; }
    if (this.hidden) return;
    this.#config = figureConfig(config);
    const minimum = this.shadowRoot.querySelector("[data-minimum-genes]");
    if (this.shadowRoot.activeElement !== minimum) minimum.value = this.#chart.minimumGenes();
    const counts = this.#chart.rowVisibilityCounts();
    this.shadowRoot.querySelector("[data-row-visibility]").textContent = `${counts.visible} rows shown · ${counts.eligible} eligible of ${counts.source} source rows`;
    const data = this.#chart.data();
    this.#hasFeatures = Boolean(data?.clusters?.some((cluster) => cluster.loci?.some((locus) => locus.features?.length)));
    this.shadowRoot.querySelector("[data-no-features]").hidden = this.#hasFeatures;
    this.#hasDomains = Boolean(data?.clusters?.some((cluster) => cluster.loci?.some((locus) => locus.genes?.some((gene) => gene.domains?.length))));
    const tree = data?.tree;
    this.#hasTree = Boolean(tree); this.#tree.state = { tree, config: this.#config.tree, visibleRows: this.#chart.visibleData()?.clusters.length };
    this.#sync();
  }

  #syncField(control, force = false) {
    const path = control.dataset.config, value = path.split(".").reduce((current, key) => current?.[key], this.#config);
    if (control.type === "checkbox") control.checked = Boolean(value);
    else if (force || control !== this.shadowRoot.activeElement) control.value = control.type === "color" ? colourHex(value) : value ?? "";
    const bound = path === "colourBar.domain.min" ? "min" : path === "colourBar.domain.max" ? "max" : null;
    control.disabled = Boolean((bound && this.#config?.colourBar?.domain?.[`${bound}Mode`] === "data") ||
      (path === "feature.size" && !this.#hasFeatures) || (path.startsWith("gene.domains.") && (!this.#hasDomains || (path !== "gene.domains.show" && !this.#config?.gene?.domains?.show))));
    const switcher = control.nextElementSibling;
    if (switcher?.localName === "clinker-view-switcher") {
      switcher.value = String(value ?? "");
      for (const option of switcher.querySelectorAll("option")) if (option.disabled !== control.disabled) option.disabled = control.disabled;
    }
  }

  #sync() {
    let visible = 0;
    const tabs = this.shadowRoot.querySelector("[data-legend-tabs]");
    tabs.hidden = !this.#hasDomains || Boolean(this.#filter);
    tabs.value = this.#legendTab;
    const category = (key) => key === "plot" || key === "plot-navigation" ? "general" : key;
    for (const { box, details, fields } of this.#sections) {
      for (const { control, row, search } of fields) {
        this.#syncField(control);
        const path = control.dataset.config;
        const domainLegend = path.startsWith("legend.domains.");
        const commonLegend = ["legend.show", "legend.position", "legend.marginLeft", "legend.marginTop"].includes(path);
        const inactiveLegend = path.startsWith("legend.") && !commonLegend && this.#hasDomains && !this.#filter && (domainLegend !== (this.#legendTab === "domains"));
        const inactiveGeneSetting = !this.#filter && ((path.startsWith("gene.label.") && path !== "gene.label.show" && !this.#config.gene.label.show) ||
          (path.startsWith("gene.domains.") && path !== "gene.domains.show" && (!this.#hasDomains || !this.#config.gene.domains.show)));
        const inactiveSetting = !this.#filter && (((path === "colourBar.domain.min" || path === "colourBar.domain.max") && this.#config.colourBar.domain[`${path.endsWith("min") ? "min" : "max"}Mode`] === "data") ||
          (path === "link.padding" && this.#config.link.anchor !== "edge") ||
          (path.startsWith("locus.trimIndicators.") && path !== "locus.trimIndicators.show" && !this.#config.locus.trimIndicators.show) ||
          (path.startsWith("plot.minimap.") && path !== "plot.minimap.show" && !this.#config.plot.minimap.show));
        row.hidden = Boolean(inactiveSetting || inactiveGeneSetting || inactiveLegend || (domainLegend && !this.#hasDomains) || (this.#scopePrefix && !control.dataset.config.startsWith(this.#scopePrefix)) || (this.#scopePaths && !this.#scopePaths.some((path) => control.dataset.config === path || (path.endsWith(".") && control.dataset.config.startsWith(path)))) || (this.#filter && !search.includes(this.#filter)));
        row.classList.toggle("cm-appearance-match", Boolean(this.#filter && !row.hidden));
      }
      if (box.dataset.appearanceSection === "plot-navigation") {
        box.querySelector("[data-scale-label]").textContent = this.#config.plot.scaleGenes ? "Width per 1 kb" : "Width per gene";
        box.querySelector("[data-packed-hint]").hidden = this.#config.plot.scaleGenes || Boolean(this.#filter);
      }
      if (box.dataset.appearanceSection === "clusters-loci") {
        const minimumRow = box.querySelector("[data-minimum-genes]").closest("label");
        minimumRow.hidden = Boolean((this.#scopePaths && !this.hasAttribute("data-multi-section")) || this.#scopePrefix || (this.#filter && !"minimum genes rows".includes(this.#filter)));
        box.querySelector("[data-row-visibility]").hidden = minimumRow.hidden;
      }
      for (const group of box.querySelectorAll("[data-settings-group]")) {
        group.hidden = [...group.querySelectorAll("label")].every((row) => row.hidden);
      }
      if (box.dataset.appearanceSection === "genes") {
        for (const group of box.querySelectorAll("[data-gene-group]")) {
          group.hidden = [...group.querySelectorAll("label")].every((row) => row.hidden);
        }
        const scope = this.#config.gene.label.scope;
        const scopeHint = box.querySelector("[data-label-scope]");
        scopeHint.parentElement.hidden = !this.#config.gene.label.show || scope.mode !== "selected" || Boolean(this.#filter);
        scopeHint.textContent = `${scope.clusters.length} clusters · ${scope.loci.length} loci · ${scope.genes.length} genes`;
        const shape = this.#config.gene.shape;
        const preview = box.querySelector("[data-gene-preview]");
        const length = Math.max(100, shape.tipLength * 2 + 20), height = shape.bodyHeight + 2 * shape.tipHeight;
        preview.setAttribute("viewBox", "0 0 180 60");
        const scale = Math.min(1, 132 / (length + shape.strokeWidth), 36 / Math.max(1, height + shape.strokeWidth));
        preview.querySelector("[data-diagram]").setAttribute("transform", `translate(${90 - length * scale / 2} ${29 - height * scale / 2}) scale(${scale})`);
        const arrow = preview.querySelector("polygon");
        arrow.setAttribute("points", getGenePolygonCoordinates({ start: 0, end: length, strand: 1 }, { scaleX: (value) => value, shape }).join(" "));
        arrow.setAttribute("stroke", shape.stroke); arrow.setAttribute("stroke-width", shape.strokeWidth);
        const tick = 4, left = -8, right = length + 8, bottom = height + 8, shaft = Math.max(0, length - shape.tipLength);
        preview.querySelector('[data-guide="body"]').setAttribute("d", `M${left - tick} ${shape.tipHeight}h${tick * 2}M${left} ${shape.tipHeight}v${shape.bodyHeight}M${left - tick} ${shape.tipHeight + shape.bodyHeight}h${tick * 2}`);
        preview.querySelector('[data-guide="tip-height"]').setAttribute("d", `M${right - tick} 0h${tick * 2}M${right} 0v${shape.tipHeight}M${right - tick} ${shape.tipHeight}h${tick * 2}`);
        preview.querySelector('[data-guide="tip-length"]').setAttribute("d", `M${shaft} ${bottom - tick}v${tick * 2}M${shaft} ${bottom}h${length - shaft}M${length} ${bottom - tick}v${tick * 2}`);
      }
      const sectionFields = this.#popoverAdvanced ? fields.filter(({ advanced }) => !advanced) : fields;
      const minimumVisible = box.dataset.appearanceSection === "clusters-loci" && !box.querySelector("[data-minimum-genes]").closest("label").hidden;
      box.hidden = Boolean((this.#section && box.dataset.appearanceSection !== this.#section) || (this.#scopeSections && !this.#scopeSections.includes(box.dataset.appearanceSection))) || (this.#popoverAdvanced && category(box.dataset.appearanceSection) !== this.#popoverCategory) || (sectionFields.every(({ row }) => row.hidden) && !minimumVisible);
      if (!box.hidden) visible++;
      if (details) {
        details.hidden = Boolean(this.#popoverAdvanced) || !fields.some(({ advanced, row }) => advanced && !row.hidden);
        details.open = Boolean(this.#filter) || this.#expanded.has(details.dataset.appearanceSection);
      }
    }
    if (this.#popoverAdvanced) {
      for (const { key, button } of this.#popoverAdvanced.buttons) button.setAttribute("aria-pressed", String(key === this.#popoverCategory));
      for (const { group, fields, key } of this.#popoverAdvanced.groups) group.hidden = category(key) !== this.#popoverCategory || fields.every(({ row }) => row.hidden);
      this.#popoverAdvanced.details.hidden = this.#popoverAdvanced.groups.every(({ group }) => group.hidden);
    }
    const empty = this.shadowRoot.querySelector(".empty");
    empty.hidden = visible > 0; empty.textContent = `No appearance settings match “${this.#filter}”.`;
    this.#tree.hidden = !this.#hasTree || Boolean((this.#section && this.#section !== "tree") || (this.#scopeSections && !this.#scopeSections.includes("tree"))) || Boolean(this.#filter && !/tree|clade|colour|color|annotation|branch|cut|palette/.test(this.#filter));
  }
}

function defineAppearancePanel() {
  defineSearchField(); defineTreeAppearance(); defineViewSwitcher();
  if (!customElements.get("clinker-appearance-panel")) customElements.define("clinker-appearance-panel", ClinkerAppearancePanelElement);
}

export { defineAppearancePanel as d };
