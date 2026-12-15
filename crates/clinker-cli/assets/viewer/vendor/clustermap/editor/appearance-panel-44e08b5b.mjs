import { j as color, m as mountComponent, c as createTemplate, d as uiAppearanceStyles, l as lightControlStyles, h as defineSearchField, i as createActionRunner, u as upgradeProperty, a as applyEditorTheme, g as colourHex, e as editorThemeStyles } from './search-field-9dade32f.mjs';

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

function canRerootTree(tree) {
  return Boolean(tree && tree.distance?.kind !== "mergeHeight" &&
    (tree.rooting || tree.nodes.find((node) => node.uid === tree.root)?.children?.length > 1));
}

const [markup$1, css$1] = await Promise.all([
  "<fieldset hidden>\n  <legend>Clade colouring</legend>\n  <label><span>Colour clades</span><input type=\"checkbox\" data-enabled aria-label=\"Colour clades\"></label>\n  <div data-options hidden>\n    <label><span>Cut height</span><input type=\"number\" min=\"0\" step=\"any\" data-height aria-label=\"Cut height\"><button type=\"button\" data-auto title=\"Use automatic cut height (70%)\">Auto</button></label>\n    <input type=\"range\" min=\"0\" aria-label=\"Preview cut height\">\n    <label><span>Palette</span><select aria-label=\"Clade palette\"><option value=\"custom\" hidden>Custom</option><option value=\"muted\">Muted</option><option value=\"accessible\">Colorblind friendly</option></select></label>\n    <label><span>Show cut line</span><input type=\"checkbox\" data-line aria-label=\"Show cut line\"></label>\n  </div>\n</fieldset>\n<fieldset data-collapse hidden>\n  <legend>Collapse rows</legend>\n  <div data-collapse-options>\n    <label class=\"collapse-target\"><span>Collapse cut height</span><input type=\"range\" min=\"0\" data-collapse-slider aria-label=\"Collapse cut height slider\"></label>\n    <label><span>Exact cut height</span><input type=\"number\" min=\"0\" step=\"any\" data-collapse-height aria-label=\"Exact collapse cut height\"></label>\n    <label><span>Show cut line</span><input type=\"checkbox\" data-collapse-line aria-label=\"Show collapse cut line\"></label>\n  </div>\n  <div class=\"collapse-actions\"><small data-collapse-count></small>\n  <button type=\"button\" data-expand>Expand all</button></div>\n</fieldset>\n<button type=\"button\" data-reset title=\"Clear manual tree styles and labels; keep automatic clade colouring.\" disabled>Reset all manual styles</button>\n<button type=\"button\" data-reset-root hidden disabled>Reset rooting</button>\n<p role=\"status\" hidden></p>\n",
  ":host { display: block; min-width: 0; color: inherit; font: inherit; }\nfieldset { min-width: 0; margin: 0 0 10px; padding: 8px; border: 1px solid var(--cm-border,var(--_cm-border, #cbd3de)); border-radius: 6px; }\nlegend { padding: 0 4px; font-weight: 600; }\nlabel { display: flex; align-items: center; gap: 6px; margin: 6px 0; }\nlabel > span { flex: 1; min-width: 0; }\ninput[type=number] { width: 100px; min-width: 0; }\ninput[type=range] { width: 100%; }\n.collapse-target { display:block; }\n.collapse-target > span { display:block; margin-bottom:4px; }\nselect { width: 132px; min-width: 0; }\nbutton[aria-pressed=true] { font-weight: 600; }\np { color: var(--cm-danger,var(--_cm-danger, #b42318)); margin: 6px 0 0; }\n:host([data-plot-popover]) fieldset { margin:0 0 8px; padding:8px 0 0; border:0; border-top:1px solid var(--cm-border,var(--_cm-border, #e5e9ef)); border-radius:0; }\n:host([data-plot-popover]) legend { padding:0 6px 0 0; }\n\n.collapse-actions { display:flex; align-items:center; justify-content:space-between; gap:8px; margin-top:8px; }\n",
]);
const template$1 = createTemplate(markup$1);
const palettes = { muted: TREE_COLOURING_DEFAULTS.palette, accessible: ["#0072b2", "#e69f00", "#009e73", "#cc79a7", "#d55e00", "#56b4e9"] };
const HTMLElementBase$1 = globalThis.HTMLElement || class {};
const COLLAPSE_SLIDER_STEPS = 1000;
const COLLAPSE_PREVIEW_DELAY = 120;
const collapseStopsCache = new WeakMap();

function collapseHeightStops(tree) {
  if (!tree || tree.distance?.kind !== "mergeHeight") return { all: [0], positive: [] };
  const cached = collapseStopsCache.get(tree.nodes);
  if (cached) return cached;
  const metrics = treeMetrics(tree);
  if (!metrics.ultrametric) return { all: [0], positive: [] };
  const positive = [...new Set(metrics.canonical
    .filter((node) => node.children?.length)
    .map((node) => metrics.height - metrics.distances.get(node.uid))
    .filter((height) => Number.isFinite(height) && height > 0))].sort((a, b) => a - b);
  const stops = { all: [0, ...positive], positive, logMin: positive.length ? Math.log(positive[0]) : 0,
    logMax: positive.length ? Math.log(positive.at(-1)) : 0 };
  collapseStopsCache.set(tree.nodes, stops);
  return stops;
}

function collapseHeightAtPosition(stops, position) {
  if (position <= 0 || stops.positive.length === 0) return 0;
  const { positive, logMin, logMax } = stops;
  const target = Math.exp(logMin + (position - 1) / (COLLAPSE_SLIDER_STEPS - 1) * (logMax - logMin));
  let low = 0, high = positive.length - 1;
  while (low < high) {
    const middle = Math.floor((low + high) / 2);
    if (positive[middle] < target) low = middle + 1;
    else high = middle;
  }
  if (low > 0 && Math.abs(Math.log(positive[low - 1] / target)) <= Math.abs(Math.log(positive[low] / target))) low--;
  return positive[low];
}

function collapseSliderPosition(stops, height) {
  if (!(height > 0) || stops.positive.length === 0) return 0;
  const { logMin, logMax } = stops;
  const fraction = logMax === logMin ? 0 : Math.max(0, Math.min(1, (Math.log(height) - logMin) / (logMax - logMin)));
  return Math.round(1 + fraction * (COLLAPSE_SLIDER_STEPS - 1));
}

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
  #collapsePreviewApplied = false;
  #collapseLinePreviewApplied = false;
  #collapsePreviewTimer = null;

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
      if (!this.#collapsePreview) this.#collapseOriginalHeight = this.#collapseHeight;
      const stops = this.#state.collapseStops;
      this.#collapseHeight = collapseHeightAtPosition(stops, Number(collapseSlider.value));
      collapseHeight.value = formatCollapseHeight(this.#collapseHeight);
      this.#collapsePreview = true;
      if (this.#state.collapseLine) {
        if (!this.#emit("collapse-line-preview", this.#collapseHeight)) this.#cancelCollapsePreview();
        else this.#collapseLinePreviewApplied = true;
      }
      clearTimeout(this.#collapsePreviewTimer);
      this.#collapsePreviewTimer = setTimeout(() => {
        this.#collapsePreviewTimer = null;
        if (!this.#collapsePreview) return;
        if (!this.#emit("collapse-preview", this.#collapseHeight)) this.#cancelCollapsePreview();
        else { this.#collapsePreviewApplied = true; this.#collapseLinePreviewApplied = false; }
      }, COLLAPSE_PREVIEW_DELAY);
    };
    collapseSlider.onkeydown = (event) => { if (event.key === "Escape" && this.#collapsePreview) { this.#cancelCollapsePreview(); event.preventDefault(); } };
    collapseSlider.onpointercancel = () => this.#cancelCollapsePreview();
    root.querySelector("[data-collapse-line]").onchange = (event) => {
      if (!this.#emit("collapse-line", event.target.checked)) this.#sync();
    };
    const commitCollapse = (height) => {
      clearTimeout(this.#collapsePreviewTimer); this.#collapsePreviewTimer = null;
      const previous = this.#collapseHeight;
      this.#collapseHeight = height; this.#collapseOriginalHeight = height;
      this.#collapsePreview = false; this.#collapsePreviewApplied = false; this.#collapseLinePreviewApplied = false;
      if (!this.#emit("collapse-height", this.#collapseHeight)) this.#collapseHeight = this.#collapseOriginalHeight = previous;
      this.#sync();
    };
    collapseSlider.onchange = () => commitCollapse(this.#collapseHeight);
    collapseHeight.onchange = () => { if (collapseHeight.reportValidity()) commitCollapse(Number(collapseHeight.value)); };
    root.querySelector("[data-expand]").onclick = () => {
      clearTimeout(this.#collapsePreviewTimer); this.#collapsePreviewTimer = null;
      this.#collapsePreview = false; this.#collapsePreviewApplied = false; this.#collapseLinePreviewApplied = false;
      const previous = this.#collapseHeight; this.#collapseHeight = 0;
      this.#collapseOriginalHeight = 0;
      if (!this.#emit("collapse-height", null)) this.#collapseHeight = this.#collapseOriginalHeight = previous;
      this.#sync();
    };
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
    this.#state = { policy, height, compatible, visibleRows, collapseStops: collapseHeightStops(tree), collapseLine: tree.presentation?.collapseCut?.showLine !== false, canRoot: canRerootTree(tree), canResetRoot: Boolean(tree.rooting),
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
    clearTimeout(this.#collapsePreviewTimer); this.#collapsePreviewTimer = null;
    const applied = this.#collapsePreviewApplied;
    const lineApplied = this.#collapseLinePreviewApplied;
    this.#collapsePreview = false; this.#collapsePreviewApplied = false;
    this.#collapseLinePreviewApplied = false;
    if (applied) this.#emit("collapse-preview", null);
    else if (lineApplied) this.#emit("collapse-line-preview", null);
    else this.#collapseHeight = this.#collapseOriginalHeight;
    if (!applied && lineApplied) this.#collapseHeight = this.#collapseOriginalHeight;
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
    root.querySelector("[data-collapse]").hidden = false;
    root.querySelector("[data-collapse-options]").hidden = !compatible;
    const collapseHeight = root.querySelector("[data-collapse-height]"), collapseSlider = root.querySelector("[data-collapse-slider]");
    if (root.activeElement !== collapseHeight) collapseHeight.value = formatCollapseHeight(this.#collapseHeight);
    const stops = this.#state.collapseStops;
    Object.assign(collapseSlider, { min: "0", max: String(COLLAPSE_SLIDER_STEPS), step: "1", value: String(collapseSliderPosition(stops, this.#collapseHeight)), disabled: stops.all.length < 2 });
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
  ".cm-chart { background:var(--cm-background,var(--_cm-background)); }\n.cm-chart > :is(svg.clusterMap,canvas.clusterMapCanvas,canvas.clusterMapWebGpuOverlay) { z-index:1; background:transparent; color-scheme:light; }\n.cm-chart > .clusterMapFigureSurface { z-index:0; box-shadow:0 2px 12px rgba(0,0,0,.2); outline:1px solid var(--cm-border,var(--_cm-border)); }\n.cm-chart > .clusterMapFigureDimensions { z-index:2; color:var(--cm-muted,var(--_cm-muted)); font:var(--cm-font,var(--_cm-font)); line-height:20px; white-space:nowrap; }\n.cm-chart > canvas.clusterMapMinimap { color-scheme:light; }\n\n.cm-chart > :is(svg.clusterMap,canvas.clusterMapCanvas) { position:relative; }\n.cm-chart > :is(canvas.clusterMapCanvas,canvas.clusterMapWebGpuOverlay) { display:block; width:100%; height:100%; }\n.cm-chart > canvas.clusterMapCanvas { outline:none; cursor:grab; }\n.cm-chart > canvas.clusterMapWebGpuOverlay { position:absolute; inset:0; pointer-events:none; }\n.cm-chart > canvas.clusterMapCollapseLine { position:absolute; z-index:2; pointer-events:none; }\n.cm-chart > canvas.clusterMapMinimap { position:absolute; z-index:2; display:block; box-sizing:border-box; background:white; box-shadow:0 1px 4px rgba(0,0,0,.25); cursor:grab; touch-action:none; }\n.cm-chart > :is(.clusterMapFigureSurface,.clusterMapFigureDimensions) { position:absolute; left:0; top:0; pointer-events:none; }\n.cm-chart > .clusterMapFigureSurface { transform-origin:0 0; }\n.cm-chart > .clusterMapFigureSurface--frameless { outline:none; box-shadow:none; }\n.cm-chart > input.colourPicker { position:absolute; opacity:0; }\n.cm-chart > div.tooltip { position:absolute; pointer-events:none; z-index:4; --_cm-control-height:26px; --_cm-control-padding:3px 7px; --_cm-control-radius:4px; }\n.cm-chart .tooltip-contents { display:flex; flex-direction:column; gap:6px; width:260px; max-width:calc(100vw - 40px); }\n.cm-chart .tooltip-contents :is(input:not([type=color]),select) { box-sizing:border-box; width:100%; }\n/* Compact, explicit labels keep tree actions understandable without a legend. */\n.cm-chart > .cm-tree-node-actions { position:absolute; z-index:5; display:flex; gap:1px; padding:2px; border:1px solid #cbd2d9; border-radius:4px; background:#fff; box-shadow:0 1px 3px #0002; }\n.cm-chart > .cm-tree-node-actions[hidden] { display:none; }\n.cm-tree-node-actions button { min-height:26px; padding:2px 8px; cursor:pointer; font:500 12px/1 system-ui,sans-serif; color:#344250; background:transparent; border:0; border-radius:3px; white-space:nowrap; }\n.cm-tree-node-actions button + button { border-left:1px solid #e4e8ed; border-radius:0 3px 3px 0; }\n.cm-tree-node-actions button:hover, .cm-tree-node-actions button:focus-visible { background:#edf3f8; outline:1px solid #8aaccd; }\n.cm-chart > .cm-plot-settings-toolbar { position:absolute; z-index:3; inset:0; pointer-events:none; }\n.cm-chart > .cm-plot-settings-toolbar[hidden] { display:none; }\n.cm-plot-settings-toolbar button { position:absolute; min-height:26px; padding:3px 9px; border:1px solid var(--cm-border,var(--_cm-border,#cbd3de)); border-radius:4px; background:var(--cm-surface,var(--_cm-surface,#fff)); box-shadow:0 1px 4px #0002; color:var(--cm-foreground,var(--_cm-foreground,#273444)); font:500 12px system-ui,sans-serif; cursor:pointer; opacity:0; pointer-events:none; }\n.cm-plot-settings-toolbar button[data-revealed], .cm-plot-settings-toolbar button:focus-visible { opacity:1; pointer-events:auto; }\n.cm-plot-settings-toolbar button[hidden] { display:none; }\n.cm-plot-settings-toolbar button:hover, .cm-plot-settings-toolbar button:focus-visible { background:var(--cm-hover,var(--_cm-hover,#e3ecf8)); outline:1px solid var(--cm-focus-ring,var(--_cm-focus-ring,#1677ff)); }\n.cm-chart > .cm-organization-controls { position:absolute; inset:0; z-index:3; pointer-events:none; }\n.cm-organization-controls button { position:absolute; width:20px; height:20px; padding:0; border:1px solid var(--cm-border,var(--_cm-border,#cbd3de)); border-radius:4px; background:var(--cm-surface,var(--_cm-surface,#fff)); color:var(--cm-foreground,var(--_cm-foreground,#273444)); font:14px/1 system-ui,sans-serif; cursor:pointer; pointer-events:auto; }\n.cm-organization-controls button:hover, .cm-organization-controls button:focus-visible { background:var(--cm-hover,var(--_cm-hover,#e3ecf8)); outline:2px solid var(--cm-focus-ring,var(--_cm-focus-ring,#1677ff)); }\n";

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
    legend: { ...config.legend, symbolBorderColour: config.legend?.symbolBorderColour ?? theme.outline },
    scaleBar: { ...config.scaleBar, colour: config.scaleBar?.colour ?? theme.foreground },
  };
}

const [markup, css] = await Promise.all([
  "<div class=\"toolbar\" part=\"toolbar\"><clinker-search-field data-appearance-filter label=\"Find an appearance setting\" placeholder=\"Find a setting\"></clinker-search-field></div>\n<div class=\"settings\" part=\"settings\">\n  <fieldset data-appearance-section=\"plot\">\n    <legend>Plot</legend>\n    <label><span>Show figure frame</span><input type=\"checkbox\" data-config=\"plot.showFigureFrame\" aria-label=\"Show figure border and dimensions\"></label>\n    <label><span>Figure background</span><input type=\"color\" data-config=\"plot.background\" aria-label=\"Figure background\"></label>\n    <label><span>Enable annotation panels</span><input type=\"checkbox\" data-config=\"annotations.enabled\" aria-label=\"Enable annotation panels\"></label>\n  </fieldset>\n  <fieldset data-appearance-section=\"legend\">\n    <legend>Legend</legend>\n    <label><span>Show legend</span><input type=\"checkbox\" data-config=\"legend.show\" aria-label=\"Show legend\"></label>\n    <label><span>Symbol</span><select data-config=\"legend.symbol\" aria-label=\"Legend symbol\"><option value=\"circle\">Circle</option><option value=\"square\">Square</option><option value=\"arrow\">Gene arrow</option></select></label>\n    <label><span>Position</span><select data-config=\"legend.position\" aria-label=\"Position\"><option value=\"right\">right</option><option value=\"bottom\">bottom</option></select></label>\n    <label><span>Columns</span><input type=\"number\" step=\"any\" data-config=\"legend.columns\" aria-label=\"Columns\"></label>\n    <details data-appearance-section=\"legend\">\n      <summary>Advanced</summary>\n      <label><span>Symbol scale</span><input type=\"number\" min=\"0\" step=\"any\" data-config=\"legend.symbolScale\" aria-label=\"Legend symbol scale\"></label>\n      <label><span>Symbol border width</span><input type=\"number\" min=\"0\" step=\"any\" data-config=\"legend.symbolBorderWidth\" aria-label=\"Legend symbol border width\"></label>\n      <label><span>Symbol border colour</span><input type=\"color\" data-config=\"legend.symbolBorderColour\" aria-label=\"Legend symbol border colour\"></label>\n      <label><span>Column width</span><input type=\"number\" step=\"any\" data-config=\"legend.columnWidth\" aria-label=\"Column width\"></label>\n      <label><span>Entry height</span><input type=\"number\" step=\"any\" data-config=\"legend.entryHeight\" aria-label=\"Entry height\"></label>\n      <label><span>Font size</span><input type=\"number\" step=\"any\" data-config=\"legend.fontSize\" aria-label=\"Font size\"></label>\n      <label><span>Subtitle size</span><input type=\"number\" step=\"any\" data-config=\"legend.subtitleFontSize\" aria-label=\"Subtitle size\"></label>\n      <label><span>Left margin</span><input type=\"number\" step=\"any\" data-config=\"legend.marginLeft\" aria-label=\"Left margin\"></label>\n      <label><span>Top margin</span><input type=\"number\" step=\"any\" data-config=\"legend.marginTop\" aria-label=\"Top margin\"></label>\n    </details>\n  </fieldset>\n  <fieldset data-appearance-section=\"links\">\n    <legend>Links</legend>\n    <label><span>Show links</span><input type=\"checkbox\" data-config=\"link.show\" aria-label=\"Show links\"></label>\n    <label><span>Draw as lines</span><input type=\"checkbox\" data-config=\"link.asLine\" aria-label=\"Draw as lines\"></label>\n    <label><span>Best match only</span><input type=\"checkbox\" data-config=\"link.bestOnly\" aria-label=\"Best match only\"></label>\n    <label><span>Minimum identity</span><input type=\"number\" step=\"any\" data-config=\"link.threshold\" aria-label=\"Minimum identity\" aria-describedby=\"link-threshold-help\"><small id=\"link-threshold-help\" class=\"setting-help\" role=\"tooltip\">Hide links below this identity.</small></label>\n    <details data-appearance-section=\"links\">\n      <summary>Advanced</summary>\n      <label><span>Straight links</span><input type=\"checkbox\" data-config=\"link.straight\" aria-label=\"Straight links\"></label>\n      <label><span>Use group colour</span><input type=\"checkbox\" data-config=\"link.groupColour\" aria-label=\"Use group colour\"></label>\n      <label><span>Stroke width</span><input type=\"number\" step=\"any\" data-config=\"link.strokeWidth\" aria-label=\"Stroke width\"></label>\n    </details>\n  </fieldset>\n  <fieldset data-appearance-section=\"link-labels\">\n    <legend>Link labels</legend>\n    <label><span>Show link labels</span><input type=\"checkbox\" data-config=\"link.label.show\" aria-label=\"Show link labels\"></label>\n    <details data-appearance-section=\"link-labels\">\n      <summary>Advanced</summary>\n      <label><span>Label background</span><input type=\"checkbox\" data-config=\"link.label.background\" aria-label=\"Label background\"></label>\n      <label><span>Font size</span><input type=\"number\" step=\"any\" data-config=\"link.label.fontSize\" aria-label=\"Font size\"></label>\n      <label><span>Position</span><input type=\"number\" step=\"any\" data-config=\"link.label.position\" aria-label=\"Position\"></label>\n    </details>\n  </fieldset>\n  <fieldset data-appearance-section=\"tree\">\n    <legend>Tree</legend>\n    <label><span>Show tree</span><input type=\"checkbox\" data-config=\"tree.show\" aria-label=\"Show tree\"></label>\n    <label><span>Show tree nodes</span><input type=\"checkbox\" data-config=\"tree.node.show\" aria-label=\"Show tree nodes\"></label>\n    <label><span>Show root stem</span><input type=\"checkbox\" data-config=\"tree.rootStem.show\" aria-label=\"Show root stem\"></label>\n    <label><span>Tree width</span><input type=\"number\" step=\"any\" data-config=\"tree.width\" aria-label=\"Tree width\"></label>\n    <label><span>Use branch lengths</span><input type=\"checkbox\" data-config=\"tree.useBranchLengths\" aria-label=\"Use branch lengths\"></label>\n    <label><span>Branch stroke width</span><input type=\"number\" step=\"any\" data-config=\"tree.branch.width\" aria-label=\"Branch stroke width\"></label>\n    <label><span>Branch colour</span><input type=\"color\" data-config=\"tree.branch.colour\" aria-label=\"Branch colour\"></label>\n    <label><span>Show support values</span><input type=\"checkbox\" data-config=\"tree.support.show\" aria-label=\"Show support values\"></label>\n    <label><span>Show tree scale bar</span><input type=\"checkbox\" data-config=\"tree.scaleBar.show\" aria-label=\"Show tree scale bar\"></label>\n    <label><span>Show dashed leaf guides</span><input type=\"checkbox\" data-config=\"tree.leafGuide.show\" aria-label=\"Show dashed leaf guides\"></label>\n    <details data-appearance-section=\"tree\">\n      <summary>Advanced</summary>\n      <label><span>Support font size</span><input type=\"number\" step=\"any\" data-config=\"tree.support.fontSize\" aria-label=\"Support font size\"></label>\n      <label><span>Support precision</span><input type=\"number\" step=\"any\" data-config=\"tree.support.precision\" aria-label=\"Support precision\"></label>\n      <label><span>Leaf guide colour</span><input type=\"color\" data-config=\"tree.leafGuide.colour\" aria-label=\"Leaf guide colour\"></label>\n      <label><span>Leaf guide width</span><input type=\"number\" step=\"any\" data-config=\"tree.leafGuide.width\" aria-label=\"Leaf guide width\"></label>\n      <label><span>Leaf guide dash pattern</span><input type=\"text\" data-config=\"tree.leafGuide.dash\" aria-label=\"Leaf guide dash pattern\"></label>\n    </details>\n  </fieldset>\n  <fieldset data-appearance-section=\"clusters-loci\">\n    <legend>Clusters &amp; loci</legend>\n    <label><span>Minimum genes</span><input type=\"number\" min=\"0\" step=\"1\" data-minimum-genes aria-label=\"Minimum genes\"></label>\n    <label><span>Show represented-row count bar</span><input type=\"checkbox\" data-config=\"annotations.rowCountBar\" aria-label=\"Show represented-row count bar\"></label>\n    <small data-row-visibility></small>\n    <label><span>Align cluster labels</span><input type=\"checkbox\" data-config=\"cluster.alignLabels\" aria-label=\"Align cluster labels\"></label>\n    <label><span>Label alignment</span><select data-config=\"cluster.labelAlignment\" aria-label=\"Label alignment\"><option value=\"right\">Right</option><option value=\"left\">Left</option></select></label>\n    <label><span>Hide locus labels</span><input type=\"checkbox\" data-config=\"cluster.hideLocusLabels\" aria-label=\"Hide locus labels\"></label>\n    <label><span>Hide locus coordinates</span><input type=\"checkbox\" data-config=\"cluster.hideLocusCoordinates\" aria-label=\"Hide locus coordinates\"></label>\n    <label><span>Show trim indicators</span><input type=\"checkbox\" data-config=\"locus.trimIndicators.show\" aria-label=\"Show trim indicators\"></label>\n    <label><span>Cluster spacing</span><input type=\"number\" step=\"any\" data-config=\"cluster.spacing\" aria-label=\"Cluster spacing\"></label>\n    <label><span>Locus spacing</span><input type=\"number\" step=\"any\" data-config=\"locus.spacing\" aria-label=\"Locus spacing\"></label>\n    <details data-appearance-section=\"clusters-loci\">\n      <summary>Advanced</summary>\n      <label><span>Cluster name size</span><input type=\"number\" step=\"any\" data-config=\"cluster.nameFontSize\" aria-label=\"Cluster name size\"></label>\n      <label><span>Locus label size</span><input type=\"number\" step=\"any\" data-config=\"cluster.lociFontSize\" aria-label=\"Locus label size\"></label>\n      <label><span>Trim indicator size</span><input type=\"number\" step=\"any\" data-config=\"locus.trimIndicators.fontSize\" aria-label=\"Trim indicator size\"></label>\n      <label><span>Trim indicator weight</span><input type=\"number\" step=\"any\" data-config=\"locus.trimIndicators.fontWeight\" aria-label=\"Trim indicator weight\"></label>\n      <label><span>Trim indicator border</span><input type=\"number\" step=\"any\" data-config=\"locus.trimIndicators.borderWidth\" aria-label=\"Trim indicator border\"></label>\n      <label><span>Trim indicator border opacity</span><input type=\"number\" step=\"any\" data-config=\"locus.trimIndicators.borderOpacity\" aria-label=\"Trim indicator border opacity\"></label>\n      <label><span>Track colour</span><input type=\"color\" data-config=\"locus.trackBar.colour\" aria-label=\"Track colour\"></label>\n      <label><span>Track stroke</span><input type=\"number\" step=\"any\" data-config=\"locus.trackBar.stroke\" aria-label=\"Track stroke\"></label>\n    </details>\n  </fieldset>\n  <fieldset data-appearance-section=\"genes\">\n    <legend>Genes</legend>\n    <label><span>Show gene labels</span><input type=\"checkbox\" data-config=\"gene.label.show\" aria-label=\"Show gene labels\"></label>\n    <label><span>Label field</span><select data-config=\"gene.label.name\" aria-label=\"Label field\"><option value=\"uid\">uid</option><option value=\"name\">name</option><option value=\"label\">label</option></select></label>\n    <label><span>Label position</span><select data-config=\"gene.label.position\" aria-label=\"Label position\"><option value=\"top\">top</option><option value=\"middle\">middle</option><option value=\"bottom\">bottom</option></select></label>\n    <details data-appearance-section=\"genes\">\n      <summary>Advanced</summary>\n      <label><span>Label anchor</span><select data-config=\"gene.label.anchor\" aria-label=\"Label anchor\"><option value=\"start\">start</option><option value=\"middle\">middle</option><option value=\"end\">end</option></select></label>\n      <label><span>Label size</span><input type=\"number\" step=\"any\" data-config=\"gene.label.fontSize\" aria-label=\"Label size\"></label>\n      <label><span>Label rotation</span><input type=\"number\" step=\"any\" data-config=\"gene.label.rotation\" aria-label=\"Label rotation\"></label>\n      <label><span>Label spacing</span><input type=\"number\" step=\"any\" data-config=\"gene.label.spacing\" aria-label=\"Label spacing\"></label>\n      <label><span>Label start</span><input type=\"number\" step=\"any\" data-config=\"gene.label.start\" aria-label=\"Label start\"></label>\n      <label><span>Body height</span><input type=\"number\" step=\"any\" data-config=\"gene.shape.bodyHeight\" aria-label=\"Body height\"></label>\n      <label><span>Tip height</span><input type=\"number\" step=\"any\" data-config=\"gene.shape.tipHeight\" aria-label=\"Tip height\"></label>\n      <label><span>Tip length</span><input type=\"number\" step=\"any\" data-config=\"gene.shape.tipLength\" aria-label=\"Tip length\"></label>\n      <label><span>Stroke colour</span><input type=\"color\" data-config=\"gene.shape.stroke\" aria-label=\"Stroke colour\"></label>\n      <label><span>Stroke width</span><input type=\"number\" step=\"any\" data-config=\"gene.shape.strokeWidth\" aria-label=\"Stroke width\"></label>\n    </details>\n  </fieldset>\n  <fieldset data-appearance-section=\"scale-bars\">\n    <legend>Scale bars</legend>\n    <label><span>Show scale bar</span><input type=\"checkbox\" data-config=\"scaleBar.show\" aria-label=\"Show scale bar\"></label>\n    <label><span>Base pairs</span><input type=\"number\" step=\"any\" data-config=\"scaleBar.basePair\" aria-label=\"Base pairs\"></label>\n    <label><span>Show identity bar</span><input type=\"checkbox\" data-config=\"colourBar.show\" aria-label=\"Show identity bar\"></label>\n    <label><span>Minimum colour</span><input type=\"color\" data-config=\"colourBar.minColour\" aria-label=\"Minimum colour\"></label>\n    <label><span>Maximum colour</span><input type=\"color\" data-config=\"colourBar.maxColour\" aria-label=\"Maximum colour\"></label>\n    <label><span>Minimum source</span><select data-config=\"colourBar.domain.minMode\" aria-label=\"Minimum source\"><option value=\"fixed\">Custom value</option><option value=\"data\">Lowest identity in data</option></select></label>\n    <label><span>Minimum identity</span><input type=\"number\" step=\"any\" data-config=\"colourBar.domain.min\" aria-label=\"Minimum identity\" aria-describedby=\"colour-min-help\"><small id=\"colour-min-help\" class=\"setting-help\" role=\"tooltip\">Set the low end of the colour scale; links are not filtered.</small></label>\n    <label><span>Maximum source</span><select data-config=\"colourBar.domain.maxMode\" aria-label=\"Maximum source\"><option value=\"fixed\">Custom value</option><option value=\"data\">Highest identity in data</option></select></label>\n    <label><span>Maximum identity</span><input type=\"number\" step=\"any\" data-config=\"colourBar.domain.max\" aria-label=\"Maximum identity\" aria-describedby=\"colour-max-help\"><small id=\"colour-max-help\" class=\"setting-help\" role=\"tooltip\">Set the high end of the colour scale; links are not filtered.</small></label>\n    <details data-appearance-section=\"scale-bars\">\n      <summary>Advanced</summary>\n      <label><span>Height</span><input type=\"number\" step=\"any\" data-config=\"scaleBar.height\" aria-label=\"Height\"></label>\n      <label><span>Font size</span><input type=\"number\" step=\"any\" data-config=\"scaleBar.fontSize\" aria-label=\"Font size\"></label>\n      <label><span>Stroke</span><input type=\"number\" step=\"any\" data-config=\"scaleBar.stroke\" aria-label=\"Stroke\"></label>\n      <label><span>Colour</span><input type=\"color\" data-config=\"scaleBar.colour\" aria-label=\"Colour\"></label>\n      <label><span>Scale margin</span><input type=\"number\" step=\"any\" data-config=\"scaleBar.marginTop\" aria-label=\"Scale margin\"></label>\n      <label><span>Identity width</span><input type=\"number\" step=\"any\" data-config=\"colourBar.width\" aria-label=\"Identity width\"></label>\n      <label><span>Identity height</span><input type=\"number\" step=\"any\" data-config=\"colourBar.height\" aria-label=\"Identity height\"></label>\n      <label><span>Identity font size</span><input type=\"number\" step=\"any\" data-config=\"colourBar.fontSize\" aria-label=\"Identity font size\"></label>\n      <label><span>Identity margin</span><input type=\"number\" step=\"any\" data-config=\"colourBar.marginTop\" aria-label=\"Identity margin\"></label>\n    </details>\n  </fieldset>\n  <fieldset data-appearance-section=\"plot-navigation\">\n    <legend>Plot &amp; navigation</legend>\n    <label><span>Renderer</span><select data-config=\"plot.renderer\" aria-label=\"Renderer\"><option value=\"svg\">svg</option><option value=\"canvas\">canvas</option><option value=\"webgpu\">webgpu</option></select></label>\n    <label><span>Show minimap</span><input type=\"checkbox\" data-config=\"plot.minimap.show\" aria-label=\"Show minimap\"></label>\n    <label><span>Minimum zoom</span><input type=\"number\" step=\"any\" data-config=\"plot.minZoom\" aria-label=\"Minimum zoom\"></label>\n    <label><span>Maximum zoom</span><input type=\"number\" step=\"any\" data-config=\"plot.maxZoom\" aria-label=\"Maximum zoom\"></label>\n    <details data-appearance-section=\"plot-navigation\">\n      <summary>Advanced</summary>\n      <label><span>Transition (ms)</span><input type=\"number\" step=\"any\" data-config=\"plot.transitionDuration\" aria-label=\"Transition (ms)\"></label>\n      <label><span>Scale factor</span><input type=\"number\" step=\"any\" data-config=\"plot.scaleFactor\" aria-label=\"Scale factor\"></label>\n      <label><span>Scale genes</span><input type=\"checkbox\" data-config=\"plot.scaleGenes\" aria-label=\"Scale genes\"></label>\n      <label><span>Font family</span><input type=\"text\" data-config=\"plot.fontFamily\" aria-label=\"Font family\"></label>\n      <label><span>Minimap links</span><input type=\"checkbox\" data-config=\"plot.minimap.showLinks\" aria-label=\"Minimap links\"></label>\n      <label><span>Minimap width</span><input type=\"number\" step=\"any\" data-config=\"plot.minimap.width\" aria-label=\"Minimap width\"></label>\n      <label><span>Minimap height</span><input type=\"number\" step=\"any\" data-config=\"plot.minimap.height\" aria-label=\"Minimap height\"></label>\n      <label><span>Minimap margin</span><input type=\"number\" step=\"any\" data-config=\"plot.minimap.margin\" aria-label=\"Minimap margin\"></label>\n    </details>\n  </fieldset>\n  <p class=\"empty\" hidden></p>\n  <clinker-tree-appearance hidden></clinker-tree-appearance>\n  <p class=\"error\" role=\"alert\" hidden></p>\n</div>\n",
  ":host { display: flex; flex: 1; flex-direction: column; min-width: 0; min-height: 0; gap: 8px; }\n.toolbar { display: flex; flex-shrink: 0; }\n.settings { display: grid; grid-template-columns: repeat(auto-fit, minmax(min(100%, 210px), 1fr)); gap: 10px 20px; align-content: start; overflow: auto; padding: 4px 0; min-height: 0; }\nfieldset { min-width: 0; margin: 0; padding: 8px; border: 1px solid var(--cm-border,var(--_cm-border, #cbd3de)); border-radius: 6px; }\n.cm-appearance-highlight { animation: cm-appearance-highlight 1.8s ease-out; }\n.cm-appearance-match { background: var(--cm-hover,var(--_cm-hover,#e7f0ff)); border-radius: 3px; }\n@keyframes cm-appearance-highlight { 0%, 35% { box-shadow: 0 0 0 2px var(--cm-focus-ring,#85b7ff); } 100% { box-shadow: none; } }\n@media (prefers-reduced-motion: reduce) { .cm-appearance-highlight { animation-duration: .01ms; } }\nlegend { padding: 0 4px; font-weight: 600; }\nlabel { display: flex; align-items: center; gap: 6px; margin: 6px 0; }\nlabel > span { min-width: 0; flex: 1; }\nlabel:has(.setting-help) { position:relative; }\n.setting-help { display:none; position:absolute; z-index:5; right:0; bottom:calc(100% + 4px); width:max-content; max-width:min(260px, 100%); box-sizing:border-box; padding:6px 8px; border:1px solid var(--cm-border,var(--_cm-border,#cbd3de)); border-radius:4px; background:var(--cm-surface,var(--_cm-surface,#fff)); color:var(--cm-foreground,var(--_cm-foreground,#273444)); box-shadow:0 2px 8px #0003; font-size:11px; line-height:1.35; pointer-events:none; }\nlabel:hover .setting-help, label:focus-within .setting-help { display: block; }\nselect, input:not([type=checkbox]):not([type=color]) { width: 88px; min-width: 0; }\ndetails { margin-top: 8px; border-top: 1px solid var(--cm-border,var(--_cm-border, #e5e9ef)); }\n.empty { grid-column: 1 / -1; padding: 16px; color: var(--cm-muted,var(--_cm-muted, #667386)); text-align: center; }\n.error { grid-column: 1 / -1; color: var(--cm-danger,var(--_cm-danger, #b42318)); margin: 0; }\n/* In a floating menu the dialog already supplies the section heading. */\n:host([data-plot-popover]) .settings { display:block; overflow:visible; padding:0; }\n:host([data-plot-popover]) fieldset { border:0; border-radius:0; padding:0; }\n:host([data-plot-popover]:not([data-multi-section])) fieldset > legend { position:absolute; width:1px; height:1px; padding:0; overflow:hidden; clip-path:inset(50%); white-space:nowrap; }\n:host([data-plot-popover]) label { margin:5px 0; }\n:host([data-plot-popover]) select { width:132px; max-width:55%; }\n:host([data-plot-popover]) input:not([type=checkbox]):not([type=color]) { width:88px; max-width:55%; }\n:host([data-plot-popover]) clinker-tree-appearance { margin-top:8px; }\n\n:host([data-plot-popover][data-multi-section]) fieldset { margin:0 0 10px; padding:6px 0 0; border-top:1px solid var(--cm-border,var(--_cm-border,#e5e9ef)); }\n:host([data-plot-popover][data-multi-section]) fieldset > legend { padding:0 6px 0 0; }\n\n:host([data-plot-popover]) .cm-popover-advanced-group { margin:8px 0; }\n:host([data-plot-popover]) .cm-popover-advanced-group > strong { display:block; color:var(--cm-muted,var(--_cm-muted,#687586)); font-size:11px; }\n\n.cm-popover-categories { display:flex; flex-wrap:wrap; gap:4px; margin:0 0 12px; }\n.cm-popover-categories button { padding:5px 8px; border:1px solid transparent; border-radius:5px; background:transparent; color:inherit; cursor:pointer; }\n.cm-popover-categories button[aria-pressed=\"true\"] { background:var(--cm-hover,var(--_cm-hover,#e7f0ff)); border-color:var(--cm-border,var(--_cm-border,#cbd3de)); font-weight:600; }\n.cm-popover-categories button:focus-visible { outline:2px solid var(--cm-focus-ring,#85b7ff); outline-offset:2px; }\n",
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
    this.#tree.addEventListener("collapse-preview", (event) => { if (!runTreeEdit(() => this.#chart.previewCollapseTree(event.detail))) event.preventDefault(); });
    this.#tree.addEventListener("collapse-line-preview", (event) => { if (!runPreview(() => this.#chart.previewCollapseTreeLine(event.detail))) event.preventDefault(); });
    this.#tree.addEventListener("collapse-line", (event) => { if (!runTreeEdit(() => this.#chart.patch([{ type: "tree.presentation.update", scope: "tree", changes: { collapseCut: { showLine: event.detail } } }]))) event.preventDefault(); });
    this.#tree.addEventListener("collapse-height", (event) => { if (!runTreeEdit(() => this.#chart.collapseTree(event.detail))) event.preventDefault(); });
    this.#tree.addEventListener("reset-styles", (event) => { if (!runTreeEdit(() => this.#chart.patch([{ type: "tree.presentation.reset", scope: "manual" }]))) event.preventDefault(); });
    this.#tree.addEventListener("reset-rooting", (event) => { if (!runTreeEdit(() => this.#chart.patch([{ type: "tree.reroot.reset" }]))) event.preventDefault(); });
    this.#sections = [...root.querySelectorAll("fieldset")].map((box) => ({ box, key: box.dataset.appearanceSection, details: box.querySelector("details"),
      fields: [...box.querySelectorAll("[data-config]")].map((control) => ({ control, row: control.closest("label"), advanced: Boolean(control.closest("details")),
        search: `${box.querySelector("legend").textContent} ${control.getAttribute("aria-label")} ${control.dataset.config}`.toLowerCase() })) }));
    const search = root.querySelector("clinker-search-field");
    search.addEventListener("input", () => { this.#filter = search.value.trim().toLowerCase(); this.#sync(); });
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
      const value = input.type === "checkbox" ? input.checked : input.type === "number" ? Number(input.value) : input.value;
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
    details.className = "cm-popover-advanced"; summary.textContent = "Advanced"; details.append(summary);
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
        if (key === "plot-navigation" && ["plot.scaleFactor", "plot.scaleGenes"].includes(field.control.dataset.config)) {
          section.box.insertBefore(field.row, section.details); field.advanced = false;
        } else if (field.advanced || key === "plot-navigation") {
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
      else if (["config.change", "data.replace", "state.replace", "tree.replace", "tree.preview"].includes(change.type) ||
          (change.type === "data.apply" && change.operations?.some((op) => op.type.startsWith("tree.")))) this.#render();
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
    const tree = this.#chart.data()?.tree;
    this.#hasTree = Boolean(tree); this.#tree.state = { tree, config: this.#config.tree, visibleRows: this.#chart.visibleData()?.clusters.length };
    this.#sync();
  }

  #syncField(control, force = false) {
    const path = control.dataset.config, value = path.split(".").reduce((current, key) => current?.[key], this.#config);
    if (control.type === "checkbox") control.checked = Boolean(value);
    else if (force || control !== this.shadowRoot.activeElement) control.value = control.type === "color" ? colourHex(value) : value ?? "";
    const bound = path === "colourBar.domain.min" ? "min" : path === "colourBar.domain.max" ? "max" : null;
    control.disabled = Boolean(bound && this.#config?.colourBar?.domain?.[`${bound}Mode`] === "data");
  }

  #sync() {
    let visible = 0;
    const category = (key) => key === "plot" || key === "plot-navigation" ? "general" : key;
    for (const { box, details, fields } of this.#sections) {
      for (const { control, row, search } of fields) {
        this.#syncField(control); row.hidden = Boolean((this.#scopePrefix && !control.dataset.config.startsWith(this.#scopePrefix)) || (this.#scopePaths && !this.#scopePaths.some((path) => control.dataset.config === path || (path.endsWith(".") && control.dataset.config.startsWith(path)))) || (this.#filter && !search.includes(this.#filter)));
        row.classList.toggle("cm-appearance-match", Boolean(this.#filter && !row.hidden));
      }
      const sectionFields = this.#popoverAdvanced ? fields.filter(({ advanced }) => !advanced) : fields;
      box.hidden = Boolean((this.#section && box.dataset.appearanceSection !== this.#section) || (this.#scopeSections && !this.#scopeSections.includes(box.dataset.appearanceSection))) || (this.#popoverAdvanced && category(box.dataset.appearanceSection) !== this.#popoverCategory) || sectionFields.every(({ row }) => row.hidden);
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
  defineSearchField(); defineTreeAppearance();
  if (!customElements.get("clinker-appearance-panel")) customElements.define("clinker-appearance-panel", ClinkerAppearancePanelElement);
}

export { defineAppearancePanel as d };
