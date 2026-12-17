// Shared by shadow components and light DOM popovers. Keep defaults easy to override.
const controlStyles = `
:host([hidden]), :where(.cm-ui)[hidden], :where(:host,.cm-ui) [hidden] { display:none!important; }
:where(:host,.cm-ui) :where(form) { margin:0; }
:where(:host,.cm-ui) :where(.cm-button,.cm-field,.cm-disclosure) { box-sizing:border-box; font:inherit; color:inherit; }
:where(:host,.cm-ui) :where(.cm-disclosure) { padding:8px 0 2px; font-weight:600; cursor:pointer; }
:where(:host,.cm-ui) :where(.cm-button,.cm-field:not([type=color]):not([type=checkbox]):not([type=range])) {
  min-height:var(--cm-control-height,var(--_cm-control-height,30px));
  padding:var(--cm-control-padding,var(--_cm-control-padding,4px 8px));
  border:1px solid var(--cm-border,var(--_cm-border,#cbd3de));
  border-radius:var(--cm-control-radius,var(--_cm-control-radius,6px));
  background:var(--cm-surface,var(--_cm-surface,#fff));
}
:where(:host,.cm-ui) :where(.cm-field[type=color]) { width:30px; height:22px; padding:0; border:0; background:transparent; cursor:pointer; }
:where(:host,.cm-ui) :where(.cm-button,.cm-disclosure,.cm-field[type=checkbox]) { cursor:pointer; }
:where(:host,.cm-ui) :where(.cm-field)::placeholder { color:var(--cm-muted,var(--_cm-muted,#687586)); }
:where(:host,.cm-ui) :where(.cm-button:hover:not(:disabled)) { border-color:var(--cm-accent,var(--_cm-accent,#78a9ed)); background:var(--cm-hover,var(--_cm-hover,#f4f8ff)); }
:where(:host,.cm-ui) :where(.cm-disclosure:hover) { color:var(--cm-accent,var(--_cm-accent,#1677ff)); }
:where(:host,.cm-ui) :where(.cm-button:disabled) { color:var(--cm-muted,var(--_cm-muted,#8993a1)); opacity:.45; cursor:default; }
:where(:host,.cm-ui) :where(.cm-field:disabled) { color:var(--cm-muted,var(--_cm-muted,#8993a1)); opacity:.6; cursor:default; }
:where(:host,.cm-ui) :where(:is(.cm-button,.cm-disclosure):focus-visible) { outline:2px solid var(--cm-focus-ring,var(--_cm-focus-ring,#1677ff)); outline-offset:2px; }
:where(:host,.cm-ui) :where(.cm-field:focus-visible) { outline:2px solid var(--cm-focus-ring,var(--_cm-focus-ring,#1677ff)); outline-offset:-2px; }
:where(:host,.cm-ui) :where(.cm-menu-item,clinker-action-menu > .cm-button) { border:0; border-radius:4px; background:transparent; text-align:left; }
:where(:host,.cm-ui) :where(:is(.cm-menu-item,clinker-action-menu > .cm-button):hover:not(:disabled)) { background:var(--cm-hover,var(--_cm-hover,#e3ecf8)); }
:where(:host,.cm-ui) :where(:is(.cm-menu-item,clinker-action-menu > .cm-button)[aria-pressed=true]) { background:var(--cm-selection,var(--_cm-selection,#d6e6fc)); }
.cm-popover { box-sizing:border-box; padding:8px; border:1px solid var(--cm-border,var(--_cm-border,#cbd3de)); border-radius:4px; background:var(--cm-surface,var(--_cm-surface,#fff)); box-shadow:0 2px 8px rgba(0,0,0,.2); color:var(--cm-foreground,var(--_cm-foreground,#273444)); }
`;

// Light DOM needs an owned class scope; shadow component variants stay easy to override.
const lightControlStyles = controlStyles.replaceAll(":where(:host,.cm-ui)", ".cm-ui");

// UI appearance is separate from figure colours and persisted chart settings.
const uiPalettes = {
  light: { background: "#ffffff", surface: "#ffffff", subtle: "#f3f6fa", hover: "#e3ecf8",
    foreground: "#20252c", muted: "#687586", border: "#cbd3de", accent: "#1677ff",
    "focus-ring": "#1677ff", selection: "#d6e6fc", danger: "#b42318" },
  dark: { background: "#171b22", surface: "#232a35", subtle: "#293241", hover: "#354660",
    foreground: "#e5eaf1", muted: "#a0adbd", border: "#465365", accent: "#85b7ff",
    "focus-ring": "#85b7ff", selection: "#3a5276", danger: "#ffaaa3" },
};

function validateUiAppearance(mode) {
  if (!["auto", "light", "dark"].includes(mode)) throw new TypeError("UI appearance must be auto, light or dark.");
  return mode;
}

/** Only private defaults are declared here: inherited public tokens always win. */
function uiAppearanceStyles(scope) {
  const attribute = (mode) => scope === ":host" ? `:host([appearance=${mode}])` : `${scope}[appearance=${mode}]`;
  return `
${scope} {
  ${Object.entries(uiPalettes.light).map(([key, light]) => `--_cm-${key}:light-dark(${light},${uiPalettes.dark[key]});`).join("\n  ")}
  --_cm-font:13px/1.4 system-ui,sans-serif;
  color-scheme:var(--_cm-ui-scheme,var(--_cm-chart-scheme,light dark));
  color:var(--cm-foreground,var(--_cm-foreground));
  font:var(--cm-font,var(--_cm-font));
}
${attribute("light")} { --_cm-ui-scheme:light; }
${attribute("dark")} { --_cm-ui-scheme:dark; }
${attribute("auto")} { --_cm-ui-scheme:light dark; }
`;
}

function applyUiAppearance(element, mode = "auto") {
  validateUiAppearance(mode);
  // Keep auto responsive through CSS, including disconnected standalone panels.
  element.style.setProperty("--_cm-chart-scheme", mode === "auto" ? "light dark" : mode);
}

function define(constructor, factory, prototype) {
  constructor.prototype = factory.prototype = prototype;
  prototype.constructor = constructor;
}

function extend(parent, definition) {
  var prototype = Object.create(parent.prototype);
  for (var key in definition) prototype[key] = definition[key];
  return prototype;
}

function Color() {}

var darker = 0.7;
var brighter = 1 / darker;

var reI = "\\s*([+-]?\\d+)\\s*",
    reN = "\\s*([+-]?(?:\\d*\\.)?\\d+(?:[eE][+-]?\\d+)?)\\s*",
    reP = "\\s*([+-]?(?:\\d*\\.)?\\d+(?:[eE][+-]?\\d+)?)%\\s*",
    reHex = /^#([0-9a-f]{3,8})$/,
    reRgbInteger = new RegExp(`^rgb\\(${reI},${reI},${reI}\\)$`),
    reRgbPercent = new RegExp(`^rgb\\(${reP},${reP},${reP}\\)$`),
    reRgbaInteger = new RegExp(`^rgba\\(${reI},${reI},${reI},${reN}\\)$`),
    reRgbaPercent = new RegExp(`^rgba\\(${reP},${reP},${reP},${reN}\\)$`),
    reHslPercent = new RegExp(`^hsl\\(${reN},${reP},${reP}\\)$`),
    reHslaPercent = new RegExp(`^hsla\\(${reN},${reP},${reP},${reN}\\)$`);

var named = {
  aliceblue: 0xf0f8ff,
  antiquewhite: 0xfaebd7,
  aqua: 0x00ffff,
  aquamarine: 0x7fffd4,
  azure: 0xf0ffff,
  beige: 0xf5f5dc,
  bisque: 0xffe4c4,
  black: 0x000000,
  blanchedalmond: 0xffebcd,
  blue: 0x0000ff,
  blueviolet: 0x8a2be2,
  brown: 0xa52a2a,
  burlywood: 0xdeb887,
  cadetblue: 0x5f9ea0,
  chartreuse: 0x7fff00,
  chocolate: 0xd2691e,
  coral: 0xff7f50,
  cornflowerblue: 0x6495ed,
  cornsilk: 0xfff8dc,
  crimson: 0xdc143c,
  cyan: 0x00ffff,
  darkblue: 0x00008b,
  darkcyan: 0x008b8b,
  darkgoldenrod: 0xb8860b,
  darkgray: 0xa9a9a9,
  darkgreen: 0x006400,
  darkgrey: 0xa9a9a9,
  darkkhaki: 0xbdb76b,
  darkmagenta: 0x8b008b,
  darkolivegreen: 0x556b2f,
  darkorange: 0xff8c00,
  darkorchid: 0x9932cc,
  darkred: 0x8b0000,
  darksalmon: 0xe9967a,
  darkseagreen: 0x8fbc8f,
  darkslateblue: 0x483d8b,
  darkslategray: 0x2f4f4f,
  darkslategrey: 0x2f4f4f,
  darkturquoise: 0x00ced1,
  darkviolet: 0x9400d3,
  deeppink: 0xff1493,
  deepskyblue: 0x00bfff,
  dimgray: 0x696969,
  dimgrey: 0x696969,
  dodgerblue: 0x1e90ff,
  firebrick: 0xb22222,
  floralwhite: 0xfffaf0,
  forestgreen: 0x228b22,
  fuchsia: 0xff00ff,
  gainsboro: 0xdcdcdc,
  ghostwhite: 0xf8f8ff,
  gold: 0xffd700,
  goldenrod: 0xdaa520,
  gray: 0x808080,
  green: 0x008000,
  greenyellow: 0xadff2f,
  grey: 0x808080,
  honeydew: 0xf0fff0,
  hotpink: 0xff69b4,
  indianred: 0xcd5c5c,
  indigo: 0x4b0082,
  ivory: 0xfffff0,
  khaki: 0xf0e68c,
  lavender: 0xe6e6fa,
  lavenderblush: 0xfff0f5,
  lawngreen: 0x7cfc00,
  lemonchiffon: 0xfffacd,
  lightblue: 0xadd8e6,
  lightcoral: 0xf08080,
  lightcyan: 0xe0ffff,
  lightgoldenrodyellow: 0xfafad2,
  lightgray: 0xd3d3d3,
  lightgreen: 0x90ee90,
  lightgrey: 0xd3d3d3,
  lightpink: 0xffb6c1,
  lightsalmon: 0xffa07a,
  lightseagreen: 0x20b2aa,
  lightskyblue: 0x87cefa,
  lightslategray: 0x778899,
  lightslategrey: 0x778899,
  lightsteelblue: 0xb0c4de,
  lightyellow: 0xffffe0,
  lime: 0x00ff00,
  limegreen: 0x32cd32,
  linen: 0xfaf0e6,
  magenta: 0xff00ff,
  maroon: 0x800000,
  mediumaquamarine: 0x66cdaa,
  mediumblue: 0x0000cd,
  mediumorchid: 0xba55d3,
  mediumpurple: 0x9370db,
  mediumseagreen: 0x3cb371,
  mediumslateblue: 0x7b68ee,
  mediumspringgreen: 0x00fa9a,
  mediumturquoise: 0x48d1cc,
  mediumvioletred: 0xc71585,
  midnightblue: 0x191970,
  mintcream: 0xf5fffa,
  mistyrose: 0xffe4e1,
  moccasin: 0xffe4b5,
  navajowhite: 0xffdead,
  navy: 0x000080,
  oldlace: 0xfdf5e6,
  olive: 0x808000,
  olivedrab: 0x6b8e23,
  orange: 0xffa500,
  orangered: 0xff4500,
  orchid: 0xda70d6,
  palegoldenrod: 0xeee8aa,
  palegreen: 0x98fb98,
  paleturquoise: 0xafeeee,
  palevioletred: 0xdb7093,
  papayawhip: 0xffefd5,
  peachpuff: 0xffdab9,
  peru: 0xcd853f,
  pink: 0xffc0cb,
  plum: 0xdda0dd,
  powderblue: 0xb0e0e6,
  purple: 0x800080,
  rebeccapurple: 0x663399,
  red: 0xff0000,
  rosybrown: 0xbc8f8f,
  royalblue: 0x4169e1,
  saddlebrown: 0x8b4513,
  salmon: 0xfa8072,
  sandybrown: 0xf4a460,
  seagreen: 0x2e8b57,
  seashell: 0xfff5ee,
  sienna: 0xa0522d,
  silver: 0xc0c0c0,
  skyblue: 0x87ceeb,
  slateblue: 0x6a5acd,
  slategray: 0x708090,
  slategrey: 0x708090,
  snow: 0xfffafa,
  springgreen: 0x00ff7f,
  steelblue: 0x4682b4,
  tan: 0xd2b48c,
  teal: 0x008080,
  thistle: 0xd8bfd8,
  tomato: 0xff6347,
  turquoise: 0x40e0d0,
  violet: 0xee82ee,
  wheat: 0xf5deb3,
  white: 0xffffff,
  whitesmoke: 0xf5f5f5,
  yellow: 0xffff00,
  yellowgreen: 0x9acd32
};

define(Color, color, {
  copy(channels) {
    return Object.assign(new this.constructor, this, channels);
  },
  displayable() {
    return this.rgb().displayable();
  },
  hex: color_formatHex, // Deprecated! Use color.formatHex.
  formatHex: color_formatHex,
  formatHex8: color_formatHex8,
  formatHsl: color_formatHsl,
  formatRgb: color_formatRgb,
  toString: color_formatRgb
});

function color_formatHex() {
  return this.rgb().formatHex();
}

function color_formatHex8() {
  return this.rgb().formatHex8();
}

function color_formatHsl() {
  return hslConvert(this).formatHsl();
}

function color_formatRgb() {
  return this.rgb().formatRgb();
}

function color(format) {
  var m, l;
  format = (format + "").trim().toLowerCase();
  return (m = reHex.exec(format)) ? (l = m[1].length, m = parseInt(m[1], 16), l === 6 ? rgbn(m) // #ff0000
      : l === 3 ? new Rgb((m >> 8 & 0xf) | (m >> 4 & 0xf0), (m >> 4 & 0xf) | (m & 0xf0), ((m & 0xf) << 4) | (m & 0xf), 1) // #f00
      : l === 8 ? rgba(m >> 24 & 0xff, m >> 16 & 0xff, m >> 8 & 0xff, (m & 0xff) / 0xff) // #ff000000
      : l === 4 ? rgba((m >> 12 & 0xf) | (m >> 8 & 0xf0), (m >> 8 & 0xf) | (m >> 4 & 0xf0), (m >> 4 & 0xf) | (m & 0xf0), (((m & 0xf) << 4) | (m & 0xf)) / 0xff) // #f000
      : null) // invalid hex
      : (m = reRgbInteger.exec(format)) ? new Rgb(m[1], m[2], m[3], 1) // rgb(255, 0, 0)
      : (m = reRgbPercent.exec(format)) ? new Rgb(m[1] * 255 / 100, m[2] * 255 / 100, m[3] * 255 / 100, 1) // rgb(100%, 0%, 0%)
      : (m = reRgbaInteger.exec(format)) ? rgba(m[1], m[2], m[3], m[4]) // rgba(255, 0, 0, 1)
      : (m = reRgbaPercent.exec(format)) ? rgba(m[1] * 255 / 100, m[2] * 255 / 100, m[3] * 255 / 100, m[4]) // rgb(100%, 0%, 0%, 1)
      : (m = reHslPercent.exec(format)) ? hsla(m[1], m[2] / 100, m[3] / 100, 1) // hsl(120, 50%, 50%)
      : (m = reHslaPercent.exec(format)) ? hsla(m[1], m[2] / 100, m[3] / 100, m[4]) // hsla(120, 50%, 50%, 1)
      : named.hasOwnProperty(format) ? rgbn(named[format]) // eslint-disable-line no-prototype-builtins
      : format === "transparent" ? new Rgb(NaN, NaN, NaN, 0)
      : null;
}

function rgbn(n) {
  return new Rgb(n >> 16 & 0xff, n >> 8 & 0xff, n & 0xff, 1);
}

function rgba(r, g, b, a) {
  if (a <= 0) r = g = b = NaN;
  return new Rgb(r, g, b, a);
}

function rgbConvert(o) {
  if (!(o instanceof Color)) o = color(o);
  if (!o) return new Rgb;
  o = o.rgb();
  return new Rgb(o.r, o.g, o.b, o.opacity);
}

function rgb(r, g, b, opacity) {
  return arguments.length === 1 ? rgbConvert(r) : new Rgb(r, g, b, opacity == null ? 1 : opacity);
}

function Rgb(r, g, b, opacity) {
  this.r = +r;
  this.g = +g;
  this.b = +b;
  this.opacity = +opacity;
}

define(Rgb, rgb, extend(Color, {
  brighter(k) {
    k = k == null ? brighter : Math.pow(brighter, k);
    return new Rgb(this.r * k, this.g * k, this.b * k, this.opacity);
  },
  darker(k) {
    k = k == null ? darker : Math.pow(darker, k);
    return new Rgb(this.r * k, this.g * k, this.b * k, this.opacity);
  },
  rgb() {
    return this;
  },
  clamp() {
    return new Rgb(clampi(this.r), clampi(this.g), clampi(this.b), clampa(this.opacity));
  },
  displayable() {
    return (-0.5 <= this.r && this.r < 255.5)
        && (-0.5 <= this.g && this.g < 255.5)
        && (-0.5 <= this.b && this.b < 255.5)
        && (0 <= this.opacity && this.opacity <= 1);
  },
  hex: rgb_formatHex, // Deprecated! Use color.formatHex.
  formatHex: rgb_formatHex,
  formatHex8: rgb_formatHex8,
  formatRgb: rgb_formatRgb,
  toString: rgb_formatRgb
}));

function rgb_formatHex() {
  return `#${hex(this.r)}${hex(this.g)}${hex(this.b)}`;
}

function rgb_formatHex8() {
  return `#${hex(this.r)}${hex(this.g)}${hex(this.b)}${hex((isNaN(this.opacity) ? 1 : this.opacity) * 255)}`;
}

function rgb_formatRgb() {
  const a = clampa(this.opacity);
  return `${a === 1 ? "rgb(" : "rgba("}${clampi(this.r)}, ${clampi(this.g)}, ${clampi(this.b)}${a === 1 ? ")" : `, ${a})`}`;
}

function clampa(opacity) {
  return isNaN(opacity) ? 1 : Math.max(0, Math.min(1, opacity));
}

function clampi(value) {
  return Math.max(0, Math.min(255, Math.round(value) || 0));
}

function hex(value) {
  value = clampi(value);
  return (value < 16 ? "0" : "") + value.toString(16);
}

function hsla(h, s, l, a) {
  if (a <= 0) h = s = l = NaN;
  else if (l <= 0 || l >= 1) h = s = NaN;
  else if (s <= 0) h = NaN;
  return new Hsl(h, s, l, a);
}

function hslConvert(o) {
  if (o instanceof Hsl) return new Hsl(o.h, o.s, o.l, o.opacity);
  if (!(o instanceof Color)) o = color(o);
  if (!o) return new Hsl;
  if (o instanceof Hsl) return o;
  o = o.rgb();
  var r = o.r / 255,
      g = o.g / 255,
      b = o.b / 255,
      min = Math.min(r, g, b),
      max = Math.max(r, g, b),
      h = NaN,
      s = max - min,
      l = (max + min) / 2;
  if (s) {
    if (r === max) h = (g - b) / s + (g < b) * 6;
    else if (g === max) h = (b - r) / s + 2;
    else h = (r - g) / s + 4;
    s /= l < 0.5 ? max + min : 2 - max - min;
    h *= 60;
  } else {
    s = l > 0 && l < 1 ? 0 : h;
  }
  return new Hsl(h, s, l, o.opacity);
}

function hsl(h, s, l, opacity) {
  return arguments.length === 1 ? hslConvert(h) : new Hsl(h, s, l, opacity == null ? 1 : opacity);
}

function Hsl(h, s, l, opacity) {
  this.h = +h;
  this.s = +s;
  this.l = +l;
  this.opacity = +opacity;
}

define(Hsl, hsl, extend(Color, {
  brighter(k) {
    k = k == null ? brighter : Math.pow(brighter, k);
    return new Hsl(this.h, this.s, this.l * k, this.opacity);
  },
  darker(k) {
    k = k == null ? darker : Math.pow(darker, k);
    return new Hsl(this.h, this.s, this.l * k, this.opacity);
  },
  rgb() {
    var h = this.h % 360 + (this.h < 0) * 360,
        s = isNaN(h) || isNaN(this.s) ? 0 : this.s,
        l = this.l,
        m2 = l + (l < 0.5 ? l : 1 - l) * s,
        m1 = 2 * l - m2;
    return new Rgb(
      hsl2rgb(h >= 240 ? h - 240 : h + 120, m1, m2),
      hsl2rgb(h, m1, m2),
      hsl2rgb(h < 120 ? h + 240 : h - 120, m1, m2),
      this.opacity
    );
  },
  clamp() {
    return new Hsl(clamph(this.h), clampt(this.s), clampt(this.l), clampa(this.opacity));
  },
  displayable() {
    return (0 <= this.s && this.s <= 1 || isNaN(this.s))
        && (0 <= this.l && this.l <= 1)
        && (0 <= this.opacity && this.opacity <= 1);
  },
  formatHsl() {
    const a = clampa(this.opacity);
    return `${a === 1 ? "hsl(" : "hsla("}${clamph(this.h)}, ${clampt(this.s) * 100}%, ${clampt(this.l) * 100}%${a === 1 ? ")" : `, ${a})`}`;
  }
}));

function clamph(value) {
  value = (value || 0) % 360;
  return value < 0 ? value + 360 : value;
}

function clampt(value) {
  return Math.max(0, Math.min(1, value || 0));
}

/* From FvD 13.37, CSS Color Module Level 3 */
function hsl2rgb(h, m1, m2) {
  return (h < 60 ? m1 + (m2 - m1) * h / 60
      : h < 180 ? m2
      : h < 240 ? m1 + (m2 - m1) * (240 - h) / 60
      : m1) * 255;
}

const controlClasses = { BUTTON: "cm-button", INPUT: "cm-field", SELECT: "cm-field", TEXTAREA: "cm-field", FIELDSET: "cm-section", SUMMARY: "cm-disclosure" };
const classifyControl = (node) => {
  const name = controlClasses[node.tagName];
  if (name) node.classList.add(name);
  if (node.tagName === "BUTTON" && node.closest("clinker-action-menu")) node.classList.add("cm-menu-item");
};

/** Classify only library-owned markup, including controls built dynamically. */
function prepareUi(root) {
  root.querySelectorAll("button,input,select,textarea,fieldset,summary").forEach(classifyControl);
  root.querySelectorAll("template").forEach((template) => prepareUi(template.content));
}

const colourHex = (value, fallback = "#888888") => color(value)?.formatHex() || fallback;

function upgradeProperty(element, name) {
  if (!Object.prototype.hasOwnProperty.call(element, name)) return;
  const value = element[name]; delete element[name]; element[name] = value;
}

/** Parse static markup once per document; each mount receives its own nodes. */
function createTemplate(markup) {
  const templates = new WeakMap();
  return (document) => {
    let template = templates.get(document);
    if (!template) {
      template = document.createElement("template"); template.innerHTML = markup;
      prepareUi(template.content);
      templates.set(document, template);
    }
    return document.importNode(template.content, true);
  };
}

function mountComponent(element, template, css) {
  const root = element.attachShadow({ mode: "open" });
  const style = element.ownerDocument.createElement("style"); style.textContent = controlStyles + css;
  root.append(style, template(element.ownerDocument));
  return root;
}

const selectOptions = new WeakMap();
function updateSelectOptions(control, entries) {
  const options = entries.map((entry) => Array.isArray(entry) ? entry : [entry, entry]);
  const key = JSON.stringify(options);
  if (selectOptions.get(control) === key) return;
  const value = control.value;
  control.replaceChildren(...options.map(([value, label]) => {
    const option = control.ownerDocument.createElement("option");
    option.value = value; option.textContent = label; return option;
  }));
  control.value = value; selectOptions.set(control, key);
}

/** Native controls for in-plot popovers. */
function createControls(document) {
  const el = (tag, text, parent, className) => {
    const node = document.createElement(tag);
    if (text !== undefined) node.textContent = text;
    if (className) node.className = className;
    classifyControl(node);
    parent?.append(node); return node;
  };
  const row = (parent, label) => {
    const node = el("label", undefined, parent);
    el("span", label, node); return node;
  };
  const button = (parent, label, action, className) => {
    const node = el("button", label, parent, className); node.type = "button"; node.onclick = action; return node;
  };
  const input = (parent, label, value, type = "text", options = {}) => {
    const node = el("input", undefined, parent); Object.assign(node, { type, ...options });
    node.setAttribute("aria-label", label);
    if (type === "checkbox") node.checked = Boolean(value);
    else node.value = type === "color" ? colourHex(value) : value ?? "";
    if (type === "number" && options.step === undefined) node.step = "any";
    return node;
  };
  const select = (parent, label, value, entries) => {
    const node = el("select", undefined, parent); node.setAttribute("aria-label", label);
    updateSelectOptions(node, entries);
    node.value = value;
    return node;
  };
  return { el, row, button, input, select };
}

/** Report rejected UI edits consistently while leaving validation in the model. */
function createActionRunner(report) {
  return (action, control) => {
    control?.setCustomValidity("");
    try { action(); report(""); return true; }
    catch (error) { report(error.message); control?.setCustomValidity(error.message); return false; }
  };
}

// Nested controls inherit public overrides and the enclosing editor's explicit
// appearance. Each panel also works independently with complete system defaults.
const editorThemeStyles = uiAppearanceStyles(":host") + `
:host { background:var(--cm-surface,var(--_cm-surface)); }
`;

function applyEditorTheme(element, chart) {
  applyUiAppearance(element, chart ? chart.uiAppearance() : "auto");
}

/** Shared activation and horizontal keyboard navigation for option buttons. */
function bindOptionButtons(group, choose) {
  group.addEventListener("click", (event) => choose(event.target.closest("button")));
  group.addEventListener("keydown", (event) => {
    if (!["ArrowLeft", "ArrowRight", "Home", "End"].includes(event.key)) return;
    const buttons = [...group.querySelectorAll("button:not(:disabled)")];
    if (!buttons.length) return;
    const index = buttons.indexOf(event.target);
    const next = event.key === "Home" ? 0 : event.key === "End" ? buttons.length - 1
      : (index + (event.key === "ArrowLeft" ? -1 : 1) + buttons.length) % buttons.length;
    event.preventDefault(); buttons[next].focus(); choose(buttons[next]);
  });
}

const [markup$1, css$1] = await Promise.all([
  "<div role=\"group\">\n  <template><button type=\"button\"></button></template>\n</div>\n",
  ":host { display: block; color: inherit; font: inherit; }\n:host([hidden]) { display: none !important; }\ndiv {\n  display: flex;\n  padding: 3px;\n  border: 1px solid var(--cm-border,var(--_cm-border, #e0e5eb));\n  border-radius: 7px;\n  background: var(--cm-subtle,var(--_cm-subtle, #f3f6fa));\n}\nbutton {\n  min-height: var(--cm-control-height,var(--_cm-control-height,28px));\n  border: 0;\n  border-radius: var(--cm-control-radius,var(--_cm-control-radius, 6px));\n  background: transparent;\n  white-space: nowrap;\n}\nbutton[aria-pressed=true] { background: var(--cm-surface,var(--_cm-surface, #fff)); box-shadow: 0 1px 2px #1d2b3d29; font-weight: 600; }\nbutton:hover:not(:disabled) { background: var(--cm-hover,var(--_cm-hover, #e3ecf8)); }\n:host([compact]) { width:168px; max-width:100%; flex:0 0 168px; }\n:host([compact]) div { box-sizing:border-box; width:100%; padding:2px; border-radius:5px; }\n:host([compact]) button { flex:1 1 0; min-width:0; min-height:22px; padding:2px 4px; font-size:12px; }\n",
]);
const template$1 = createTemplate(markup$1);
const HTMLElementBase$1 = globalThis.HTMLElement || class {};

class ViewSwitcher extends HTMLElementBase$1 {
  static observedAttributes = ["value", "label"];
  #group;
  #template;
  #buttons = [];
  #observer;

  constructor() {
    super();
    const root = mountComponent(this, template$1, css$1);
    this.#group = root.querySelector("div"); this.#template = root.querySelector("template");
    bindOptionButtons(this.#group, (button) => this.#choose(button));
    this.#observer = new this.ownerDocument.defaultView.MutationObserver((records) => {
      if (records.some((record) => record.target !== this || record.type === "childList")) this.#renderOptions();
    });
  }

  get value() { return this.getAttribute("value") || ""; }
  set value(value) { if (this.value !== String(value)) this.setAttribute("value", String(value)); }
  attributeChangedCallback() { this.#sync(); }
  connectedCallback() {
    this.#renderOptions();
    this.#observer.observe(this, { childList: true, subtree: true, characterData: true, attributes: true, attributeFilter: ["value", "label", "disabled"] });
  }
  disconnectedCallback() { this.#observer.disconnect(); }

  #renderOptions() {
    this.#buttons = [...this.querySelectorAll("option")].map((option) => {
      const button = this.ownerDocument.importNode(this.#template.content, true).firstElementChild;
      button.value = option.value; button.textContent = option.label; button.disabled = option.disabled;
      return button;
    });
    this.#group.replaceChildren(this.#template, ...this.#buttons);
    if (!this.hasAttribute("value")) this.value = this.#buttons.find((button) => !button.disabled)?.value || "";
    this.#sync();
  }

  #sync() {
    this.#group.setAttribute("aria-label", this.getAttribute("label") || "View");
    const active = this.#buttons.find((button) => !button.disabled && button.value === this.value)
      || this.#buttons.find((button) => !button.disabled);
    for (const button of this.#buttons) {
      button.setAttribute("aria-pressed", String(button.value === this.value));
      button.tabIndex = button === active ? 0 : -1;
    }
  }

  #choose(button) {
    if (!button || button.disabled || button.value === this.value) return;
    this.value = button.value;
    this.dispatchEvent(new CustomEvent("value-change", { detail: { value: this.value }, bubbles: true, composed: true }));
  }
}

function defineViewSwitcher() {
  if (!customElements.get("clinker-view-switcher")) customElements.define("clinker-view-switcher", ViewSwitcher);
}

const [markup, css] = await Promise.all([
  "<input type=\"search\" part=\"input\">\n<button type=\"button\" part=\"clear\" aria-label=\"Clear search\" title=\"Clear search\" hidden>×</button>\n",
  ":host { position: relative; display: flex; flex: 1; min-width: 140px; color: inherit; font: inherit; }\n:host([hidden]), [hidden] { display: none !important; }\ninput {\n  width: 100%;\n  min-width: 0;\n  border-radius: var(--cm-control-radius,var(--_cm-control-radius, 6px));\n}\ninput[data-filled] { padding-inline-end: 30px; }\ninput::-webkit-search-cancel-button { appearance: none; }\nbutton {\n  position: absolute;\n  inset-inline-end: 4px;\n  top: 50%;\n  transform: translateY(-50%);\n  display: grid;\n  place-items: center;\n  width: 22px;\n  height: 22px;\n  min-height: 0;\n  padding: 0;\n  border: 0;\n  border-radius: var(--cm-control-radius,var(--_cm-control-radius, 6px));\n  background: transparent;\n  color: var(--cm-muted,var(--_cm-muted, #687586));\n  cursor: pointer;\n}\nbutton:hover { background: var(--cm-hover,var(--_cm-hover, #e3ecf8)); color: var(--cm-accent,var(--_cm-accent, #1677ff)); }\n",
]);
const template = createTemplate(markup);
const HTMLElementBase = globalThis.HTMLElement || class {};

class SearchField extends HTMLElementBase {
  static observedAttributes = ["label", "placeholder"];
  #input;
  #clear;

  constructor() {
    super();
    const root = mountComponent(this, template, css);
    this.#input = root.querySelector("input"); this.#clear = root.querySelector("button");
    this.#input.oninput = () => this.#sync();
    this.#clear.onclick = () => this.#clearValue();
    this.#input.onkeydown = (event) => {
      if (event.key !== "Escape" || !this.value || event.isComposing) return;
      event.preventDefault(); event.stopPropagation(); this.#clearValue();
    };
    this.#sync();
  }

  get value() { return this.#input.value; }
  set value(value) {
    const next = String(value ?? "");
    if (next !== this.value) this.#input.value = next;
    this.#sync();
  }
  focus(options) { this.#input.focus(options); }
  attributeChangedCallback() { this.#sync(); }

  #sync() {
    this.#input.setAttribute("aria-label", this.getAttribute("label") || "Filter records");
    this.#input.placeholder = this.getAttribute("placeholder") || "Search";
    this.#input.toggleAttribute("data-filled", Boolean(this.value));
    this.#clear.hidden = !this.value;
  }

  #clearValue() {
    this.value = ""; this.focus();
    this.dispatchEvent(new Event("input", { bubbles: true, composed: true }));
  }
}

function defineSearchField() {
  if (!customElements.get("clinker-search-field")) customElements.define("clinker-search-field", SearchField);
}

const TRIM_INDICATOR_DEFAULTS = Object.freeze({
  show: true, fontSize: 10, fontWeight: 600, borderWidth: 3, borderOpacity: 1,
});

export { TRIM_INDICATOR_DEFAULTS as T, applyEditorTheme as a, bindOptionButtons as b, createTemplate as c, controlStyles as d, editorThemeStyles as e, uiAppearanceStyles as f, updateSelectOptions as g, colourHex as h, defineSearchField as i, createActionRunner as j, color as k, lightControlStyles as l, mountComponent as m, defineViewSwitcher as n, classifyControl as o, createControls as p, rgb as r, upgradeProperty as u };
