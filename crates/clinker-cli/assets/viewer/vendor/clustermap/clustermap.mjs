// Domains are 5'-to-3' offsets into the source gene, in nucleotide units.
// Their coordinates remain independent of the current display orientation.
// Allocate colours per domain identity across the complete input, avoiding
// hash collisions between visible domains while keeping filtering stable.
const palette = ["#4e79a7", "#f28e2b", "#b07aa1", "#59a14f", "#e15759", "#76b7b2", "#edc949", "#ff9da7", "#9c755f", "#86bcb6", "#d37295", "#8cd17d", "#b6992d", "#499894", "#d4a6c8", "#fabfd2", "#79706e", "#a0cbe8", "#ffbe7d", "#d7b5a6", "#b6c967", "#ce8b59", "#9d9fd4", "#e2b46b"];
const domainSource = (domain) => domain.source || "";
const domainVisible = (domain, settings = {}) => !domain.hidden && !(settings.hiddenSources || []).includes(domainSource(domain));
const domainIdentity = (domain) => String(domain.accession || domain.name || "domain");
function hashIdentity(key) {
  let hash = 2166136261;
  for (let i = 0; i < key.length; i++) hash = Math.imul(hash ^ key.charCodeAt(i), 16777619);
  return hash >>> 0;
}
function domainColourMap(data) {
  const identities = new Set();
  for (const cluster of data?.clusters || []) for (const locus of cluster.loci || []) for (const gene of locus.genes || [])
    for (const domain of gene.domains || []) identities.add(domainIdentity(domain));
  const result = new Map(), used = new Set();
  for (const key of [...identities].sort()) {
    const base = hashIdentity(key) % palette.length;
    let index = base;
    while (used.has(index) && used.size < palette.length) index = (index + 1) % palette.length;
    used.add(index); result.set(key, palette[index]);
  }
  return result;
}
function domainColour(domain, colours = null) {
  if (domain.colour) return domain.colour;
  const key = domainIdentity(domain);
  return colours?.get(key) || palette[hashIdentity(key) % palette.length];
}
function clipEdge(points, edge, keepLeft, axis = 0) {
  const inside = (point) => keepLeft ? point[axis] <= edge : point[axis] >= edge;
  const output = [];
  for (let i = 0; i < points.length; i++) {
    const a = points[(i + points.length - 1) % points.length], b = points[i];
    const aInside = inside(a), bInside = inside(b);
    if (aInside !== bInside) {
      const t = (edge - a[axis]) / (b[axis] - a[axis]);
      output.push([a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])]);
    }
    if (bInside) output.push(b);
  }
  return output;
}
function domainGeneFill(gene, settings, fallback) {
  if (settings?.show === false) return fallback;
  if (settings?.geneFill === "neutral") return "#eeeeee";
  if (settings?.geneFill === "mixed" && gene.domains?.some((domain) => domainVisible(domain, settings))) return "#eeeeee";
  return fallback;
}
function geneDomainPolygons(gene, { local = false, previous = null, target = null, progress = 1, colours = null, settings = {} } = {}) {
  const domains = gene?.source?.domains;
  if (!domains?.length) return [];
  const bio = gene.source.bio || gene.source, length = bio.end - bio.start;
  const polygon = local ? gene.localPolygon : gene.polygon;
  if (!(length > 0) || !polygon?.length) return [];
  const points = []; for (let i = 0; i < polygon.length; i += 2) points.push([polygon[i], polygon[i + 1]]);
  const left = Math.min(...points.map(([x]) => x)), right = Math.max(...points.map(([x]) => x));
  const forward = gene.display.strand === 1;
  return domains.flatMap((domain, index) => {
    if (!domainVisible(domain, settings)) return [];
    const a = domain.start / length, b = domain.end / length;
    let x1 = left + (forward ? a : 1 - b) * (right - left), x2 = left + (forward ? b : 1 - a) * (right - left);
    if (previous && target && progress < 1) {
      const extent = (layout) => {
        const coords = local ? layout.localPolygon : layout.polygon;
        if (!coords?.length) return null;
        const xs = coords.filter((_, i) => i % 2 === 0), min = Math.min(...xs), max = Math.max(...xs);
        return layout.display.strand === 1 ? [min + a * (max - min), min + b * (max - min)] : [min + (1 - b) * (max - min), min + (1 - a) * (max - min)];
      };
      const from = extent(previous), to = extent(target);
      if (from && to) { x1 = from[0] + (to[0] - from[0]) * progress; x2 = from[1] + (to[1] - from[1]) * progress; }
    }
    // Height is relative to the whole arrow, including its tip. Clipping the
    // inset to the arrow preserves its outline at any configured tip height.
    const bodyTop = points[0][1], bodyBottom = points[points.length - 1][1];
    const centre = (bodyTop + bodyBottom) / 2;
    const overlay = settings.style === "overlay", height = settings.height ?? 1;
    const halfBand = (Math.max(...points.map((point) => point[1])) - Math.min(...points.map((point) => point[1]))) * height / 2;
    let clipped = overlay ? [[x1, centre - halfBand], [x2, centre - halfBand], [x2, centre + halfBand], [x1, centre + halfBand]] : clipEdge(clipEdge(points, x1, false), x2, true);
    if (!overlay) clipped = clipEdge(clipEdge(clipped, centre - halfBand, false, 1), centre + halfBand, true, 1);
    return clipped.length >= 3 ? [{ source: domain, key: index, colour: domainColour(domain, colours), points: clipped.flat() }] : [];
  });
}

function textFont({ fontSize, fontFamily, fontWeight = 400, fontStyle = "normal" }) {
  return `${fontStyle} ${fontWeight} ${fontSize}px ${fontFamily}`;
}

const finite = (value, fallback) => Number.isFinite(value) ? value : fallback;

function measure(value, { fontSize, fontFamily, fontWeight = 400, fontStyle = "normal", baseline = "alphabetic" }, measureText) {
  const text = String(value ?? "");
  if (!text) return { width: 0, left: 0, right: 0, top: 0, bottom: 0 };
  const metrics = measureText?.(text, { fontSize, fontFamily, fontWeight, fontStyle, textBaseline: baseline });
  const width = finite(metrics?.width, text.length * fontSize * 0.6);
  const top = baseline === "top" ? 0 : baseline === "middle" ? -fontSize / 2 : baseline === "bottom" ? -fontSize : -fontSize * 0.8;
  return { width,
    left: -finite(metrics?.actualBoundingBoxLeft, 0),
    right: finite(metrics?.actualBoundingBoxRight, width),
    top: -finite(metrics?.actualBoundingBoxAscent, -top),
    bottom: finite(metrics?.actualBoundingBoxDescent, top + fontSize),
  };
}

/** Unrotated layout dimensions include glyph overhang and the advance width. */
function textDimensions(value, style, measureText) {
  const box = measure(value, style, measureText);
  const overhang = Math.max(0, -box.left, box.right - box.width);
  return { width: box.width + overhang * 2, overhang,
    height: Math.max(style.fontSize, box.bottom - box.top) };
}

/** Ink bounds relative to the text anchor and baseline, in chart units. */
function textBounds(value, style, measureText) {
  const box = measure(value, style, measureText);
  const shift = style.anchor === "end" ? -box.width : style.anchor === "middle" ? -box.width / 2 : 0;
  const angle = (style.rotation || 0) * Math.PI / 180, cos = Math.cos(angle), sin = Math.sin(angle);
  const points = [[box.left, box.top], [box.right, box.top], [box.left, box.bottom], [box.right, box.bottom]]
    .map(([x, y]) => [(x + shift) * cos - y * sin, (x + shift) * sin + y * cos]);
  return { minX: Math.min(...points.map(([x]) => x)), maxX: Math.max(...points.map(([x]) => x)),
    minY: Math.min(...points.map(([, y]) => y)), maxY: Math.max(...points.map(([, y]) => y)) };
}

// The count belongs to the derived display view, not the source cluster.
const collapsedRowCount = Symbol("collapsed row count");
function clusterDisplayName(cluster) {
  const name = String(cluster?.name ?? "");
  const count = cluster?.[collapsedRowCount];
  return count > 1 ? `${name} (${count} regions)` : name;
}

/** Shared label positions for drawing, figure bounds and interaction. */
function clusterLabelLayout(config) {
  const nameSize = config.cluster.nameFontSize;
  if (config.cluster.hideLocusLabels) {
    const shape = config.gene.shape;
    const nameY = shape.tipHeight + shape.bodyHeight / 2;
    return { nameY, nameBaseline: "middle", top: nameY - nameSize / 2, bottom: nameY + nameSize / 2 };
  }
  return { nameY: 8, nameBaseline: "alphabetic", top: 8 - nameSize, bottom: 12 + config.cluster.lociFontSize };
}

/** Width shared by label layout, tree placement and hit testing. */
function clusterLabelWidth(name, locusText, config, measureText) {
  const width = (text, fontSize, fontWeight) =>
    textDimensions(text, { fontSize, fontWeight, fontFamily: config.plot.fontFamily }, measureText).width;
  return Math.max(width(name, config.cluster.nameFontSize, 700),
    width(locusText, config.cluster.lociFontSize, 400));
}

/** Project the same label blocks for committed geometry and live previews. */
function layoutClusterLabels(clusters, { alignLabels = true, labelAlignment = "right", contentStart,
  startFor = (locus) => locus.worldStart, textFor = (cluster) => cluster.info.locusText,
  widthFor = (cluster) => cluster.info.width } = {}) {
  const left = labelAlignment === "left", labels = [];
  let firstStart = Infinity, maxWidth = 0;
  for (const cluster of clusters) {
    let start = Infinity;
    for (const locus of cluster.loci) start = Math.min(start, startFor(locus));
    firstStart = Math.min(firstStart, start);
    const locusText = textFor(cluster), width = left ? widthFor(cluster, locusText) : 0;
    maxWidth = Math.max(maxWidth, width);
    labels.push({ cluster, start: Number.isFinite(start) ? start : cluster.x, locusText, width });
  }
  const sharedStart = contentStart ?? firstStart;
  return new Map(labels.map(({ cluster, start, locusText, width }) => {
    const edge = alignLabels && Number.isFinite(sharedStart) ? sharedStart : start;
    const blockWidth = left ? (alignLabels ? maxWidth : width) : 0;
    return [cluster.source.uid, { x: edge - cluster.x - 10 - blockWidth,
      y: 0, locusText, width, anchor: left ? "start" : "end" }];
  }));
}

/** Small, viewport-limited group controls; biological marks stay in the renderer. */
function createOrganizationControls(host, toggle) {
  const document = host.ownerDocument, layer = document.createElement("div");
  layer.className = "cm-organization-controls"; host.append(layer);
  const context = document.createElement("canvas").getContext("2d");
  const buttons = new Map();
  let lastScene = null, lastView = null, anchors = [], widths = new Map();
  const measure = (text, style) => { context.font = textFont(style); return context.measureText(text); };
  const clear = () => { layer.replaceChildren(); buttons.clear(); lastScene = lastView = null; anchors = []; widths.clear(); };
  return {
    update({ view, scene, camera, config, surface, clusters, excluded }) {
      if (!view || !scene || !surface?.isConnected) { clear(); return; }
      if (lastScene !== scene || lastView !== view) {
        lastScene = scene; lastView = view; widths.clear();
        const expanded = new Set(view.expanded), available = new Set(clusters.map((cluster) => cluster.uid));
        anchors = view.groups.flatMap((group) => {
          const visible = group.members.filter((id) => available.has(id) && !excluded.has(id));
          if (visible.length < 2) return [];
          const isExpanded = expanded.has(group.id);
          const uid = isExpanded ? visible[0] : visible.includes(group.representative) ? group.representative : visible[0];
          const row = scene.clusters.get(uid);
          return row ? [{ group, row, count: visible.length, expanded: isExpanded }] : [];
        }).sort((a, b) => a.row.y - b.row.y);
      }
      const box = surface.getBoundingClientRect(), hostBox = host.getBoundingClientRect();
      const label = clusterLabelLayout(config), active = new Set();
      let previousY = -Infinity;
      for (const item of anchors) {
        const { row, group, expanded, count } = item;
        const y = box.top + camera.y + (row.y + label.nameY) * camera.k;
        if (y < box.top + 10 || y > box.bottom - 10 || y - previousY < 22) continue;
        let width = widths.get(row.source.uid);
        if (width === undefined) {
          width = clusterLabelWidth(clusterDisplayName(row.source), row.info.locusText || "", config, measure);
          widths.set(row.source.uid, width);
        }
        const labelX = box.left + camera.x + (row.x + row.info.x) * camera.k;
        const labelLeft = row.info.anchor === "start" ? labelX : labelX - width * camera.k;
        const labelRight = row.info.anchor === "start" ? labelX + width * camera.k : labelX;
        if (labelRight < box.left || labelLeft > box.right) continue;
        const left = Math.max(box.left + 2, Math.min(labelLeft - 24, box.right - 22));
        previousY = y; active.add(group.id);
        let button = buttons.get(group.id);
        if (!button) {
          button = document.createElement("button"); button.type = "button"; button.dataset.groupId = group.id;
          button.addEventListener("click", () => toggle(group.id)); layer.append(button); buttons.set(group.id, button);
        }
        button.textContent = expanded ? "▾" : "▸";
        button.setAttribute("aria-label", `${expanded ? "Collapse" : "Expand"} ${group.label || "group"} (${count} regions)`);
        button.setAttribute("aria-expanded", String(expanded)); button.title = button.getAttribute("aria-label");
        button.style.left = `${left - hostBox.left}px`; button.style.top = `${y - hostBox.top - 10}px`;
      }
      for (const [id, button] of buttons) if (!active.has(id)) { button.remove(); buttons.delete(id); }
    },
    dispose() { clear(); layer.remove(); },
  };
}

// A deliberately small set of SBOL Visual 3 sequence-feature glyphs.
// Coordinates are in the same biological coordinate system as the locus.
const SBOL_ROLES = Object.freeze({
  "SO:0000167": "promoter",
  "SO:0000315": "transcription_start_site",
  "SO:0000141": "terminator",
  "SO:0000139": "ribosome_entry_site",
  "SO:0000057": "operator",
  "SO:0000409": "binding_site",
});
const roleNames = new Set([...Object.values(SBOL_ROLES), "position_marker"]);
const sbolRole = (role) => SBOL_ROLES[role] || (roleNames.has(role) ? role : null);

/** Project feature symbols into world coordinates, without changing source data. */
function sbolFeatureGlyphs(locus, { preview = null, includeOffsets = true, shape = null, size = 1 } = {}) {
  const sourceFeatures = locus?.source?.features;
  const override = preview?.type === "feature-position" && preview.locusUid === locus?.source?.uid ? preview.feature : null;
  const features = override ? sourceFeatures?.map((feature) => feature.uid === override.uid ? { ...feature, ...override } : feature) : sourceFeatures;
  if (!features?.length) return [];
  const state = locus.state, origin = (locus.source.bio || locus.source).start;
  const length = (locus.source.bio || locus.source).end - origin;
  const displayedLength = state.end - state.start;
  if (!(displayedLength > 0)) return [];
  const factor = (locus.worldEnd - locus.worldStart) / displayedLength;
  const axis = preview?.type === "locus-flip" ? preview.axes?.get(locus.source.uid) : undefined;
  const flipScale = axis === undefined ? 1 : 1 - 2 * preview.progress;
  const dx = includeOffsets ? preview?.locusOffsets?.get(locus.source.uid) || 0 : 0;
  const clusterUid = locus.cluster?.uid ?? locus.source.clusterUid;
  const dy = includeOffsets ? preview?.clusterOffsets?.get(clusterUid) || 0 : 0;
  const trim = preview?.loci?.get(locus.source.uid);
  const glyphs = [];
  for (const feature of features) {
    const kind = sbolRole(feature.role);
    if (!kind || feature.hidden) continue;
    const start = feature.start - origin, end = feature.end - origin;
    const displayStart = state.flipped ? length - end : start;
    const displayEnd = state.flipped ? length - start : end;
    if (displayStart < state.start || displayEnd > state.end) continue;
    const display = (displayStart + displayEnd) / 2;
    let x = locus.worldStart + (display - state.start) * factor;
    if (trim && (locus.worldStart + (displayStart - state.start) * factor < trim.worldStart ||
        locus.worldStart + (displayEnd - state.start) * factor > trim.worldEnd)) continue;
    if (axis !== undefined) x = axis + (x - axis) * flipScale;
    x += dx;
    const y = locus.y + locus.track.y + dy;
    const direction = (feature.strand === -1 ? -1 : 1) * (state.flipped ? -1 : 1) * flipScale;
    let lines;
    if (kind === "promoter" || kind === "transcription_start_site") {
      const tip = x + 10 * direction;
      lines = [[[x, y], [x, y - 10], [tip, y - 10]],
        [[tip - 3 * direction, y - 13], [tip, y - 10], [tip - 3 * direction, y - 7]]];
    } else if (kind === "terminator") {
      lines = [[[x, y], [x, y - 10]], [[x - 5, y - 10], [x + 5, y - 10]]];
    } else if (kind === "ribosome_entry_site") {
      lines = [Array.from({ length: 13 }, (_, i) => {
        const angle = Math.PI - Math.PI * i / 12;
        return [x + 5 * Math.cos(angle), y - 6 * Math.sin(angle)];
      })];
    } else if (kind === "position_marker") {
      const direction = feature.markerSide === "below" ? 1 : -1;
      lines = [[[x, y], [x, y + direction * (feature.markerHeight ?? 10)]]];
    } else {
      lines = [[[x - 5, y - 5], [x - 5, y + 5], [x + 5, y + 5], [x + 5, y - 5]]];
    }
    const scale = size * (shape ? (shape.bodyHeight + 2 * shape.tipHeight) / 22 : 1);
    lines = lines.map((line) => line.map(([px, py]) => [x + (px - x) * scale, y + (py - y) * scale]));
    const text = kind === "position_marker" && feature.name
      ? { value: feature.name, x, y: y + (feature.markerSide === "below" ? 1 : -1) * ((feature.markerHeight ?? 10) + 2) * scale,
          fontSize: 10 * scale, anchor: feature.markerLabelAnchor || "middle", angle: feature.markerLabelAngle || 0,
          baseline: feature.markerSide === "below" ? "hanging" : "alphabetic" } : null;
    glyphs.push({ uid: feature.uid, role: kind, colour: feature.colour, label: feature.name || kind, lines, text });
  }
  return glyphs;
}

/** Interpolate matching feature geometry with the containing locus transition. */
function interpolateSbolFeatures(previous, next, progress, options = {}) {
  const target = sbolFeatureGlyphs(next, options);
  if (!previous || progress >= 1) return target;
  const before = new Map(sbolFeatureGlyphs(previous, options).map((glyph) => [glyph.uid, glyph]));
  const mix = (a, b) => a + (b - a) * progress;
  return target.map((glyph) => {
    const prior = before.get(glyph.uid);
    if (!prior || prior.lines.length !== glyph.lines.length || prior.lines.some((line, i) => line.length !== glyph.lines[i].length)) return glyph;
    const lines = glyph.lines.map((line, i) => line.map(([x, y], j) => [mix(prior.lines[i][j][0], x), mix(prior.lines[i][j][1], y)]));
    const text = glyph.text && prior.text ? { ...glyph.text, x: mix(prior.text.x, glyph.text.x), y: mix(prior.text.y, glyph.text.y) } : glyph.text;
    return { ...glyph, lines, text };
  });
}

function sbolFeatureBounds(glyphs) {
  let bounds = null;
  for (const glyph of glyphs) for (const line of glyph.lines) for (const [x, y] of line) {
    if (!bounds) bounds = { minX: x - 1, minY: y - 1, maxX: x + 1, maxY: y + 1 };
    else {
      bounds.minX = Math.min(bounds.minX, x - 1); bounds.maxX = Math.max(bounds.maxX, x + 1);
      bounds.minY = Math.min(bounds.minY, y - 1); bounds.maxY = Math.max(bounds.maxY, y + 1);
    }
  }
  for (const glyph of glyphs) if (bounds && glyph.text) {
    const { x, y, value, fontSize, anchor, angle, baseline } = glyph.text;
    const width = Math.max(fontSize, [...value].length * fontSize);
    const left = anchor === "start" ? 0 : anchor === "end" ? -width : -width / 2;
    const top = baseline === "hanging" ? 0 : -fontSize * 1.2;
    const radians = angle * Math.PI / 180, cos = Math.cos(radians), sin = Math.sin(radians);
    for (const px of [left, left + width]) for (const py of [top, top + fontSize * 1.4]) {
      const xx = x + px * cos - py * sin, yy = y + px * sin + py * cos;
      bounds.minX = Math.min(bounds.minX, xx); bounds.maxX = Math.max(bounds.maxX, xx);
      bounds.minY = Math.min(bounds.minY, yy); bounds.maxY = Math.max(bounds.maxY, yy);
    }
  }
  return bounds;
}

// Split the backbone at cup-shaped glyphs. Fixed slot count lets WebGPU update
// retained track geometry as a locus is trimmed or flipped during a preview.
function sbolTrackSegments(locus, config, start, end, preview = null, includeOffsets = true, glyphOverride = null) {
  const source = locus.source?.features || [];
  const count = source.filter((f) => ["operator", "binding_site"].includes(sbolRole(f.role))).length +
    (source.some((f) => !["operator", "binding_site"].includes(sbolRole(f.role))) ? 1 : 0);
  const low = Math.min(start, end), high = Math.max(start, end);
  const glyphs = config.plot?.scaleGenes === false ? [] : glyphOverride || sbolFeatureGlyphs(locus, { preview, includeOffsets, shape: config.gene?.shape, size: config.feature?.size ?? 1 });
  const gaps = glyphs.filter((g) => g.role === "operator" || g.role === "binding_site").map((g) => {
    const xs = g.lines[0].map((point) => point[0]);
    return [Math.max(low, Math.min(...xs)), Math.min(high, Math.max(...xs))];
  }).filter(([a, b]) => b > a).sort((a, b) => a[0] - b[0]);
  const segments = []; let position = low;
  for (const [a, b] of gaps) { if (a > position) segments.push([position, a]); position = Math.max(position, b); }
  segments.push([position, high]);
  while (segments.length < count + 1) segments.push([high, high]);
  return segments;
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
      : l === 8 ? rgba$1(m >> 24 & 0xff, m >> 16 & 0xff, m >> 8 & 0xff, (m & 0xff) / 0xff) // #ff000000
      : l === 4 ? rgba$1((m >> 12 & 0xf) | (m >> 8 & 0xf0), (m >> 8 & 0xf) | (m >> 4 & 0xf0), (m >> 4 & 0xf) | (m & 0xf0), (((m & 0xf) << 4) | (m & 0xf)) / 0xff) // #f000
      : null) // invalid hex
      : (m = reRgbInteger.exec(format)) ? new Rgb(m[1], m[2], m[3], 1) // rgb(255, 0, 0)
      : (m = reRgbPercent.exec(format)) ? new Rgb(m[1] * 255 / 100, m[2] * 255 / 100, m[3] * 255 / 100, 1) // rgb(100%, 0%, 0%)
      : (m = reRgbaInteger.exec(format)) ? rgba$1(m[1], m[2], m[3], m[4]) // rgba(255, 0, 0, 1)
      : (m = reRgbaPercent.exec(format)) ? rgba$1(m[1] * 255 / 100, m[2] * 255 / 100, m[3] * 255 / 100, m[4]) // rgb(100%, 0%, 0%, 1)
      : (m = reHslPercent.exec(format)) ? hsla(m[1], m[2] / 100, m[3] / 100, 1) // hsl(120, 50%, 50%)
      : (m = reHslaPercent.exec(format)) ? hsla(m[1], m[2] / 100, m[3] / 100, m[4]) // hsla(120, 50%, 50%, 1)
      : named.hasOwnProperty(format) ? rgbn(named[format]) // eslint-disable-line no-prototype-builtins
      : format === "transparent" ? new Rgb(NaN, NaN, NaN, 0)
      : null;
}

function rgbn(n) {
  return new Rgb(n >> 16 & 0xff, n >> 8 & 0xff, n & 0xff, 1);
}

function rgba$1(r, g, b, a) {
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

const radians = Math.PI / 180;
const degrees$1 = 180 / Math.PI;

var A = -0.14861,
    B = +1.78277,
    C = -0.29227,
    D = -0.90649,
    E = +1.97294,
    ED = E * D,
    EB = E * B,
    BC_DA = B * C - D * A;

function cubehelixConvert(o) {
  if (o instanceof Cubehelix) return new Cubehelix(o.h, o.s, o.l, o.opacity);
  if (!(o instanceof Rgb)) o = rgbConvert(o);
  var r = o.r / 255,
      g = o.g / 255,
      b = o.b / 255,
      l = (BC_DA * b + ED * r - EB * g) / (BC_DA + ED - EB),
      bl = b - l,
      k = (E * (g - l) - C * bl) / D,
      s = Math.sqrt(k * k + bl * bl) / (E * l * (1 - l)), // NaN if l=0 or l=1
      h = s ? Math.atan2(k, bl) * degrees$1 - 120 : NaN;
  return new Cubehelix(h < 0 ? h + 360 : h, s, l, o.opacity);
}

function cubehelix$1(h, s, l, opacity) {
  return arguments.length === 1 ? cubehelixConvert(h) : new Cubehelix(h, s, l, opacity == null ? 1 : opacity);
}

function Cubehelix(h, s, l, opacity) {
  this.h = +h;
  this.s = +s;
  this.l = +l;
  this.opacity = +opacity;
}

define(Cubehelix, cubehelix$1, extend(Color, {
  brighter(k) {
    k = k == null ? brighter : Math.pow(brighter, k);
    return new Cubehelix(this.h, this.s, this.l * k, this.opacity);
  },
  darker(k) {
    k = k == null ? darker : Math.pow(darker, k);
    return new Cubehelix(this.h, this.s, this.l * k, this.opacity);
  },
  rgb() {
    var h = isNaN(this.h) ? 0 : (this.h + 120) * radians,
        l = +this.l,
        a = isNaN(this.s) ? 0 : this.s * l * (1 - l),
        cosh = Math.cos(h),
        sinh = Math.sin(h);
    return new Rgb(
      255 * (l + a * (A * cosh + B * sinh)),
      255 * (l + a * (C * cosh + D * sinh)),
      255 * (l + a * (E * cosh)),
      this.opacity
    );
  }
}));

/** Small screen-sized actions shared by the SVG and raster tree renderers. */
function createTreeNodeActions(host, { rotate, toggle, isCollapsed }) {
  const doc = host.ownerDocument;
  const panel = doc.createElement("div");
  panel.className = "cm-tree-node-actions";
  panel.hidden = true;
  panel.setAttribute("role", "group");
  panel.setAttribute("aria-label", "Tree node actions");
  const rotateButton = doc.createElement("button");
  const toggleButton = doc.createElement("button");
  rotateButton.type = toggleButton.type = "button";
  rotateButton.textContent = "Rotate";
  rotateButton.title = "Rotate branches";
  rotateButton.setAttribute("aria-label", "Rotate branches");
  panel.append(rotateButton, toggleButton);
  host.append(panel);
  let uid = null, timer = null;
  const cancelHide = () => { clearTimeout(timer); timer = null; };
  const hide = () => { cancelHide(); panel.hidden = true; uid = null; };
  const scheduleHide = () => { cancelHide(); timer = setTimeout(hide, 250); };
  panel.addEventListener("pointerenter", cancelHide);
  panel.addEventListener("pointerleave", scheduleHide);
  panel.addEventListener("focusin", cancelHide);
  panel.addEventListener("focusout", (event) => { if (!panel.contains(event.relatedTarget)) scheduleHide(); });
  panel.addEventListener("keydown", (event) => { if (event.key === "Escape") { event.stopPropagation(); hide(); } });
  rotateButton.addEventListener("click", () => { const target = uid; hide(); rotate(target); });
  toggleButton.addEventListener("click", () => { const target = uid; hide(); toggle(target); });
  return {
    show(event, nodeUid) {
      cancelHide();
      if (uid === nodeUid && !panel.hidden) return;
      uid = nodeUid;
      const collapsed = isCollapsed(uid);
      const action = collapsed ? "Expand rows" : "Collapse rows";
      toggleButton.textContent = collapsed ? "Expand" : "Collapse";
      toggleButton.title = action;
      toggleButton.setAttribute("aria-label", action);
      const hostRect = host.getBoundingClientRect();
      const rect = event.currentTarget?.getBoundingClientRect?.();
      const x = event.type === "focus" && rect ? rect.right : event.clientX;
      const y = event.type === "focus" && rect ? rect.top + rect.height / 2 : event.clientY;
      panel.hidden = false;
      panel.style.left = `${Math.max(0, Math.min(x - hostRect.left + 6, hostRect.width - panel.offsetWidth))}px`;
      panel.style.top = `${Math.max(0, Math.min(y - hostRect.top - panel.offsetHeight / 2, hostRect.height - panel.offsetHeight))}px`;
    },
    focus() { if (!panel.hidden) rotateButton.focus(); },
    hide, scheduleHide,
    dispose() { hide(); panel.remove(); },
  };
}

function clusterPairKey(left, right) {
  const a = JSON.stringify(left), b = JSON.stringify(right);
  return a < b ? `[${a},${b}]` : `[${b},${a}]`;
}

function endpointGeneId(endpoint) {
  return endpoint.kind === "span" ? undefined : endpoint.geneId ?? endpoint.uid;
}

function endpointLocus(endpoint, { genes, loci }) {
  return endpoint.kind === "span" ? loci?.get(endpoint.locusId) : genes.get(endpointGeneId(endpoint))?.locus;
}

/** Project a biological endpoint into the displayed locus coordinate system. */
function projectLinkEndpoint(endpoint, { genes, loci, scaleX, scaleGenes = true }) {
  if (endpoint.kind !== "span") {
    const gene = genes.get(endpointGeneId(endpoint));
    if (!gene) return null;
    const { display, locus } = gene;
    const start = scaleX(display.start) + locus.x, end = scaleX(display.end) + locus.x;
    return { locus, visible: gene.visible,
      anchors: display.strand === 1 ? [start, end, locus.y + locus.track.y] : [end, start, locus.y + locus.track.y] };
  }
  const locus = loci?.get(endpoint.locusId);
  if (!locus || !scaleGenes) return null;
  const origin = (locus.source.bio || locus.source).start;
  let start = endpoint.start - origin, end = endpoint.end - origin;
  if (locus.state.flipped) [start, end] = [locus.source.end - end, locus.source.end - start];
  const visible = start >= locus.state.start && end <= locus.state.end;
  const left = scaleX(start) + locus.x, right = scaleX(end) + locus.x;
  return { locus, visible, anchors: locus.state.flipped
    ? [right, left, locus.y + locus.track.y] : [left, right, locus.y + locus.track.y] };
}

/** Resolve endpoint geometry from a retained scene without rebuilding scales. */
function projectSceneEndpoint(endpoint, scene) {
  const locus = endpointLocus(endpoint, scene);
  if (!locus) return null;
  const length = locus.state.end - locus.state.start;
  if (!length) return null;
  const factor = (locus.worldEnd - locus.worldStart) / length;
  const scaleX = (value) => locus.worldStart - locus.x + (value - locus.state.start) * factor;
  return projectLinkEndpoint(endpoint, { ...scene, scaleX });
}

/** Keep each gene's directional endpoints together, with the upper row first. */
function orderLinkAnchors(query, target) {
  return query[2] > target[2] ? [...target, ...query] : [...query, ...target];
}

/** Move endpoints toward each other, leaving a gap around each gene row. */
function offsetLinkRows(anchors, inset = 0) {
  if (!anchors || !(inset > 0)) return anchors;
  const offset = Math.min(inset, Math.max(0, (anchors[5] - anchors[2]) / 2));
  return [anchors[0], anchors[1], anchors[2] + offset, anchors[3], anchors[4], anchors[5] - offset];
}

function linkRowInset(config) {
  return config?.link?.anchor === "edge"
    ? (config.gene?.shape?.bodyHeight ?? 0) / 2 + (config.gene?.shape?.tipHeight ?? 0) + (config.link.padding ?? 0)
    : 0;
}

function interpolateLinkOpacity(previous, next, amount, enabled = true) {
  const isRenderable = (link) => Boolean(enabled && link?.visible && link?.anchors);
  const from = isRenderable(previous) ? 1 : 0;
  const to = isRenderable(next) ? 1 : 0;
  return from + (to - from) * amount;
}

function interpolateLinkAnchors(previousScene, previous, nextScene, next, amount) {
  const inQueryOrder = (scene, link) => {
    if (!link?.anchors) return null;
    const queryY = scene && endpointLocus(link.source.query, scene)?.y;
    if (!Number.isFinite(queryY)) return link.anchors;
    const anchors = link.anchors;
    const queryFirst = Math.abs(anchors[2] - queryY) <= Math.abs(anchors[5] - queryY);
    return queryFirst ? anchors : [anchors[3], anchors[4], anchors[5], anchors[0], anchors[1], anchors[2]];
  };
  const from = inQueryOrder(previousScene, previous);
  const to = inQueryOrder(nextScene, next);
  if (!from) return to;
  if (!to) return from;
  return to.map((value, index) => from[index] + (value - from[index]) * amount);
}

function getLinkLabelPosition(
  [ax1, ax2, ay, bx1, bx2, by],
  position
) {
  const aMid = ax1 + (ax2 - ax1) / 2;
  const bMid = bx1 + (bx2 - bx1) / 2;
  return {
    x: aMid + (bMid - aMid) * position,
    y: ay + (by - ay) * position,
  };
}

function linkPathCommands(anchors, { asLine = false, straight = false } = {}) {
  if (!anchors) return [];
  const [ax1, ax2, ay, bx1, bx2, by] = anchors;
  const aMid = ax1 + (ax2 - ax1) / 2;
  const bMid = bx1 + (bx2 - bx1) / 2;
  const middle = ay + (by - ay) / 2;
  if (asLine) {
    return straight
      ? [["M", aMid, ay], ["L", bMid, by]]
      : [["M", aMid, ay], ["C", aMid, middle, bMid, middle, bMid, by]];
  }
  return straight
    ? [["M", ax1, ay], ["L", ax2, ay], ["L", bx2, by], ["L", bx1, by], ["L", ax1, ay], ["Z"]]
    : [
        ["M", ax2, ay],
        ["C", ax2, middle, bx2, middle, bx2, by],
        ["L", bx1, by],
        ["C", bx1, middle, ax1, middle, ax1, ay],
        ["Z"],
      ];
}

/** Trace the same link shape used by SVG onto a Canvas context. */
function traceLinkPath(context, anchors, style) {
  for (const [command, ...values] of linkPathCommands(anchors, style)) {
    if (command === "M") context.moveTo(...values);
    else if (command === "L") context.lineTo(...values);
    else if (command === "C") context.bezierCurveTo(...values);
    else context.closePath();
  }
}

function getLinkPath(anchors, style) {
  return linkPathCommands(anchors, style)
    .map(([command, ...values]) => `${command}${values.join(",")}`)
    .join("");
}

// A query captures both the link store and its index, so an older chart view
// continues to describe the links it was created with after a later edit.
const sources = new WeakMap();
function linkQuery(source, index, { visible = false } = {}) {
  const genes = index.linksByGeneId, pairs = index.linksByClusterPair;
  const geneById = index.geneById, locusById = index.locusById;
  const present = (endpoint) => endpoint.kind === "span"
    ? locusById.has(endpoint.locusId) : geneById.has(endpointGeneId(endpoint));
  const query = {
    get: (uid) => source.get(uid),
    has: (uid) => source.has(uid),
    values: () => source.values(),
    *forGene(uid) {
      for (const link of genes.records(uid)) {
        if (!visible || present(link.query) && present(link.target)) yield link;
      }
    },
    forClusters: (left, right) => pairs.records(clusterPairKey(left, right)),
  };
  // Position access lets the editor sort explicit columns without creating a
  // record for every row. Factorised sources intentionally remain streaming.
  if (typeof source.getAt === "function") {
    query.size = source.size;
    for (const name of ["getAt", "queryAt", "targetAt", "endpointAt", "identityAt", "labelAt"]) {
      query[name] = (...args) => source[name](...args);
    }
  }
  sources.set(query, source);
  return Object.freeze(query);
}

function linkQuerySource(value) { return sources.get(value) || value; }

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

function sameValue(a, b) {
  if (Object.is(a, b) || a === b) return true;
  if (!a || !b || typeof a !== "object" || typeof b !== "object" || Array.isArray(a) !== Array.isArray(b)) return false;
  const keys = Object.keys(a);
  return keys.length === Object.keys(b).length && keys.every((key) => Object.hasOwn(b, key) && sameValue(a[key], b[key]));
}

const sameArray = (one, two) => one === two || Array.isArray(one) && Array.isArray(two) &&
  one.length === two.length && one.every((value, index) => value === two[index]);

const isRecordId = (value) => typeof value === "string" ? Boolean(value.trim()) : Number.isFinite(value);

/** Compare computed coordinates while allowing only floating-point roundoff. */
const sameCoordinate = (a, b, c = 0, d = 0, e = 0) =>
  Number.isFinite(a) && Number.isFinite(b) && Number.isFinite(c) && Number.isFinite(d) && Number.isFinite(e) &&
  Math.abs(a - b) <= Number.EPSILON * 16 * Math.max(1, Math.abs(a), Math.abs(b), Math.abs(c), Math.abs(d), Math.abs(e));

const editableLinkFields = new Set(["label", "colour", "hidden", "identity"]);

function validateRecordFields(record, fail) {
  for (const field of ["name", "label", "subtitle"]) {
    if (record[field] != null && typeof record[field] !== "string") fail(`${field} must be text or null`);
  }
  if (record.colour != null && (typeof record.colour !== "string" || !color(record.colour))) fail("colour must be a CSS colour or null");
  if (record.hidden !== undefined && typeof record.hidden !== "boolean") fail("hidden must be boolean");
  if (record.identity !== undefined && (!Number.isFinite(record.identity) || record.identity < 0 || record.identity > 1)) {
    fail("identity must be a number from 0 to 1");
  }
}

function validateMarkerFields(feature, fail) {
  if (feature.markerHeight !== undefined && (!Number.isFinite(feature.markerHeight) || feature.markerHeight <= 0)) fail("markerHeight must be positive and finite");
  if (feature.markerSide !== undefined && !["above", "below"].includes(feature.markerSide)) fail("markerSide must be above or below");
  if (feature.markerLabelAnchor !== undefined && !["start", "middle", "end"].includes(feature.markerLabelAnchor)) fail("markerLabelAnchor must be start, middle or end");
  if (feature.markerLabelAngle !== undefined && !Number.isFinite(feature.markerLabelAngle)) fail("markerLabelAngle must be finite");
}

// Immutable columnar link table for canonical, ordered Clinker link IDs.
// Inputs are copied: callers can mutate their arrays without affecting a chart
// or an old scene. Sparse edit overlays share the immutable columns.
const sharedColumns = Symbol("shared compact columns");
const transferredColumns = Symbol("transferred compact columns");
const recordColumns = Symbol("columns built from validated records");
function validateCompactColumns({ genes, query, target, identity, similarity, spans = null, ids = null } = {}) {
  if (!Array.isArray(genes) || !genes.every(isRecordId)) {
    throw new TypeError("Compact links require a gene ID dictionary.");
  }
  if (!(query instanceof Uint32Array) || !(target instanceof Uint32Array) ||
      !(identity instanceof Float64Array || identity instanceof Float32Array) ||
      !(similarity instanceof Float64Array || similarity instanceof Float32Array) ||
      query.length !== target.length || query.length !== identity.length || query.length !== similarity.length) {
    throw new TypeError("Compact link columns must be equal-length Uint32 and Float32/Float64 arrays.");
  }
  if (ids !== null && (!Array.isArray(ids) || ids.length !== query.length || !ids.every(isRecordId) || new Set(ids).size !== ids.length)) {
    throw new TypeError("Compact link IDs must be unique record IDs matching the columns.");
  }
  if (spans && (!Array.isArray(spans.loci) || !spans.loci.every(isRecordId) ||
      !(spans.kinds instanceof Uint8Array) || !(spans.orientation instanceof Int8Array) ||
      ![spans.queryStart, spans.queryEnd, spans.targetStart, spans.targetEnd].every((column) => column instanceof Float64Array) ||
      [spans.kinds, spans.orientation, spans.queryStart, spans.queryEnd, spans.targetStart, spans.targetEnd].some((column) => column.length !== query.length))) {
    throw new TypeError("Compact span columns must have matching lengths and a locus dictionary.");
  }
  const validSpan = (start, end) => Number.isSafeInteger(start) && Number.isSafeInteger(end) && start >= 0 && end > start;
  for (let i = 0; i < query.length; i++) {
    const kinds = spans?.kinds[i] || 0;
    if (kinds > 3 || query[i] >= (kinds & 1 ? spans.loci.length : genes.length) ||
        target[i] >= (kinds & 2 ? spans.loci.length : genes.length) ||
        (kinds & 1 && !validSpan(spans.queryStart[i], spans.queryEnd[i])) ||
        (kinds & 2 && !validSpan(spans.targetStart[i], spans.targetEnd[i])) ||
        (spans && spans.orientation[i] !== 0 && spans.orientation[i] !== 1 && spans.orientation[i] !== -1) || !Number.isFinite(identity[i]) ||
        identity[i] < 0 || identity[i] > 1 || !Number.isFinite(similarity[i])) {
      throw new TypeError(`Invalid compact link at position ${i}.`);
    }
  }
}
class CompactLinkStore {
  static get supportsFloat32Scores() { return true; }
  #genes; #query; #target; #identity; #similarity; #spans; #ids; #idPositions; #extras; #overrides; #deleted; #fingerprint; #activePositions;
  constructor(input, mode = null) {
    if (mode === sharedColumns) {
      this.#genes = input.#genes; this.#query = input.#query; this.#target = input.#target;
      this.#identity = input.#identity; this.#similarity = input.#similarity;
      this.#spans = input.#spans;
      this.#ids = input.#ids; this.#idPositions = input.#idPositions;
      this.#extras = input.#extras;
      this.#overrides = new Map(input.#overrides);
      this.#deleted = input.#deleted.slice();
      this.#fingerprint = input.#fingerprint;
      this.#activePositions = input.#activePositions;
      return;
    }
    const { genes, query, target, identity, similarity, spans = null, ids = null } = input;
    // Transferred columns have already been validated before ownership moved.
    if (mode !== transferredColumns && mode !== recordColumns) validateCompactColumns({ genes, query, target, identity, similarity, spans, ids });
    this.#ids = ids && Object.freeze([...ids]);
    this.#idPositions = ids && new Map(ids.map((uid, position) => [uid, position]));
    this.#genes = Object.freeze([...genes]);
    const own = mode === transferredColumns || mode === recordColumns;
    this.#query = own ? query : query.slice();
    this.#target = own ? target : target.slice();
    this.#identity = own ? identity : identity.slice();
    this.#similarity = own ? similarity : similarity.slice();
    this.#spans = spans && { loci: Object.freeze([...spans.loci]), ...Object.fromEntries(
      ["kinds", "orientation", "queryStart", "queryEnd", "targetStart", "targetEnd"].map((key) => [key, own ? spans[key] : spans[key].slice()])) };
    this.#extras = mode === recordColumns ? input.extras : null;
    this.#overrides = new Map();
    this.#deleted = [];
    this.#fingerprint = null;
    this.#activePositions = null;
  }
  // Explicit ownership transfer avoids the second copy of large columns.
  // All views of the transferred buffers in the caller become detached.
  static fromTransferred(input) {
    const { genes, query, target, identity, similarity, spans = null, ids = null } = input || {};
    validateCompactColumns({ genes, query, target, identity, similarity, spans, ids });
    const columns = [query, target, identity, similarity, ...(spans ? [spans.kinds, spans.orientation, spans.queryStart, spans.queryEnd, spans.targetStart, spans.targetEnd] : [])];
    if (columns.some((column) => !(column.buffer instanceof ArrayBuffer))) {
      throw new TypeError("Compact link transfer requires transferable ArrayBuffers.");
    }
    const moved = structuredClone({ query, target, identity, similarity, spans },
      { transfer: [...new Set(columns.map((column) => column.buffer))] });
    return new CompactLinkStore({ genes, ids, ...moved }, transferredColumns);
  }
  get size() { return this.#query.length - this.#deleted.length; }
  get geneCount() { return this.#genes.length; }
  get hasSpans() { return Boolean(this.#spans); }
  geneAt(position) { return this.#genes[position]; }
  get locusCount() { return this.#spans?.loci.length ?? 0; }
  locusAt(position) { return this.#spans?.loci[position]; }
  endpointKindsAt(position) { return this.#spans?.kinds[this.#physicalAt(position)] ?? 0; }
  get byteLength() { return this.#query.byteLength + this.#target.byteLength + this.#identity.byteLength + this.#similarity.byteLength +
    (this.#spans ? ["kinds", "orientation", "queryStart", "queryEnd", "targetStart", "targetEnd"].reduce((sum, key) => sum + this.#spans[key].byteLength, 0) : 0); }
  #deletedBefore(position) {
    let low = 0, high = this.#deleted.length;
    while (low < high) { const middle = (low + high) >>> 1;
      if (this.#deleted[middle] < position) low = middle + 1; else high = middle; }
    return low;
  }
  #physicalForUid(uid) {
    if (this.#idPositions) return this.#idPositions.get(uid);
    if (typeof uid !== "string" || !/^link-(0|[1-9]\d*)$/.test(uid)) return undefined;
    const position = Number(uid.slice(5));
    return Number.isSafeInteger(position) && position < this.#query.length ? position : undefined;
  }
  #physicalAt(position) {
    if (!Number.isInteger(position) || position < 0 || position >= this.size) return undefined;
    if (!this.#deleted.length) return position;
    if (this.#deleted.length === 1) return position < this.#deleted[0] ? position : position + 1;
    if (this.#deleted.length > 128) {
      if (!this.#activePositions) {
        const positions = new Uint32Array(this.size);
        let removed = 0, next = 0;
        for (let physical = 0; physical < this.#query.length; physical++) {
          if (this.#deleted[removed] === physical) removed++;
          else positions[next++] = physical;
        }
        this.#activePositions = positions;
      }
      return this.#activePositions[position];
    }
    let low = position, high = position + this.#deleted.length;
    while (low < high) {
      const middle = Math.floor((low + high) / 2);
      if (middle - this.#deletedBefore(middle + 1) < position) low = middle + 1;
      else high = middle;
    }
    return low;
  }
  order(uid) {
    const position = this.#physicalForUid(uid);
    if (position === undefined) return undefined;
    const removedBefore = this.#deletedBefore(position);
    return this.#deleted[removedBefore] === position ? undefined : position - removedBefore;
  }
  has(uid) { return this.order(uid) !== undefined; }
  #uidForPhysical(position) { return this.#ids ? this.#ids[position] : `link-${position}`; }
  uidAt(position) { const physical = this.#physicalAt(position); return physical === undefined ? undefined : this.#uidForPhysical(physical); }
  queryIndexAt(position) { const physical = this.#physicalAt(position); return this.#query[physical]; }
  targetIndexAt(position) { const physical = this.#physicalAt(position); return this.#target[physical]; }
  queryAt(position) { const physical = this.#physicalAt(position); return this.#spans?.kinds[physical] & 1 ? undefined : this.#genes[this.#query[physical]]; }
  targetAt(position) { const physical = this.#physicalAt(position); return this.#spans?.kinds[physical] & 2 ? undefined : this.#genes[this.#target[physical]]; }
  queryLocusAt(position) { const physical = this.#physicalAt(position); return this.#spans?.kinds[physical] & 1 ? this.#spans.loci[this.#query[physical]] : undefined; }
  targetLocusAt(position) { const physical = this.#physicalAt(position); return this.#spans?.kinds[physical] & 2 ? this.#spans.loci[this.#target[physical]] : undefined; }
  #endpointAtPhysical(physical, side) {
    const original = this.#extras?.get(physical)?.[side];
    if (original) return clonePlainValue(original);
    const query = side === "query", span = this.#spans && (this.#spans.kinds[physical] & (query ? 1 : 2));
    const index = (query ? this.#query : this.#target)[physical];
    return span ? { kind: "span", locusId: this.#spans.loci[index], start: this.#spans[`${side}Start`][physical], end: this.#spans[`${side}End`][physical] }
      : { uid: this.#genes[index] };
  }
  endpointAt(position, side) {
    const physical = this.#physicalAt(position);
    return physical === undefined ? undefined : this.#endpointAtPhysical(physical, side);
  }
  similarityAt(position) { const physical = this.#physicalAt(position), value = this.#similarity[physical]; return Number.isNaN(value) ? this.#extras?.get(physical)?.fields?.similarity : value; }
  identityAt(position) {
    const physical = this.#physicalAt(position), changes = this.#overrides.get(physical);
    const value = changes && Object.hasOwn(changes, "identity") ? changes.identity : this.#identity[physical];
    return Number.isNaN(value) ? undefined : value;
  }
  hiddenAt(position) { const physical = this.#physicalAt(position), changes = this.#overrides.get(physical); return changes && Object.hasOwn(changes, "hidden") ? changes.hidden : this.#extras?.get(physical)?.fields?.hidden; }
  labelAt(position) { const physical = this.#physicalAt(position), changes = this.#overrides.get(physical); return changes && Object.hasOwn(changes, "label") ? changes.label : this.#extras?.get(physical)?.fields?.label; }
  getAt(position) {
    const physical = this.#physicalAt(position);
    if (physical === undefined) return undefined;
    return this.#recordAtPhysical(physical);
  }
  #recordAtPhysical(physical) {
    return { uid: this.#uidForPhysical(physical), query: this.#endpointAtPhysical(physical, "query"),
      target: this.#endpointAtPhysical(physical, "target"), ...(this.#spans?.orientation[physical] ? { orientation: this.#spans.orientation[physical] } : {}),
      ...(Number.isNaN(this.#identity[physical]) ? {} : { identity: this.#identity[physical] }),
      ...(Number.isNaN(this.#similarity[physical]) ? {} : { similarity: this.#similarity[physical] }),
      ...clonePlainValue(this.#extras?.get(physical)?.fields), ...this.#overrides.get(physical) };
  }
  get(uid) { const position = this.order(uid); return position === undefined ? undefined : this.getAt(position); }
  restoreRecord(uid) { return { index: this.order(uid), link: this.get(uid) }; }
  forEachGroupConnection(visit, join, availableGenes = null) {
    for (let i = 0; i < this.size; i++) {
      const query = this.queryAt(i), target = this.targetAt(i);
      if (query === undefined || target === undefined || availableGenes && (!availableGenes.has(query) || !availableGenes.has(target))) continue;
      visit(query); visit(target); join(query, target);
    }
  }
  identityExtent(availableGenes, availableLoci) {
    let min = Infinity, max = -Infinity;
    for (let i = 0; i < this.size; i++) {
      const query = this.queryAt(i), target = this.targetAt(i);
      if (!(query === undefined ? availableLoci.has(this.queryLocusAt(i)) : availableGenes.has(query)) ||
          !(target === undefined ? availableLoci.has(this.targetLocusAt(i)) : availableGenes.has(target))) continue;
      const value = Number(this.identityAt(i));
      if (Number.isFinite(value)) { min = Math.min(min, value); max = Math.max(max, value); }
    }
    return min === Infinity ? null : [min, max];
  }
  // A deterministic checksum catches an accidentally mismatched base on load.
  // It is not a cryptographic integrity or authenticity guarantee.
  get fingerprint() {
    if (this.#fingerprint) return this.#fingerprint;
    let one = 0x811c9dc5, two = 0x9e3779b9;
    const add = (word) => { one = Math.imul(one ^ word, 0x01000193); two = Math.imul(two ^ word, 0x85ebca6b); };
    const bytes = new DataView(new ArrayBuffer(8));
    // JSON serializes -0 as 0, so both must produce the same durable identity.
    const addNumber = (value) => {
      bytes.setFloat64(0, value === 0 ? 0 : value, true);
      add(bytes.getUint32(0, true)); add(bytes.getUint32(4, true));
    };
    add(this.#genes.length); add(this.#query.length);
    const addId = (uid) => { if (typeof uid === "number") { add(0xffffffff); addNumber(uid); } else { add(uid.length); for (let i = 0; i < uid.length; i++) add(uid.charCodeAt(i)); } };
    for (const uid of this.#genes) addId(uid);
    for (let i = 0; i < this.#query.length; i++) {
      add(this.#query[i]); add(this.#target[i]);
      addNumber(this.#identity[i]); addNumber(this.#similarity[i]);
    }
    if (this.#spans) {
      add(this.#spans.loci.length);
      for (const uid of this.#spans.loci) addId(uid);
      for (let i = 0; i < this.#query.length; i++) {
        add(this.#spans.kinds[i]); add(this.#spans.orientation[i]);
        if (this.#spans.kinds[i] & 1) { addNumber(this.#spans.queryStart[i]); addNumber(this.#spans.queryEnd[i]); }
        if (this.#spans.kinds[i] & 2) { addNumber(this.#spans.targetStart[i]); addNumber(this.#spans.targetEnd[i]); }
      }
    }
    if (this.#ids) { add(this.#ids.length); for (const uid of this.#ids) addId(uid); }
    if (this.#extras?.size) {
      for (const [position, extra] of this.#extras) {
        add(position);
        const encoded = JSON.stringify(extra, (_key, value) => value === undefined ? { "\u0000undefined": true } : value);
        for (let i = 0; i < encoded.length; i++) add(encoded.charCodeAt(i));
      }
    }
    return this.#fingerprint = `cl1-${(one >>> 0).toString(16).padStart(8, "0")}${(two >>> 0).toString(16).padStart(8, "0")}`;
  }
  get isUnedited() { return this.#deleted.length === 0 && this.#overrides.size === 0; }
  sharesBase(other) {
    return other instanceof CompactLinkStore && this.#query === other.#query && this.#target === other.#target &&
      this.#identity === other.#identity && this.#similarity === other.#similarity && this.#genes === other.#genes && this.#spans === other.#spans && this.#ids === other.#ids;
  }
  // Only durable edits are saved: deleted records need no presentation overlay.
  snapshotEdits() {
    const deleted = this.#deleted.slice();
    const updates = [];
    for (const [position, changes] of [...this.#overrides].sort((a, b) => a[0] - b[0])) {
      if (this.#deleted[this.#deletedBefore(position)] === position) continue;
      const fields = Object.entries(changes).map(([key, value]) => value === undefined ? [key] : [key, value]);
      if (fields.length) updates.push([position, fields]);
    }
    return { version: 1, base: this.fingerprint, deleted, updates };
  }
  applyEdits(snapshot) {
    if (!this.isUnedited || !isPlainObject(snapshot) || snapshot.version !== 1 ||
        !Array.isArray(snapshot.deleted) || !Array.isArray(snapshot.updates)) {
      throw new TypeError("Invalid compact link edit snapshot or edited base.");
    }
    if (snapshot.base !== this.fingerprint) throw new TypeError("Compact link snapshot does not match its base table.");
    const removed = new Set();
    for (const position of snapshot.deleted) {
      if (!Number.isInteger(position) || position < 0 || position >= this.size || removed.has(position)) {
        throw new TypeError("Invalid compact link deletion snapshot.");
      }
      removed.add(position);
    }
    const seen = new Set(), updates = [];
    for (const entry of snapshot.updates) {
      if (!Array.isArray(entry) || entry.length !== 2 || !Number.isInteger(entry[0]) || entry[0] < 0 ||
          entry[0] >= this.size || removed.has(entry[0]) || seen.has(entry[0]) || !Array.isArray(entry[1]) || !entry[1].length) {
        throw new TypeError("Invalid compact link update snapshot.");
      }
      seen.add(entry[0]);
      const changes = {};
      for (const field of entry[1]) {
        if (!Array.isArray(field) || field.length < 1 || field.length > 2 || !editableLinkFields.has(field[0]) || Object.hasOwn(changes, field[0])) {
          throw new TypeError("Invalid compact link update field.");
        }
        changes[field[0]] = field.length === 1 ? undefined : field[1];
      }
      updates.push({ uid: this.#uidForPhysical(entry[0]), changes });
    }
    return this.withUpdates(updates).withDeleted([...removed].map((position) => this.#uidForPhysical(position)));
  }
  // Return a new view so older scenes and history retain their original data.
  withUpdates(updates) {
    if (!Array.isArray(updates)) throw new TypeError("Compact link updates must be an array.");
    const next = new CompactLinkStore(this, sharedColumns);
    for (const { uid, changes } of updates) {
      const position = this.order(uid);
      if (position === undefined) throw new TypeError(`Unknown compact link ID ${uid}.`);
      if (!isPlainObject(changes) || !Object.keys(changes).length || Object.keys(changes).some((key) => !editableLinkFields.has(key))) {
        throw new TypeError("Compact link update contains unsupported fields.");
      }
      validateRecordFields(changes, (message) => { throw new TypeError(`Invalid compact link update: ${message}.`); });
      const physical = this.#physicalForUid(uid);
      next.#overrides.set(physical, { ...next.#overrides.get(physical), ...changes });
    }
    return next;
  }
  withDeleted(ids) {
    if (!Array.isArray(ids)) throw new TypeError("Compact link deletion requires IDs.");
    const next = new CompactLinkStore(this, sharedColumns), removed = new Set(next.#deleted);
    for (const uid of ids) {
      if (!this.has(uid)) throw new TypeError(`Unknown compact link ID ${uid}.`);
      removed.add(this.#physicalForUid(uid));
    }
    next.#deleted = [...removed].sort((a, b) => a - b);
    next.#activePositions = null;
    return next;
  }
  filterEndpoints(geneIds, locusIds = new Set()) {
    const next = new CompactLinkStore(this, sharedColumns), removed = [...this.#deleted];
    for (let position = 0; position < this.size; position++) {
      const physical = this.#physicalAt(position), kinds = this.#spans?.kinds[physical] || 0;
      const query = kinds & 1 ? locusIds.has(this.#spans.loci[this.#query[physical]]) : geneIds.has(this.#genes[this.#query[physical]]);
      const target = kinds & 2 ? locusIds.has(this.#spans.loci[this.#target[physical]]) : geneIds.has(this.#genes[this.#target[physical]]);
      if (!query || !target) removed.push(physical);
    }
    next.#deleted = removed.sort((a, b) => a - b);
    next.#activePositions = null;
    return next;
  }
  withRestored(records) {
    if (!Array.isArray(records)) throw new TypeError("Compact link restoration requires records.");
    const next = new CompactLinkStore(this, sharedColumns);
    for (const { index, link } of records) {
      const physical = next.#physicalForUid(link?.uid), deletedIndex = physical === undefined ? -1 : next.#deleted.indexOf(physical);
      const immutable = (record) => Object.fromEntries(Object.entries(record).filter(([key]) => !editableLinkFields.has(key)));
      if (deletedIndex < 0 || !sameValue(immutable(link), immutable(next.#recordAtPhysical(physical)))) {
        throw new TypeError("Compact links can only restore deleted canonical records.");
      }
      next.#deleted.splice(deletedIndex, 1);
      next.#activePositions = null;
      if (next.order(link.uid) !== Math.min(index, next.size - 1)) throw new TypeError("Compact link restoration would change canonical order.");
      const changes = Object.fromEntries(Object.entries(link).filter(([key]) => editableLinkFields.has(key)));
      validateRecordFields(changes, (message) => { throw new TypeError(`Invalid compact link restoration: ${message}.`); });
      next.#overrides.set(physical, changes);
    }
    return next;
  }
  *keys() { for (let i = 0; i < this.size; i++) yield this.uidAt(i); }
  *values() { for (let i = 0; i < this.size; i++) yield this.getAt(i); }
  *entries() { for (let i = 0; i < this.size; i++) { const link = this.getAt(i); yield [link.uid, link]; } }
  [Symbol.iterator]() { return this.entries(); }
}

// Called after chart-data validation. Keep only non-column fields and
// noncanonical endpoint shapes as sparse, chart-owned records.
function linkStoreFromRecords(records) {
  const n = records.length, genes = [], loci = [], geneIndex = new Map(), locusIndex = new Map();
  const query = new Uint32Array(n), target = new Uint32Array(n);
  const identity = new Float64Array(n), similarity = new Float64Array(n), ids = records.map((link) => link.uid);
  const needsSpans = records.some((link) => link.query.kind === "span" || link.target.kind === "span" || link.orientation !== undefined);
  const spans = needsSpans ? { loci, kinds: new Uint8Array(n), orientation: new Int8Array(n),
    queryStart: new Float64Array(n), queryEnd: new Float64Array(n), targetStart: new Float64Array(n), targetEnd: new Float64Array(n) } : null;
  const extras = new Map();
  const index = (value, values, map) => {
    if (!map.has(value)) { map.set(value, values.length); values.push(value); }
    return map.get(value);
  };
  for (let i = 0; i < n; i++) {
    const link = records[i], extra = {};
    const fields = Object.fromEntries(Object.entries(link).filter(([key]) => !["uid", "query", "target", "identity", "similarity", "orientation"].includes(key)));
    if (Object.keys(fields).length) extra.fields = clonePlainValue(fields);
    for (const [side, column, bit] of [["query", query, 1], ["target", target, 2]]) {
      const endpoint = link[side];
      if (endpoint.kind === "span") {
        column[i] = index(endpoint.locusId, loci, locusIndex); spans.kinds[i] |= bit;
        spans[`${side}Start`][i] = endpoint.start; spans[`${side}End`][i] = endpoint.end;
        if (Object.keys(endpoint).some((key) => !["kind", "locusId", "start", "end"].includes(key))) extra[side] = clonePlainValue(endpoint);
      } else {
        column[i] = index(endpointGeneId(endpoint), genes, geneIndex);
        if (Object.keys(endpoint).length !== 1 || !Object.hasOwn(endpoint, "uid")) extra[side] = clonePlainValue(endpoint);
      }
    }
    identity[i] = link.identity === undefined ? NaN : link.identity;
    similarity[i] = typeof link.similarity === "number" && Number.isFinite(link.similarity) ? link.similarity : NaN;
    if (Object.hasOwn(link, "identity") && link.identity === undefined) (extra.fields ??= {}).identity = undefined;
    if (Object.hasOwn(link, "similarity") && Number.isNaN(similarity[i])) (extra.fields ??= {}).similarity = clonePlainValue(link.similarity);
    if (Object.hasOwn(link, "orientation") && link.orientation === undefined) (extra.fields ??= {}).orientation = undefined;
    if (spans) spans.orientation[i] = link.orientation || 0;
    if (Object.keys(extra).length) extras.set(i, extra);
  }
  const canonicalIds = ids.every((uid, position) => uid === `link-${position}`);
  return new CompactLinkStore({ genes, query, target, identity, similarity, spans, ids: canonicalIds ? null : ids, extras }, recordColumns);
}

const transferColumns = Symbol("transfer columns");
const sharedBase = Symbol("shared base");
const linkPrefix = "factorised:";
const littleEndian = new Uint8Array(new Uint32Array([1]).buffer)[0] === 1;

// JSON encodes types and escaping as well as the two separate IDs.
function factorisedLinkId(query, target) {
  if (!isRecordId(query) || !isRecordId(target)) throw new TypeError("Factorised links require valid gene IDs.");
  return linkPrefix + JSON.stringify([query, target]);
}

// Internal building block for sequence-derived links. Cluster ranks refer to
// the original analysis order, never to the current display order.
class FactorisedMatches {
  #genes; #geneIndex; #geneSet; #ranks; #offsets; #members; #query; #target; #identity; #similarity;
  #setsByCluster; #matchOffsets; #matchPositions; #targetOffsets; #targetPositions; #ranges;
  #updates; #deleted; #fingerprint;

  constructor(input, mode = null) {
    if (mode === sharedBase) {
      this.#genes = input.#genes; this.#geneIndex = input.#geneIndex; this.#geneSet = input.#geneSet;
      this.#ranks = input.#ranks; this.#offsets = input.#offsets; this.#members = input.#members;
      this.#query = input.#query; this.#target = input.#target; this.#identity = input.#identity; this.#similarity = input.#similarity;
      this.#setsByCluster = input.#setsByCluster; this.#matchOffsets = input.#matchOffsets;
      this.#matchPositions = input.#matchPositions; this.#targetOffsets = input.#targetOffsets;
      this.#targetPositions = input.#targetPositions; this.#ranges = input.#ranges;
      this.#updates = new Map(input.#updates); this.#deleted = new Set(input.#deleted);
      this.#fingerprint = input.#fingerprint;
      return;
    }
    const { genes, geneClusterRanks, setOffsets, setGenes, querySet, targetSet, identity, similarity } = input;
    const invalid = (message) => { throw new TypeError(`Invalid factorised matches: ${message}.`); };
    if (!Array.isArray(genes) || !genes.every(isRecordId) || new Set(genes).size !== genes.length) invalid("gene IDs must be unique");
    if (!(geneClusterRanks instanceof Uint32Array) || geneClusterRanks.length !== genes.length) invalid("gene cluster ranks must match genes");
    for (let i = 1; i < geneClusterRanks.length; i++) {
      if (geneClusterRanks[i] < geneClusterRanks[i - 1]) invalid("gene cluster ranks must follow original analysis order");
    }
    if (!(setOffsets instanceof Uint32Array) || !setOffsets.length || !(setGenes instanceof Uint32Array) ||
        setOffsets[0] !== 0 || setOffsets[setOffsets.length - 1] !== setGenes.length) invalid("invalid set offsets");
    const count = setOffsets.length - 1;
    if (!(querySet instanceof Uint32Array) || !(targetSet instanceof Uint32Array) ||
        !(identity instanceof Float32Array) || !(similarity instanceof Float32Array) ||
        [targetSet, identity, similarity].some((column) => column.length !== querySet.length)) invalid("match columns must have equal lengths and expected types");

    const geneSet = new Uint32Array(genes.length); geneSet.fill(0xffffffff);
    const ranges = [], setsByCluster = new Map();
    for (let set = 0; set < count; set++) {
      const start = setOffsets[set], end = setOffsets[set + 1];
      if (start > end || end > setGenes.length) invalid("set offsets must be nondecreasing");
      const byCluster = new Map();
      let previous = -1;
      for (let i = start; i < end; i++) {
        const gene = setGenes[i];
        if (gene >= genes.length || geneSet[gene] !== 0xffffffff || gene <= previous) invalid("set members must be unique and in original gene order");
        geneSet[gene] = set; previous = gene;
        const rank = geneClusterRanks[gene];
        let range = byCluster.get(rank);
        if (!range) {
          range = { start: i, end: i + 1 }; byCluster.set(rank, range);
          let sets = setsByCluster.get(rank);
          if (!sets) setsByCluster.set(rank, sets = []);
          sets.push(set);
        } else range.end = i + 1;
      }
      ranges.push(byCluster);
    }
    const matchOffsets = new Uint32Array(count + 1), targetOffsets = new Uint32Array(count + 1);
    for (let i = 0; i < querySet.length; i++) {
      const query = querySet[i], target = targetSet[i];
      if (query >= count || target >= count) invalid("match set index out of bounds");
      if (!Number.isFinite(identity[i]) || !Number.isFinite(similarity[i]) || identity[i] < 0 || identity[i] > similarity[i] || similarity[i] > 1) invalid("invalid match scores");
      if (matchOffsets[query + 1] === 0xffffffff) invalid("too many matches");
      matchOffsets[query + 1]++;
      if (targetOffsets[target + 1] === 0xffffffff) invalid("too many matches");
      targetOffsets[target + 1]++;
    }
    const indexMatches = (sets, offsets) => {
      for (let set = 0; set < count; set++) {
        const next = offsets[set] + offsets[set + 1];
        if (next > 0xffffffff) invalid("too many matches");
        offsets[set + 1] = next;
      }
      const positions = new Uint32Array(sets.length), nextPosition = offsets.slice();
      for (let i = 0; i < sets.length; i++) positions[nextPosition[sets[i]]++] = i;
      return positions;
    };
    const positions = indexMatches(querySet, matchOffsets), targetPositions = indexMatches(targetSet, targetOffsets);
    for (let set = 0; set < count; set++) {
      const targets = new Set();
      for (let i = matchOffsets[set]; i < matchOffsets[set + 1]; i++) {
        const target = targetSet[positions[i]];
        if (targets.has(target)) invalid("duplicate directed set pair");
        targets.add(target);
      }
    }
    let columns = { geneClusterRanks, setOffsets, setGenes, querySet, targetSet, identity, similarity };
    if (mode === transferColumns) {
      const arrays = Object.values(columns);
      if (arrays.some((column) => !(column.buffer instanceof ArrayBuffer))) invalid("transfer requires ArrayBuffers");
      columns = structuredClone(columns, { transfer: [...new Set(arrays.map((column) => column.buffer))] });
    } else columns = Object.fromEntries(Object.entries(columns).map(([key, value]) => [key, value.slice()]));
    this.#genes = [...genes]; this.#geneIndex = new Map(genes.map((id, i) => [id, i])); this.#geneSet = geneSet;
    this.#ranks = columns.geneClusterRanks; this.#offsets = columns.setOffsets; this.#members = columns.setGenes;
    this.#query = columns.querySet; this.#target = columns.targetSet;
    this.#identity = columns.identity; this.#similarity = columns.similarity;
    this.#setsByCluster = setsByCluster; this.#matchOffsets = matchOffsets; this.#matchPositions = positions;
    this.#targetOffsets = targetOffsets; this.#targetPositions = targetPositions; this.#ranges = ranges;
    this.#updates = new Map(); this.#deleted = new Set();
    this.#fingerprint = null;
  }

  // Validation happens before ownership moves; all caller views are detached.
  static fromTransferred(input) { return new FactorisedMatches(input, transferColumns); }

  // Provide independently owned chunks so an archive writer can save the
  // immutable base without allocating another full set of columns.
  get genes() { return this.#genes.slice(); }
  get isUnedited() { return !this.#updates.size && !this.#deleted.size; }
  sharesBase(other) {
    return other instanceof FactorisedMatches && this.#members === other.#members && this.#ranks === other.#ranks &&
      this.#offsets === other.#offsets && this.#query === other.#query && this.#target === other.#target &&
      this.#identity === other.#identity && this.#similarity === other.#similarity;
  }
  // Like CompactLinkStore's fingerprint, this is a mismatch check, not an
  // authentication or cryptographic integrity guarantee.
  get fingerprint() {
    if (this.#fingerprint) return this.#fingerprint;
    let first = 0x811c9dc5, second = 0x9e3779b9;
    const add = (bytes) => { for (let i = 0; i < bytes.length; i++) {
      const byte = bytes[i];
      first = Math.imul(first ^ byte, 0x01000193); second = Math.imul(second ^ byte, 0x85ebca6b);
    } };
    add(new TextEncoder().encode(JSON.stringify(this.#genes)));
    for (const [name, length] of Object.entries(this.columnLengths)) {
      add(new TextEncoder().encode(`${name}:${length};`));
      for (const chunk of this.columnChunks(name)) add(chunk);
    }
    return this.#fingerprint = `fm1-${(first >>> 0).toString(16).padStart(8, "0")}${(second >>> 0).toString(16).padStart(8, "0")}`;
  }
  get columnLengths() {
    return { geneClusterRanks: this.#ranks.length, setOffsets: this.#offsets.length,
      setGenes: this.#members.length, querySet: this.#query.length, targetSet: this.#target.length,
      identity: this.#identity.length, similarity: this.#similarity.length };
  }

  // A data-derived colour scale needs score extrema, not the expanded links.
  identityExtent(availableGenes = null) {
    const minimumRank = new Float64Array(this.#offsets.length - 1).fill(Infinity);
    const maximumRank = new Float64Array(this.#offsets.length - 1).fill(-Infinity);
    for (let set = 0; set < minimumRank.length; set++) {
      for (let i = this.#offsets[set]; i < this.#offsets[set + 1]; i++) {
        const gene = this.#members[i];
        if (availableGenes && !availableGenes.has(this.#genes[gene])) continue;
        minimumRank[set] = Math.min(minimumRank[set], this.#ranks[gene]);
        maximumRank[set] = Math.max(maximumRank[set], this.#ranks[gene]);
      }
    }
    const changed = new Map();
    for (const uid of new Set([...this.#deleted, ...this.#updates.keys()])) {
      const position = this.#find(uid);
      if (!position) continue;
      let ids = changed.get(position[0]);
      if (!ids) changed.set(position[0], ids = new Set());
      ids.add(uid);
    }
    let min = Infinity, max = -Infinity;
    const include = (identity) => {
      if (!Number.isFinite(identity)) return;
      min = Math.min(min, identity); max = Math.max(max, identity);
    };
    for (const [uid] of this.#updates) {
      const link = this.get(uid);
      if (link && (!availableGenes || availableGenes.has(link.query.uid) && availableGenes.has(link.target.uid))) include(link.identity);
    }
    for (let match = 0; match < this.#query.length; match++) {
      const query = this.#query[match], target = this.#target[match];
      if (!(minimumRank[query] < maximumRank[target])) continue;
      const touched = changed.get(match);
      if (!touched) { include(this.#identity[match]); continue; }
      let unchanged = false;
      for (let q = this.#offsets[query]; q < this.#offsets[query + 1] && !unchanged; q++) {
        const queryGene = this.#members[q], queryId = this.#genes[queryGene];
        if (availableGenes && !availableGenes.has(queryId)) continue;
        for (let t = this.#offsets[target]; t < this.#offsets[target + 1]; t++) {
          const targetGene = this.#members[t], targetId = this.#genes[targetGene];
          if (this.#ranks[queryGene] >= this.#ranks[targetGene] || availableGenes && !availableGenes.has(targetId)) continue;
          if (!touched.has(factorisedLinkId(queryId, targetId))) { unchanged = true; break; }
        }
      }
      if (unchanged) include(this.#identity[match]);
    }
    return min === Infinity ? null : [min, max];
  }
  *columnChunks(name, chunkSize = 1024 * 1024) {
    const columns = { geneClusterRanks: this.#ranks, setOffsets: this.#offsets, setGenes: this.#members,
      querySet: this.#query, targetSet: this.#target, identity: this.#identity, similarity: this.#similarity };
    const column = Object.hasOwn(columns, name) && columns[name];
    if (!column) throw new TypeError("Unknown factorised match column.");
    if (!Number.isSafeInteger(chunkSize) || chunkSize < 4) throw new TypeError("Column chunk size must be at least four bytes.");
    const chunkBytes = Math.floor(chunkSize / 4) * 4;
    const bytes = new Uint8Array(column.buffer, column.byteOffset, column.byteLength);
    for (let offset = 0; offset < bytes.length; offset += chunkBytes) {
      const chunk = bytes.slice(offset, offset + chunkBytes);
      if (!littleEndian) for (let i = 0; i < chunk.length; i += 4) {
        [chunk[i], chunk[i + 3]] = [chunk[i + 3], chunk[i]];
        [chunk[i + 1], chunk[i + 2]] = [chunk[i + 2], chunk[i + 1]];
      }
      yield chunk;
    }
  }

  get(uid) {
    if (this.#deleted.has(uid)) return;
    const position = this.#find(uid);
    return position && this.#record(...position);
  }
  has(uid) { return this.order(uid) !== undefined; }
  restoreRecord(uid) { return { index: 0, link: this.get(uid) }; }

  // Stream in analysis order for explicit browsing; never retain all links.
  *values() {
    for (let match = 0; match < this.#query.length; match++) {
      const query = this.#query[match], target = this.#target[match];
      for (let q = this.#offsets[query]; q < this.#offsets[query + 1]; q++) {
        const queryGene = this.#members[q];
        let low = this.#offsets[target], high = this.#offsets[target + 1];
        while (low < high) {
          const middle = Math.floor((low + high) / 2);
          if (this.#ranks[this.#members[middle]] <= this.#ranks[queryGene]) low = middle + 1;
          else high = middle;
        }
        for (let t = low; t < this.#offsets[target + 1]; t++) {
          const targetGene = this.#members[t];
          const record = this.#record(match, queryGene, targetGene);
          if (!this.#deleted.has(record.uid)) yield record;
        }
      }
    }
  }

  // Supply enough edges for connected components without expanding the join.
  // visit() preserves the first-appearance order of the expanded links.
  forEachGroupConnection(visit, join, availableGenes = null) {
    const deletedByMatch = new Map();
    for (const uid of this.#deleted) {
      const position = this.#find(uid);
      if (!position) continue;
      let deleted = deletedByMatch.get(position[0]);
      if (!deleted) deletedByMatch.set(position[0], deleted = new Set());
      deleted.add(uid);
    }
    const members = Array.from({ length: this.#offsets.length - 1 }, (_, set) => {
      const result = [];
      for (let i = this.#offsets[set]; i < this.#offsets[set + 1]; i++) {
        const gene = this.#members[i];
        if (!availableGenes || availableGenes.has(this.#genes[gene])) result.push(gene);
      }
      return result;
    });
    const blocked = (deleted, q, t) => deleted?.has(factorisedLinkId(this.#genes[q], this.#genes[t]));
    const connect = (q, t) => { visit(this.#genes[q]); visit(this.#genes[t]); join(this.#genes[q], this.#genes[t]); };
    for (let match = 0; match < this.#query.length; match++) {
      const queries = members[this.#query[match]], targets = members[this.#target[match]];
      if (!queries.length || !targets.length || this.#ranks[queries[0]] >= this.#ranks[targets.at(-1)]) continue;
      const deleted = deletedByMatch.get(match);
      if (!deleted) {
        // The earliest query reaches every eligible target; every later query
        // can join through the last target. This is a spanning tree.
        const first = queries[0];
        for (const target of targets) if (this.#ranks[first] < this.#ranks[target]) connect(first, target);
        const last = targets.at(-1);
        for (let i = 1; i < queries.length; i++) {
          if (this.#ranks[queries[i]] >= this.#ranks[last]) break;
          connect(queries[i], last);
        }
        continue;
      }
      // Establish the same endpoint order as the expanded traversal. A target
      // is removed once visited or once later queries can no longer reach it.
      const pending = new Set(targets);
      for (const query of queries) {
        let first;
        for (const target of targets) {
          if (this.#ranks[query] < this.#ranks[target] && !blocked(deleted, query, target)) { first = target; break; }
        }
        if (first === undefined) continue;
        visit(this.#genes[query]);
        for (const target of pending) {
          if (this.#ranks[query] >= this.#ranks[target]) { pending.delete(target); continue; }
          if (!blocked(deleted, query, target)) { visit(this.#genes[target]); pending.delete(target); }
        }
      }
      // Traverse the remaining bipartite graph. Successor indexes remove each
      // discovered endpoint once; only deleted edges are skipped repeatedly.
      const successor = (length) => {
        const next = Uint32Array.from({ length: length + 1 }, (_, i) => i);
        const find = (i) => { let root = i; while (next[root] !== root) root = next[root];
          while (next[i] !== i) { const old = next[i]; next[i] = root; i = old; } return root; };
        return { find, remove: (i) => { next[i] = find(i + 1); } };
      };
      const qNext = successor(queries.length), tNext = successor(targets.length), queue = [];
      while (qNext.find(0) < queries.length) {
        const start = qNext.find(0); qNext.remove(start); queue.push([0, start]);
        for (let cursor = 0; cursor < queue.length; cursor++) {
          const [side, index] = queue[cursor];
          if (side === 0) {
            const query = queries[index];
            let low = 0, high = targets.length;
            while (low < high) { const mid = Math.floor((low + high) / 2);
              if (this.#ranks[targets[mid]] <= this.#ranks[query]) low = mid + 1; else high = mid; }
            for (let i = tNext.find(low); i < targets.length;) {
              if (blocked(deleted, query, targets[i])) { i = tNext.find(i + 1); continue; }
              join(this.#genes[query], this.#genes[targets[i]]); tNext.remove(i); queue.push([1, i]); i = tNext.find(i);
            }
          } else {
            const target = targets[index];
            for (let i = qNext.find(0); i < queries.length && this.#ranks[queries[i]] < this.#ranks[target];) {
              if (blocked(deleted, queries[i], target)) { i = qNext.find(i + 1); continue; }
              join(this.#genes[queries[i]], this.#genes[target]); qNext.remove(i); queue.push([0, i]); i = qNext.find(i);
            }
          }
        }
        queue.length = 0;
      }
    }
  }

  // The three coordinates preserve expansion order without assigning a
  // potentially unsafe integer position to every implied link.
  order(uid) { return this.#deleted.has(uid) ? undefined : this.#find(uid); }

  clusterRanksForLink(uid) {
    const record = this.get(uid);
    if (!record) return;
    return [this.#ranks[this.#geneIndex.get(record.query.uid)], this.#ranks[this.#geneIndex.get(record.target.uid)]];
  }

  clusterRankForGene(uid) {
    const gene = this.#geneIndex.get(uid);
    return gene === undefined ? undefined : this.#ranks[gene];
  }

  *linksForGene(uid) {
    const gene = this.#geneIndex.get(uid);
    if (gene === undefined) return;
    const set = this.#geneSet[gene];
    if (set === 0xffffffff) return;
    let q = this.#matchOffsets[set], t = this.#targetOffsets[set];
    const qEnd = this.#matchOffsets[set + 1], tEnd = this.#targetOffsets[set + 1];
    while (q < qEnd || t < tEnd) {
      const queryMatch = q < qEnd ? this.#matchPositions[q] : Infinity;
      const targetMatch = t < tEnd ? this.#targetPositions[t] : Infinity;
      const match = Math.min(queryMatch, targetMatch);
      if (queryMatch === match) q++;
      if (targetMatch === match) t++;
      const queryRange = this.#ranges[this.#query[match]], targetRange = this.#ranges[this.#target[match]];
      // A self-set match can involve this gene on either side, but never both.
      for (const [rank, range] of queryRange) if (targetMatch === match && rank < this.#ranks[gene]) {
        for (let i = range.start; i < range.end; i++) {
          const record = this.#record(match, this.#members[i], gene);
          if (!this.#deleted.has(record.uid)) yield record;
        }
      }
      for (const [rank, range] of targetRange) if (queryMatch === match && rank > this.#ranks[gene]) {
        for (let i = range.start; i < range.end; i++) {
          const record = this.#record(match, gene, this.#members[i]);
          if (!this.#deleted.has(record.uid)) yield record;
        }
      }
    }
  }

  #find(uid) {
    if (typeof uid !== "string" || !uid.startsWith(linkPrefix)) return;
    let pair;
    try { pair = JSON.parse(uid.slice(linkPrefix.length)); } catch { return; }
    if (!Array.isArray(pair) || pair.length !== 2 || !pair.every(isRecordId) || factorisedLinkId(...pair) !== uid) return;
    const query = this.#geneIndex.get(pair[0]), target = this.#geneIndex.get(pair[1]);
    if (query === undefined || target === undefined || this.#ranks[query] >= this.#ranks[target]) return;
    const querySet = this.#geneSet[query], targetSet = this.#geneSet[target];
    if (querySet === 0xffffffff || targetSet === 0xffffffff) return;
    for (let i = this.#matchOffsets[querySet]; i < this.#matchOffsets[querySet + 1]; i++) {
      const match = this.#matchPositions[i];
      if (this.#target[match] === targetSet) return [match, query, target];
    }
  }

  #record(match, query, target) {
    const queryId = this.#genes[query], targetId = this.#genes[target];
    const uid = factorisedLinkId(queryId, targetId);
    return { uid, query: { uid: queryId }, target: { uid: targetId },
      identity: this.#identity[match], similarity: this.#similarity[match], ...clonePlainValue(this.#updates.get(uid)) };
  }

  withUpdates(updates) {
    if (!Array.isArray(updates)) throw new TypeError("Factorised link updates must be an array.");
    const next = new FactorisedMatches(this, sharedBase);
    for (const { uid, changes } of updates) {
      if (!this.get(uid)) throw new TypeError(`Unknown factorised link ID ${uid}.`);
      if (!isPlainObject(changes) || !Object.keys(changes).length || Object.keys(changes).some((key) => !editableLinkFields.has(key))) {
        throw new TypeError("Factorised link update contains unsupported fields.");
      }
      validateRecordFields(changes, (message) => { throw new TypeError(`Invalid factorised link update: ${message}.`); });
      next.#updates.set(uid, { ...next.#updates.get(uid), ...clonePlainValue(changes) });
    }
    return next;
  }

  withDeleted(ids) {
    if (!Array.isArray(ids)) throw new TypeError("Factorised link deletion requires IDs.");
    const next = new FactorisedMatches(this, sharedBase);
    for (const uid of ids) {
      if (!this.get(uid)) throw new TypeError(`Unknown factorised link ID ${uid}.`);
      next.#deleted.add(uid);
    }
    return next;
  }

  withRestored(ids) {
    if (!Array.isArray(ids)) throw new TypeError("Factorised link restoration requires IDs.");
    const next = new FactorisedMatches(this, sharedBase);
    for (const entry of ids) {
      const uid = typeof entry === "object" && entry !== null ? entry.link?.uid : entry;
      if (!next.#deleted.has(uid)) throw new TypeError(`Unknown deleted factorised link ID ${uid}.`);
      if (typeof entry === "object" && entry !== null) {
        const position = next.#find(uid), original = position && next.#record(...position);
        if (!original || !sameValue(original, entry.link)) {
          throw new TypeError("Factorised links can only restore deleted canonical records.");
        }
      }
      next.#deleted.delete(uid);
    }
    return next;
  }

  // Snapshot only changed links; IDs identify pairs across reordered inputs.
  snapshotEdits() {
    const deleted = [...this.#deleted];
    const updates = [];
    for (const [uid, changes] of this.#updates) {
      if (this.#deleted.has(uid)) continue;
      updates.push([uid, Object.entries(changes).map(([key, value]) => value === undefined ? [key] : [key, value])]);
    }
    return { version: 1, base: this.fingerprint, deleted, updates };
  }

  applyEdits(snapshot) {
    if (this.#updates.size || this.#deleted.size || !isPlainObject(snapshot) || snapshot.version !== 1 ||
        !Array.isArray(snapshot.deleted) || !Array.isArray(snapshot.updates)) {
      throw new TypeError("Invalid factorised link edit snapshot or edited base.");
    }
    if (snapshot.base !== this.fingerprint) throw new TypeError("Factorised link snapshot does not match its base table.");
    const seen = new Set(), updates = [];
    for (const uid of snapshot.deleted) {
      if (seen.has(uid) || !this.get(uid)) throw new TypeError("Invalid factorised link deletion snapshot.");
      seen.add(uid);
    }
    for (const entry of snapshot.updates) {
      if (!Array.isArray(entry) || entry.length !== 2 || seen.has(entry[0]) || !this.get(entry[0]) ||
          !Array.isArray(entry[1]) || !entry[1].length) throw new TypeError("Invalid factorised link update snapshot.");
      const changes = {};
      for (const field of entry[1]) {
        if (!Array.isArray(field) || field.length < 1 || field.length > 2 || !editableLinkFields.has(field[0]) || Object.hasOwn(changes, field[0])) {
          throw new TypeError("Invalid factorised link update field.");
        }
        changes[field[0]] = field[1];
      }
      seen.add(entry[0]); updates.push({ uid: entry[0], changes });
    }
    return this.withUpdates(updates).withDeleted(snapshot.deleted);
  }

  // Reanalysis may append genes and therefore change the base fingerprint.
  // Carry an edit only if its same directed pair and original scores survive.
  withEditsFrom(previous) {
    if (!this.isUnedited || !(previous instanceof FactorisedMatches)) {
      throw new TypeError("Factorised edit transfer requires an unedited base and a previous source.");
    }
    const ids = new Set([...previous.#updates.keys(), ...previous.#deleted]);
    for (const uid of ids) {
      const oldPosition = previous.#find(uid), newPosition = this.#find(uid);
      if (!oldPosition || !newPosition || previous.#identity[oldPosition[0]] !== this.#identity[newPosition[0]] ||
          previous.#similarity[oldPosition[0]] !== this.#similarity[newPosition[0]]) {
        throw new TypeError(`Cannot transfer factorised edits for changed or missing link ${uid}.`);
      }
    }
    const updates = [...previous.#updates].map(([uid, changes]) => ({ uid, changes }));
    return this.withUpdates(updates).withDeleted([...previous.#deleted]);
  }

  // Match order, then query member order, then target member order, matching
  // Clinker's expansion. Reversing display rows does not reverse the link.
  *linksForClusters(first, second) {
    if (first === second) return;
    const queryRank = Math.min(first, second), targetRank = Math.max(first, second);
    const candidates = [];
    for (const set of this.#setsByCluster.get(queryRank) || []) {
      for (let i = this.#matchOffsets[set]; i < this.#matchOffsets[set + 1]; i++) {
        const match = this.#matchPositions[i];
        if (this.#ranges[this.#target[match]].has(targetRank)) candidates.push(match);
      }
    }
    candidates.sort((a, b) => a - b);
    for (const match of candidates) {
      const query = this.#ranges[this.#query[match]].get(queryRank);
      const target = this.#ranges[this.#target[match]].get(targetRank);
      for (let q = query.start; q < query.end; q++) for (let t = target.start; t < target.end; t++) {
        const uid = factorisedLinkId(this.#genes[this.#members[q]], this.#genes[this.#members[t]]);
        if (!this.#deleted.has(uid)) yield this.#record(match, this.#members[q], this.#members[t]);
      }
    }
  }
}

const factorId = (uid) => typeof uid === "string" && uid.startsWith("factorised:");
const validated = Symbol("validated mixed links");

// One chart can contain a factorised base and ordinary gene/span links. The
// factorised links come first in painter order, followed by explicit links.
class MixedLinkStore {
  constructor({ matches, links }, mode = null) {
    if (!(matches instanceof FactorisedMatches) || !(links instanceof CompactLinkStore)) {
      throw new TypeError("Mixed links require factorised matches and a compact explicit link store.");
    }
    if (mode !== validated) for (const uid of links.keys()) if (factorId(uid)) throw new TypeError("Explicit link IDs cannot use the factorised: prefix.");
    this.matches = matches; this.links = links;
    Object.freeze(this);
  }
  get isUnedited() { return this.matches.isUnedited && this.links.isUnedited; }
  sharesBase(other) { return other instanceof MixedLinkStore && this.matches.sharesBase(other.matches) && this.links.sharesBase(other.links); }
  get(uid) { return factorId(uid) ? this.matches.get(uid) : this.links.get(uid); }
  has(uid) { return (factorId(uid) ? this.matches : this.links).has(uid); }
  restoreRecord(uid) { return (factorId(uid) ? this.matches : this.links).restoreRecord(uid); }
  order(uid) {
    const order = factorId(uid) ? this.matches.order(uid) : this.links.order(uid);
    return order === undefined ? undefined : factorId(uid) ? [0, ...order] : [1, order];
  }
  *values() { yield* this.matches.values(); yield* this.links.values(); }
  #edit(method, entries, id) {
    if (!Array.isArray(entries)) throw new TypeError("Mixed link edits require an array.");
    const factor = [], explicit = [];
    for (const entry of entries) (factorId(id(entry)) ? factor : explicit).push(entry);
    if (!entries.length) return this;
    return new MixedLinkStore({ matches: factor.length ? this.matches[method](factor) : this.matches,
      links: explicit.length ? this.links[method](explicit) : this.links }, validated);
  }
  withUpdates(updates) { return this.#edit("withUpdates", updates, ({ uid }) => uid); }
  withDeleted(ids) { return this.#edit("withDeleted", ids, (uid) => uid); }
  withRestored(records) { return this.#edit("withRestored", records, ({ link }) => link.uid); }
  snapshotEdits() { return { version: 1, matches: this.matches.snapshotEdits(), links: this.links.snapshotEdits() }; }
  applyEdits(snapshot) {
    if (!snapshot || snapshot.version !== 1) throw new TypeError("Invalid mixed link edit snapshot.");
    return new MixedLinkStore({ matches: this.matches.applyEdits(snapshot.matches), links: this.links.applyEdits(snapshot.links) }, validated);
  }
  forEachGroupConnection(visit, join, availableGenes = null) {
    this.matches.forEachGroupConnection(visit, join, availableGenes);
    this.links.forEachGroupConnection(visit, join, availableGenes);
  }
  identityExtent(availableGenes, availableLoci) {
    const extents = [this.matches.identityExtent(availableGenes), this.links.identityExtent(availableGenes, availableLoci)].filter(Boolean);
    return extents.length ? [Math.min(...extents.map(([min]) => min)), Math.max(...extents.map(([, max]) => max))] : null;
  }
}

const TREE_COLOURING_DEFAULTS = {
  mode: "none",
  cutHeight: "auto",
  palette: ["#267c9e", "#d7752d", "#5c8f39", "#9963a5", "#c34d61", "#9e8433"],
  showCutLine: false,
};
const metricsCache = new WeakMap();
const stylesCache = new WeakMap();
const fail$4 = (message) => { throw new TypeError(`Invalid tree presentation: ${message}`); };
const object$2 = (value) => value && typeof value === "object" && !Array.isArray(value);
const own$1 = (value, key) => Object.prototype.hasOwnProperty.call(value, key);
function fields$1(value, allowed, where) {
  if (!object$2(value)) fail$4(`${where} must be an object.`);
  for (const key of Object.keys(value)) if (!allowed.includes(key)) fail$4(`${where}.${key} is unsupported.`);
}
function colour(value, where) {
  if (typeof value !== "string" || !color(value)) fail$4(`${where} must be a valid colour.`);
}
function positive(value, where) {
  if (!Number.isFinite(value) || value <= 0) fail$4(`${where} must be finite and positive.`);
}
function validateTreeColouring(policy) {
  if (policy === undefined) return;
  fields$1(policy, ["mode", "cutHeight", "palette", "showCutLine"], "colouring");
  if (own$1(policy, "mode") && !["none", "cutHeight"].includes(policy.mode)) fail$4("colouring.mode must be none or cutHeight.");
  if (own$1(policy, "cutHeight") && policy.cutHeight !== "auto" && (!Number.isFinite(policy.cutHeight) || policy.cutHeight < 0)) {
    fail$4('colouring.cutHeight must be "auto" or a finite non-negative number.');
  }
  if (own$1(policy, "showCutLine") && typeof policy.showCutLine !== "boolean") fail$4("colouring.showCutLine must be boolean.");
  if (own$1(policy, "palette")) {
    if (!Array.isArray(policy.palette) || !policy.palette.length) fail$4("colouring.palette must be a non-empty colour array.");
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

/** Return whether an order keeps every tree clade contiguous. */
function isTreeOrderCompatible(tree, order, { partial = false } = {}) {
  if (!tree) return true;
  const positions = new Map(order.map((uid, index) => [uid, index]));
  if (positions.size !== order.length) return false;
  const nodes = treeMetrics(tree).nodes;
  const span = (uid) => {
    const node = nodes.get(uid);
    if (!node) return null;
    if (!node.children?.length) {
      const position = positions.get(node.cluster);
      return position === undefined
        ? partial ? { min: Infinity, max: -Infinity, count: 0 } : null
        : { min: position, max: position, count: 1 };
    }
    let min = Infinity, max = -Infinity, count = 0;
    for (const child of node.children) {
      const range = span(child);
      if (!range) return null;
      min = Math.min(min, range.min);
      max = Math.max(max, range.max);
      count += range.count;
    }
    return !count || max - min + 1 === count ? { min, max, count } : null;
  };
  return span(tree.root)?.count === order.length;
}

function treeClusterOrder(tree) {
  const nodes = treeMetrics(tree).nodes;
  const result = [];
  const visit = (uid) => {
    const node = nodes.get(uid);
    if (node.children) node.children.forEach(visit);
    else result.push(node.cluster);
  };
  visit(tree.root);
  return result;
}

/** Commit a compatible display order to the tree's ordered child arrays. */
function setTreeClusterOrder(tree, order, { partial = false, lockedSubtrees = new Set() } = {}) {
  if (!tree) return;
  if (!order.length || !isTreeOrderCompatible(tree, order, { partial })) {
    throw new TypeError("Cluster order must keep every tree clade contiguous.");
  }
  const positions = new Map(order.map((uid, index) => [uid, index]));
  const nodes = treeMetrics(tree).nodes;
  const firstPosition = (uid, locked = false) => {
    const node = nodes.get(uid);
    if (!node.children) return positions.get(node.cluster) ?? Infinity;
    locked ||= lockedSubtrees.has(uid);
    const first = new Map(node.children.map((child) => [child, firstPosition(child, locked)]));
    if (!locked) node.children.sort((a, b) => first.get(a) - first.get(b));
    return Math.min(...first.values());
  };
  firstPosition(tree.root);
  return treeClusterOrder(tree);
}

function validateBranch(style, where) {
  fields$1(style, ["colour", "width"], where);
  if (own$1(style, "colour")) colour(style.colour, `${where}.colour`);
  if (own$1(style, "width")) positive(style.width, `${where}.width`);
}

/** Validate optional data fields and the effective tree/config colouring policy. */
function validateTreePresentation(tree, config = {}) {
  validateTreeColouring(config.colouring);
  if (!tree) return;
  if (tree.distance !== undefined) {
    fields$1(tree.distance, ["kind", "label"], "distance");
    if (tree.distance.kind !== "mergeHeight") fail$4("distance.kind must be mergeHeight.");
    if (own$1(tree.distance, "label") && typeof tree.distance.label !== "string") fail$4("distance.label must be text.");
  }
  const presentation = tree.presentation;
  if (presentation !== undefined) {
    fields$1(presentation, ["colouring", "collapseCut", "subtrees", "nodes"], "presentation");
    validateTreeColouring(presentation.colouring);
    if (presentation.collapseCut !== undefined) {
      fields$1(presentation.collapseCut, ["height", "showLine"], "collapseCut");
      const cut = presentation.collapseCut;
      if (cut.height !== undefined && (!Number.isFinite(cut.height) || cut.height < 0)) fail$4("collapseCut.height must be non-negative.");
      if (cut.showLine !== undefined && typeof cut.showLine !== "boolean") fail$4("collapseCut.showLine must be boolean.");
    }
    const nodes = treeMetrics(tree).nodes;
    for (const scope of ["subtrees", "nodes"]) {
      if (presentation[scope] === undefined) continue;
      if (!object$2(presentation[scope])) fail$4(`presentation.${scope} must be a node-ID dictionary.`);
      for (const [uid, record] of Object.entries(presentation[scope])) {
        const node = nodes.get(uid);
        if (!node) fail$4(`presentation.${scope} refers to unknown node '${uid}'.`);
        fields$1(record, scope === "subtrees" ? ["branch", "collapsed", "rowsCollapsed", "rowRepresentative"] : ["branch", "label"], `${scope}.${uid}`);
        if (scope === "subtrees" && !node.children) fail$4(`subtree '${uid}' must be an internal node.`);
        if (record.collapsed !== undefined && typeof record.collapsed !== "boolean") fail$4(`subtrees.${uid}.collapsed must be boolean.`);
        if (record.rowsCollapsed !== undefined && typeof record.rowsCollapsed !== "boolean") fail$4(`subtrees.${uid}.rowsCollapsed must be boolean.`);
        if (record.rowRepresentative !== undefined) {
          const contains = (id) => {
            const current = nodes.get(id);
            return current.children ? current.children.some(contains) : current.cluster === record.rowRepresentative;
          };
          if (!contains(uid)) fail$4(`subtrees.${uid}.rowRepresentative must be a descendant cluster.`);
        }
        if (record.branch !== undefined) {
          if (scope === "nodes" && uid === tree.root) fail$4("the display root has no incoming edge to style.");
          validateBranch(record.branch, `${scope}.${uid}.branch`);
        }
        if (record.label !== undefined) {
          if (!node.children) fail$4(`annotation '${uid}' must belong to an internal node.`);
          const label = record.label;
          fields$1(label, ["text", "colour", "fontSize", "fontWeight", "fontStyle"], `nodes.${uid}.label`);
          if (own$1(label, "text") && typeof label.text !== "string") fail$4(`annotation '${uid}' text must be a string.`);
          if (own$1(label, "colour")) colour(label.colour, `annotation '${uid}' colour`);
          if (own$1(label, "fontSize")) positive(label.fontSize, `annotation '${uid}' fontSize`);
          if (own$1(label, "fontWeight") && ![400, 700].includes(label.fontWeight)) fail$4("annotation fontWeight must be 400 or 700.");
          if (own$1(label, "fontStyle") && !["normal", "italic"].includes(label.fontStyle)) fail$4("annotation fontStyle must be normal or italic.");
        }
      }
    }
  }
  const policy = { ...TREE_COLOURING_DEFAULTS, ...config.colouring, ...presentation?.colouring };
  if (policy.mode === "cutHeight") {
    if (tree.distance?.kind !== "mergeHeight") fail$4("cutHeight colouring requires distance.kind = mergeHeight.");
    if (!treeMetrics(tree).ultrametric) fail$4("cutHeight colouring requires complete lengths and equal root-to-tip distances (absolute 1e-12 + relative 1e-9 tolerance).");
  }
}

function invalidateTreePresentation(tree) {
  if (tree) stylesCache.delete(tree);
}

function invalidateTreeTopology(tree) {
  metricsCache.delete(tree);
  stylesCache.delete(tree);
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

/** Expand an owned accumulator, copying the first extent when it is empty. */
function includeBounds(bounds, extent) {
  if (!extent) return bounds;
  if (!bounds) return { ...extent };
  bounds.minX = Math.min(bounds.minX, extent.minX);
  bounds.maxX = Math.max(bounds.maxX, extent.maxX);
  bounds.minY = Math.min(bounds.minY, extent.minY);
  bounds.maxY = Math.max(bounds.maxY, extent.maxY);
  return bounds;
}

/** Test world bounds after applying a preview translation. */
function boundsInViewport(bounds, viewport, { x = 0, y = 0 } = {}) {
  return !viewport || !bounds || bounds.minX + x <= viewport.maxX && bounds.maxX + x >= viewport.minX &&
    bounds.minY + y <= viewport.maxY && bounds.maxY + y >= viewport.minY;
}

function validBounds$1(bounds) {
  return (
    bounds &&
    Number.isFinite(bounds.minX) &&
    Number.isFinite(bounds.maxX) &&
    Number.isFinite(bounds.minY) &&
    Number.isFinite(bounds.maxY) &&
    bounds.maxX > bounds.minX &&
    bounds.maxY > bounds.minY
  );
}

/** Camera-visible world rectangle, with overscan measured in screen pixels. */
function worldViewport(camera, { width, height }, overscan = 20) {
  const margin = overscan / camera.k;
  return {
    minX: -camera.x / camera.k - margin,
    maxX: (width - camera.x) / camera.k + margin,
    minY: -camera.y / camera.k - margin,
    maxY: (height - camera.y) / camera.k + margin,
  };
}

/**
 * Fit a world-space figure envelope into a viewport.
 *
 * Renderers may obtain the envelope differently (SVG can use getBBox while
 * raster renderers measure text), but camera policy stays shared: cap an
 * ordinary fit, optionally retain a readable scale for oversized figures,
 * and align each cropped axis to its start independently.
 */
function fitCameraForBounds({
  bounds,
  viewport,
  padding = 20,
  maximumFitScale = 1.2,
  minimumReadableScale = 0,
  constrainScale = (scale) => scale,
} = {}) {
  if (!validBounds$1(bounds) || !viewport?.width || !viewport?.height) return null;

  const width = bounds.maxX - bounds.minX;
  const height = bounds.maxY - bounds.minY;
  const fitScale = Math.min(
    maximumFitScale,
    (viewport.width - padding * 2) / width,
    (viewport.height - padding * 2) / height
  );
  const k = constrainScale(Math.max(fitScale, minimumReadableScale));
  const croppedX = width * k > viewport.width - padding * 2;
  const croppedY = height * k > viewport.height - padding * 2;
  const cropped = croppedX || croppedY;
  return {
    x: croppedX
      ? padding - bounds.minX * k
      : (viewport.width - width * k) / 2 - bounds.minX * k,
    y: croppedY
      ? padding - bounds.minY * k
      : (viewport.height - height * k) / 2 - bounds.minY * k,
    k,
    fitScale,
    cropped,
  };
}

/** Convert a pointer event on a surface into chart-world coordinates. */
function worldPoint(surface, event, camera) {
  const bounds = surface.getBoundingClientRect();
  return {
    x: (event.clientX - bounds.left - camera.x) / camera.k,
    y: (event.clientY - bounds.top - camera.y) / camera.k,
  };
}

function validateGroupPanel(panel, clusterIds, tree, fail) {
  if (!Array.isArray(panel.groups) || !panel.groups.length) fail("group panels require a non-empty groups array.");
  for (const key of ["markerWidth", "laneGap"]) {
    if (panel[key] !== undefined && (!Number.isFinite(panel[key]) || panel[key] <= 0)) fail(`${key} must be positive.`);
  }
  const ids = new Set(), nodes = tree ? treeMetrics(tree).nodes : new Map();
  for (const group of panel.groups) {
    if (!group || typeof group.uid !== "string" || !group.uid.trim() || ids.has(group.uid)) fail("groups require unique, non-empty uid strings.");
    ids.add(group.uid);
    if (group.label !== undefined && typeof group.label !== "string") fail("group label must be text.");
    if (group.colour !== undefined && (typeof group.colour !== "string" || !color(group.colour))) fail("group colour must be a CSS colour.");
    if ((group.nodeUid !== undefined) === (group.clusterIds !== undefined)) fail("each group requires either nodeUid or clusterIds.");
    if (group.nodeUid !== undefined) {
      if (!nodes.has(group.nodeUid)) fail(`unknown tree node '${group.nodeUid}'.`);
    } else if (!Array.isArray(group.clusterIds) || !group.clusterIds.length ||
        new Set(group.clusterIds).size !== group.clusterIds.length || group.clusterIds.some((uid) => !clusterIds.has(uid))) {
      fail("group clusterIds must contain unique, existing cluster IDs.");
    }
  }
}

/** Resolve membership and allocate lanes once; placement remains independent of tree geometry. */
function layoutGroupPanel(source, clusters, { tree, measureBounds }) {
  const nodes = tree ? treeMetrics(tree).nodes : new Map();
  const descendants = new Map();
  const collect = (uid) => {
    if (!descendants.has(uid)) {
      const node = nodes.get(uid);
      descendants.set(uid, node?.children?.length ? node.children.flatMap(collect) : node ? [node.cluster] : []);
    }
    return descendants.get(uid);
  };
  const markerWidth = source.markerWidth ?? 3, laneGap = source.laneGap ?? 12;
  const lanes = [];
  const markerGroups = source.groups.map((group) => {
    const clusterIds = group.clusterIds ?? collect(group.nodeUid);
    let laneIndex = lanes.findIndex((lane) => clusterIds.every((uid) => !lane.members.has(uid)));
    if (laneIndex < 0) { laneIndex = lanes.length; lanes.push({ members: new Set(), width: 0 }); }
    const lane = lanes[laneIndex], label = group.label ?? group.uid;
    const labelBounds = measureBounds(label);
    for (const uid of clusterIds) lane.members.add(uid);
    lane.width = Math.max(lane.width, markerWidth + (label ? 6 + labelBounds.maxX - labelBounds.minX : 0));
    return { uid: group.uid, label, clusterIds: new Set(clusterIds), laneIndex, labelBounds,
      colour: group.colour ?? source.colour ?? "#267c9e" };
  });
  let width = 0;
  for (const lane of lanes) { lane.x = width; width += lane.width + laneGap; }
  width -= laneGap;
  for (const group of markerGroups) group.x = lanes[group.laneIndex].x;
  return { width, markerWidth, markerGroups,
    rows: [...clusters.keys()].map((uid) => ({ uid, cells: [] })) };
}

/** Split non-contiguous memberships using the current row order, including drag previews. */
function groupPanelMarks(panel, rows) {
  const sorted = [...rows].sort((a, b) => a.y - b.y);
  const rects = [], texts = [];
  for (const group of panel.markerGroups) {
    let start = -1;
    const segment = (end) => {
      const top = sorted[start].y - panel.cellHeight / 2, bottom = sorted[end].y + panel.cellHeight / 2;
      const uid = `${group.uid}:${sorted[start].uid}`;
      rects.push({ uid, x: group.x, y: top, width: panel.markerWidth, height: bottom - top,
        fill: group.colour, keyIndex: rects.length });
      if (group.label) texts.push({ uid, text: group.label, x: group.x + panel.markerWidth + 6 - group.labelBounds.minX,
        y: (top + bottom - group.labelBounds.minY - group.labelBounds.maxY) / 2,
        anchor: "start", fontSize: panel.labelFontSize, bounds: group.labelBounds });
    };
    for (let i = 0; i <= sorted.length; i++) {
      const member = i < sorted.length && group.clusterIds.has(sorted[i].uid);
      if (member && start < 0) start = i;
      if (!member && start >= 0) { segment(i - 1); start = -1; }
    }
  }
  return { rects, texts };
}

function ascending$1(a, b) {
  return a == null || b == null ? NaN : a < b ? -1 : a > b ? 1 : a >= b ? 0 : NaN;
}

function descending(a, b) {
  return a == null || b == null ? NaN
    : b < a ? -1
    : b > a ? 1
    : b >= a ? 0
    : NaN;
}

function bisector(f) {
  let compare1, compare2, delta;

  // If an accessor is specified, promote it to a comparator. In this case we
  // can test whether the search value is (self-) comparable. We can’t do this
  // for a comparator (except for specific, known comparators) because we can’t
  // tell if the comparator is symmetric, and an asymmetric comparator can’t be
  // used to test whether a single value is comparable.
  if (f.length !== 2) {
    compare1 = ascending$1;
    compare2 = (d, x) => ascending$1(f(d), x);
    delta = (d, x) => f(d) - x;
  } else {
    compare1 = f === ascending$1 || f === descending ? f : zero$1;
    compare2 = f;
    delta = f;
  }

  function left(a, x, lo = 0, hi = a.length) {
    if (lo < hi) {
      if (compare1(x, x) !== 0) return hi;
      do {
        const mid = (lo + hi) >>> 1;
        if (compare2(a[mid], x) < 0) lo = mid + 1;
        else hi = mid;
      } while (lo < hi);
    }
    return lo;
  }

  function right(a, x, lo = 0, hi = a.length) {
    if (lo < hi) {
      if (compare1(x, x) !== 0) return hi;
      do {
        const mid = (lo + hi) >>> 1;
        if (compare2(a[mid], x) <= 0) lo = mid + 1;
        else hi = mid;
      } while (lo < hi);
    }
    return lo;
  }

  function center(a, x, lo = 0, hi = a.length) {
    const i = left(a, x, lo, hi - 1);
    return i > lo && delta(a[i - 1], x) > -delta(a[i], x) ? i - 1 : i;
  }

  return {left, center, right};
}

function zero$1() {
  return 0;
}

function number$1(x) {
  return x === null ? NaN : +x;
}

const ascendingBisect = bisector(ascending$1);
const bisectRight = ascendingBisect.right;
bisector(number$1).center;
var bisect = bisectRight;

class InternMap extends Map {
  constructor(entries, key = keyof) {
    super();
    Object.defineProperties(this, {_intern: {value: new Map()}, _key: {value: key}});
    if (entries != null) for (const [key, value] of entries) this.set(key, value);
  }
  get(key) {
    return super.get(intern_get(this, key));
  }
  has(key) {
    return super.has(intern_get(this, key));
  }
  set(key, value) {
    return super.set(intern_set(this, key), value);
  }
  delete(key) {
    return super.delete(intern_delete(this, key));
  }
}

function intern_get({_intern, _key}, value) {
  const key = _key(value);
  return _intern.has(key) ? _intern.get(key) : value;
}

function intern_set({_intern, _key}, value) {
  const key = _key(value);
  if (_intern.has(key)) return _intern.get(key);
  _intern.set(key, value);
  return value;
}

function intern_delete({_intern, _key}, value) {
  const key = _key(value);
  if (_intern.has(key)) {
    value = _intern.get(key);
    _intern.delete(key);
  }
  return value;
}

function keyof(value) {
  return value !== null && typeof value === "object" ? value.valueOf() : value;
}

const e10 = Math.sqrt(50),
    e5 = Math.sqrt(10),
    e2 = Math.sqrt(2);

function tickSpec(start, stop, count) {
  const step = (stop - start) / Math.max(0, count),
      power = Math.floor(Math.log10(step)),
      error = step / Math.pow(10, power),
      factor = error >= e10 ? 10 : error >= e5 ? 5 : error >= e2 ? 2 : 1;
  let i1, i2, inc;
  if (power < 0) {
    inc = Math.pow(10, -power) / factor;
    i1 = Math.round(start * inc);
    i2 = Math.round(stop * inc);
    if (i1 / inc < start) ++i1;
    if (i2 / inc > stop) --i2;
    inc = -inc;
  } else {
    inc = Math.pow(10, power) * factor;
    i1 = Math.round(start / inc);
    i2 = Math.round(stop / inc);
    if (i1 * inc < start) ++i1;
    if (i2 * inc > stop) --i2;
  }
  if (i2 < i1 && 0.5 <= count && count < 2) return tickSpec(start, stop, count * 2);
  return [i1, i2, inc];
}

function ticks(start, stop, count) {
  stop = +stop, start = +start, count = +count;
  if (!(count > 0)) return [];
  if (start === stop) return [start];
  const reverse = stop < start, [i1, i2, inc] = reverse ? tickSpec(stop, start, count) : tickSpec(start, stop, count);
  if (!(i2 >= i1)) return [];
  const n = i2 - i1 + 1, ticks = new Array(n);
  if (reverse) {
    if (inc < 0) for (let i = 0; i < n; ++i) ticks[i] = (i2 - i) / -inc;
    else for (let i = 0; i < n; ++i) ticks[i] = (i2 - i) * inc;
  } else {
    if (inc < 0) for (let i = 0; i < n; ++i) ticks[i] = (i1 + i) / -inc;
    else for (let i = 0; i < n; ++i) ticks[i] = (i1 + i) * inc;
  }
  return ticks;
}

function tickIncrement(start, stop, count) {
  stop = +stop, start = +start, count = +count;
  return tickSpec(start, stop, count)[2];
}

function tickStep(start, stop, count) {
  stop = +stop, start = +start, count = +count;
  const reverse = stop < start, inc = reverse ? tickIncrement(stop, start, count) : tickIncrement(start, stop, count);
  return (reverse ? -1 : 1) * (inc < 0 ? 1 / -inc : inc);
}

function initRange(domain, range) {
  switch (arguments.length) {
    case 0: break;
    case 1: this.range(domain); break;
    default: this.range(range).domain(domain); break;
  }
  return this;
}

function initInterpolator(domain, interpolator) {
  switch (arguments.length) {
    case 0: break;
    case 1: {
      if (typeof domain === "function") this.interpolator(domain);
      else this.range(domain);
      break;
    }
    default: {
      this.domain(domain);
      if (typeof interpolator === "function") this.interpolator(interpolator);
      else this.range(interpolator);
      break;
    }
  }
  return this;
}

const implicit = Symbol("implicit");

function ordinal() {
  var index = new InternMap(),
      domain = [],
      range = [],
      unknown = implicit;

  function scale(d) {
    let i = index.get(d);
    if (i === undefined) {
      if (unknown !== implicit) return unknown;
      index.set(d, i = domain.push(d) - 1);
    }
    return range[i % range.length];
  }

  scale.domain = function(_) {
    if (!arguments.length) return domain.slice();
    domain = [], index = new InternMap();
    for (const value of _) {
      if (index.has(value)) continue;
      index.set(value, domain.push(value) - 1);
    }
    return scale;
  };

  scale.range = function(_) {
    return arguments.length ? (range = Array.from(_), scale) : range.slice();
  };

  scale.unknown = function(_) {
    return arguments.length ? (unknown = _, scale) : unknown;
  };

  scale.copy = function() {
    return ordinal(domain, range).unknown(unknown);
  };

  initRange.apply(scale, arguments);

  return scale;
}

function basis(t1, v0, v1, v2, v3) {
  var t2 = t1 * t1, t3 = t2 * t1;
  return ((1 - 3 * t1 + 3 * t2 - t3) * v0
      + (4 - 6 * t2 + 3 * t3) * v1
      + (1 + 3 * t1 + 3 * t2 - 3 * t3) * v2
      + t3 * v3) / 6;
}

function basis$1(values) {
  var n = values.length - 1;
  return function(t) {
    var i = t <= 0 ? (t = 0) : t >= 1 ? (t = 1, n - 1) : Math.floor(t * n),
        v1 = values[i],
        v2 = values[i + 1],
        v0 = i > 0 ? values[i - 1] : 2 * v1 - v2,
        v3 = i < n - 1 ? values[i + 2] : 2 * v2 - v1;
    return basis((t - i / n) * n, v0, v1, v2, v3);
  };
}

var constant$3 = x => () => x;

function linear$1(a, d) {
  return function(t) {
    return a + t * d;
  };
}

function exponential(a, b, y) {
  return a = Math.pow(a, y), b = Math.pow(b, y) - a, y = 1 / y, function(t) {
    return Math.pow(a + t * b, y);
  };
}

function hue(a, b) {
  var d = b - a;
  return d ? linear$1(a, d > 180 || d < -180 ? d - 360 * Math.round(d / 360) : d) : constant$3(isNaN(a) ? b : a);
}

function gamma(y) {
  return (y = +y) === 1 ? nogamma : function(a, b) {
    return b - a ? exponential(a, b, y) : constant$3(isNaN(a) ? b : a);
  };
}

function nogamma(a, b) {
  var d = b - a;
  return d ? linear$1(a, d) : constant$3(isNaN(a) ? b : a);
}

var interpolateRgb = (function rgbGamma(y) {
  var color = gamma(y);

  function rgb$1(start, end) {
    var r = color((start = rgb(start)).r, (end = rgb(end)).r),
        g = color(start.g, end.g),
        b = color(start.b, end.b),
        opacity = nogamma(start.opacity, end.opacity);
    return function(t) {
      start.r = r(t);
      start.g = g(t);
      start.b = b(t);
      start.opacity = opacity(t);
      return start + "";
    };
  }

  rgb$1.gamma = rgbGamma;

  return rgb$1;
})(1);

function rgbSpline(spline) {
  return function(colors) {
    var n = colors.length,
        r = new Array(n),
        g = new Array(n),
        b = new Array(n),
        i, color;
    for (i = 0; i < n; ++i) {
      color = rgb(colors[i]);
      r[i] = color.r || 0;
      g[i] = color.g || 0;
      b[i] = color.b || 0;
    }
    r = spline(r);
    g = spline(g);
    b = spline(b);
    color.opacity = 1;
    return function(t) {
      color.r = r(t);
      color.g = g(t);
      color.b = b(t);
      return color + "";
    };
  };
}

var rgbBasis = rgbSpline(basis$1);

function numberArray(a, b) {
  if (!b) b = [];
  var n = a ? Math.min(b.length, a.length) : 0,
      c = b.slice(),
      i;
  return function(t) {
    for (i = 0; i < n; ++i) c[i] = a[i] * (1 - t) + b[i] * t;
    return c;
  };
}

function isNumberArray(x) {
  return ArrayBuffer.isView(x) && !(x instanceof DataView);
}

function genericArray(a, b) {
  var nb = b ? b.length : 0,
      na = a ? Math.min(nb, a.length) : 0,
      x = new Array(na),
      c = new Array(nb),
      i;

  for (i = 0; i < na; ++i) x[i] = interpolate$1(a[i], b[i]);
  for (; i < nb; ++i) c[i] = b[i];

  return function(t) {
    for (i = 0; i < na; ++i) c[i] = x[i](t);
    return c;
  };
}

function date(a, b) {
  var d = new Date;
  return a = +a, b = +b, function(t) {
    return d.setTime(a * (1 - t) + b * t), d;
  };
}

function interpolateNumber$1(a, b) {
  return a = +a, b = +b, function(t) {
    return a * (1 - t) + b * t;
  };
}

function object$1(a, b) {
  var i = {},
      c = {},
      k;

  if (a === null || typeof a !== "object") a = {};
  if (b === null || typeof b !== "object") b = {};

  for (k in b) {
    if (k in a) {
      i[k] = interpolate$1(a[k], b[k]);
    } else {
      c[k] = b[k];
    }
  }

  return function(t) {
    for (k in i) c[k] = i[k](t);
    return c;
  };
}

var reA = /[-+]?(?:\d+\.?\d*|\.?\d+)(?:[eE][-+]?\d+)?/g,
    reB = new RegExp(reA.source, "g");

function zero(b) {
  return function() {
    return b;
  };
}

function one(b) {
  return function(t) {
    return b(t) + "";
  };
}

function interpolateString(a, b) {
  var bi = reA.lastIndex = reB.lastIndex = 0, // scan index for next number in b
      am, // current match in a
      bm, // current match in b
      bs, // string preceding current number in b, if any
      i = -1, // index in s
      s = [], // string constants and placeholders
      q = []; // number interpolators

  // Coerce inputs to strings.
  a = a + "", b = b + "";

  // Interpolate pairs of numbers in a & b.
  while ((am = reA.exec(a))
      && (bm = reB.exec(b))) {
    if ((bs = bm.index) > bi) { // a string precedes the next number in b
      bs = b.slice(bi, bs);
      if (s[i]) s[i] += bs; // coalesce with previous string
      else s[++i] = bs;
    }
    if ((am = am[0]) === (bm = bm[0])) { // numbers in a & b match
      if (s[i]) s[i] += bm; // coalesce with previous string
      else s[++i] = bm;
    } else { // interpolate non-matching numbers
      s[++i] = null;
      q.push({i: i, x: interpolateNumber$1(am, bm)});
    }
    bi = reB.lastIndex;
  }

  // Add remains of b.
  if (bi < b.length) {
    bs = b.slice(bi);
    if (s[i]) s[i] += bs; // coalesce with previous string
    else s[++i] = bs;
  }

  // Special optimization for only a single match.
  // Otherwise, interpolate each of the numbers and rejoin the string.
  return s.length < 2 ? (q[0]
      ? one(q[0].x)
      : zero(b))
      : (b = q.length, function(t) {
          for (var i = 0, o; i < b; ++i) s[(o = q[i]).i] = o.x(t);
          return s.join("");
        });
}

function interpolate$1(a, b) {
  var t = typeof b, c;
  return b == null || t === "boolean" ? constant$3(b)
      : (t === "number" ? interpolateNumber$1
      : t === "string" ? ((c = color(b)) ? (b = c, interpolateRgb) : interpolateString)
      : b instanceof color ? interpolateRgb
      : b instanceof Date ? date
      : isNumberArray(b) ? numberArray
      : Array.isArray(b) ? genericArray
      : typeof b.valueOf !== "function" && typeof b.toString !== "function" || isNaN(b) ? object$1
      : interpolateNumber$1)(a, b);
}

function interpolateRound(a, b) {
  return a = +a, b = +b, function(t) {
    return Math.round(a * (1 - t) + b * t);
  };
}

var degrees = 180 / Math.PI;

var identity$3 = {
  translateX: 0,
  translateY: 0,
  rotate: 0,
  skewX: 0,
  scaleX: 1,
  scaleY: 1
};

function decompose(a, b, c, d, e, f) {
  var scaleX, scaleY, skewX;
  if (scaleX = Math.sqrt(a * a + b * b)) a /= scaleX, b /= scaleX;
  if (skewX = a * c + b * d) c -= a * skewX, d -= b * skewX;
  if (scaleY = Math.sqrt(c * c + d * d)) c /= scaleY, d /= scaleY, skewX /= scaleY;
  if (a * d < b * c) a = -a, b = -b, skewX = -skewX, scaleX = -scaleX;
  return {
    translateX: e,
    translateY: f,
    rotate: Math.atan2(b, a) * degrees,
    skewX: Math.atan(skewX) * degrees,
    scaleX: scaleX,
    scaleY: scaleY
  };
}

var svgNode;

/* eslint-disable no-undef */
function parseCss(value) {
  const m = new (typeof DOMMatrix === "function" ? DOMMatrix : WebKitCSSMatrix)(value + "");
  return m.isIdentity ? identity$3 : decompose(m.a, m.b, m.c, m.d, m.e, m.f);
}

function parseSvg(value) {
  if (value == null) return identity$3;
  if (!svgNode) svgNode = document.createElementNS("http://www.w3.org/2000/svg", "g");
  svgNode.setAttribute("transform", value);
  if (!(value = svgNode.transform.baseVal.consolidate())) return identity$3;
  value = value.matrix;
  return decompose(value.a, value.b, value.c, value.d, value.e, value.f);
}

function interpolateTransform(parse, pxComma, pxParen, degParen) {

  function pop(s) {
    return s.length ? s.pop() + " " : "";
  }

  function translate(xa, ya, xb, yb, s, q) {
    if (xa !== xb || ya !== yb) {
      var i = s.push("translate(", null, pxComma, null, pxParen);
      q.push({i: i - 4, x: interpolateNumber$1(xa, xb)}, {i: i - 2, x: interpolateNumber$1(ya, yb)});
    } else if (xb || yb) {
      s.push("translate(" + xb + pxComma + yb + pxParen);
    }
  }

  function rotate(a, b, s, q) {
    if (a !== b) {
      if (a - b > 180) b += 360; else if (b - a > 180) a += 360; // shortest path
      q.push({i: s.push(pop(s) + "rotate(", null, degParen) - 2, x: interpolateNumber$1(a, b)});
    } else if (b) {
      s.push(pop(s) + "rotate(" + b + degParen);
    }
  }

  function skewX(a, b, s, q) {
    if (a !== b) {
      q.push({i: s.push(pop(s) + "skewX(", null, degParen) - 2, x: interpolateNumber$1(a, b)});
    } else if (b) {
      s.push(pop(s) + "skewX(" + b + degParen);
    }
  }

  function scale(xa, ya, xb, yb, s, q) {
    if (xa !== xb || ya !== yb) {
      var i = s.push(pop(s) + "scale(", null, ",", null, ")");
      q.push({i: i - 4, x: interpolateNumber$1(xa, xb)}, {i: i - 2, x: interpolateNumber$1(ya, yb)});
    } else if (xb !== 1 || yb !== 1) {
      s.push(pop(s) + "scale(" + xb + "," + yb + ")");
    }
  }

  return function(a, b) {
    var s = [], // string constants and placeholders
        q = []; // number interpolators
    a = parse(a), b = parse(b);
    translate(a.translateX, a.translateY, b.translateX, b.translateY, s, q);
    rotate(a.rotate, b.rotate, s, q);
    skewX(a.skewX, b.skewX, s, q);
    scale(a.scaleX, a.scaleY, b.scaleX, b.scaleY, s, q);
    a = b = null; // gc
    return function(t) {
      var i = -1, n = q.length, o;
      while (++i < n) s[(o = q[i]).i] = o.x(t);
      return s.join("");
    };
  };
}

var interpolateTransformCss = interpolateTransform(parseCss, "px, ", "px)", "deg)");
var interpolateTransformSvg = interpolateTransform(parseSvg, ", ", ")", ")");

var epsilon2 = 1e-12;

function cosh(x) {
  return ((x = Math.exp(x)) + 1 / x) / 2;
}

function sinh(x) {
  return ((x = Math.exp(x)) - 1 / x) / 2;
}

function tanh(x) {
  return ((x = Math.exp(2 * x)) - 1) / (x + 1);
}

var interpolateZoom = (function zoomRho(rho, rho2, rho4) {

  // p0 = [ux0, uy0, w0]
  // p1 = [ux1, uy1, w1]
  function zoom(p0, p1) {
    var ux0 = p0[0], uy0 = p0[1], w0 = p0[2],
        ux1 = p1[0], uy1 = p1[1], w1 = p1[2],
        dx = ux1 - ux0,
        dy = uy1 - uy0,
        d2 = dx * dx + dy * dy,
        i,
        S;

    // Special case for u0 ≅ u1.
    if (d2 < epsilon2) {
      S = Math.log(w1 / w0) / rho;
      i = function(t) {
        return [
          ux0 + t * dx,
          uy0 + t * dy,
          w0 * Math.exp(rho * t * S)
        ];
      };
    }

    // General case.
    else {
      var d1 = Math.sqrt(d2),
          b0 = (w1 * w1 - w0 * w0 + rho4 * d2) / (2 * w0 * rho2 * d1),
          b1 = (w1 * w1 - w0 * w0 - rho4 * d2) / (2 * w1 * rho2 * d1),
          r0 = Math.log(Math.sqrt(b0 * b0 + 1) - b0),
          r1 = Math.log(Math.sqrt(b1 * b1 + 1) - b1);
      S = (r1 - r0) / rho;
      i = function(t) {
        var s = t * S,
            coshr0 = cosh(r0),
            u = w0 / (rho2 * d1) * (coshr0 * tanh(rho * s + r0) - sinh(r0));
        return [
          ux0 + u * dx,
          uy0 + u * dy,
          w0 * coshr0 / cosh(rho * s + r0)
        ];
      };
    }

    i.duration = S * 1000 * rho / Math.SQRT2;

    return i;
  }

  zoom.rho = function(_) {
    var _1 = Math.max(1e-3, +_), _2 = _1 * _1, _4 = _2 * _2;
    return zoomRho(_1, _2, _4);
  };

  return zoom;
})(Math.SQRT2, 2, 4);

function cubehelix(hue) {
  return (function cubehelixGamma(y) {
    y = +y;

    function cubehelix(start, end) {
      var h = hue((start = cubehelix$1(start)).h, (end = cubehelix$1(end)).h),
          s = nogamma(start.s, end.s),
          l = nogamma(start.l, end.l),
          opacity = nogamma(start.opacity, end.opacity);
      return function(t) {
        start.h = h(t);
        start.s = s(t);
        start.l = l(Math.pow(t, y));
        start.opacity = opacity(t);
        return start + "";
      };
    }

    cubehelix.gamma = cubehelixGamma;

    return cubehelix;
  })(1);
}

cubehelix(hue);
var cubehelixLong = cubehelix(nogamma);

function quantize(interpolator, n) {
  var samples = new Array(n);
  for (var i = 0; i < n; ++i) samples[i] = interpolator(i / (n - 1));
  return samples;
}

function constants(x) {
  return function() {
    return x;
  };
}

function number(x) {
  return +x;
}

var unit = [0, 1];

function identity$2(x) {
  return x;
}

function normalize(a, b) {
  return (b -= (a = +a))
      ? function(x) { return (x - a) / b; }
      : constants(isNaN(b) ? NaN : 0.5);
}

function clamper(a, b) {
  var t;
  if (a > b) t = a, a = b, b = t;
  return function(x) { return Math.max(a, Math.min(b, x)); };
}

// normalize(a, b)(x) takes a domain value x in [a,b] and returns the corresponding parameter t in [0,1].
// interpolate(a, b)(t) takes a parameter t in [0,1] and returns the corresponding range value x in [a,b].
function bimap(domain, range, interpolate) {
  var d0 = domain[0], d1 = domain[1], r0 = range[0], r1 = range[1];
  if (d1 < d0) d0 = normalize(d1, d0), r0 = interpolate(r1, r0);
  else d0 = normalize(d0, d1), r0 = interpolate(r0, r1);
  return function(x) { return r0(d0(x)); };
}

function polymap(domain, range, interpolate) {
  var j = Math.min(domain.length, range.length) - 1,
      d = new Array(j),
      r = new Array(j),
      i = -1;

  // Reverse descending domains.
  if (domain[j] < domain[0]) {
    domain = domain.slice().reverse();
    range = range.slice().reverse();
  }

  while (++i < j) {
    d[i] = normalize(domain[i], domain[i + 1]);
    r[i] = interpolate(range[i], range[i + 1]);
  }

  return function(x) {
    var i = bisect(domain, x, 1, j) - 1;
    return r[i](d[i](x));
  };
}

function copy$1(source, target) {
  return target
      .domain(source.domain())
      .range(source.range())
      .interpolate(source.interpolate())
      .clamp(source.clamp())
      .unknown(source.unknown());
}

function transformer$1() {
  var domain = unit,
      range = unit,
      interpolate = interpolate$1,
      transform,
      untransform,
      unknown,
      clamp = identity$2,
      piecewise,
      output,
      input;

  function rescale() {
    var n = Math.min(domain.length, range.length);
    if (clamp !== identity$2) clamp = clamper(domain[0], domain[n - 1]);
    piecewise = n > 2 ? polymap : bimap;
    output = input = null;
    return scale;
  }

  function scale(x) {
    return x == null || isNaN(x = +x) ? unknown : (output || (output = piecewise(domain.map(transform), range, interpolate)))(transform(clamp(x)));
  }

  scale.invert = function(y) {
    return clamp(untransform((input || (input = piecewise(range, domain.map(transform), interpolateNumber$1)))(y)));
  };

  scale.domain = function(_) {
    return arguments.length ? (domain = Array.from(_, number), rescale()) : domain.slice();
  };

  scale.range = function(_) {
    return arguments.length ? (range = Array.from(_), rescale()) : range.slice();
  };

  scale.rangeRound = function(_) {
    return range = Array.from(_), interpolate = interpolateRound, rescale();
  };

  scale.clamp = function(_) {
    return arguments.length ? (clamp = _ ? true : identity$2, rescale()) : clamp !== identity$2;
  };

  scale.interpolate = function(_) {
    return arguments.length ? (interpolate = _, rescale()) : interpolate;
  };

  scale.unknown = function(_) {
    return arguments.length ? (unknown = _, scale) : unknown;
  };

  return function(t, u) {
    transform = t, untransform = u;
    return rescale();
  };
}

function continuous() {
  return transformer$1()(identity$2, identity$2);
}

function formatDecimal(x) {
  return Math.abs(x = Math.round(x)) >= 1e21
      ? x.toLocaleString("en").replace(/,/g, "")
      : x.toString(10);
}

// Computes the decimal coefficient and exponent of the specified number x with
// significant digits p, where x is positive and p is in [1, 21] or undefined.
// For example, formatDecimalParts(1.23) returns ["123", 0].
function formatDecimalParts(x, p) {
  if (!isFinite(x) || x === 0) return null; // NaN, ±Infinity, ±0
  var i = (x = p ? x.toExponential(p - 1) : x.toExponential()).indexOf("e"), coefficient = x.slice(0, i);

  // The string returned by toExponential either has the form \d\.\d+e[-+]\d+
  // (e.g., 1.2e+3) or the form \de[-+]\d+ (e.g., 1e+3).
  return [
    coefficient.length > 1 ? coefficient[0] + coefficient.slice(2) : coefficient,
    +x.slice(i + 1)
  ];
}

function exponent(x) {
  return x = formatDecimalParts(Math.abs(x)), x ? x[1] : NaN;
}

function formatGroup(grouping, thousands) {
  return function(value, width) {
    var i = value.length,
        t = [],
        j = 0,
        g = grouping[0],
        length = 0;

    while (i > 0 && g > 0) {
      if (length + g + 1 > width) g = Math.max(1, width - length);
      t.push(value.substring(i -= g, i + g));
      if ((length += g + 1) > width) break;
      g = grouping[j = (j + 1) % grouping.length];
    }

    return t.reverse().join(thousands);
  };
}

function formatNumerals(numerals) {
  return function(value) {
    return value.replace(/[0-9]/g, function(i) {
      return numerals[+i];
    });
  };
}

// [[fill]align][sign][symbol][0][width][,][.precision][~][type]
var re = /^(?:(.)?([<>=^]))?([+\-( ])?([$#])?(0)?(\d+)?(,)?(\.\d+)?(~)?([a-z%])?$/i;

function formatSpecifier(specifier) {
  if (!(match = re.exec(specifier))) throw new Error("invalid format: " + specifier);
  var match;
  return new FormatSpecifier({
    fill: match[1],
    align: match[2],
    sign: match[3],
    symbol: match[4],
    zero: match[5],
    width: match[6],
    comma: match[7],
    precision: match[8] && match[8].slice(1),
    trim: match[9],
    type: match[10]
  });
}

formatSpecifier.prototype = FormatSpecifier.prototype; // instanceof

function FormatSpecifier(specifier) {
  this.fill = specifier.fill === undefined ? " " : specifier.fill + "";
  this.align = specifier.align === undefined ? ">" : specifier.align + "";
  this.sign = specifier.sign === undefined ? "-" : specifier.sign + "";
  this.symbol = specifier.symbol === undefined ? "" : specifier.symbol + "";
  this.zero = !!specifier.zero;
  this.width = specifier.width === undefined ? undefined : +specifier.width;
  this.comma = !!specifier.comma;
  this.precision = specifier.precision === undefined ? undefined : +specifier.precision;
  this.trim = !!specifier.trim;
  this.type = specifier.type === undefined ? "" : specifier.type + "";
}

FormatSpecifier.prototype.toString = function() {
  return this.fill
      + this.align
      + this.sign
      + this.symbol
      + (this.zero ? "0" : "")
      + (this.width === undefined ? "" : Math.max(1, this.width | 0))
      + (this.comma ? "," : "")
      + (this.precision === undefined ? "" : "." + Math.max(0, this.precision | 0))
      + (this.trim ? "~" : "")
      + this.type;
};

// Trims insignificant zeros, e.g., replaces 1.2000k with 1.2k.
function formatTrim(s) {
  out: for (var n = s.length, i = 1, i0 = -1, i1; i < n; ++i) {
    switch (s[i]) {
      case ".": i0 = i1 = i; break;
      case "0": if (i0 === 0) i0 = i; i1 = i; break;
      default: if (!+s[i]) break out; if (i0 > 0) i0 = 0; break;
    }
  }
  return i0 > 0 ? s.slice(0, i0) + s.slice(i1 + 1) : s;
}

var prefixExponent;

function formatPrefixAuto(x, p) {
  var d = formatDecimalParts(x, p);
  if (!d) return prefixExponent = undefined, x.toPrecision(p);
  var coefficient = d[0],
      exponent = d[1],
      i = exponent - (prefixExponent = Math.max(-8, Math.min(8, Math.floor(exponent / 3))) * 3) + 1,
      n = coefficient.length;
  return i === n ? coefficient
      : i > n ? coefficient + new Array(i - n + 1).join("0")
      : i > 0 ? coefficient.slice(0, i) + "." + coefficient.slice(i)
      : "0." + new Array(1 - i).join("0") + formatDecimalParts(x, Math.max(0, p + i - 1))[0]; // less than 1y!
}

function formatRounded(x, p) {
  var d = formatDecimalParts(x, p);
  if (!d) return x + "";
  var coefficient = d[0],
      exponent = d[1];
  return exponent < 0 ? "0." + new Array(-exponent).join("0") + coefficient
      : coefficient.length > exponent + 1 ? coefficient.slice(0, exponent + 1) + "." + coefficient.slice(exponent + 1)
      : coefficient + new Array(exponent - coefficient.length + 2).join("0");
}

var formatTypes = {
  "%": (x, p) => (x * 100).toFixed(p),
  "b": (x) => Math.round(x).toString(2),
  "c": (x) => x + "",
  "d": formatDecimal,
  "e": (x, p) => x.toExponential(p),
  "f": (x, p) => x.toFixed(p),
  "g": (x, p) => x.toPrecision(p),
  "o": (x) => Math.round(x).toString(8),
  "p": (x, p) => formatRounded(x * 100, p),
  "r": formatRounded,
  "s": formatPrefixAuto,
  "X": (x) => Math.round(x).toString(16).toUpperCase(),
  "x": (x) => Math.round(x).toString(16)
};

function identity$1(x) {
  return x;
}

var map = Array.prototype.map,
    prefixes = ["y","z","a","f","p","n","µ","m","","k","M","G","T","P","E","Z","Y"];

function formatLocale(locale) {
  var group = locale.grouping === undefined || locale.thousands === undefined ? identity$1 : formatGroup(map.call(locale.grouping, Number), locale.thousands + ""),
      currencyPrefix = locale.currency === undefined ? "" : locale.currency[0] + "",
      currencySuffix = locale.currency === undefined ? "" : locale.currency[1] + "",
      decimal = locale.decimal === undefined ? "." : locale.decimal + "",
      numerals = locale.numerals === undefined ? identity$1 : formatNumerals(map.call(locale.numerals, String)),
      percent = locale.percent === undefined ? "%" : locale.percent + "",
      minus = locale.minus === undefined ? "−" : locale.minus + "",
      nan = locale.nan === undefined ? "NaN" : locale.nan + "";

  function newFormat(specifier, options) {
    specifier = formatSpecifier(specifier);

    var fill = specifier.fill,
        align = specifier.align,
        sign = specifier.sign,
        symbol = specifier.symbol,
        zero = specifier.zero,
        width = specifier.width,
        comma = specifier.comma,
        precision = specifier.precision,
        trim = specifier.trim,
        type = specifier.type;

    // The "n" type is an alias for ",g".
    if (type === "n") comma = true, type = "g";

    // The "" type, and any invalid type, is an alias for ".12~g".
    else if (!formatTypes[type]) precision === undefined && (precision = 12), trim = true, type = "g";

    // If zero fill is specified, padding goes after sign and before digits.
    if (zero || (fill === "0" && align === "=")) zero = true, fill = "0", align = "=";

    // Compute the prefix and suffix.
    // For SI-prefix, the suffix is lazily computed.
    var prefix = (options && options.prefix !== undefined ? options.prefix : "") + (symbol === "$" ? currencyPrefix : symbol === "#" && /[boxX]/.test(type) ? "0" + type.toLowerCase() : ""),
        suffix = (symbol === "$" ? currencySuffix : /[%p]/.test(type) ? percent : "") + (options && options.suffix !== undefined ? options.suffix : "");

    // What format function should we use?
    // Is this an integer type?
    // Can this type generate exponential notation?
    var formatType = formatTypes[type],
        maybeSuffix = /[defgprs%]/.test(type);

    // Set the default precision if not specified,
    // or clamp the specified precision to the supported range.
    // For significant precision, it must be in [1, 21].
    // For fixed precision, it must be in [0, 20].
    precision = precision === undefined ? 6
        : /[gprs]/.test(type) ? Math.max(1, Math.min(21, precision))
        : Math.max(0, Math.min(20, precision));

    function format(value) {
      var valuePrefix = prefix,
          valueSuffix = suffix,
          i, n, c;

      if (type === "c") {
        valueSuffix = formatType(value) + valueSuffix;
        value = "";
      } else {
        value = +value;

        // Determine the sign. -0 is not less than 0, but 1 / -0 is!
        var valueNegative = value < 0 || 1 / value < 0;

        // Perform the initial formatting.
        value = isNaN(value) ? nan : formatType(Math.abs(value), precision);

        // Trim insignificant zeros.
        if (trim) value = formatTrim(value);

        // If a negative value rounds to zero after formatting, and no explicit positive sign is requested, hide the sign.
        if (valueNegative && +value === 0 && sign !== "+") valueNegative = false;

        // Compute the prefix and suffix.
        valuePrefix = (valueNegative ? (sign === "(" ? sign : minus) : sign === "-" || sign === "(" ? "" : sign) + valuePrefix;
        valueSuffix = (type === "s" && !isNaN(value) && prefixExponent !== undefined ? prefixes[8 + prefixExponent / 3] : "") + valueSuffix + (valueNegative && sign === "(" ? ")" : "");

        // Break the formatted value into the integer “value” part that can be
        // grouped, and fractional or exponential “suffix” part that is not.
        if (maybeSuffix) {
          i = -1, n = value.length;
          while (++i < n) {
            if (c = value.charCodeAt(i), 48 > c || c > 57) {
              valueSuffix = (c === 46 ? decimal + value.slice(i + 1) : value.slice(i)) + valueSuffix;
              value = value.slice(0, i);
              break;
            }
          }
        }
      }

      // If the fill character is not "0", grouping is applied before padding.
      if (comma && !zero) value = group(value, Infinity);

      // Compute the padding.
      var length = valuePrefix.length + value.length + valueSuffix.length,
          padding = length < width ? new Array(width - length + 1).join(fill) : "";

      // If the fill character is "0", grouping is applied after padding.
      if (comma && zero) value = group(padding + value, padding.length ? width - valueSuffix.length : Infinity), padding = "";

      // Reconstruct the final output based on the desired alignment.
      switch (align) {
        case "<": value = valuePrefix + value + valueSuffix + padding; break;
        case "=": value = valuePrefix + padding + value + valueSuffix; break;
        case "^": value = padding.slice(0, length = padding.length >> 1) + valuePrefix + value + valueSuffix + padding.slice(length); break;
        default: value = padding + valuePrefix + value + valueSuffix; break;
      }

      return numerals(value);
    }

    format.toString = function() {
      return specifier + "";
    };

    return format;
  }

  function formatPrefix(specifier, value) {
    var e = Math.max(-8, Math.min(8, Math.floor(exponent(value) / 3))) * 3,
        k = Math.pow(10, -e),
        f = newFormat((specifier = formatSpecifier(specifier), specifier.type = "f", specifier), {suffix: prefixes[8 + e / 3]});
    return function(value) {
      return f(k * value);
    };
  }

  return {
    format: newFormat,
    formatPrefix: formatPrefix
  };
}

var locale;
var format;
var formatPrefix;

defaultLocale({
  thousands: ",",
  grouping: [3],
  currency: ["$", ""]
});

function defaultLocale(definition) {
  locale = formatLocale(definition);
  format = locale.format;
  formatPrefix = locale.formatPrefix;
  return locale;
}

function precisionFixed(step) {
  return Math.max(0, -exponent(Math.abs(step)));
}

function precisionPrefix(step, value) {
  return Math.max(0, Math.max(-8, Math.min(8, Math.floor(exponent(value) / 3))) * 3 - exponent(Math.abs(step)));
}

function precisionRound(step, max) {
  step = Math.abs(step), max = Math.abs(max) - step;
  return Math.max(0, exponent(max) - exponent(step)) + 1;
}

function tickFormat(start, stop, count, specifier) {
  var step = tickStep(start, stop, count),
      precision;
  specifier = formatSpecifier(specifier == null ? ",f" : specifier);
  switch (specifier.type) {
    case "s": {
      var value = Math.max(Math.abs(start), Math.abs(stop));
      if (specifier.precision == null && !isNaN(precision = precisionPrefix(step, value))) specifier.precision = precision;
      return formatPrefix(specifier, value);
    }
    case "":
    case "e":
    case "g":
    case "p":
    case "r": {
      if (specifier.precision == null && !isNaN(precision = precisionRound(step, Math.max(Math.abs(start), Math.abs(stop))))) specifier.precision = precision - (specifier.type === "e");
      break;
    }
    case "f":
    case "%": {
      if (specifier.precision == null && !isNaN(precision = precisionFixed(step))) specifier.precision = precision - (specifier.type === "%") * 2;
      break;
    }
  }
  return format(specifier);
}

function linearish(scale) {
  var domain = scale.domain;

  scale.ticks = function(count) {
    var d = domain();
    return ticks(d[0], d[d.length - 1], count == null ? 10 : count);
  };

  scale.tickFormat = function(count, specifier) {
    var d = domain();
    return tickFormat(d[0], d[d.length - 1], count == null ? 10 : count, specifier);
  };

  scale.nice = function(count) {
    if (count == null) count = 10;

    var d = domain();
    var i0 = 0;
    var i1 = d.length - 1;
    var start = d[i0];
    var stop = d[i1];
    var prestep;
    var step;
    var maxIter = 10;

    if (stop < start) {
      step = start, start = stop, stop = step;
      step = i0, i0 = i1, i1 = step;
    }

    while (maxIter-- > 0) {
      step = tickIncrement(start, stop, count);
      if (step === prestep) {
        d[i0] = start;
        d[i1] = stop;
        return domain(d);
      } else if (step > 0) {
        start = Math.floor(start / step) * step;
        stop = Math.ceil(stop / step) * step;
      } else if (step < 0) {
        start = Math.ceil(start * step) / step;
        stop = Math.floor(stop * step) / step;
      } else {
        break;
      }
      prestep = step;
    }

    return scale;
  };

  return scale;
}

function linear() {
  var scale = continuous();

  scale.copy = function() {
    return copy$1(scale, linear());
  };

  initRange.apply(scale, arguments);

  return linearish(scale);
}

function transformer() {
  var x0 = 0,
      x1 = 1,
      t0,
      t1,
      k10,
      transform,
      interpolator = identity$2,
      clamp = false,
      unknown;

  function scale(x) {
    return x == null || isNaN(x = +x) ? unknown : interpolator(k10 === 0 ? 0.5 : (x = (transform(x) - t0) * k10, clamp ? Math.max(0, Math.min(1, x)) : x));
  }

  scale.domain = function(_) {
    return arguments.length ? ([x0, x1] = _, t0 = transform(x0 = +x0), t1 = transform(x1 = +x1), k10 = t0 === t1 ? 0 : 1 / (t1 - t0), scale) : [x0, x1];
  };

  scale.clamp = function(_) {
    return arguments.length ? (clamp = !!_, scale) : clamp;
  };

  scale.interpolator = function(_) {
    return arguments.length ? (interpolator = _, scale) : interpolator;
  };

  function range(interpolate) {
    return function(_) {
      var r0, r1;
      return arguments.length ? ([r0, r1] = _, interpolator = interpolate(r0, r1), scale) : [interpolator(0), interpolator(1)];
    };
  }

  scale.range = range(interpolate$1);

  scale.rangeRound = range(interpolateRound);

  scale.unknown = function(_) {
    return arguments.length ? (unknown = _, scale) : unknown;
  };

  return function(t) {
    transform = t, t0 = t(x0), t1 = t(x1), k10 = t0 === t1 ? 0 : 1 / (t1 - t0);
    return scale;
  };
}

function copy(source, target) {
  return target
      .domain(source.domain())
      .interpolator(source.interpolator())
      .clamp(source.clamp())
      .unknown(source.unknown());
}

function sequential$1() {
  var scale = linearish(transformer()(identity$2));

  scale.copy = function() {
    return copy(scale, sequential$1());
  };

  return initInterpolator.apply(scale, arguments);
}

function formatLength(length) {
  const rounded = Math.round(length);
  if (rounded >= 1000) {
    const kilobases = rounded / 1000;
    return `${Number(kilobases.toFixed(kilobases >= 10 ? 0 : 1))} kb`;
  }
  return `${rounded} bp`;
}

function featureText(count) {
  return `${count} ${count === 1 ? "feature" : "features"}`;
}

const TRIM_INDICATOR_DEFAULTS = Object.freeze({
  show: true, fontSize: 10, fontWeight: 600, borderWidth: 3, borderOpacity: 1,
});

/** Shared typography for collision lanes and renderer text. */
function resolveTrimIndicatorStyle(style = {}) {
  const { fontSize, fontWeight, borderWidth, borderOpacity } = { ...TRIM_INDICATOR_DEFAULTS, ...style };
  return { fontSize, fontWeight, borderWidth, borderOpacity,
    lineHeight: Math.ceil(fontSize * 1.2),
    characterWidth: fontSize * (fontWeight >= 600 ? 0.6 : 0.56) };
}

function indicatorBounds(locus, indicator, metrics) {
  const width = indicator.text.length * metrics.characterWidth;
  const x = locus.x + indicator.x;
  const left = indicator.anchor === "end" ? x - width : x;
  return {
    left: left - 2,
    right: left + width + 2,
    top: locus.y + indicator.y - 1,
    bottom: locus.y + indicator.y + metrics.fontSize + 1,
  };
}

function overlaps(one, two) {
  return (
    one.left < two.right && one.right > two.left &&
    one.top < two.bottom && one.bottom > two.top
  );
}

/**
 * Assign the smallest non-overlapping vertical lane to every trim label.
 * This keeps both labels on one locus aligned whenever they fit, while also
 * preventing labels from separate loci in the same cluster from colliding.
 */
function arrangeTrimIndicators(loci, replacements = new Map(), style = {}) {
  const metrics = resolveTrimIndicatorStyle(style);
  const arranged = new Map();
  const placed = [];
  for (const locus of [...loci].sort((one, two) => one.y - two.y || one.x - two.x)) {
    const indicators = replacements.get(locus.source.uid) || locus.trimIndicators || [];
    const positioned = [];
    for (const indicator of indicators) {
      const next = { ...indicator };
      let bounds = indicatorBounds(locus, next, metrics);
      while (placed.some((candidate) => overlaps(bounds, candidate))) {
        next.y += metrics.lineHeight;
        bounds = indicatorBounds(locus, next, metrics);
      }
      positioned.push(next);
      placed.push(bounds);
    }
    arranged.set(locus.source.uid, positioned);
  }
  return arranged;
}

/**
 * Describe the hidden flanks of a trimmed locus in its local display space.
 * The resulting records are deliberately renderer-neutral: SVG can use them
 * as text nodes while Canvas and WebGPU's Canvas overlay draw the same labels.
 */
function createTrimIndicators({ locus, state, getGeneState, scaleX, shape = {} }) {
  if (!locus || !state) return [];
  const start = Number(state.start);
  const end = Number(state.end);
  const fullStart = Number(locus.start);
  const fullEnd = Number(locus.end);
  if (![start, end, fullStart, fullEnd].every(Number.isFinite)) return [];

  const genes = locus.genes || [];
  const countBefore = (boundary) =>
    genes.filter((gene) => Number(getGeneState(gene)?.end) <= boundary).length;
  const countAfter = (boundary) =>
    genes.filter((gene) => Number(getGeneState(gene)?.start) >= boundary).length;
  const y = (shape.tipHeight || 0) * 2 + (shape.bodyHeight || 0) + 4;
  const indicators = [];

  if (start > fullStart) {
    indicators.push({
      side: "left",
      x: scaleX(start) + 3,
      y,
      anchor: "start",
      text: `← ${formatLength(start - fullStart)} · ${featureText(countBefore(start))}`,
    });
  }
  if (end < fullEnd) {
    indicators.push({
      side: "right",
      x: scaleX(end) - 3,
      y,
      anchor: "end",
      text: `${featureText(countAfter(end))} · ${formatLength(fullEnd - end)} →`,
    });
  }
  return indicators;
}

// Scene edits preserve the previous scene for animation. Copying a multi-million
// entry Map for a small edit is expensive, so share a stable base and replace
// only changed records. Periodically compact to bound retained overrides.
class PatchedLinkRecords {
  constructor(base, changes) { this.base = base; this.changes = changes; }
  get size() { return this.base.size; }
  get(uid) { return this.changes.has(uid) ? this.changes.get(uid) : this.base.get(uid); }
  has(uid) { return this.base.has(uid); }
  *entries() {
    for (const [uid, record] of this.base) yield [uid, this.changes.has(uid) ? this.changes.get(uid) : record];
  }
  *keys() { yield* this.base.keys(); }
  *values() { for (const [, record] of this.entries()) yield record; }
  [Symbol.iterator]() { return this.entries(); }
}

class UndrawableLinkLayout {
  constructor(source, order, allowed) { this.source = source; this.order = order; this.allowed = allowed; }
}
Object.assign(UndrawableLinkLayout.prototype, {
  anchors: null, bounds: null, labelPosition: null, visible: false,
});

// Materialize geometry only for adjacent pairs. All retained links remain
// addressable in input order, and previews can derive nonadjacent records.
class LazyLinkRecords {
  constructor(index, geometry, allowed) { this.index = index; this.geometry = geometry; this.allowed = allowed; }
  get size() { return this.index.size; }
  has(uid) { return this.index.has(uid); }
  get(uid) {
    const existing = this.geometry.get(uid);
    if (existing) return existing;
    const source = this.index.get(uid);
    return source ? new UndrawableLinkLayout(source, this.index.order(uid), this.allowed(source)) : undefined;
  }
  *keys() { yield* this.index.keys(); }
  *values() { for (const uid of this.keys()) yield this.get(uid); }
  *entries() { for (const uid of this.keys()) yield [uid, this.get(uid)]; }
  [Symbol.iterator]() { return this.entries(); }
}

// An animation frame is transient and never patched again; layer its small
// changes over the target scene without copying its persistent edit overlay.
function overlayLinkRecords(records, changes) {
  return changes.size ? new PatchedLinkRecords(records, changes) : records;
}

function patchLinkRecords(records, changes) {
  if (!changes.size) return records;
  const base = records instanceof PatchedLinkRecords ? records.base : records;
  const combined = records instanceof PatchedLinkRecords ? new Map(records.changes) : new Map();
  for (const [uid, record] of changes) {
    if (!base.has(uid)) throw new TypeError("Link scene patches cannot add records.");
    combined.set(uid, record);
  }
  if (combined.size > base.size / 4) {
    const compacted = new Map(base);
    for (const [uid, record] of combined) compacted.set(uid, record);
    return compacted;
  }
  return new PatchedLinkRecords(base, combined);
}

// Ordinary links have numeric positions; factorised links use [match, query,
// target] so their order remains exact even when the implied count is huge.
function comparePainterOrder(left, right) {
  if (typeof left === "number" && typeof right === "number") return left - right;
  const a = Array.isArray(left) ? left : [left], b = Array.isArray(right) ? right : [right];
  for (let i = 0; i < Math.max(a.length, b.length); i++) {
    const difference = (a[i] ?? 0) - (b[i] ?? 0);
    if (difference) return difference;
  }
  return 0;
}

function validPainterOrder(order) {
  return Number.isFinite(order) || Array.isArray(order) && order.length > 0 && order.every(Number.isSafeInteger);
}

function clusterUidForLocus(locus) {
  return locus.cluster?.uid ?? locus.cluster?.source?.uid ?? locus.source.clusterUid;
}

function chromeForPreview(scene, maxX) {
  if (!scene.chrome) return null;
  const dx = scene.annotationPanels?.length ? annotationOffsetForPreview(scene, { contentMaxX: maxX }) : maxX - scene.bounds.maxX;
  return {
    ...scene.chrome,
    legend: {
      ...scene.chrome.legend,
      position: {
        ...scene.chrome.legend.position,
        x:
          scene.chrome.legend.placement === "bottom"
            ? scene.chrome.legend.position.x
            : scene.chrome.legend.position.x + dx,
      },
    },
  };
}

/** Keep the annotation group beyond stationary scales while loci move. */
function annotationOffsetForPreview(scene, preview) {
  if (!scene.annotationPanels?.length || preview?.contentMaxX === undefined) return 0;
  let right = -Infinity;
  for (const locus of scene.loci.values()) right = Math.max(right, locus.worldEnd);
  const movingRight = scene.bounds.maxX + preview.contentMaxX - right;
  return Math.max(movingRight, scene.annotationChromeRight ?? -Infinity) -
    (scene.annotationAnchorX ?? scene.bounds.maxX);
}

function locusPreview(scene, fields, { startFor, endFor, alignLabels = false,
  affectedClusters = scene.clusters.values(), labelWidthFor = null }) {
  let contentMaxX = -Infinity;
  for (const locus of scene.loci.values()) contentMaxX = Math.max(contentMaxX, endFor(locus));
  const alignment = scene.clusters.values().next().value?.info.anchor === "start" ? "left" : "right";
  const labels = layoutClusterLabels(alignLabels ? scene.clusters.values() : affectedClusters, {
    alignLabels, labelAlignment: alignment, startFor,
    textFor: (cluster) => fields.clusterLabelTexts?.get(cluster.source.uid) ?? cluster.info.locusText,
    widthFor: (cluster, text) => labelWidthFor && fields.clusterLabelTexts?.has(cluster.source.uid)
      ? labelWidthFor(cluster.source, text) : cluster.info.width,
  });
  const clusterLabelOffsets = new Map([...labels].map(([uid, info]) =>
    [uid, info.x - scene.clusters.get(uid).info.x]));
  return {
    ...fields,
    contentMaxX,
    clusterLabelOffsets,
    chrome: chromeForPreview(scene, contentMaxX),
  };
}

/** Describe several transient locus translations without rebuilding the scene. */
function createLocusOffsetsPreview(scene, offsets, { alignLabels }) {
  const locusOffsets = new Map();
  const affectedClusters = new Set();
  for (const [locusUid, offset] of offsets) {
    const locus = scene.loci.get(locusUid);
    if (!locus) continue;
    locusOffsets.set(locusUid, offset - locus.localX);
    const cluster = scene.clusters.get(locus.cluster.uid);
    if (cluster) affectedClusters.add(cluster);
  }
  if (!locusOffsets.size) return null;
  const offsetFor = (candidate) => locusOffsets.get(candidate.source.uid) || 0;
  const startFor = (candidate) => candidate.worldStart + offsetFor(candidate);
  const endFor = (candidate) => candidate.worldEnd + offsetFor(candidate);
  return locusPreview(scene, {
    type: "locus-offsets",
    locusOffsets,
  }, { startFor, endFor, alignLabels, affectedClusters });
}

/**
 * Describe a transient trim using the current scene and updated locus-scale
 * offsets. The controller updates scales (but not the scene) before calling
 * this, so sibling loci retain their correct packed positions without a full
 * data-to-scene projection for every pointer event.
 */
function createLocusTrimPreview(
  scene,
  locusUid,
  state,
  { localXFor, scaleX, alignLabels, shape, trimIndicatorStyle = {}, clusterLabelText = null, labelWidthFor = null }
) {
  const locus = scene.loci.get(locusUid);
  if (!locus) return null;

  const locusOffsets = new Map();
  for (const candidate of scene.loci.values()) {
    locusOffsets.set(candidate.source.uid, localXFor(candidate.source.uid) - candidate.localX);
  }
  const offsetFor = (candidate) => locusOffsets.get(candidate.source.uid) || 0;
  const trimmed = {
    worldStart: locus.x + offsetFor(locus) + scaleX(state.start),
    worldEnd: locus.x + offsetFor(locus) + scaleX(state.end),
    track: {
      ...locus.track,
      x1: scaleX(state.start),
      x2: scaleX(state.end),
    },
    hover: {
      ...locus.hover,
      x: scaleX(state.start),
      width: scaleX(state.end) - scaleX(state.start),
      leftHandleX: scaleX(state.start) - 8,
      rightHandleX: scaleX(state.end),
    },
    trimIndicators: createTrimIndicators({
      locus: locus.source,
      state,
      getGeneState: (gene) => scene.genes.get(gene.uid)?.display || gene,
      scaleX,
      shape,
    }),
  };
  const locusGeometry = new Map([[locusUid, trimmed]]);
  const arrangedTrimIndicators = arrangeTrimIndicators(
    scene.loci.values(),
    new Map([[locusUid, trimmed.trimIndicators]]),
    trimIndicatorStyle
  );
  trimmed.trimIndicators = arrangedTrimIndicators.get(locusUid) || [];
  const startFor = (candidate) =>
    candidate.source.uid === locusUid
      ? trimmed.worldStart
      : candidate.worldStart + offsetFor(candidate);
  const endFor = (candidate) =>
    candidate.source.uid === locusUid
      ? trimmed.worldEnd
      : candidate.worldEnd + offsetFor(candidate);
  const geneVisibility = new Map();
  for (const gene of locus.genes) {
    geneVisibility.set(
      gene.source.uid,
      gene.display.start >= state.start && gene.display.end <= state.end + 1
    );
  }

  return locusPreview(scene, {
    type: "locus-trim",
    locusUid,
    locusOffsets,
    loci: locusGeometry,
    geneVisibility,
    ...(clusterLabelText === null
      ? {}
      : {
          clusterLabelTexts: new Map([[
            clusterUidForLocus(locus),
            clusterLabelText,
          ]]),
        }),
  }, { startFor, endFor, alignLabels, labelWidthFor });
}

// Preview patches carry layout deltas rather than cloned scenes. These
// accessors keep SVG, Canvas chrome, and dense WebGPU marks on the same
// locus, cluster, and link geometry.
function locusOffsetForPreview(preview, locusUid) {
  return preview?.locusOffsets?.get(locusUid) ?? 0;
}

function clusterLabelOffsetForPreview(preview, clusterUid) {
  return preview?.clusterLabelOffsets?.get(clusterUid) || 0;
}

function clusterLabelTextForPreview(preview, clusterUid, fallback) {
  return preview?.clusterLabelTexts?.get(clusterUid) ?? fallback;
}

function clusterOffsetForPreview(preview, clusterUid) {
  return preview?.clusterOffsets?.get(clusterUid) || 0;
}

function previewOffsetsForLocus(preview, locus) {
  if (!preview || !locus) return { x: 0, y: 0 };
  return {
    x: locusOffsetForPreview(preview, locus.source?.uid),
    y: clusterOffsetForPreview(preview, locus.cluster?.uid ?? locus.source?.clusterUid),
  };
}

function locusGeometryForPreview(preview, locus) {
  if (preview?.type === "locus-flip") {
    const axis = preview.axes?.get(locus.source.uid);
    if (axis !== undefined) {
      const flip = (x) => x + (axis * 2 - x - x) * preview.progress;
      const start = flip(locus.worldStart);
      const end = flip(locus.worldEnd);
      const hoverStart = flip(locus.x + locus.hover.x);
      const hoverEnd = flip(locus.x + locus.hover.x + locus.hover.width);
      const left = Math.min(start, end);
      const right = Math.max(start, end);
      return {
        offsets: previewOffsetsForLocus(preview, locus),
        worldStart: left,
        worldEnd: right,
        track: {
          ...locus.track,
          x1: flip(locus.x + locus.track.x1) - locus.x,
          x2: flip(locus.x + locus.track.x2) - locus.x,
        },
        hover: {
          ...locus.hover,
          x: Math.min(hoverStart, hoverEnd) - locus.x,
          width: Math.abs(hoverEnd - hoverStart),
          leftHandleX: left - locus.x - 8,
          rightHandleX: right - locus.x,
        },
      };
    }
  }
  const trimmed = preview?.loci?.get(locus.source.uid);
  return {
    offsets: previewOffsetsForLocus(preview, locus),
    ...(trimmed || {}),
  };
}

function geneVisibleForPreview(preview, gene) {
  return gene && (preview?.geneVisibility?.get(gene.source.uid) ?? gene.visible);
}

/** Describe flip frames without re-projecting the chart. */
function hasDirectionalStrand(gene) {
  return gene?.display.strand === 1 || gene?.display.strand === -1;
}

// Reflected endpoints reverse their order, whereas unstranded endpoints do
// not. Those linked loci need the general source-to-target transition.
function canPreviewLocusFlip(scene, locusUid) {
  const locus = scene?.loci.get(locusUid);
  if (!locus) return false;
  for (const gene of locus.genes) {
    if (hasDirectionalStrand(gene)) continue;
    for (const source of scene.linksByGene.get(gene.source.uid) || []) {
      if (scene.links.get(source.uid)?.visible) return false;
    }
  }
  return true;
}

function createLocusFlipPreview(
  scene,
  locusUid,
  { progress = 0, clusterLabelText = null } = {}
) {
  const locus = scene.loci.get(locusUid);
  if (!locus) return null;
  return createLocusFlipsPreview(scene, [locusUid], {
    progress,
    clusterLabelTexts: clusterLabelText === null ? null : new Map([[clusterUidForLocus(locus), clusterLabelText]]),
  });
}

/** Describe simultaneous flips against a shared, unchanged source scene. */
function createLocusFlipsPreview(scene, locusIds, { progress = 0, clusterLabelTexts = null } = {}) {
  const axes = new Map();
  for (const uid of locusIds) {
    const locus = scene.loci.get(uid);
    if (locus) axes.set(uid, (locus.worldStart + locus.worldEnd) / 2);
  }
  if (!axes.size) return null;
  return {
    type: "locus-flip",
    locusUid: axes.keys().next().value,
    progress,
    ...(clusterLabelTexts === null ? {} : { clusterLabelTexts }),
    // The projected bounds reflect the currently displayed locus, including
    // any committed trim. Source coordinates describe the original record and
    // must not determine the transient flip axis.
    axes,
  };
}

// A flip plus row/locus translations can share the retained source geometry.
function createLocusFlipTransition(source, target, locusIds, { clusterLabelTexts = null } = {}) {
  const selected = new Set(locusIds || []), changes = target?.changes;
  if (!source || !selected.size || !changes?.clusters || !changes?.loci) return null;
  if (source.clusterOrder?.length !== target.clusterOrder?.length ||
      source.clusterOrder?.some((uid, index) => uid !== target.clusterOrder[index])) return null;
  const clusterDeltas = new Map(), locusDeltas = new Map();
  for (const uid of changes.clusters) {
    const before = source.clusters.get(uid), after = target.clusters.get(uid);
    if (!before || !after || !Number.isFinite(after.x - before.x) || !Number.isFinite(after.y - before.y)) return null;
    if (!sameCoordinate(before.y, after.y)) clusterDeltas.set(uid, after.y - before.y);
  }
  for (const uid of changes.loci) {
    const before = source.loci.get(uid), after = target.loci.get(uid);
    if (!before || !after) return null;
    // A flipped trimmed locus can change its coordinate origin while its
    // visible world-space span remains unchanged.
    const dx = after.worldStart - before.worldStart, dy = clusterDeltas.get(before.cluster.uid) || 0;
    if (!Number.isFinite(dx) || !sameCoordinate(after.y, before.y + dy) ||
        !sameCoordinate(after.worldEnd, before.worldEnd + dx, before.worldEnd, before.worldStart, dx) ||
        (selected.has(uid) ? before.state.flipped === after.state.flipped : before.state.flipped !== after.state.flipped)) return null;
    if (selected.has(uid)) {
      if (before.state.trimLeft?.uid !== after.state.trimRight?.uid ||
          before.state.trimRight?.uid !== after.state.trimLeft?.uid) return null;
    } else if (!sameCoordinate(after.x, before.x + dx, before.x, dx) ||
        before.state.start !== after.state.start || before.state.end !== after.state.end) return null;
    if (!sameCoordinate(before.worldStart, after.worldStart)) locusDeltas.set(uid, dx);
  }
  if ([...selected].some((uid) => !changes.loci.has(uid))) return null;
  for (const uid of changes.genes || []) {
    const before = source.genes.get(uid), after = target.genes.get(uid);
    if (!before || !after || before.visible !== after.visible) return null;
    const locus = before.locus, dx = locusDeltas.get(locus.source.uid) || 0;
    const dy = clusterDeltas.get(locus.cluster.uid) || 0;
    const axis = (locus.worldStart + locus.worldEnd) / 2;
    const minX = selected.has(locus.source.uid) ? 2 * axis - before.bounds.maxX + dx : before.bounds.minX + dx;
    const maxX = selected.has(locus.source.uid) ? 2 * axis - before.bounds.minX + dx : before.bounds.maxX + dx;
    if (!sameCoordinate(after.bounds.minX, minX, axis, locus.worldStart, locus.worldEnd) ||
        !sameCoordinate(after.bounds.maxX, maxX, axis, locus.worldStart, locus.worldEnd) ||
        !sameCoordinate(after.bounds.minY, before.bounds.minY + dy) ||
        !sameCoordinate(after.bounds.maxY, before.bounds.maxY + dy)) return null;
  }
  for (const uid of changes.links || []) {
    const before = source.links.get(uid), after = target.links.get(uid);
    if (before?.visible !== after?.visible) return null;
    if (before?.visible) for (const endpoint of [before.source.query, before.source.target]) {
      const gene = source.genes.get(endpointGeneId(endpoint));
      // An unstranded link endpoint keeps its ordering after a flip, unlike a
      // reflected directional endpoint. Use the general transition for it.
      if (selected.has(gene?.locus.source.uid) && !hasDirectionalStrand(gene)) return null;
    }
  }
  const preview = createLocusFlipsPreview(source, selected, { clusterLabelTexts });
  return preview && { ...preview, clusterDeltas, locusDeltas };
}

function locusFlipTransitionFrame(scene, transition, progress, { alignLabels = false, labelWidthFor = null } = {}) {
  if (!transition.locusDeltas.size && !transition.clusterDeltas.size) return { ...transition, progress };
  const locusOffsets = new Map([...transition.locusDeltas].map(([uid, delta]) => [uid, delta * progress]));
  const clusterOffsets = new Map([...transition.clusterDeltas].map(([uid, delta]) => [uid, delta * progress]));
  const offset = (locus) => locusOffsets.get(locus.source.uid) || 0;
  return locusPreview(scene, { ...transition, progress, locusOffsets, clusterOffsets }, {
    startFor: (locus) => locus.worldStart + offset(locus), endFor: (locus) => locus.worldEnd + offset(locus),
    alignLabels, labelWidthFor,
  });
}

/** Describe temporary cluster rows without rebuilding a scene. */
function createClusterDragPreview(scene, { clusterUid, position, positions, order, rows }) {
  const clusterOffsets = new Map();
  const clusterOrder = new Map();
  for (const [index, uid] of order.entries()) {
    const cluster = scene.clusters.get(uid);
    if (!cluster) continue;
    const y = positions?.get(uid) ?? (uid === clusterUid ? position : rows[index]);
    clusterOffsets.set(uid, y - cluster.y);
    clusterOrder.set(uid, index);
  }
  return { type: "cluster-drag", clusterUid, clusterOffsets, clusterOrder };
}

function flipAxisForGene(preview, gene) {
  return preview?.type === "locus-flip"
    ? preview.axes?.get(gene?.locus?.source?.uid)
    : undefined;
}

function geneGeometryForPreview(preview, gene) {
  const axis = flipAxisForGene(preview, gene);
  if (axis === undefined) return {};
  const progress = preview.progress;
  const flipScale = 1 - 2 * progress;
  const flip = (x) => axis + (x - axis) * flipScale;
  return {
    flipAxis: axis,
    flipScale,
    labelX: flip(gene.locus.x + gene.label.x),
  };
}

function linkOffsetsForPreview(scene, link, preview) {
  const query = endpointLocus(link.source.query, scene), target = endpointLocus(link.source.target, scene);
  const uidFor = (endpoint, locus) => locus?.source?.uid ?? scene.genes.get(endpointGeneId(endpoint))?.source?.locusUid;
  const queryOffset = locusOffsetForPreview(preview, uidFor(link.source.query, query));
  const targetOffset = locusOffsetForPreview(preview, uidFor(link.source.target, target));
  // Link anchors are ordered from the upper locus to the lower one, not from
  // source.query to source.target.
  return query?.y <= target?.y
    ? { a: queryOffset, b: targetOffset }
    : { a: targetOffset, b: queryOffset };
}

function previewLinkAnchors(scene, link, preview, config) {
  const query = endpointLocus(link.source.query, scene), target = endpointLocus(link.source.target, scene);
  if (!query || !target) return null;
  const anchorForGene = (gene) => {
    const offsets = previewOffsetsForLocus(preview, gene.locus);
    // Bounds are calculated when the retained scene is built and equal the
    // polygon's horizontal extent. Reusing them avoids a vertex scan for each
    // animated link endpoint on every frame.
    let minX = gene.bounds?.minX;
    let maxX = gene.bounds?.maxX;
    // Retain support for compact third-party scenes that only expose a
    // polygon. Production scenes always take the cached-bounds path above.
    if (!Number.isFinite(minX) || !Number.isFinite(maxX)) {
      minX = Infinity;
      maxX = -Infinity;
      for (let index = 0; index < gene.polygon.length; index += 2) {
        minX = Math.min(minX, gene.polygon[index]);
        maxX = Math.max(maxX, gene.polygon[index]);
      }
    }
    const forward = gene.display.strand === 1;
    const axis = flipAxisForGene(preview, gene);
    if (axis === undefined) {
      return [
        (forward ? minX : maxX) + offsets.x,
        (forward ? maxX : minX) + offsets.x,
        gene.locus.y + gene.locus.track.y + offsets.y,
      ];
    }
    const progress = preview.progress;
    const targetMin = axis * 2 - maxX;
    const targetMax = axis * 2 - minX;
    const from = forward ? [minX, maxX] : [maxX, minX];
    const to = forward ? [targetMax, targetMin] : [targetMin, targetMax];
    return [
      from[0] + (to[0] - from[0]) * progress + offsets.x,
      from[1] + (to[1] - from[1]) * progress + offsets.x,
      gene.locus.y + gene.locus.track.y + offsets.y,
    ];
  };
  const anchorFor = (endpoint, locus, reverse = false) => {
    if (endpoint.kind !== "span") {
      const anchors = anchorForGene(scene.genes.get(endpointGeneId(endpoint)));
      return reverse ? [anchors[1], anchors[0], anchors[2]] : anchors;
    }
    const projected = projectSceneEndpoint(endpoint, scene);
    if (!projected) return null;
    let [first, second, y] = projected.anchors;
    if (reverse) [first, second] = [second, first];
    const axis = preview?.type === "locus-flip" ? preview.axes?.get(locus.source.uid) : undefined;
    if (axis !== undefined) {
      first += (2 * axis - 2 * first) * preview.progress;
      second += (2 * axis - 2 * second) * preview.progress;
    }
    const offsets = previewOffsetsForLocus(preview, locus);
    return [first + offsets.x, second + offsets.x, y + offsets.y];
  };
  const first = anchorFor(link.source.query, query), second = anchorFor(link.source.target, target,
    link.source.orientation === -1 && (link.source.query.kind === "span" || link.source.target.kind === "span"));
  return first && second ? offsetLinkRows(orderLinkAnchors(first, second), linkRowInset(config)) : null;
}

function linkGeometryForPreview(scene, link, preview, config) {
  const visible = linkVisibleForPreview(scene, link, preview, config);
  const spans = link.source.query.kind === "span" || link.source.target.kind === "span";
  if (spans && preview) return { visible, anchors: visible ? previewLinkAnchors(scene, link, preview, config) : link.anchors };
  if (preview?.type === "cluster-drag" || preview?.type === "locus-flip") {
    const query = scene.genes.get(endpointGeneId(link.source.query));
    const target = scene.genes.get(endpointGeneId(link.source.target));
    const affected = preview.type === "cluster-drag" ||
      preview.axes?.has(query?.locus?.source?.uid) ||
      preview.axes?.has(target?.locus?.source?.uid) ||
      preview.locusOffsets?.has(query?.locus?.source?.uid) ||
      preview.locusOffsets?.has(target?.locus?.source?.uid) || Boolean(preview.clusterOffsets?.size);
    return { visible, anchors: visible && affected ? previewLinkAnchors(scene, link, preview, config) : link.anchors };
  }
  const anchors = link.anchors;
  if (!preview || !anchors) return { visible, anchors };
  const { a, b } = linkOffsetsForPreview(scene, link, preview);
  return { visible, anchors: a || b
    ? [anchors[0] + a, anchors[1] + a, anchors[2], anchors[3] + b, anchors[4] + b, anchors[5]]
    : anchors };
}

function linkVisibleForPreview(scene, link, preview, config) {
  if (config.link.show === false) return false;
  if (!preview) return link.visible;
  const query = endpointLocus(link.source.query, scene), target = endpointLocus(link.source.target, scene);
  if (!query || !target) return false;
  if (link.source.query.kind !== "span" && link.source.target.kind !== "span") {
    if (!geneVisibleForPreview(preview, scene.genes.get(endpointGeneId(link.source.query))) ||
        !geneVisibleForPreview(preview, scene.genes.get(endpointGeneId(link.source.target)))) return false;
  } else {
    for (const [endpoint, locus] of [[link.source.query, query], [link.source.target, target]]) {
      if (endpoint.kind !== "span") {
        if (!geneVisibleForPreview(preview, scene.genes.get(endpointGeneId(endpoint)))) return false;
        continue;
      }
      if (config.plot?.scaleGenes === false) return false;
      const projected = projectSceneEndpoint(endpoint, scene);
      if (!projected) return false;
      const trim = preview.loci?.get(locus.source.uid);
      if (trim) {
        const offset = locusOffsetForPreview(preview, locus.source.uid);
        const [a, b] = projected.anchors;
        if (Math.min(a, b) + offset < trim.worldStart || Math.max(a, b) + offset > trim.worldEnd) return false;
      } else if (!projected.visible) return false;
    }
  }
  if (preview?.type === "locus-trim") {
    return link.allowed && !link.source.hidden && link.source.identity >= config.link.threshold;
  }
  if (preview?.type !== "cluster-drag") return link.visible;
  const queryOrder = preview.clusterOrder.get(query.cluster.uid);
  const targetOrder = preview.clusterOrder.get(target.cluster.uid);
  return (
    queryOrder !== undefined &&
    targetOrder !== undefined &&
    Math.abs(queryOrder - targetOrder) === 1 &&
    link.allowed &&
    link.source.identity >= config.link.threshold
  );
}

function recordsForPreview(scene, preview, { includeClusters = false } = {}) {
  if (!preview) return null;
  if (preview.type === "feature-position") return { loci: new Set([preview.locusUid]), genes: new Set(), links: new Set() };
  if (preview.type === "cluster-drag" && !includeClusters) {
    return {
      // Genes, tracks, and instanced link ribbons all resolve their row
      // offsets on the GPU, leaving only a compact visible-link index list to
      // upload while the pointer moves.
      loci: new Set(),
      genes: new Set(),
      links: new Set(),
      clusterOffsets: true,
    };
  }
  const loci = new Set();
  if (preview.type === "cluster-drag") {
    for (const locus of scene.loci.values()) {
      if (clusterOffsetForPreview(preview, locus.cluster.uid)) loci.add(locus.source.uid);
    }
  }
  if (preview.type === "locus-offsets") {
    for (const locusUid of preview.locusOffsets.keys()) loci.add(locusUid);
  }
  if (preview.type === "locus-flip") {
    for (const uid of preview.axes.keys()) loci.add(uid);
    for (const uid of preview.locusOffsets?.keys() || []) loci.add(uid);
    if (preview.clusterOffsets?.size) for (const locus of scene.loci.values()) {
      if (preview.clusterOffsets.has(locus.cluster.uid)) loci.add(locus.source.uid);
    }
  }
  if (preview.type === "locus-trim") {
    const trimmed = scene.loci.get(preview.locusUid);
    const clusterUid = trimmed?.cluster?.uid ?? trimmed?.source?.clusterUid;
    // getLocusScaleValues packs loci independently within each cluster. A
    // trim can therefore shift every sibling locus even when its individual
    // offset happens to be zero in a particular preview frame.
    for (const locus of scene.loci.values()) {
      if ((locus.cluster?.uid ?? locus.source?.clusterUid) === clusterUid) loci.add(locus.source.uid);
    }
  }
  const genes = new Set();
  for (const uid of loci) {
    for (const gene of scene.loci.get(uid)?.genes || []) genes.add(gene.source.uid);
  }
  const links = new Set();
  if (scene.linksByGene) {
    for (const uid of genes) {
      for (const link of scene.linksByGene.get(uid) || []) links.add(link.uid);
    }
  } else {
    for (const link of scene.links.values()) {
      if (genes.has(endpointGeneId(link.source.query)) || genes.has(endpointGeneId(link.source.target))) links.add(link.source.uid);
    }
  }
  for (const uid of loci) for (const link of scene.linksByLocus?.get(uid) || []) links.add(link.uid);
  return { loci, genes, links };
}

function genePolygonForPreview(preview, gene, { includeClusterOffset = true } = {}) {
  const { x, y } = previewOffsetsForLocus(preview, gene.locus);
  // Retained GPU vertices and SVG children apply cluster rows at their parent.
  const bakedY = includeClusterOffset ? y : 0;
  const axis = preview?.type === "locus-flip"
    ? preview.axes?.get(gene.locus.source.uid)
    : undefined;
  if (!x && !y && axis === undefined) return gene.polygon;
  const scale = axis === undefined ? 1 : 1 - 2 * preview.progress;
  return gene.polygon.map((coordinate, index) =>
    index % 2
      ? coordinate + bakedY
      : (axis === undefined ? coordinate : axis + (coordinate - axis) * scale) + x
  );
}

/** Visible preview rows and their adjacent cluster pairs, shared by raster backends. */
function clusterPreviewInViewport(scene, preview, viewport, { includeLinks = true } = {}) {
  const clusters = [...scene.clusters.values()].filter((cluster) => boundsInViewport(
    cluster.bounds, viewport, { y: clusterOffsetForPreview(preview, cluster.source.uid) }
  ));
  const pairs = new Set();
  if (includeLinks) {
    const clusterUidByOrder = new Map([...preview.clusterOrder].map(([uid, order]) => [order, uid]));
    for (const cluster of clusters) {
      const order = preview.clusterOrder.get(cluster.source.uid);
      for (const neighbourOrder of [order - 1, order + 1]) {
        const neighbour = clusterUidByOrder.get(neighbourOrder);
        if (neighbour !== undefined) pairs.add(clusterPairKey(cluster.source.uid, neighbour));
      }
    }
  }
  return { clusters, pairs };
}

const interpolateNumber = (from, to, amount) => from + (to - from) * amount;

function interpolateFields(from, to, amount, fields = ["x", "y"]) {
  if (!from || !to || from === to) return to;
  const result = { ...to };
  for (const field of fields) result[field] = interpolateNumber(from[field] ?? to[field], to[field], amount);
  return result;
}

function interpolateArray(from, to, amount) {
  if (!from || !to || from.length !== to.length) return to;
  return to.map((value, index) => interpolateNumber(from[index], value, amount));
}

function interpolateLocus(from, to, amount) {
  if (!from) return to;
  const trackX = (locus, side) =>
    locus.track[side] ??
    locus[side === "x1" ? "worldStart" : "worldEnd"] - locus.x;
  return {
    ...interpolateFields(from, to, amount, ["x", "y", "worldStart", "worldEnd"]),
    track: {
      ...to.track,
      x1: interpolateNumber(trackX(from, "x1"), trackX(to, "x1"), amount),
      x2: interpolateNumber(trackX(from, "x2"), trackX(to, "x2"), amount),
      y: interpolateNumber(from.track.y, to.track.y, amount),
    },
    hover: interpolateFields(from.hover, to.hover, amount,
      ["x", "y", "width", "height", "leftHandleX", "rightHandleX"]),
  };
}

/**
 * Interpolate compatible scene geometry for animation. Sources,
 * hit-regions, and semantic state remain those of the target scene; only the
 * pixels in flight are interpolated.
 */
function interpolateScene(previous, scene, amount) {
  if (!previous || amount >= 1) return scene;
  const loci = new Map();
  for (const [uid, locus] of scene.loci) {
    loci.set(uid, interpolateLocus(previous.loci.get(uid), locus, amount));
  }

  const clusters = new Map();
  for (const [uid, cluster] of scene.clusters) {
    const prior = previous.clusters.get(uid);
    clusters.set(uid, {
      ...interpolateFields(prior, cluster, amount),
      info: interpolateFields(prior?.info, cluster.info, amount),
      loci: cluster.loci.map((locus) => loci.get(locus.source.uid)),
    });
  }

  const genes = new Map();
  for (const [uid, gene] of scene.genes) {
    const prior = previous.genes.get(uid);
    genes.set(uid, {
      ...gene,
      polygon: interpolateArray(prior?.polygon, gene.polygon, amount),
      locus: interpolateFields(prior?.locus, gene.locus, amount),
      label: interpolateFields(prior?.label, gene.label, amount, ["x", "y", "rotation"]),
    });
  }

  const previousBounds = previous.index?.links?.boundsById;
  const nextBounds = scene.index?.links?.boundsById;
  // Only links with geometry at either endpoint can fade or move. Fall back
  // to all records for external compact scenes without spatial indexes.
  const candidates = previousBounds && nextBounds
    ? new Set([...previousBounds.keys(), ...nextBounds.keys()]) : scene.links.keys();
  const changedLinks = new Map();
  for (const uid of candidates) {
    const link = scene.links.get(uid);
    if (!link) continue;
    const prior = previous.links.get(uid);
    // Invisible links cannot contribute to this transition. Preserve their
    // retained record for drag previews without allocating an interpolated
    // object and geometry on every animation frame.
    if (!prior?.visible && !link.visible) {
      continue;
    }
    const opacity = interpolateLinkOpacity(prior, link, amount);
    const anchors = interpolateLinkAnchors(previous, prior, scene, link, amount);
    changedLinks.set(uid, {
      ...link,
      // Retained scene link anchors are normalized upper-to-lower. During a
      // row swap that reverses which endpoint is upper, so interpolate in
      // stable query/target order to keep each end attached to its gene.
      anchors,
      labelPosition: interpolateFields(prior?.labelPosition, link.labelPosition, amount),
      opacity,
      visible: opacity > 0 && Boolean(prior?.visible || link.visible),
    });
  }
  const links = overlayLinkRecords(scene.links, changedLinks);
  const animationLinkIds = previousBounds && nextBounds
    ? [...changedLinks.keys()].sort((a, b) => comparePainterOrder(scene.links.get(a).order, scene.links.get(b).order)) : null;

  const priorPanels = new Map((previous.annotationPanels || []).map((panel) => [panel.uid, panel]));
  const annotationPanels = (scene.annotationPanels || []).map((panel) => ({ ...panel,
    x: interpolateNumber(priorPanels.get(panel.uid)?.x ?? panel.x, panel.x, amount) }));
  return { ...scene, clusters, loci, genes, links, annotationPanels, animationLinkIds };
}

const sequential = ["#f7fbff", "#08306b"];
const categorical = ["#4477aa", "#ee6677", "#228833", "#ccbb44", "#66ccee", "#aa3377", "#bbbbbb"];
const ANNOTATION_DEFAULTS = Object.freeze({ cellWidth: 32, cellHeight: 20, gap: 24,
  titleFontSize: 10, columnFontSize: 10, labelFontSize: 10, headingRotation: -60, missingColour: "#eeeeee",
  cellGap: 0, cellBorderWidth: 0, cellBorderColour: "#ffffff", width: 120, colour: "#267c9e" });
const ANNOTATION_PALETTES = {
  Blue: sequential,
  "Blue–red": ["#2166ac", "#f7f7f7", "#b2182b"],
  Viridis: ["#440154", "#21918c", "#fde725"],
  Qualitative: categorical,
};

// Validate at the JSON boundary; renderers only consume projected records.
function validateAnnotationPanels(panels, clusters, { previousPanels = null, tree = null } = {}) {
  if (panels == null) return;
  const fail = (message) => { throw new TypeError(`Invalid annotationPanels: ${message}`); };
  if (!Array.isArray(panels)) fail("expected an array.");
  const ids = new Set(), previous = new Map(previousPanels?.map((panel) => [panel.uid, panel]));
  let clusterIds;
  for (const panel of panels) {
    if (!panel || typeof panel !== "object") fail("each panel must be an object.");
    if (typeof panel.uid !== "string" || !panel.uid.trim() || ids.has(panel.uid)) fail("panels require unique, non-empty uid strings.");
    ids.add(panel.uid);
    const before = previous.get(panel.uid);
    if (before === panel) continue;
    if (!["heatmap", "bar", "groups"].includes(panel.type)) fail(`unsupported type for '${panel.uid}'; expected heatmap, bar or groups.`);
    if (panel.title != null && typeof panel.title !== "string") fail("title must be text.");
    for (const key of ["show", "showKey", "showColumnLabels", "showYAxisLine", "showXGridLines"]) {
      if (panel[key] !== undefined && typeof panel[key] !== "boolean") fail(`${key} must be a boolean.`);
    }
    if (panel.tickStep != null && (!Number.isFinite(panel.tickStep) || panel.tickStep <= 0)) fail("tickStep must be positive, or null for automatic ticks.");
    if (panel.headingRotation !== undefined && (!Number.isFinite(panel.headingRotation) || panel.headingRotation < -90 || panel.headingRotation > 0)) fail("headingRotation must be between -90 and 0 degrees.");
    for (const key of ["cellWidth", "cellHeight", "titleFontSize", "columnFontSize", "labelFontSize", "width"]) {
      if (panel[key] !== undefined && (!Number.isFinite(panel[key]) || panel[key] <= 0)) fail(`${key} must be positive.`);
    }
    if (panel.gap !== undefined && (!Number.isFinite(panel.gap) || panel.gap < 0)) fail("gap must be non-negative.");
    for (const key of ["cellGap", "cellBorderWidth"]) {
      if (panel[key] !== undefined && (!Number.isFinite(panel[key]) || panel[key] < 0)) fail(`${key} must be non-negative.`);
    }
    if ((panel.cellGap ?? 0) >= Math.min(panel.cellWidth ?? ANNOTATION_DEFAULTS.cellWidth,
      panel.cellHeight ?? ANNOTATION_DEFAULTS.cellHeight)) fail("cellGap must be smaller than cellWidth and cellHeight.");
    if (panel.cellBorderColour !== undefined && (typeof panel.cellBorderColour !== "string" || !color(panel.cellBorderColour))) fail("cellBorderColour must be a CSS colour.");
    if (panel.colour !== undefined && (typeof panel.colour !== "string" || !color(panel.colour))) fail("colour must be a CSS colour.");
    if (panel.type === "groups") {
      clusterIds ??= new Set(clusters.map((cluster) => cluster.uid));
      validateGroupPanel(panel, clusterIds, tree, fail);
      continue;
    }
    if (!Array.isArray(panel.columns) || !panel.columns.length ||
        panel.columns.some((column) => typeof column !== "string" || !column.trim()) ||
        new Set(panel.columns).size !== panel.columns.length) fail("columns must be unique, non-empty strings.");
    if (panel.type === "bar" && panel.columns.length !== 1) fail("bar panels require exactly one column.");
    if (!panel.values || typeof panel.values !== "object" || Array.isArray(panel.values)) fail("values must map cluster IDs to row arrays.");
    const scale = panel.scale ?? {};
    if (!scale || typeof scale !== "object" || Array.isArray(scale)) fail("scale must be an object.");
    const type = scale.type ?? "continuous";
    if (panel.type === "bar" && type !== "continuous") fail("bar panels require a continuous scale.");
    if (!["continuous", "categorical"].includes(type)) fail("scale.type must be continuous or categorical.");
    if (scale.colours !== undefined && (!Array.isArray(scale.colours) || !scale.colours.length ||
        scale.colours.some((value) => typeof value !== "string" || !color(value)))) fail("scale.colours must contain valid CSS colours.");
    if (type === "continuous" && scale.colours?.length < 2) fail("continuous scales need at least two colours.");
    if (panel.missingColour !== undefined && (typeof panel.missingColour !== "string" || !color(panel.missingColour))) fail("missingColour must be a CSS colour.");
    if (scale.domain !== undefined) {
      if (!Array.isArray(scale.domain)) fail("scale.domain must be an array.");
      if (type === "continuous" && (scale.domain.length !== 2 || !scale.domain.every(Number.isFinite) || scale.domain[0] >= scale.domain[1])) fail("continuous domain must be [min, max] with min < max.");
      if (panel.type === "bar" && (scale.domain[0] > 0 || scale.domain[1] < 0)) fail("bar domains must include zero.");
      if (type === "categorical" && (scale.domain.some((value) => typeof value !== "string") || new Set(scale.domain).size !== scale.domain.length)) fail("categorical domain must contain unique strings.");
    }
    // Presentation changes leave the matrix valid unless they change its
    // shape, value type or allowed categories. JSON loading always checks it.
    const oldScale = before?.scale ?? {};
    const sameCategories = sameArray(oldScale.domain, scale.domain);
    const sameValueRules = before?.columns?.length === panel.columns.length &&
      (oldScale.type ?? "continuous") === type && (type !== "categorical" || sameCategories);
    if (!(before?.values === panel.values && sameValueRules)) {
      clusterIds ??= new Set(clusters.map((cluster) => cluster.uid));
      const categories = type === "categorical" && scale.domain ? new Set(scale.domain) : null;
      for (const [uid, values] of Object.entries(panel.values)) {
        if (!clusterIds.has(uid)) fail(`unknown cluster '${uid}'.`);
        if (sameValueRules && before.values[uid] === values) continue;
        if (!Array.isArray(values) || values.length !== panel.columns.length) fail(`row '${uid}' must have one value per column.`);
        for (const value of values) {
          if (value === null) continue;
          if (type === "continuous" ? !Number.isFinite(value) : typeof value !== "string") fail(`invalid ${type} value in row '${uid}'.`);
          if (categories && !categories.has(value)) fail(`category '${value}' is absent from scale.domain.`);
        }
      }
    }
    if (panel.type === "bar" && panel.tickStep != null) barTicks(resolveAnnotationScale(panel).domain, panel.width ?? ANNOTATION_DEFAULTS.width, panel.tickStep);
  }
}

function barTicks(domain, width, step) {
  if (step == null) return linear().domain(domain).ticks(Math.max(2, Math.min(6, Math.floor(width / 40))));
  const [min, max] = domain.map((value) => value / step);
  const tolerance = Number.EPSILON * Math.max(1, Math.abs(min), Math.abs(max)) * 4;
  const first = Math.ceil(min - tolerance), count = Math.floor(max + tolerance) - first + 1;
  if (!Number.isSafeInteger(count) || count > 1000) throw new TypeError("Invalid annotationPanels: tickStep is too small for this range (maximum 1000 ticks).");
  return Array.from({ length: count }, (_, i) => Number(((first + i) * step).toPrecision(15)));
}

const numberLabel = (value) => Number(value.toPrecision(3)).toString();
const text = (value, x, y, extra = {}) => ({ text: String(value), x, y, anchor: "start", ...extra });

/** Right edge of scale/identity decorations; gene legends are placed separately. */
function annotationChromeRightEdge(chrome, measureText = null) {
  let right = -Infinity;
  const bar = chrome?.scaleBar, identity = chrome?.colourBar;
  if (bar?.visible) {
    const label = textBounds(bar.label, { fontSize: bar.fontSize, fontFamily: bar.fontFamily, anchor: "middle" }, measureText);
    right = Math.max(right, bar.position.x + bar.length + (bar.strokeWidth || 0) / 2,
      bar.position.x + bar.length / 2 + label.maxX);
  }
  if (identity?.visible) {
    const label = textBounds(identity.label, { fontSize: identity.fontSize, fontFamily: identity.fontFamily, anchor: "middle" }, measureText);
    const start = textBounds(identity.startLabel, { fontSize: identity.fontSize, fontFamily: identity.fontFamily }, measureText);
    right = Math.max(right, identity.position.x + identity.width + 0.5,
      identity.position.x + identity.width / 2 + label.maxX, identity.position.x + start.maxX);
  }
  return right;
}

/** Visible legend footprint; column spacing is not trailing figure padding. */
function legendContentBounds(legend, measureText = null) {
  const bounds = { minX: Infinity, maxX: -Infinity, minY: Infinity, maxY: -Infinity };
  const include = (minX, maxX, minY, maxY) => {
    bounds.minX = Math.min(bounds.minX, minX); bounds.maxX = Math.max(bounds.maxX, maxX);
    bounds.minY = Math.min(bounds.minY, minY); bounds.maxY = Math.max(bounds.maxY, maxY);
  };
  if (!legend.visible || !legend.items.length) return { minX: 0, maxX: 0, minY: 0, maxY: 0 };
  for (const heading of legend.headings || []) {
    const box = textBounds(heading.label, { fontSize: legend.fontSize, fontFamily: legend.fontFamily, baseline: "middle" }, measureText);
    include(heading.x + box.minX, heading.x + box.maxX, heading.y + box.minY, heading.y + box.maxY);
  }
  for (const item of legend.items) {
    const symbol = (item.symbol || legend.symbol).bounds;
    include(item.x + symbol.minX, item.x + symbol.maxX, item.y + symbol.minY, item.y + symbol.maxY);
    const addText = (value, fontSize, y) => {
      if (!value) return;
      const text = textBounds(value, { fontSize, fontFamily: legend.fontFamily, baseline: "middle" }, measureText);
      include(item.x + item.textX + text.minX, item.x + item.textX + text.maxX,
        item.y + y + text.minY, item.y + y + text.maxY);
    };
    addText(item.label, item.fontSize || legend.fontSize, item.textY);
    addText(item.subtitle, legend.subtitleFontSize, item.subtitleY);
  }
  return bounds;
}

/** Top ink extent relative to a legend's origin, including tall text/subtitles. */
function legendTopExtent(legend, measureText = null) {
  return Math.min(0, legendContentBounds(legend, measureText).minY);
}

// Values are replaced at data boundaries and shared by presentation edits.
// Retain only their inferred domain, not a second flattened copy of the matrix.
const domainCache = new WeakMap();
function inferredDomain(values, type, isBar) {
  let cached = domainCache.get(values);
  if (!cached) { cached = {}; domainCache.set(values, cached); }
  const key = type === "categorical" ? "categories" : isBar ? "bars" : "numeric";
  if (cached[key]) return cached[key];
  const categories = new Set();
  let min = Infinity, max = -Infinity, count = 0;
  for (const row of Object.values(values)) for (const value of row) {
    if (value === null) continue;
    count++;
    if (type === "categorical") categories.add(value);
    else { min = Math.min(min, value); max = Math.max(max, value); }
  }
  if (isBar) { min = Math.min(0, min); max = Math.max(0, max); }
  return cached[key] = type === "categorical" ? [...categories]
    : !count || isBar && min === max ? [0, 1]
    : min === max ? [min - 0.5, max + 0.5] : [min, max];
}

/** Resolve scales identically for layout and the appearance editor. */
function resolveAnnotationScale(source) {
  const scale = source.scale ?? {}, type = scale.type ?? "continuous";
  const domain = scale.domain ?? inferredDomain(source.values, type, source.type === "bar");
  const colours = scale.colours ?? (type === "continuous" ? sequential : categorical);
  const colour = type === "categorical"
    ? ordinal(domain, colours).unknown(source.missingColour ?? "#eeeeee")
    : linear().domain(colours.map((_, i) => domain[0] + (domain[1] - domain[0]) * i / (colours.length - 1))).range(colours).clamp(true);
  return { type, domain, colours, colour };
}

// Draw the fill and a non-overlapping inset border ring using ordinary rects.
// All backends consume the same primitives, including instanced WebGPU cells.
function cellRectangles(rect, borderWidth, borderColour) {
  const result = [rect];
  const width = Math.min(borderWidth, rect.width / 2, rect.height / 2);
  if (!width) return result;
  const { x, y, width: w, height: h } = rect;
  result.push(
    { x, y, width: w, height: width, fill: borderColour },
    { x, y: y + h - width, width: w, height: width, fill: borderColour },
  );
  if (h > width * 2) result.push(
    { x, y: y + width, width, height: h - width * 2, fill: borderColour },
    { x: x + w - width, y: y + width, width, height: h - width * 2, fill: borderColour },
  );
  return result;
}

function barRectangles(value, position, width, height, fill, missingColour, borderWidth, borderColour) {
  const zero = position(0);
  if (value === null) {
    const markerWidth = Math.min(6, width);
    return [{ x: Math.max(0, Math.min(width - markerWidth, zero - markerWidth / 2)),
      y: -height / 2, width: markerWidth, height, fill: missingColour }];
  }
  const end = position(value);
  // The baseline remains visible for zero values and when bars are narrower
  // than a pixel. It is a rectangle, so all renderers share its geometry.
  const rects = [{ x: Math.max(0, Math.min(width - Math.min(1, width), zero - 0.5)),
    y: -height / 2, width: Math.min(1, width), height, fill: "#999999" }];
  if (end !== zero) rects.push(...cellRectangles({ x: Math.min(zero, end), y: -height / 2,
    width: Math.abs(end - zero), height, fill }, borderWidth, borderColour));
  return rects;
}

function sameCellStyle(before, after) {
  return before && sameArray(before.columns, after.columns) &&
    ["type", "width", "cellWidth", "cellHeight", "cellGap", "cellBorderWidth", "cellBorderColour", "colour", "missingColour"]
      .every((field) => before[field] === after[field]) &&
    before.scale?.type === after.scale?.type &&
    sameArray(before.scale?.colours, after.scale?.colours);
}

function samePanelRows(panel, clusters) {
  return panel?.rows.length === clusters.size && panel.rows.every((row) => clusters.has(row.uid));
}

function layoutMatrixPanel(source, clusters, { before, labelFontSize, columnFontSize, cellHeight, theme }) {
  const isBar = source.type === "bar";
  const cellWidth = isBar ? source.width ?? ANNOTATION_DEFAULTS.width : source.cellWidth ?? ANNOTATION_DEFAULTS.cellWidth;
  const width = cellWidth * source.columns.length;
  const { type, domain, colour } = resolveAnnotationScale(source);
  const cellGap = isBar ? 0 : source.cellGap ?? ANNOTATION_DEFAULTS.cellGap;
  const borderWidth = source.cellBorderWidth ?? ANNOTATION_DEFAULTS.cellBorderWidth;
  const borderColour = source.cellBorderColour ?? ANNOTATION_DEFAULTS.cellBorderColour;
  const missingColour = source.missingColour ?? theme?.missing ?? ANNOTATION_DEFAULTS.missingColour;
  const position = isBar ? linear().domain(domain).range([0, width]).clamp(true) : null;
  const reuseRows = sameCellStyle(before?.definition, source) && sameArray(before.domain, domain) &&
    before.missingColour === missingColour;
  const sameRows = samePanelRows(before, clusters);
  const previousRows = reuseRows && (before.definition.values !== source.values || !sameRows)
    ? new Map(before.rows.map((row) => [row.uid, row])) : null;
  const rows = reuseRows && sameRows && before.definition.values === source.values ? before.rows : [...clusters.keys()].map((uid) => {
    if (previousRows?.has(uid) && before.definition.values[uid] === source.values[uid]) return previousRows.get(uid);
    return { uid, cells: source.columns.map((_, i) => {
      const value = Object.hasOwn(source.values, uid) ? source.values[uid][i] : null;
      const rect = { x: i * cellWidth + cellGap / 2, y: -cellHeight / 2 + cellGap / 2,
        width: cellWidth - cellGap, height: cellHeight - cellGap,
        fill: value === null ? missingColour : colour(value) };
      return { ...rect, value, column: source.columns[i], columnIndex: i,
        rects: isBar ? barRectangles(value, position, width, cellHeight,
          source.colour ?? ANNOTATION_DEFAULTS.colour, missingColour,
          borderWidth, borderColour) : cellRectangles(rect, borderWidth, borderColour) };
    }) };
  });
  const rotation = source.headingRotation ?? (isBar ? 0 : ANNOTATION_DEFAULTS.headingRotation);
  const header = source.showColumnLabels === false ? [] : source.columns.map((column, i) => text(column, isBar ? 0 : (i + 0.5) * cellWidth, 0, { rotation, fontSize: columnFontSize }));
  const tickPositions = isBar ? barTicks(domain, width, source.tickStep) : [];
  if (isBar && !tickPositions.includes(0)) tickPositions.push(0);
  tickPositions.sort((a, b) => a - b);
  const gridX = isBar ? tickPositions.map((value) => Math.max(0, Math.min(width - 1, position(value) - 0.5)))
    : [];
  const footer = [], key = [];
  if (source.showKey !== false && isBar) {
    key.push({ x: 0, y: 0, width, height: 1, fill: theme?.muted ?? "#555555" });
    for (const [i, value] of tickPositions.entries()) {
      const tickX = position(value);
      key.push({ x: gridX[i], y: 0,
        width: Math.min(1, width), height: 5, fill: theme?.muted ?? "#555555" });
      footer.push(text(source.tickStep == null ? numberLabel(value) : String(value), tickX, labelFontSize + 9,
        { anchor: tickX === 0 ? "start" : tickX === width ? "end" : "middle" }));
    }
  } else if (source.showKey !== false && type === "continuous") {
    for (let i = 0; i < 32; i++) key.push({ x: i * width / 32, y: 0, width: width / 32 + 0.1, height: 8,
      fill: colour(domain[0] + (domain[1] - domain[0]) * i / 31) });
    footer.push(text(numberLabel(domain[0]), 0, 8 + labelFontSize + 3),
      text(numberLabel(domain[1]), width, 8 + labelFontSize + 3, { anchor: "end" }));
  } else if (source.showKey !== false) domain.forEach((category, i) => {
    key.push({ x: 0, y: i * (labelFontSize + 6), width: 10, height: 10, fill: colour(category) });
    footer.push(text(category, 15, i * (labelFontSize + 6) + 9));
  });
  for (const item of footer) item.fontSize = labelFontSize;
  return { width, rows, header, footer, key, domain, missingColour, gridX };
}

const panelLayoutInputs = new WeakMap();

/** Project JSON annotations once, using the same row coordinates as loci. */
function layoutAnnotationPanels(definitions, clusters, bounds,
  { fontFamily = "sans-serif", rowOffset = 0, anchorX = bounds?.maxX, measureText = null,
    textMetricsRevision = 0, previousPanels = null, theme = null, tree = null } = {}) {
  if (!definitions?.length || !bounds || !clusters.size) return [];
  const previous = new Map(previousPanels?.map((panel) => [panel.uid, panel]));
  let right = anchorX;
  const panels = definitions.filter((source) => source.show !== false).map((source) => {
    const before = previous.get(source.uid);
    const inputs = panelLayoutInputs.get(before);
    const place = (panel) => {
      // x remains the origin of the data marks; gap separates full footprints.
      const x = right + (source.gap ?? ANNOTATION_DEFAULTS.gap) - panel.horizontalBounds.minX;
      const placed = panel.x === x ? panel : { ...panel, x };
      right = x + panel.horizontalBounds.maxX;
      panelLayoutInputs.set(placed, { measureText, textMetricsRevision, theme, tree });
      return placed;
    };
    if (inputs && before.definition === source && before.fontFamily === fontFamily && before.rowOffset === rowOffset &&
        inputs.measureText === measureText && inputs.textMetricsRevision === textMetricsRevision &&
        inputs.theme === theme && (source.type !== "groups" || inputs.tree === tree) &&
        samePanelRows(before, clusters)) return place(before);
    const titleFontSize = source.titleFontSize ?? ANNOTATION_DEFAULTS.titleFontSize;
    const columnFontSize = source.columnFontSize ?? ANNOTATION_DEFAULTS.columnFontSize;
    const labelFontSize = source.labelFontSize ?? ANNOTATION_DEFAULTS.labelFontSize;
    const cellHeight = source.cellHeight ?? ANNOTATION_DEFAULTS.cellHeight;
    const measureBounds = (value, options = {}) => textBounds(value,
      { ...options, fontSize: options.fontSize ?? labelFontSize, fontFamily, fontWeight: options.weight ?? 400 }, measureText);
    const geometry = source.type === "groups"
      ? layoutGroupPanel(source, clusters, { tree, measureBounds })
      : layoutMatrixPanel(source, clusters, { before, labelFontSize, columnFontSize, cellHeight, theme });
    const { header = [], footer = [], key = [] } = geometry;
    for (const item of [...header, ...footer]) item.bounds = measureBounds(item.text, item);
    const headingHeight = Math.max(0, ...header.map((item) => -item.bounds.minY));
    const title = source.title ?? source.uid;
    let titleDescent = 0;
    if (title) {
      const item = text(title, 0, 0, { weight: 700, kind: "title", fontSize: titleFontSize });
      item.bounds = measureBounds(title, item);
      titleDescent = Math.max(0, item.bounds.maxY);
      header.push(item);
    }
    const panel = { ...geometry, uid: source.uid, definition: source, title, cellHeight, rowOffset,
      labelFontSize, fontFamily, textColour: theme?.foreground ?? "#333333", header, footer, key,
      axisColour: theme?.muted ?? "#555555", gridColour: color(theme?.muted ?? "#555555").copy({ opacity: 0.25 }).formatRgb(),
      headingHeight, titleDescent };
    const texts = [...header, ...footer];
    panel.horizontalBounds = {
      minX: Math.min(0, ...texts.map((item) => item.x + item.bounds.minX), ...key.map((item) => item.x)),
      maxX: Math.max(panel.width, ...texts.map((item) => item.x + item.bounds.maxX),
        ...key.map((item) => item.x + item.width)),
    };
    return place(panel);
  });
  return sameArray(panels, previousPanels) ? previousPanels : panels;
}

// Keep the static projection and only the latest preview per scene. Weak keys
// let retired scenes go; a long drag cannot accumulate preview snapshots.
const frameCache = new WeakMap();
const emptyFrames = Object.freeze([]);
const rowIndexes = new WeakMap();

function rowBoundary(rows, y, upper = false) {
  let low = 0, high = rows.length;
  while (low < high) {
    const mid = (low + high) >>> 1;
    if (rows[mid].y < y || upper && rows[mid].y === y) low = mid + 1; else high = mid;
  }
  return low;
}

function rowsInRange(panel, minY, maxY) {
  let sorted = rowIndexes.get(panel);
  if (!sorted) { sorted = [...panel.rows].sort((a, b) => a.y - b.y); rowIndexes.set(panel, sorted); }
  return sorted.slice(rowBoundary(sorted, minY - panel.cellHeight / 2),
    rowBoundary(sorted, maxY + panel.cellHeight / 2, true));
}

/** Cull shared records, retaining source cells and their contiguous column range. */
function annotationPanelsInViewport(scene, preview, viewport, { geometry = true, labels = true } = {}) {
  const panels = annotationPanelsForFrame(scene, preview);
  if (!viewport) return panels;
  const visible = [];
  for (const panel of panels) {
    const texts = labels ? panel.texts.filter((item) => boundsInViewport({
      minX: panel.x + item.x + item.bounds.minX, maxX: panel.x + item.x + item.bounds.maxX,
      minY: item.y + item.bounds.minY, maxY: item.y + item.bounds.maxY }, viewport)) : emptyFrames;
    const rects = geometry ? panel.rects.filter((rect) => boundsInViewport({
      minX: panel.x + rect.x, maxX: panel.x + rect.x + rect.width,
      minY: rect.y, maxY: rect.y + rect.height }, viewport)) : emptyFrames;
    let rows = emptyFrames;
    if (geometry && panel.x <= viewport.maxX && panel.x + panel.width >= viewport.minX) {
      const count = panel.rows[0]?.cells.length || 1, cellWidth = panel.width / count;
      const firstCell = Math.max(0, Math.floor((viewport.minX - panel.x) / cellWidth));
      const lastCell = Math.min(count, Math.floor((viewport.maxX - panel.x) / cellWidth) + 1);
      rows = rowsInRange(panel, viewport.minY, viewport.maxY).map((row) => ({ ...row, firstCell, lastCell }));
    }
    if (rows.length || rects.length || texts.length) visible.push({ ...panel, rows, rects, texts });
  }
  return visible;
}

/** Read-only frame records shared by rendering, bounds and hit testing. */
function annotationPanelsForFrame(scene, preview = null) {
  if (!scene.annotationPanels?.length) return emptyFrames;
  let cached = frameCache.get(scene);
  if (!cached) { cached = {}; frameCache.set(scene, cached); }
  if (!preview && cached.static) return cached.static;
  if (preview && cached.preview === preview) return cached.frame;
  const frames = projectAnnotationFrame(scene, preview);
  if (!preview) cached.static = frames;
  else { cached.preview = preview; cached.frame = frames; }
  return frames;
}

function projectAnnotationFrame(scene, preview) {
  const dx = annotationOffsetForPreview(scene, preview);
  // Shared header and key baselines keep every panel aligned, including when
  // their labels, font sizes or cell heights differ.
  const cellHeight = Math.max(...scene.annotationPanels.map((panel) => panel.cellHeight));
  const headingHeight = Math.max(...scene.annotationPanels.map((panel) => panel.headingHeight));
  const titleDescent = Math.max(...scene.annotationPanels.map((panel) => panel.titleDescent));
  const titleOffset = headingHeight > 0 ? headingHeight + 6 + titleDescent : 0;
  const frames = scene.annotationPanels.map((panel) => {
    const rows = panel.rows.map((row) => ({ ...row,
      y: scene.clusters.get(row.uid).y + panel.rowOffset + clusterOffsetForPreview(preview, row.uid) }));
    let minY = Infinity, maxY = -Infinity;
    for (const row of rows) { minY = Math.min(minY, row.y); maxY = Math.max(maxY, row.y); }
    const top = minY - cellHeight / 2 - 10, bottom = maxY + cellHeight / 2 + 20;
    const groupMarks = panel.markerGroups ? groupPanelMarks(panel, rows) : null;
    const decorations = [];
    const axisTop = minY - panel.cellHeight / 2;
    const axisBottom = panel.definition.type === "bar" && panel.definition.showKey !== false
      ? bottom + 1 : maxY + panel.cellHeight / 2;
    if (rows.length && panel.definition.showXGridLines) for (const x of panel.gridX ?? []) {
      decorations.push({ x, y: axisTop, width: 1, height: axisBottom - axisTop,
        fill: panel.gridColour, background: true, kind: "x-grid" });
    }
    if (panel.definition.type === "bar" && panel.definition.showYAxisLine && rows.length) decorations.push({ x: 0, y: axisTop,
      width: 1, height: axisBottom - axisTop, fill: panel.axisColour, kind: "y-axis" });
    return { ...panel, x: panel.x + dx, rows: groupMarks ? [] : rows,
      texts: [...(groupMarks?.texts ?? []), ...panel.header.map((item) => ({ ...item, y: (item.kind === "title" ? -titleOffset : item.y) + top })),
        ...panel.footer.map((item) => ({ ...item, y: item.y + bottom }))],
      rects: [...decorations, ...(groupMarks?.rects ?? panel.key.map((item) => ({ ...item, y: item.y + bottom })))]
        .map((item, keyIndex) => ({ ...item, keyIndex })) };
  });
  let minY = Infinity, maxY = -Infinity;
  for (const frame of frames) {
    const bounds = annotationPanelBounds(frame);
    minY = Math.min(minY, bounds.minY); maxY = Math.max(maxY, bounds.maxY);
  }
  return frames.map((frame) => ({ ...frame, verticalBounds: { minY, maxY } }));
}

function annotationFigureBounds(bounds, panels, clusters, frames = null) {
  if (!bounds || !panels.length) return bounds;
  const result = { ...bounds };
  for (const panel of frames || annotationPanelsForFrame({ annotationPanels: panels, clusters })) {
    includeBounds(result, annotationPanelBounds(panel));
  }
  return result;
}

/** Panel area includes whitespace between rows, headings and the colour key. */
function annotationPanelBounds(panel) {
  const bounds = { minX: panel.x + panel.horizontalBounds.minX,
    maxX: panel.x + panel.horizontalBounds.maxX, minY: Infinity, maxY: -Infinity };
  if (panel.verticalBounds) return { ...bounds, ...panel.verticalBounds };
  for (const item of panel.texts) {
    bounds.minY = Math.min(bounds.minY, item.y + item.bounds.minY);
    bounds.maxY = Math.max(bounds.maxY, item.y + item.bounds.maxY);
  }
  for (const rect of panel.rects) {
    bounds.minY = Math.min(bounds.minY, rect.y);
    bounds.maxY = Math.max(bounds.maxY, rect.y + rect.height);
  }
  for (const row of panel.rows) {
    bounds.minY = Math.min(bounds.minY, row.y - panel.cellHeight / 2);
    bounds.maxY = Math.max(bounds.maxY, row.y + panel.cellHeight / 2);
  }
  return bounds;
}

/** Shared cell hit testing, independent of DOM elements or raster backends. */
function hitTestAnnotationCell(scene, point, preview = null) {
  if (!scene?.annotationPanels?.length) return null;
  const panels = annotationPanelsForFrame(scene, preview);
  for (let index = panels.length - 1; index >= 0; index--) {
    const panel = panels[index];
    if (point.x < panel.x || point.x > panel.x + panel.width) continue;
    for (const row of rowsInRange(panel, point.y, point.y)) {
      const cell = row.cells.find((cell) => point.x >= panel.x + cell.x && point.x <= panel.x + cell.x + cell.width &&
        point.y >= row.y + cell.y && point.y <= row.y + cell.y + cell.height);
      if (cell) return { panelUid: panel.uid, title: panel.title, clusterUid: row.uid,
        clusterName: scene.clusters.get(row.uid).source.name || row.uid,
        column: cell.column, value: cell.value };
    }
  }
  return null;
}

const fail$3 = (message) => { throw new TypeError(`Invalid tree rooting: ${message}`); };

function canRerootTree(tree) {
  return Boolean(tree && tree.distance?.kind !== "mergeHeight" &&
    (tree.rooting || tree.nodes.find((node) => node.uid === tree.root)?.children?.length > 1));
}

function joinedEdge(first, second) {
  const joined = { ...second, ...first };
  delete joined.branchLength;
  if (first.branchLength !== undefined && second.branchLength !== undefined) joined.branchLength = first.branchLength + second.branchLength;
  return joined;
}

function suppressNode(graph, uid, primary) {
  const neighbours = [...graph.edges.get(uid)];
  if (neighbours.length !== 2) fail$3("only a degree-two display root can be suppressed.");
  const record = { node: structuredClone(graph.nodes.get(uid)), index: [...graph.nodes.keys()].indexOf(uid), edges: structuredClone(neighbours) };
  if (neighbours[1][0] === primary) neighbours.reverse();
  const [[a, first], [b, second]] = neighbours, joined = joinedEdge(first, second);
  for (const [node, other] of [[a, b], [b, a]]) {
    graph.edges.set(node, new Map([...graph.edges.get(node)].map(([key, edge]) => key === uid ? [other, joined] : [key, edge])));
  }
  graph.nodes.delete(uid); graph.edges.delete(uid);
  return record;
}

function graphFor(tree, restore = false) {
  const nodes = new Map(tree.nodes.map((node) => [node.uid, node]));
  const parents = new Map(), edges = new Map(tree.nodes.map((node) => [node.uid, new Map()]));
  for (const node of tree.nodes) for (const child of node.children || []) {
    const record = nodes.get(child), edge = {};
    for (const key of ["branchLength", "support"]) if (record[key] !== undefined) edge[key] = structuredClone(record[key]);
    const branch = tree.presentation?.nodes?.[child]?.branch;
    if (branch) edge.branch = structuredClone(branch);
    edges.get(node.uid).set(child, edge); edges.get(child).set(node.uid, edge);
    parents.set(child, node.uid);
  }
  for (const node of tree.nodes) {
    const order = [...node.children || [], ...parents.has(node.uid) ? [parents.get(node.uid)] : []];
    edges.set(node.uid, new Map(order.map((uid) => [uid, edges.get(node.uid).get(uid)])));
  }
  if (tree.rooting !== undefined) {
    const baseline = tree.rooting;
    if (!isPlainObject(baseline) || Object.keys(baseline).some((key) => !["root", "node", "outgroup", "children", "suppressed"].includes(key)) ||
        baseline.node !== tree.root || typeof baseline.root !== "string" || baseline.root === baseline.node ||
        !Array.isArray(baseline.children) || nodes.get(tree.root).children?.length !== 2 ||
        !nodes.get(tree.root).children.includes(baseline.outgroup)) fail$3("invalid saved rooting baseline.");
    const suppressed = baseline.suppressed, known = new Set(nodes.keys());
    if (suppressed !== undefined) {
      if (!isPlainObject(suppressed) || Object.keys(suppressed).some((key) => !["node", "index", "edges"].includes(key)) ||
          !isPlainObject(suppressed.node) || suppressed.node.uid !== baseline.root || nodes.has(baseline.root) ||
          suppressed.node.cluster !== undefined || suppressed.node.branchLength !== undefined || suppressed.node.support !== undefined ||
          !Number.isInteger(suppressed.index) || suppressed.index < 0 || suppressed.index >= nodes.size ||
          !Array.isArray(suppressed.edges) || suppressed.edges.length !== 2 || !Array.isArray(suppressed.node.children) ||
          suppressed.node.children.length !== 2 || new Set(suppressed.node.children).size !== 2 ||
          suppressed.edges.some((entry) => !Array.isArray(entry) || entry.length !== 2 || !nodes.has(entry[0]) || entry[0] === tree.root ||
            !suppressed.node.children.includes(entry[0]) || !isPlainObject(entry[1]) ||
            Object.keys(entry[1]).some((key) => !["branchLength", "support", "branch"].includes(key))) ||
          new Set(suppressed.edges.map(([uid]) => uid)).size !== 2) fail$3("invalid suppressed display root.");
      known.add(baseline.root);
    }
    if (!known.has(baseline.root)) fail$3("the original root is missing.");
    const seen = new Set();
    for (const entry of baseline.children) {
      if (!Array.isArray(entry) || entry.length !== 2 || !known.has(entry[0]) || entry[0] === baseline.node || seen.has(entry[0]) ||
          !Array.isArray(entry[1]) || !entry[1].length || entry[1].some((uid) => typeof uid !== "string" || uid === baseline.node || !known.has(uid))) {
        fail$3("invalid original child ordering.");
      }
      seen.add(entry[0]);
    }
    suppressNode({ nodes, edges }, tree.root, baseline.outgroup);
    if (restore && suppressed) {
      const [[a, first], [b, second]] = structuredClone(suppressed.edges), current = edges.get(a).get(b);
      if (!current) fail$3("the suppressed root branch is missing.");
      const original = joinedEdge(first, second);
      if (current.branch?.colour !== original.branch?.colour || current.branch?.width !== original.branch?.width) {
        for (const edge of [first, second]) {
          if (current.branch) edge.branch = structuredClone(current.branch);
          else delete edge.branch;
        }
      }
      for (const [uid, other, edge] of [[a, b, first], [b, a, second]]) {
        edges.set(uid, new Map([...edges.get(uid)].map(([key, value]) => key === other ? [baseline.root, edge] : [key, value])));
      }
      const entries = [...nodes]; entries.splice(suppressed.index, 0, [baseline.root, suppressed.node]);
      nodes.clear(); for (const [uid, node] of entries) nodes.set(uid, node);
      edges.set(baseline.root, new Map([[a, first], [b, second]]));
    }
  }
  return { nodes, edges };
}

function orient(tree, graph, root, ordering = null) {
  const nodes = new Map([...graph.nodes].map(([uid, node]) => {
    const copy = structuredClone(node);
    delete copy.children; delete copy.branchLength; delete copy.support;
    return [uid, copy];
  }));
  const records = new Map(Object.entries(tree.presentation?.nodes || {}).filter(([uid]) => nodes.has(uid))
    .map(([uid, record]) => {
      const copy = structuredClone(record); delete copy.branch;
      return [uid, copy];
    }));
  const visited = new Set();
  const visit = (uid, parent = null) => {
    if (visited.has(uid)) fail$3("invalid original topology.");
    visited.add(uid);
    const node = nodes.get(uid), neighbours = [...graph.edges.get(uid).keys()].filter((key) => key !== parent);
    const children = ordering ? ordering.get(uid) || [] : neighbours;
    if (children.length !== neighbours.length || new Set(children).size !== children.length || children.some((key) => !neighbours.includes(key))) {
      fail$3("saved rooting does not match the tree topology.");
    }
    if (children.length) {
      if (node.cluster !== undefined) fail$3("a leaf cannot become an internal node.");
      node.children = [...children];
    } else if (node.cluster === undefined) fail$3("cannot reroot a tree with a unary display root.");
    for (const child of children) {
      const edge = graph.edges.get(uid).get(child), target = nodes.get(child);
      for (const key of ["branchLength", "support"]) if (edge[key] !== undefined) target[key] = structuredClone(edge[key]);
      if (edge.branch) records.set(child, { ...records.get(child), branch: structuredClone(edge.branch) });
      visit(child, uid);
    }
  };
  visit(root);
  if (visited.size !== nodes.size) fail$3("the saved topology is incomplete.");
  const result = { ...structuredClone(tree), root, nodes: [...nodes.values()] };
  if (result.presentation) {
    const entries = [...records].filter(([, record]) => Object.keys(record).length);
    if (entries.length) result.presentation.nodes = Object.fromEntries(entries);
    else delete result.presentation.nodes;
    const previous = new Map(tree.nodes.map((node) => [node.uid, node]));
    const leaves = (map, uid) => {
      const node = map.get(uid);
      return node?.children ? node.children.flatMap((child) => leaves(map, child)) : [uid];
    };
    for (const [uid, record] of Object.entries(result.presentation.subtrees || {})) {
      if (!nodes.has(uid)) { delete result.presentation.subtrees[uid]; continue; }
      if (!record.collapsed && !record.rowsCollapsed && record.rowRepresentative === undefined) continue;
      const before = new Set(leaves(previous, uid)), after = leaves(nodes, uid);
      if (before.size !== after.length || after.some((leaf) => !before.has(leaf))) {
        delete record.collapsed;
        delete record.rowsCollapsed;
        delete record.rowRepresentative;
        if (!Object.keys(record).length) delete result.presentation.subtrees[uid];
      }
    }
    if (result.presentation.subtrees && !Object.keys(result.presentation.subtrees).length) delete result.presentation.subtrees;
    if (!Object.keys(result.presentation).length) delete result.presentation;
  }
  return result;
}

function resetTreeRoot(tree) {
  if (tree.rooting === undefined) return structuredClone(tree);
  const graph = graphFor(tree, true);
  const result = orient(tree, graph, tree.rooting.root, new Map(tree.rooting.children));
  delete result.rooting;
  return result;
}

function rerootTree(tree, nodeId) {
  if (tree.distance?.kind === "mergeHeight") fail$3("merge-height trees cannot be rerooted.");
  if (nodeId === tree.root) fail$3("the selected node is already the root.");
  const selected = tree.nodes.find((node) => node.uid === nodeId);
  if (!selected) fail$3(`unknown node '${nodeId}'.`);
  const parent = tree.nodes.find((node) => node.children?.includes(nodeId))?.uid;
  const parentSide = parent === tree.rooting?.node
    ? tree.nodes.find((node) => node.uid === tree.root).children.find((uid) => uid !== nodeId) : parent;
  const graph = graphFor(tree);
  const originalRoot = tree.rooting?.root || tree.root, oldRoot = graph.nodes.get(originalRoot);
  const originalChildren = tree.rooting ? new Map(tree.rooting.children).get(originalRoot) : oldRoot?.children;
  const suppress = oldRoot && graph.edges.get(originalRoot).size === 2 && !oldRoot.label &&
    !tree.presentation?.nodes?.[originalRoot]?.label && !tree.presentation?.subtrees?.[originalRoot];
  const suppressed = tree.rooting?.suppressed || (suppress ? suppressNode(graph, originalRoot, originalChildren[0]) : undefined);
  if (suppressed && oldRoot) {
    suppressed.node.children = [...originalChildren];
    delete suppressed.node.branchLength; delete suppressed.node.support;
    suppressed.edges.sort(([a], [b]) => originalChildren.indexOf(a) - originalChildren.indexOf(b));
  }
  const targetId = nodeId === suppressed?.node.uid ? suppressed.edges.find(([uid]) => uid !== parentSide)[0] : nodeId;
  let root = tree.rooting?.node || "clustermap-root";
  if (!tree.rooting) while (tree.nodes.some((node) => node.uid === root)) root += "-";
  const other = parentSide === suppressed?.node.uid ? suppressed.edges.find(([uid]) => uid !== targetId)?.[0] : parentSide;
  const edge = graph.edges.get(targetId)?.get(other);
  if (!edge) fail$3("the selected branch does not exist.");
  const first = structuredClone(edge), second = structuredClone(edge);
  delete second.support;
  if (edge.branchLength !== undefined) {
    first.branchLength = edge.branchLength / 2;
    second.branchLength = edge.branchLength - first.branchLength;
  }
  graph.edges.get(targetId).delete(other); graph.edges.get(other).delete(targetId);
  graph.edges.get(targetId).set(root, first); graph.edges.get(other).set(root, second);
  graph.nodes.set(root, tree.rooting ? tree.nodes.find((node) => node.uid === root) : { uid: root });
  graph.edges.set(root, new Map([[targetId, first], [other, second]]));
  const result = orient(tree, graph, root);
  result.rooting = { root: tree.rooting?.root || tree.root, node: root, outgroup: targetId,
    children: tree.rooting ? structuredClone(tree.rooting.children) : tree.nodes.filter((node) => node.children).map((node) => [node.uid, [...node.children]]),
    ...(suppressed ? { suppressed: structuredClone(suppressed) } : {}) };
  return result;
}

const linkStore$1 = (value) => value instanceof CompactLinkStore || value instanceof FactorisedMatches || value instanceof MixedLinkStore;

// Chart data is JSON-like: it is also the format used for data/project export.
// Clone plain values at the boundary so chart edits never mutate caller-owned
// records, including nested link endpoints and user metadata.
function normalizeGene(gene, locusUid, clusterUid) {
  return {
    ...gene,
    locusUid,
    clusterUid,
    bio: gene.bio || {
      start: gene.start,
      end: gene.end,
      strand: gene.strand,
    },
  };
}

function normalizeLocus(locus, clusterUid) {
  const bio = locus.bio || { start: locus.start, end: locus.end };
  return {
    ...locus,
    clusterUid,
    bio,
    start: 0,
    end: bio.end - bio.start,
    genes: locus.genes.map((gene) =>
      normalizeGene(gene, locus.uid, clusterUid)
    ),
  };
}

function validateRecordIds(data) {
  const ids = new Map();
  const records = (kind, values) => {
    if (!Array.isArray(values)) throw new TypeError(`Invalid chart data: ${kind} must be an array.`);
    const known = ids.get(kind) || new Set();
    ids.set(kind, known);
    for (const record of values) {
      if (!isPlainObject(record) || !isRecordId(record.uid)) throw new TypeError(`Invalid chart data: ${kind} require records with non-empty string or finite numeric IDs.`);
      validateRecordFields(record, (message) => { throw new TypeError(`Invalid chart data: ${kind} '${record.uid}' ${message}.`); });
      if (known.has(record.uid)) throw new TypeError(`Invalid chart data: duplicate ${kind} ID '${record.uid}'.`);
      known.add(record.uid);
    }
  };
  if (!isPlainObject(data)) throw new TypeError("Chart data must be an object.");
  records("clusters", data.clusters);
  for (const cluster of data.clusters) {
    records("loci", cluster.loci);
    for (const locus of cluster.loci) {
      records("genes", locus.genes);
      if (locus.features !== undefined) records("features", locus.features);
    }
  }
  if (!linkStore$1(data.links)) records("links", data.links);
  records("groups", data.groups ?? []);
}

function validateRecords(data) {
  const fail = (message) => { throw new TypeError(`Invalid chart data: ${message}.`); };
  const range = (record, description, gene = false) => {
    if (!isPlainObject(record) || !Number.isFinite(record.start) || !Number.isFinite(record.end) || record.end < record.start) {
      fail(`${description} requires finite start <= end`);
    }
    if (gene && ![-1, 0, 1].includes(record.strand)) fail(`${description} strand must be -1, 0 or 1`);
  };
  for (const cluster of data.clusters) for (const locus of cluster.loci) {
    range(locus, `locus '${locus.uid}'`);
    if (locus.offset !== undefined && !Number.isFinite(locus.offset)) fail(`locus '${locus.uid}' offset must be finite`);
    if (locus.bio !== undefined) range(locus.bio, `locus '${locus.uid}' bio`);
    for (const feature of locus.features || []) {
      range(feature, `feature '${feature.uid}'`);
      validateMarkerFields(feature, (message) => fail(`feature '${feature.uid}' ${message}`));
      const role = sbolRole(feature.role);
      if (!role) fail(`feature '${feature.uid}' requires a supported SBOL role`);
      if (![-1, 0, 1].includes(feature.strand)) fail(`feature '${feature.uid}' strand must be -1, 0 or 1`);
      if ((role === "promoter" || role === "transcription_start_site") && feature.strand === 0) {
        fail(`feature '${feature.uid}' requires a direction`);
      }
    }
    for (const gene of locus.genes) {
      range(gene, `gene '${gene.uid}'`, true);
      if (gene.bio !== undefined) range(gene.bio, `gene '${gene.uid}' bio`, true);
      if (gene.domains !== undefined) {
        if (!Array.isArray(gene.domains)) fail(`gene '${gene.uid}' domains must be an array`);
        const bio = gene.bio || gene, length = bio.end - bio.start;
        if (gene.domains.length && ![-1, 1].includes(bio.strand)) fail(`gene '${gene.uid}' domains require a directional strand`);
        for (const domain of gene.domains) {
          if (!isPlainObject(domain) || !Number.isSafeInteger(domain.start) || !Number.isSafeInteger(domain.end) ||
              domain.start < 0 || domain.start >= domain.end || domain.end > length ||
              (domain.accession != null && typeof domain.accession !== "string") ||
              (domain.source != null && (typeof domain.source !== "string" || !domain.source.trim()))) {
            fail(`gene '${gene.uid}' contains an invalid domain`);
          }
          validateRecordFields(domain, (message) => fail(`gene '${gene.uid}' domain ${message}`));
        }
      }
    }
  }
  for (const link of linkStore$1(data.links) ? [] : data.links) {
    for (const side of ["query", "target"]) {
      const endpoint = link[side];
      if (!isPlainObject(endpoint)) fail(`link '${link.uid}' ${side} requires an endpoint`);
      if (endpoint.kind === "span") {
        if (!isRecordId(endpoint.locusId) || !Number.isSafeInteger(endpoint.start) ||
            !Number.isSafeInteger(endpoint.end) || endpoint.start < 0 || endpoint.end <= endpoint.start) {
          fail(`link '${link.uid}' ${side} requires a locus ID and a non-empty zero-based half-open span`);
        }
      } else if ((endpoint.kind !== undefined && endpoint.kind !== "gene") || !isRecordId(endpointGeneId(endpoint))) {
        fail(`link '${link.uid}' ${side} requires a gene ID`);
      }
    }
    if (link.orientation !== undefined && link.orientation !== 1 && link.orientation !== -1) {
      fail(`link '${link.uid}' orientation must be 1 or -1`);
    }
  }
  const members = new Set();
  for (const group of data.groups ?? []) {
    if (!Array.isArray(group.genes)) fail(`group '${group.uid}' genes must be an array`);
    for (const uid of group.genes) {
      if (!isRecordId(uid)) fail(`group '${group.uid}' requires gene IDs`);
      if (members.has(uid)) fail(`duplicate group membership for gene '${uid}'`);
      members.add(uid);
    }
  }
  if (data.config !== undefined) {
    if (!isPlainObject(data.config)) fail("config must be an object");
    if (data.config.updateGroups !== undefined && typeof data.config.updateGroups !== "boolean") fail("config.updateGroups must be boolean");
  }
}

function normalizeChartData(data, treeConfig = {}) {
  if (isPlainObject(data)) data = { ...data, links: linkQuerySource(data.links) };
  validateRecordIds(data);
  validateRecords(data);
  const source = clonePlainValue({ ...data, links: [] });
  const links = linkStore$1(data.links) ? data.links : linkStoreFromRecords(data.links);
  if (source.tree != null) {
    validateTree(source.tree, source.clusters);
    validateTreePresentation(source.tree, treeConfig);
  }
  validateAnnotationPanels(source.annotationPanels, source.clusters, { tree: source.tree });
  return {
    ...source,
    clusters: source.clusters.map((cluster) => ({
      ...cluster,
      loci: cluster.loci.map((locus) => normalizeLocus(locus, cluster.uid)),
    })),
    links,
    groups: source.groups?.map((group) => ({
      ...group,
      genes: group.genes ? [...group.genes] : group.genes,
    })),
  };
}

function validateTree(tree, clusters) {
  const fail = (message) => { throw new TypeError(`Invalid tree: ${message}`); };
  if (!tree || typeof tree !== "object" || !Array.isArray(tree.nodes)) fail("expected an object with nodes.");
  if (tree.rooted != null && typeof tree.rooted !== "boolean") fail("rooted must be a boolean or null.");
  const nodes = new Map();
  for (const node of tree.nodes) {
    if (!node || typeof node.uid !== "string" || !node.uid.trim()) fail("node IDs must be non-empty strings.");
    if (nodes.has(node.uid)) fail(`duplicate node ID '${node.uid}'.`);
    nodes.set(node.uid, node);
  }
  if (!nodes.has(tree.root)) fail(`root '${tree.root}' does not exist.`);
  const clusterIds = new Set(clusters.map(({ uid }) => uid));
  const seenClusters = new Set();
  const visited = new Set();
  const visiting = new Set();
  const visit = (uid, root = false) => {
    if (visiting.has(uid)) fail(`cycle at node '${uid}'.`);
    if (visited.has(uid)) fail(`node '${uid}' has more than one parent.`);
    const node = nodes.get(uid);
    if (!node) fail(`child '${uid}' does not exist.`);
    if (node.label !== undefined && typeof node.label !== "string") fail(`label for '${uid}' must be text.`);
    if (root && (node.branchLength !== undefined || node.support !== undefined)) fail("the root cannot have branchLength or support.");
    if (node.branchLength !== undefined && (!Number.isFinite(node.branchLength) || node.branchLength < 0)) fail(`branchLength for '${uid}' must be finite and non-negative.`);
    if (node.support !== undefined) {
      const support = node.support;
      if (!support || typeof support !== "object" || Array.isArray(support) || !Number.isFinite(support.value)) {
        fail(`support for '${uid}' must be an object with a finite value.`);
      }
      if (support.scale !== undefined && !["percent", "proportion", "unspecified"].includes(support.scale)) {
        fail(`support scale for '${uid}' must be percent, proportion or unspecified.`);
      }
      if ((support.scale === "percent" && (support.value < 0 || support.value > 100)) ||
          (support.scale === "proportion" && (support.value < 0 || support.value > 1))) {
        fail(`support for '${uid}' is outside its ${support.scale} scale.`);
      }
      if (support.type !== undefined && typeof support.type !== "string") fail(`support type for '${uid}' must be text.`);
    }
    visiting.add(uid);
    if (node.children !== undefined) {
      if (!Array.isArray(node.children) || !node.children.length || node.cluster !== undefined) fail(`internal node '${uid}' must have children and no cluster.`);
      for (const child of node.children) visit(child);
    } else {
      if (!node.cluster || !clusterIds.has(node.cluster)) fail(`leaf '${uid}' must reference an existing cluster.`);
      if (seenClusters.has(node.cluster)) fail(`cluster '${node.cluster}' is referenced more than once.`);
      seenClusters.add(node.cluster);
    }
    visiting.delete(uid); visited.add(uid);
  };
  visit(tree.root, true);
  if (visited.size !== nodes.size) fail("all nodes must be reachable from the root.");
  if (seenClusters.size !== clusterIds.size) fail("every plotted cluster must be referenced by exactly one leaf.");
  validateTreePresentation(tree);
  if (tree.rooting !== undefined) validateTree(resetTreeRoot(tree), clusters);
  return tree;
}

function removeMissing(records, allowed) {
  for (const uid of records.keys()) if (!allowed.has(uid)) records.delete(uid);
}

function flipGeneState(state, length) {
  [state.start, state.end] = [length - state.end, length - state.start];
  if (state.strand !== 0) state.strand = -state.strand;
}

function biologicalGeneState(locus, gene, flipped) {
  const bio = gene.bio || gene, origin = (locus.bio || locus).start;
  const state = { start: bio.start - origin, end: bio.end - origin, strand: bio.strand };
  if (flipped) flipGeneState(state, locus.end - locus.start);
  return state;
}

function reconcileLocusTrims(state, locus, genes) {
  if (!state.trimLeft && !state.trimRight) return state;
  const byId = new Map(locus.genes.map((gene) => [gene.uid, gene]));
  const missingLeft = state.trimLeft && !byId.has(state.trimLeft.uid);
  const missingRight = state.trimRight && !byId.has(state.trimRight.uid);
  let left = null, right = null;
  if (missingLeft || missingRight) for (const gene of locus.genes) {
    const display = genes.get(gene.uid);
    if (display.start < state.start || display.end > state.end) continue;
    if (!left || display.start < genes.get(left.uid).start) left = gene;
    if (!right || display.end > genes.get(right.uid).end) right = gene;
  }
  return { ...state,
    trimLeft: missingLeft ? left : byId.get(state.trimLeft?.uid) || null,
    trimRight: missingRight ? right : byId.get(state.trimRight?.uid) || null,
  };
}

function createChartState(data, previous = null) {
  const loci = new Map(previous?.loci);
  const genes = new Map(previous?.genes);
  const clusterOffsets = new Map(previous?.clusterOffsets);
  const locusOffsets = new Map(previous?.locusOffsets);
  const camera = previous?.camera || { x: 0, y: 0, k: 1 };
  const dragging = previous?.dragging || false;
  const preview = {
    clusterOrder: previous?.preview?.clusterOrder ? [...previous.preview.clusterOrder] : null,
    clusterPositions: new Map(previous?.preview?.clusterPositions),
    locusOffsets: new Map(previous?.preview?.locusOffsets),
    loci: new Map(previous?.preview?.loci),
  };
  const clusterIds = data.clusters.map((cluster) => cluster.uid);
  const clusterIdSet = new Set(clusterIds);
  const excludedClusters = new Set([...previous?.excludedClusters || []].filter((uid) => clusterIdSet.has(uid)));
  const excludedLoci = new Set([...previous?.excludedLoci || []]);
  const previousOrder = previous?.clusterOrder || [];
  const previousOrderSet = new Set(previousOrder);
  const clusterOrder = data.tree ? treeClusterOrder(data.tree) : [
    ...previousOrder.filter((uid) => clusterIdSet.has(uid)),
    ...clusterIds.filter((uid) => !previousOrderSet.has(uid)),
  ];
  if (preview.clusterOrder) {
    const previewOrderSet = new Set(preview.clusterOrder);
    preview.clusterOrder = [
      ...preview.clusterOrder.filter((uid) => clusterIdSet.has(uid)),
      ...clusterIds.filter((uid) => !previewOrderSet.has(uid)),
    ];
  }
  const locusIds = new Set();
  const geneKeys = new Set();
  for (const cluster of data.clusters) {
    if (!clusterOffsets.has(cluster.uid)) clusterOffsets.set(cluster.uid, 0);
    for (const locus of cluster.loci) {
      locusIds.add(locus.uid);
      if (!loci.has(locus.uid)) {
        loci.set(locus.uid, {
          start: locus.start,
          end: locus.end,
          flipped: false,
          trimLeft: null,
          trimRight: null,
        });
      }
      for (const gene of locus.genes) {
        const key = gene.uid;
        geneKeys.add(key);
        if (!genes.has(key)) {
          genes.set(key, biologicalGeneState(locus, gene, loci.get(locus.uid).flipped));
        }
      }
      loci.set(locus.uid, reconcileLocusTrims(loci.get(locus.uid), locus, genes));
    }
  }
  removeMissing(loci, locusIds);
  removeMissing(genes, geneKeys);
  removeMissing(clusterOffsets, clusterIdSet);
  removeMissing(locusOffsets, locusIds);
  removeMissing(preview.locusOffsets, locusIds);
  removeMissing(preview.clusterPositions, clusterIdSet);
  removeMissing(preview.loci, locusIds);
  for (const uid of excludedLoci) if (!locusIds.has(uid)) excludedLoci.delete(uid);
  for (const cluster of data.clusters) {
    if (cluster.loci.length && cluster.loci.every((locus) => excludedLoci.has(locus.uid))) excludedClusters.add(cluster.uid);
  }
  return { loci, genes, clusterOffsets, locusOffsets, clusterOrder, camera, dragging, preview, excludedClusters, excludedLoci, minimumGenes: previous?.minimumGenes ?? 0 };
}

function isDragging(chartState) {
  return chartState.dragging;
}

function setDragging(chartState, dragging) {
  chartState.dragging = dragging;
}

function getClusterOrder(chartState) {
  return chartState.preview.clusterOrder || chartState.clusterOrder;
}

function setPreviewClusterOrder(chartState, order) {
  chartState.preview.clusterOrder = [...order];
}

function getClusterPosition(chartState, uid, fallback) {
  return chartState.preview.clusterPositions.get(uid) ?? fallback;
}

function setPreviewClusterPosition(chartState, uid, position) {
  chartState.preview.clusterPositions.set(uid, position);
}

function commitPreviewClusterOrder(chartState) {
  if (chartState.preview.clusterOrder) {
    const order = chartState.preview.clusterOrder;
    const included = new Set(order);
    chartState.clusterOrder = [...order, ...chartState.clusterOrder.filter((uid) => !included.has(uid))];
    chartState.preview.clusterOrder = null;
  }
  chartState.preview.clusterPositions.clear();
  return chartState.clusterOrder;
}

function getClusterOffset(chartState, uid) {
  return chartState.clusterOffsets.get(uid) ?? 0;
}

function setClusterOffset(chartState, uid, offset) {
  chartState.clusterOffsets.set(uid, offset);
}

function getLocusOffset(chartState, uid) {
  return chartState.preview.locusOffsets.get(uid) ?? getCommittedLocusOffset(chartState, uid);
}

function getCommittedLocusOffset(chartState, uid) {
  return chartState.locusOffsets.get(uid) ?? 0;
}

function setLocusOffset(chartState, uid, offset) {
  chartState.locusOffsets.set(uid, offset);
}

function setPreviewLocusOffset(chartState, uid, offset) {
  chartState.preview.locusOffsets.set(uid, offset);
}

function commitPreviewLocusOffset(chartState, uid) {
  const offset = chartState.preview.locusOffsets.get(uid);
  if (offset !== undefined) {
    chartState.locusOffsets.set(uid, offset);
    chartState.preview.locusOffsets.delete(uid);
  }
  return getCommittedLocusOffset(chartState, uid);
}

function initializeLocusOffsets(chartState, defaults) {
  for (const [uid, offset] of defaults) {
    if (!chartState.locusOffsets.has(uid)) chartState.locusOffsets.set(uid, offset);
  }
}

function getCamera(chartState) {
  return chartState.camera;
}

function setCamera(chartState, { x, y, k }) {
  chartState.camera = { x, y, k };
}

function getLocusState(chartState, locus) {
  return chartState.preview.loci.get(locus.uid) || chartState.loci.get(locus.uid);
}

function getGeneState(chartState, gene) {
  return chartState.genes.get(gene.uid);
}

function restoreScaledLocusGenes(chartState, locus) {
  const { flipped } = getLocusState(chartState, locus);
  for (const gene of locus.genes) Object.assign(getGeneState(chartState, gene), biologicalGeneState(locus, gene, flipped));
}

function getDisplayGenes(chartState, genes, { scaleGenes = true } = {}) {
  // Restored genes can have biological coordinates among already packed genes.
  const startFor = scaleGenes ? (gene) => getGeneState(chartState, gene).start : (gene) => (gene.bio || gene).start;
  const ordered = [...genes].sort((left, right) => startFor(left) - startFor(right));
  if (!scaleGenes && chartState.loci.get(genes[0]?.locusUid)?.flipped) ordered.reverse();
  return ordered;
}

function formatLocusText(loci, chartState, hideCoordinates) {
  return loci
    .map((locus) => {
      let start;
      let end;

      const state = getLocusState(chartState, locus);
      if (locus.bio) {
        let startDiff = state.start - locus.start;
        let endDiff = locus.end - state.end;
        if (state.flipped) [startDiff, endDiff] = [endDiff, startDiff];
        start = locus.bio.start + startDiff + 1;
        end = locus.bio.end - endDiff;
      } else {
        start = state.start + 1;
        end = state.end;
      }

      if (state.flipped) [start, end] = [end, start];

      const reversed = state.flipped ? " (reversed)" : "";
      if (hideCoordinates || state.start == null || state.end == null)
        return `${locus.name}${reversed}`;
      return `${locus.name}${reversed}:${start.toFixed(0)}-${end.toFixed(0)}`;
    })
    .join(", ");
}

/**
 * Synchronize derived display coordinates after a trim, flip, or a change to
 * unscaled-gene mode. This is state work: it deliberately does not depend on
 * a renderer or a D3 scale.
 */
function synchronizeLocusState(chartState, locus, scaleGenes) {
  let fullEnd = locus.end;
  if (!scaleGenes) {
    fullEnd = 0;
    for (const gene of getDisplayGenes(chartState, locus.genes, { scaleGenes: false })) {
      const state = getGeneState(chartState, gene);
      state.start = fullEnd;
      fullEnd += 1000;
      state.end = fullEnd;
    }
  }

  const state = getLocusState(chartState, locus);
  const oldStart = state.start;
  state.start = state.trimLeft
    ? getGeneState(chartState, state.trimLeft).start
    : 0;
  state.end = state.trimRight
    ? getGeneState(chartState, state.trimRight).end
    : fullEnd;

  return { oldStart };
}

function boundaryIndex(values, target, edge) {
  let low = 0;
  let high = values.length;
  while (low < high) {
    const middle = Math.floor((low + high) / 2);
    if (values[middle] < target) low = middle + 1;
    else high = middle;
  }
  if (edge === "left") return Math.min(low, values.length - 1);
  if (low === 0) return 0;
  if (low === values.length) return values.length - 1;
  return target - values[low - 1] <= values[low] - target ? low - 1 : low;
}

/**
 * Apply a trim at the display boundary under a resize handle. The left handle
 * rounds forward to a gene start; the right handle selects the nearest gene
 * end, matching the drawn gene geometry.
 * `coordinateFor` is supplied by the caller, keeping the state transition
 * independent of D3 scales and any particular renderer.
 */
function trimLocus(chartState, locus, {
  edge,
  position,
  coordinateFor,
  scaleGenes,
}) {
  const state = getLocusState(chartState, locus);
  const genes = getDisplayGenes(chartState, locus.genes, { scaleGenes });

  if (edge === "left") {
    const visible = genes.filter(
      (gene) => getGeneState(chartState, gene).end <= state.end
    );
    const boundaries = [
      locus.start,
      ...visible.map((gene) => getGeneState(chartState, gene).start),
    ];
    const index = boundaryIndex(boundaries.map(coordinateFor), position, edge);
    state.start = boundaries[index];
    state.trimLeft = index === 0 ? null : visible[index - 1];
    return { state, coordinate: coordinateFor(state.start) };
  }

  if (edge === "right") {
    const visible = genes.filter(
      (gene) => getGeneState(chartState, gene).start >= state.start
    );
    const boundaries = [
      ...visible.map((gene) => getGeneState(chartState, gene).end),
      scaleGenes ? locus.end : state.end,
    ];
    const index = boundaryIndex(boundaries.map(coordinateFor), position, edge);
    state.end = boundaries[index];
    state.trimRight = visible[index] || null;
    return { state, coordinate: coordinateFor(state.end) };
  }

  throw new Error(`Unknown locus trim edge: ${edge}`);
}

/** Trim both flanks of a locus to its displayed outermost genes. */
function trimLocusToGeneBounds(chartState, locus) {
  const state = chartState.loci.get(locus.uid);
  const genes = getDisplayGenes(chartState, locus.genes.filter((gene) => {
    const display = getGeneState(chartState, gene);
    return display.start >= state.start && display.end <= state.end;
  }));
  if (!genes.length) return false;
  const first = genes[0];
  const last = genes.reduce((rightmost, gene) =>
    getGeneState(chartState, gene).end > getGeneState(chartState, rightmost).end ? gene : rightmost);
  const start = getGeneState(chartState, first).start;
  const end = getGeneState(chartState, last).end;
  const changed =
    state.start !== start ||
    state.end !== end ||
    state.trimLeft !== first ||
    state.trimRight !== last;
  if (!changed) return false;
  Object.assign(state, { start, end, trimLeft: first, trimRight: last });
  return true;
}

/** Restore a locus's full extent without changing its orientation or offset. */
function restoreLocusBounds(chartState, locus) {
  const state = chartState.loci.get(locus.uid);
  const changed =
    state.start !== locus.start ||
    state.end !== locus.end ||
    state.trimLeft !== null ||
    state.trimRight !== null;
  if (!changed) return false;
  Object.assign(state, {
    start: locus.start,
    end: locus.end,
    trimLeft: null,
    trimRight: null,
  });
  return true;
}

function finalizeLocusTrim(chartState, locus) {
  const state = getLocusState(chartState, locus);
  if (state.end === locus.end) state.trimRight = null;
  if (state.start === locus.start) state.trimLeft = null;
}

function previewLocusTrim(chartState, locus, options) {
  if (!chartState.preview.loci.has(locus.uid)) {
    chartState.preview.loci.set(locus.uid, { ...chartState.loci.get(locus.uid) });
  }
  return trimLocus(chartState, locus, options);
}

function commitPreviewLocusState(chartState, locus) {
  const state = chartState.preview.loci.get(locus.uid);
  if (!state) return getLocusState(chartState, locus);
  chartState.loci.set(locus.uid, state);
  chartState.preview.loci.delete(locus.uid);
  return state;
}

/**
 * Align each represented cluster with an anchor gene. Coordinate projection is
 * injected by the controller, so this state transition remains independent of
 * D3 and of a particular renderer.
 */
function anchorGeneGroup(chartState, {
  anchor,
  genes,
  locusForGene,
  coordinateForGene,
  matchCoordinateForGene = coordinateForGene,
  flipMismatchedLoci = false,
  onLocusFlipped = () => {},
}) {
  const anchorsByCluster = new Map();
  const anchorState = getGeneState(chartState, anchor);
  for (const gene of genes) {
    const clusterGenes = anchorsByCluster.get(gene.clusterUid) || [];
    clusterGenes.push(gene); anchorsByCluster.set(gene.clusterUid, clusterGenes);
  }
  const target = coordinateForGene(anchor), matchTarget = matchCoordinateForGene(anchor);
  const matches = [];
  for (const [clusterUid, clusterGenes] of anchorsByCluster) {
    if (clusterGenes.some((gene) => gene.uid === anchor.uid)) continue;
    const closest = clusterGenes.reduce((best, gene) =>
      Math.abs(matchCoordinateForGene(gene) - matchTarget) < Math.abs(matchCoordinateForGene(best) - matchTarget) ? gene : best);
    matches.push({ clusterUid, gene: closest });
  }
  const flipped = new Set();
  for (const { gene } of matches) {
    if (flipMismatchedLoci && !flipped.has(gene.locusUid) && getGeneState(chartState, gene).strand !== anchorState.strand) {
      const locus = locusForGene(gene); flipLocus(chartState, locus); onLocusFlipped(locus); flipped.add(gene.locusUid);
    }
  }
  const changes = [];
  for (const { clusterUid, gene } of matches) {
    const offset = target - coordinateForGene(gene);
    setClusterOffset(chartState, clusterUid, getClusterOffset(chartState, clusterUid) + offset);
    changes.push({ clusterUid, offset, gene });
  }
  return changes;
}

function flipLocus(chartState, locus) {
  const state = getLocusState(chartState, locus);
  state.flipped = !state.flipped;
  const length = locus.end - locus.start;

  [state.trimLeft, state.trimRight] = [
    state.trimRight,
    state.trimLeft,
  ];

  for (const gene of locus.genes) flipGeneState(getGeneState(chartState, gene), length);
  return true;
}

const finiteNumber = (value) => Number.isFinite(value) ? value : null;
const stateEntries = (value) => value ?? [];
const snapshotVersion = 2;

function offsetEntries(entries) {
  return [...entries].filter(([, value]) => Number.isFinite(value) && value !== 0);
}

function locusSnapshot(state) {
  return {
    start: state.start,
    end: state.end,
    flipped: Boolean(state.flipped),
    trimLeft: state.trimLeft?.uid ?? null,
    trimRight: state.trimRight?.uid ?? null,
  };
}

function geneSnapshot(state) {
  return { start: state.start, end: state.end, strand: state.strand };
}

function createSnapshotBaseline(data) {
  const genes = new Map();
  const loci = new Map();
  const clusterOrder = [];
  for (const cluster of data.clusters) {
    clusterOrder.push(cluster.uid);
    for (const locus of cluster.loci) {
      loci.set(locus.uid, { start: locus.start, end: locus.end });
      const locusBio = locus.bio || locus;
      for (const gene of locus.genes) {
        const geneBio = gene.bio || gene;
        genes.set(gene.uid, {
          start: geneBio.start - locusBio.start,
          end: geneBio.end - locusBio.start,
          strand: geneBio.strand,
        });
      }
    }
  }
  return { genes, loci, clusterOrder };
}

function sameState(left, right) {
  return left && right && left.start === right.start && left.end === right.end && left.strand === right.strand;
}

function changedLocusEntries(state, loci) {
  return [...state.loci]
    .filter(([uid, value]) => {
      const locus = loci.get(uid);
      return locus && (
        value.start !== locus.start ||
        value.end !== locus.end ||
        value.flipped ||
        value.trimLeft ||
        value.trimRight
      );
    })
    .map(([uid, value]) => [uid, locusSnapshot(value)]);
}

function snapshotFromBaseline(state, data, baseline) {
  const defaultOrder = baseline.clusterOrder;
  const genes = [];
  for (const [uid, value] of state.genes) {
    if (!sameState(value, baseline.genes.get(uid))) genes.push([uid, geneSnapshot(value)]);
  }
  return {
    version: snapshotVersion,
    ...(state.excludedClusters.size ? { excludedClusters: [...state.excludedClusters] } : {}),
    ...(state.excludedLoci.size ? { excludedLoci: [...state.excludedLoci] } : {}),
    ...(state.minimumGenes ? { minimumGenes: state.minimumGenes } : {}),
    // Tree child order changes with edits. Keep its leaf order explicit so an
    // undo snapshot can restore it even if it matched source cluster order.
    clusterOrder: !data.tree && state.clusterOrder.length === defaultOrder.length && state.clusterOrder.every((uid, index) => uid === defaultOrder[index])
      ? []
      : [...state.clusterOrder],
    clusterOffsets: offsetEntries(state.clusterOffsets),
    locusOffsets: offsetEntries(state.locusOffsets),
    loci: changedLocusEntries(state, baseline.loci),
    genes,
    camera: { ...state.camera },
  };
}

/**
 * One baseline per chart, shared by history, state reads, and project exports.
 * reset(data) rebuilds eagerly, including for in-place source edits; reset()
 * releases the cache. Geometry/state-only edits do not invalidate the baseline.
 * Returned snapshots own their values and never retain the baseline Maps.
 */
function createChartStateSerializer() {
  let source = null;
  let baseline = null;
  function reset(data = null) {
    source = data;
    baseline = data ? createSnapshotBaseline(data) : null;
  }
  return {
    reset,
    serialize(state, data) {
      if (source !== data || !baseline) reset(data);
      return snapshotFromBaseline(state, data, baseline);
    },
  };
}

function validateSnapshot(snapshot) {
  const fail = (message) => { throw new TypeError(`Invalid chart state: ${message}`); };
  if (!snapshot || typeof snapshot !== "object" || Array.isArray(snapshot)) fail("expected an object.");
  if (snapshot.version !== snapshotVersion) fail(`unsupported version; expected version ${snapshotVersion}.`);
  if (snapshot.minimumGenes !== undefined && (!Number.isSafeInteger(snapshot.minimumGenes) || snapshot.minimumGenes < 0)) fail("minimumGenes must be a non-negative integer.");
  const record = (value) => value && typeof value === "object" && !Array.isArray(value);
  for (const field of ["excludedClusters", "excludedLoci", "clusterOrder"]) {
    const values = snapshot[field];
    if (values !== undefined && (!Array.isArray(values) || values.some((uid) => !isRecordId(uid)) || new Set(values).size !== values.length)) {
      fail(`${field} must contain unique record IDs.`);
    }
  }
  for (const field of ["clusterOffsets", "locusOffsets", "loci", "genes"]) {
    const values = snapshot[field];
    if (values === undefined) continue;
    if (!Array.isArray(values)) fail(`${field} must be an array.`);
    const ids = new Set();
    for (const entry of values) {
      if (!Array.isArray(entry) || entry.length !== 2 || !isRecordId(entry[0]) || ids.has(entry[0])) fail(`${field} requires unique [ID, value] entries.`);
      ids.add(entry[0]);
      const value = entry[1];
      if (field.endsWith("Offsets")) {
        if (!Number.isFinite(value)) fail(`${field} values must be finite numbers.`);
        continue;
      }
      if (!record(value)) fail(`${field} values must be objects.`);
      for (const key of ["start", "end"]) if (value[key] !== undefined && !Number.isFinite(value[key])) fail(`${field}.${key} must be finite.`);
      if (value.start !== undefined && value.end !== undefined && value.start > value.end) fail(`${field} start must not exceed end.`);
      if (field === "loci") {
        if (value.flipped !== undefined && typeof value.flipped !== "boolean") fail("flipped must be a boolean.");
        for (const key of ["trimLeft", "trimRight"]) if (value[key] != null && !isRecordId(value[key])) fail(`${key} must be a gene ID or null.`);
      } else if (value.strand !== undefined && ![-1, 0, 1].includes(value.strand)) fail("strand must be -1, 0 or 1.");
    }
  }
  if (snapshot.camera !== undefined && (!record(snapshot.camera) ||
      ![snapshot.camera.x, snapshot.camera.y, snapshot.camera.k].every(Number.isFinite) || snapshot.camera.k <= 0)) fail("camera requires finite x/y and a positive scale.");
}

/** Restore a durable chart snapshot, ignoring records absent from this data. */
function chartStateFromSnapshot(data, snapshot) {
  validateSnapshot(snapshot);
  const loci = data.clusters.flatMap((cluster) => cluster.loci);
  const genesByLocus = new Map(loci.map((locus) => [
    locus.uid,
    new Map(locus.genes.map((gene) => [gene.uid, gene])),
  ]));
  const restored = createChartState(data, {
    excludedClusters: Array.isArray(snapshot.excludedClusters) ? snapshot.excludedClusters : [],
    excludedLoci: Array.isArray(snapshot.excludedLoci) ? snapshot.excludedLoci : [],
    minimumGenes: snapshot.minimumGenes ?? 0,
  });
  const applyOffsets = (entries, allowed, target) => stateEntries(entries).forEach(([uid, value]) => {
    if (allowed.has(uid) && finiteNumber(value) !== null) target.set(uid, value);
  });
  applyOffsets(snapshot.clusterOffsets, restored.clusterOffsets, restored.clusterOffsets);
  applyOffsets(snapshot.locusOffsets, restored.loci, restored.locusOffsets);
  stateEntries(snapshot.loci).forEach(([uid, value]) => {
    const target = restored.loci.get(uid);
    if (!target) return;
    ["start", "end"].forEach((key) => {
      if (finiteNumber(value[key]) !== null) target[key] = value[key];
    });
    if (target.start > target.end) throw new TypeError("Invalid chart state: locus start must not exceed end.");
    target.trimLeft = genesByLocus.get(uid).get(value.trimLeft) || null;
    target.trimRight = genesByLocus.get(uid).get(value.trimRight) || null;
    if (value.flipped !== undefined) target.flipped = value.flipped;
  });
  stateEntries(snapshot.genes).forEach(([key, value]) => {
    const target = restored.genes.get(key);
    if (!target) return;
    ["start", "end", "strand"].forEach((property) => {
      if (finiteNumber(value[property]) !== null) target[property] = value[property];
    });
  });
  for (const gene of restored.genes.values()) {
    if (gene.start > gene.end) throw new TypeError("Invalid chart state: gene start must not exceed end.");
  }
  const camera = snapshot.camera || {};
  if (Array.isArray(snapshot.clusterOrder)) {
    const order = snapshot.clusterOrder.filter((uid) => restored.clusterOffsets.has(uid));
    restored.clusterOrder = [...new Set([...order, ...restored.clusterOrder])];
    setTreeClusterOrder(data.tree, restored.clusterOrder);
  }
  if (finiteNumber(camera.x) !== null && finiteNumber(camera.y) !== null && finiteNumber(camera.k) !== null && camera.k > 0) {
    restored.camera = { x: camera.x, y: camera.y, k: camera.k };
  }
  return restored;
}

const rendererModes = new Set(["svg", "canvas", "webgpu"]);

function isRendererMode(renderer) {
  return rendererModes.has(renderer);
}

function isCanvasRenderer(renderer) {
  return renderer === "canvas";
}

function isWebGpuRenderer(renderer) {
  return renderer === "webgpu";
}

// Canvas and WebGPU share the retained scene, pointer interaction, minimap,
// and preview paths. SVG is intentionally separate because D3 owns its DOM.
function isRasterRenderer(renderer) {
  return isCanvasRenderer(renderer) || isWebGpuRenderer(renderer);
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
const defaultConfig = schemaDefaults(configSchema);

/** Compare settings using the effects declared alongside their defaults. */
function configurationEffects(before, after) {
  let presentationOnly = true, clusterLabels = false, refilterLinks = false;
  const visit = (left, right, schema) => {
    if (Object.is(left, right)) return;
    if (schema && !Object.hasOwn(schema, "effect") && isPlainObject(left) && isPlainObject(right)) {
      for (const key of new Set([...Object.keys(left), ...Object.keys(right)])) {
        visit(left[key], right[key], schema[key]);
      }
      return;
    }
    if (Array.isArray(left) && Array.isArray(right) && left.length === right.length &&
        left.every((value, index) => Object.is(value, right[index]))) return;
    switch (schema?.effect) {
      case "presentation": break;
      case "clusterLabels": clusterLabels = true; break;
      case "geometry": presentationOnly = false; break;
      default: presentationOnly = false; refilterLinks = true; break;
    }
  };
  visit(before, after, configSchema);
  return { presentationOnly, clusterLabels, refilterLinks };
}

/** Return independent, recursively cloned defaults for one chart instance. */
function createDefaultConfig() {
  return clonePlainValue(defaultConfig);
}

const fail$2 = (path, message) => { throw new TypeError(`Invalid configuration: ${path} ${message}`); };

function validateValue(value, schema, path) {
  const fallback = schema.value;
  // The tree model owns the colouring contract, including palette entries.
  if (schema.external) return;
  if (fallback === null) {
    if (schema.kind === "callback") {
      if (value !== null && typeof value !== "function") fail$2(path, "must be a function or null.");
    } else if (value !== null && (typeof value !== "string" || !color(value))) fail$2(path, "must be a valid colour or null.");
    return;
  }
  if (schema.kind === "recordIds") {
    if (!Array.isArray(value) || value.some((item) => !isRecordId(item)) || new Set(value).size !== value.length) fail$2(path, "must be an array of unique record IDs.");
    return;
  }
  if (schema.kind === "domainSources") {
    if (!Array.isArray(value) || value.some((item) => typeof item !== "string") || new Set(value).size !== value.length) fail$2(path, "must be an array of unique source strings.");
    return;
  }
  if (typeof value !== typeof fallback) fail$2(path, `must be ${typeof fallback}.`);
  if (typeof fallback === "number") {
    if (!Number.isFinite(value)) fail$2(path, "must be finite.");
    if (!schema.signed && value < 0) fail$2(path, "must be non-negative.");
    if (schema.positive && value <= 0) fail$2(path, "must be positive.");
    if (schema.integer && !Number.isInteger(value)) fail$2(path, "must be an integer.");
    const range = schema.range;
    if (range && (value < range[0] || value > range[1])) fail$2(path, `must be between ${range[0]} and ${range[1]}.`);
  } else if (typeof fallback === "string") {
    if (!schema.empty && !value.trim()) fail$2(path, "must not be empty.");
    if (schema.choices && !schema.choices.includes(value)) fail$2(path, `must be one of ${schema.choices.join(", ")}.`);
    if (schema.kind === "renderer" && !isRendererMode(value)) fail$2(path, "must be svg, canvas or webgpu.");
    if (schema.kind === "colour" && !color(value)) fail$2(path, "must be a valid colour.");
    if (schema.kind === "dash" && value.trim().split(/[\s,]+/).some((part) => !part || !Number.isFinite(Number(part)) || Number(part) < 0)) fail$2(path, "must contain non-negative dash lengths.");
  }
}

function merge(target, patch, schema, path = "config") {
  if (!isPlainObject(patch)) fail$2(path, "must be a plain object.");
  const result = { ...target };
  for (const [key, value] of Object.entries(patch)) {
    const name = path === "config" ? key : `${path}.${key}`;
    if (!Object.hasOwn(schema, key)) fail$2(name, "is not a supported setting.");
    const entry = schema[key];
    if (!Object.hasOwn(entry, "effect")) result[key] = merge(target[key], value, entry, name);
    else {
      validateValue(value, entry, name);
      result[key] = clonePlainValue(value);
    }
  }
  return result;
}

/** Prepare an owned, validated configuration before replacing live settings. */
function mergeConfig(current, patch) {
  const candidate = merge(current, patch, configSchema);
  validateTreeColouring(candidate.tree.colouring);
  if (candidate.plot.minZoom > candidate.plot.maxZoom) fail$2("plot.minZoom", "must not exceed plot.maxZoom.");
  const domain = candidate.colourBar.domain;
  if (domain.minMode === "fixed" && domain.maxMode === "fixed" && domain.min > domain.max) fail$2("colourBar.domain.min", "must not exceed colourBar.domain.max.");
  if (candidate.gene.shape.bodyHeight + candidate.gene.shape.tipHeight * 2 <= 0) fail$2("gene.shape", "must have positive total height.");
  return candidate;
}

const projectFormat = "clinker-project", projectVersion = 1;
const linkStore = (value) => value instanceof CompactLinkStore || value instanceof FactorisedMatches || value instanceof MixedLinkStore;

/** Prepare shared records for immediate serialization into owned bytes/objects. */
function prepareProjectExport({ data, config, state = null, tree }, { base, extensions = {} } = {}) {
  if (!data) throw new Error("Cannot export a project before the chart has rendered.");
  if (!isPlainObject(extensions)) throw new TypeError("Project extensions must be a plain object.");
  const fields = {};
  for (const key of Object.keys(extensions)) {
    const descriptor = Object.getOwnPropertyDescriptor(extensions, key);
    if (!("value" in descriptor)) throw new TypeError("Project export does not support accessors.");
    if (key === "linkEdits") continue;
    Object.defineProperty(fields, key, { value: descriptor.value, enumerable: true });
  }
  const links = data.links;
  let linkEdits;
  if (base !== undefined) {
    if (!linkStore(base) || !base.isUnedited || !linkStore(links) || !links.sharesBase(base)) {
      throw new TypeError("Project export requires its original unedited link base.");
    }
    const { links: omitted, ...rest } = data;
    data = rest;
    linkEdits = links.snapshotEdits();
  } else if (links instanceof FactorisedMatches || links instanceof MixedLinkStore) {
    throw new TypeError("Project export requires the original link base.");
  }
  if (tree !== undefined) data = { ...data, tree };
  return { ...fields, format: projectFormat, version: projectVersion, data, config, state,
    ...(linkEdits ? { linkEdits } : {}) };
}

/** Validate and prepare a project without changing the mounted chart or link base. */
function prepareProjectImport(snapshot, currentConfig, { base } = {}) {
  if (!snapshot || typeof snapshot !== "object" || Array.isArray(snapshot)) throw new TypeError("A project snapshot must be an object.");
  if (snapshot.format !== projectFormat || snapshot.version !== projectVersion) throw new TypeError("Unsupported ClusterMap project snapshot.");
  if (!snapshot.data || !snapshot.config) throw new TypeError("A project snapshot requires data and config.");
  let source = snapshot.data;
  if (Object.hasOwn(snapshot, "linkEdits")) {
    if (!isPlainObject(source) || Object.hasOwn(source, "links") || !linkStore(base)) {
      throw new TypeError("Project link edits require their original link base.");
    }
    source = { ...source, links: base.applyEdits(snapshot.linkEdits) };
  } else if (base !== undefined) throw new TypeError("Project does not contain link edits for a base.");
  const config = mergeConfig(currentConfig, snapshot.config);
  // Normalization validates both the tree and its presentation against config.
  const data = normalizeChartData(source, config.tree);
  const state = snapshot.state ? chartStateFromSnapshot(data, snapshot.state) : createChartState(data);
  return { data, config, state, hasState: Boolean(snapshot.state), preserveGroups: Array.isArray(source.groups) };
}


// Serialize synchronously so the chart cannot change between chunks. The Blob
// owns its bytes; no chart-owned objects escape after this function returns.
function projectChunks(project, chunkSize = 1024 * 1024) {
  const chunks = [], ancestors = new Set();
  let fragments = [], length = 0;
  const flush = () => { if (length) chunks.push(fragments.join("")); fragments = []; length = 0; };
  const append = (part) => {
    fragments.push(part); length += part.length;
    if (length >= chunkSize) flush();
  };
  const write = (value, inArray = false) => {
    if (value === null || typeof value !== "object") {
      if (typeof value === "undefined" || typeof value === "function" || typeof value === "symbol") {
        if (inArray) append("null");
        return;
      }
      append(JSON.stringify(value));
      return;
    }
    if (value instanceof CompactLinkStore) {
      append("[");
      let first = true;
      for (const link of value.values()) {
        if (!first) append(",");
        first = false;
        write(link, true);
      }
      append("]");
      return;
    }
    if (!Array.isArray(value) && !isPlainObject(value)) {
      throw new TypeError("Project export requires JSON-like plain objects and arrays.");
    }
    if (ancestors.has(value)) throw new TypeError("Cannot serialize a circular project.");
    ancestors.add(value);
    if (Array.isArray(value)) {
      append("[");
      for (let i = 0; i < value.length; i++) {
        if (i) append(",");
        const descriptor = Object.getOwnPropertyDescriptor(value, i);
        if (descriptor && !("value" in descriptor)) throw new TypeError("Project export does not support accessors.");
        write(descriptor?.value, true);
      }
      append("]");
    } else {
      append("{");
      let first = true;
      for (const key of Object.keys(value)) {
        const descriptor = Object.getOwnPropertyDescriptor(value, key);
        if (!("value" in descriptor)) throw new TypeError("Project export does not support accessors.");
        const child = descriptor.value;
        if (child === undefined || typeof child === "function" || typeof child === "symbol") continue;
        if (!first) append(",");
        first = false;
        append(JSON.stringify(key)); append(":"); write(child);
      }
      append("}");
    }
    ancestors.delete(value);
  };
  write(project);
  flush();
  return chunks;
}

function projectBlob(project, { chunkSize = 1024 * 1024 } = {}) {
  return new Blob(projectChunks(project, chunkSize), { type: "application/json;charset=utf-8" });
}

function projectObject(project) {
  return JSON.parse(projectChunks(project).join(""));
}

// A scene owns the group membership snapshot used by every renderer and bounds calculation.
const groupMaps = new WeakMap();
const scopes = new WeakMap();

function geneLabelText(gene, settings, scene) {
  if (!settings.show) return "";
  const scope = settings.scope;
  if (scope?.mode === "selected") {
    let sets = scopes.get(scope);
    if (!sets) { sets = Object.fromEntries(["clusters", "loci", "genes"].map((key) => [key, new Set(scope[key])])); scopes.set(scope, sets); }
    if (!sets.clusters.has(gene.clusterUid) && !sets.loci.has(gene.locusUid) && !sets.genes.has(gene.uid)) return "";
  }
  if (settings.name === "group") {
    if (!scene) return "";
    let groups = groupMaps.get(scene);
    if (!groups) {
      groups = new Map();
      for (const group of scene.chrome?.geneLabelGroups || []) for (const uid of group.genes || []) groups.set(uid, group);
      groupMaps.set(scene, groups);
    }
    const group = groups.get(gene.uid);
    return group ? String(group.label || group.name || group.uid) : "";
  }
  const value = gene[settings.name ?? "uid"];
  return value == null ? "" : String(value);
}

const geneLabelBaseline = (position) => ({ top: "bottom", middle: "middle", bottom: "top" }[position] || "alphabetic");

const leafXAnchors = new WeakMap();
const labelClearance = 16;

/** Keep the tree in its base position until a dragged label reaches a leaf. */
function treeLeafX(tree, proposedX, dragging = false) {
  if (!tree || typeof tree !== "object") return proposedX;
  if (!dragging || !leafXAnchors.has(tree)) leafXAnchors.set(tree, proposedX);
  return Math.min(proposedX, leafXAnchors.get(tree));
}

function niceScaleValue(maxDistance) {
  const target = maxDistance / 4;
  const power = 10 ** Math.floor(Math.log10(target));
  const fraction = target / power;
  const multiplier = fraction >= 5 ? 5 : fraction >= 2 ? 2 : 1;
  const value = multiplier * power;
  return { value, label: String(Number(value.toPrecision(2))) };
}

/** Lay out branch x positions using lengths when every edge has one. */
function treeHorizontalLayout(tree, leafX, width, useBranchLengths = true) {
  const { distances, depths, maxDepth, height: maxDistance, completeLengths } = treeMetrics(tree);
  const proportional = useBranchLengths && completeLengths && maxDistance > 0;
  const leftX = leafX - width;
  const xs = new Map();
  for (const node of tree.nodes) {
    const position = proportional
      ? (distances.get(node.uid) / maxDistance) * width
      : (depths.get(node.uid) / Math.max(1, maxDepth)) * width;
    xs.set(node.uid, leftX + position);
  }
  const scale = proportional ? niceScaleValue(maxDistance) : { value: 1, label: "1 branch" };
  return {
    xs,
    maxDepth,
    maxDistance,
    proportional,
    scaleBarLength: proportional ? (scale.value / maxDistance) * width : width / Math.max(1, maxDepth),
    scaleBarLabel: scale.label,
  };
}

/** Place the tree as far right as possible without leaf tips reaching labels. */
function treeLeafAnchorX(tree, labelStarts, width, relative) {
  if (!tree || !labelStarts?.size) return 0;
  let anchor = Infinity;
  for (const node of tree.nodes) {
    if (node.children?.length) continue;
    const labelStart = labelStarts.get(node.cluster);
    if (!Number.isFinite(labelStart)) continue;
    anchor = Math.min(anchor, labelStart - labelClearance + width - relative.get(node.uid));
  }
  return Number.isFinite(anchor) ? anchor : 0;
}

function treeNodeYPositions(tree, scene, leafY = (node, sourceScene) =>
  sourceScene.clusters.get(node.cluster)?.y ?? 0
) {
  if (!tree || !scene) return new Map();
  const nodes = treeMetrics(tree).nodes;
  const positions = new Map();
  const yFor = (uid) => {
    if (positions.has(uid)) return positions.get(uid);
    const node = nodes.get(uid);
    const children = (node.children || []).map(yFor);
    const y = children.length
      ? (Math.min(...children) + Math.max(...children)) / 2
      : leafY(node, scene);
    positions.set(uid, y);
    return y;
  };
  yFor(tree.root);
  return positions;
}

/**
 * Build renderer-neutral tree marks after the adapter has measured labels.
 * scene supplies displayed label positions; targetScene supplies final row
 * positions during a retained-scene animation. Keeping these separate prevents
 * an interpolated scene from applying the tree motion a second time.
 */
function layoutTree({
  tree,
  scene,
  config,
  measureLabel,
  measureText = (text, style) => ({ width: text.length * style.fontSize * 0.6, height: style.fontSize }),
  preview = null,
  previousTree = null,
  previousScene = null,
  targetScene = scene,
  dragging = preview?.type === "cluster-drag",
  trackAnchor = true,
}) {
  if (!tree || !config.tree?.show || !scene?.clusters.size) return null;
  const labelStarts = new Map();
  for (const cluster of scene.clusters.values()) {
    const uid = cluster.source.uid;
    const text = clusterLabelTextForPreview(preview, uid, cluster.info.locusText || "");
    labelStarts.set(uid, cluster.x + cluster.info.x +
      clusterLabelOffsetForPreview(preview, uid) -
      (cluster.info.anchor === "start" ? 0 : measureLabel(cluster, text)));
  }
  const width = Number(config.tree.width) || 100;
  const horizontal = treeHorizontalLayout(tree, width, width, config.tree.useBranchLengths !== false);
  const leafY = (node, sourceScene) =>
    (sourceScene.clusters.get(node.cluster)?.y ?? 0) +
    config.gene.shape.tipHeight + config.gene.shape.bodyHeight / 2 +
    clusterOffsetForPreview(preview, node.cluster);
  const ys = treeNodeYPositions(tree, targetScene, leafY);
  const previousYs = previousTree && previousScene
    ? treeNodeYPositions(previousTree, previousScene, leafY)
    : null;
  const presentation = resolveTreePresentation(tree, config.tree);
  const hidden = new Set(), collapsed = new Map();
  const treeNodes = treeMetrics(tree).nodes;
  const collectLeaves = (uid, leaves) => {
    hidden.add(uid);
    const node = treeNodes.get(uid);
    if (node.children) for (const child of node.children) collectLeaves(child, leaves);
    else leaves.push(uid);
  };
  const visit = (uid) => {
    const node = treeNodes.get(uid);
    if (node.children && (tree.presentation?.subtrees?.[uid]?.collapsed || tree.presentation?.subtrees?.[uid]?.rowsCollapsed)) {
      const leaves = [];
      for (const child of node.children) collectLeaves(child, leaves);
      collapsed.set(uid, leaves);
    } else for (const child of node.children || []) visit(child);
  };
  visit(tree.root);
  const branch = presentation.base;
  const annotations = [...presentation.annotations].filter(([uid]) => !hidden.has(uid)).map(([uid, style]) => {
    const font = { ...style, fontFamily: config.plot.fontFamily };
    return { uid, ...font, ...measureText(style.text, font), x: horizontal.xs.get(uid) + 6, y: ys.get(uid) + 6 };
  });
  const leafTips = new Map(horizontal.xs);
  for (const leaves of collapsed.values()) {
    const edge = Math.max(...leaves.map((uid) => horizontal.xs.get(uid)));
    for (const uid of leaves) leafTips.set(uid, edge);
  }
  let proposedX = treeLeafAnchorX(tree, labelStarts, width, leafTips);
  const labelLayout = clusterLabelLayout(config);
  const rows = [...scene.clusters.values()].map((cluster) => {
    const y = cluster.y + clusterOffsetForPreview(preview, cluster.source.uid);
    return { top: y + labelLayout.top, bottom: y + labelLayout.bottom, start: labelStarts.get(cluster.source.uid) };
  }).sort((a, b) => a.top - b.top);
  // Keep collapsed markers within the available row spacing, even in dense plots.
  let rowGap = Infinity;
  for (let i = 1; i < rows.length; i++) {
    const gap = rows[i].top - rows[i - 1].top;
    if (gap > 0) rowGap = Math.min(rowGap, gap);
  }
  for (const label of annotations) {
    let low = 0, high = rows.length;
    while (low < high) {
      const middle = (low + high) >>> 1;
      if (rows[middle].bottom < label.y) low = middle + 1;
      else high = middle;
    }
    for (let index = low; index < rows.length; index++) {
      const row = rows[index];
      if (row.top > label.y + label.height) break;
      if (row.bottom >= label.y) proposedX = Math.min(proposedX, row.start - labelClearance + width - label.x - label.width);
    }
  }
  const leafX = trackAnchor ? treeLeafX(tree, proposedX, dragging) : proposedX;
  const xs = new Map([...horizontal.xs].map(([uid, x]) => [uid, x + leafX - width]));
  for (const label of annotations) label.x += leafX - width;
  const guide = {
    colour: config.tree.leafGuide?.colour || "#999",
    width: Number(config.tree.leafGuide?.width) || 1,
    dash: String(config.tree.leafGuide?.dash || "4 3").split(/[\s,]+/).map(Number).filter(Number.isFinite),
  };
  const support = {
    fontSize: Number(config.tree.support?.fontSize) || 9,
    fontFamily: config.plot.fontFamily,
    colour: branch.colour,
  };
  const rootX = xs.get(tree.root);
  const branches = [];
  if (config.tree.rootStem?.show) branches.push({ uid: "root-stem", nodeUid: tree.root, x1: rootX - 28, x2: rootX, style: branch });
  const stems = [];
  const nodes = [];
  const guides = [];
  const supports = [];
  const triangles = [];
  for (const node of tree.nodes) {
    if (hidden.has(node.uid)) continue;
    const x = xs.get(node.uid);
    if (node.children?.length) {
      if (config.tree.node?.show !== false) nodes.push({ uid: node.uid, x, radius: 4, hitRadius: 10, rowCollapsed: Boolean(tree.presentation?.subtrees?.[node.uid]?.rowsCollapsed) });
      const leaves = collapsed.get(node.uid);
      if (leaves) {
        const rowCollapsed = Boolean(tree.presentation?.subtrees?.[node.uid]?.rowsCollapsed);
        const x2 = Math.max(rowCollapsed ? x + 8 : x, ...leaves.map((uid) => xs.get(uid)));
        const representative = scene.clusters.get(treeNodes.get(leaves[0])?.cluster);
        const count = representative?.source?.[collapsedRowCount] ?? leaves.length;
        triangles.push({ uid: node.uid, x, x2, leaves, rowCollapsed,
          halfHeight: rowCollapsed ? Math.max(0, Math.min(10, rowGap / 2 - 1, 5 + 2 * Math.log2(Math.max(2, count) / 2))) : 0,
          style: presentation.stems.get(node.uid) });
        if (config.tree.leafGuide?.show) for (const uid of leaves) {
          const end = labelStarts.get(treeNodes.get(uid).cluster) - labelClearance;
          if (end - x2 > 1e-9) guides.push({ uid, nodeUid: uid, x1: x2, x2: end });
        }
      } else {
        // Square stem caps close corners without extending leaf tips.
        if (node.children.length > 1) stems.push({ uid: node.uid, x1: x, x2: x, children: node.children, style: presentation.stems.get(node.uid), lineCap: "square" });
        for (const child of node.children) {
          branches.push({ uid: `${node.uid}:${child}`, nodeUid: child, x1: x, x2: xs.get(child), style: presentation.branches.get(child) });
        }
      }
    } else if (config.tree.leafGuide?.show && Number.isFinite(labelStarts.get(node.cluster))) {
      const end = labelStarts.get(node.cluster) - labelClearance;
      if (end - x > 1e-9) guides.push({ uid: node.uid, nodeUid: node.uid, x1: x, x2: end });
    }
    if (node.children && node.uid !== tree.root && config.tree.support?.show && node.support) {
      const text = Number(node.support.value).toFixed(config.tree.support.precision ?? 1);
      supports.push({
        uid: node.uid,
        x: x - 4,
        text, ...measureText(text, support),
      });
    }
  }
  let scaleBar = null;
  if (config.tree.scaleBar?.show !== false) {
    const style = scene.chrome?.scaleBar || config.scaleBar || {};
    const height = Number(style.height) || 12;
    const length = horizontal.scaleBarLength;
    const y = scene.chrome?.scaleBar?.position?.y ??
      Math.max(...[...scene.clusters.values()].map((cluster) => cluster.y)) +
        config.gene.shape.tipHeight * 2 + config.gene.shape.bodyHeight + 20;
    scaleBar = {
      colour: style.colour || "black",
      strokeWidth: Number(style.strokeWidth ?? style.stroke) || 1,
      fontSize: Number(style.fontSize) || 10,
      fontFamily: style.fontFamily || config.plot.fontFamily,
      lines: [
        { x1: rootX, y1: y + height / 2, x2: rootX + length, y2: y + height / 2 },
        { x1: rootX, y1: y, x2: rootX, y2: y + height },
        { x1: rootX + length, y1: y, x2: rootX + length, y2: y + height },
      ],
      label: { x: rootX + length / 2, y: y + height + 5, text: config.tree.scaleBar?.label || horizontal.scaleBarLabel },
    };
    Object.assign(scaleBar.label, measureText(scaleBar.label.text, { ...scaleBar, fontSize: scaleBar.fontSize }));
  }
  const cutLeafYs = tree.nodes.filter((node) => !node.children).map((node) => ys.get(node.uid));
  const cutTop = Math.min(...cutLeafYs), cutBottom = Math.max(...cutLeafYs);
  const cutMark = (threshold, colour, kind, clamp = false) => {
    if (!horizontal.proportional || (!clamp && threshold > horizontal.maxDistance) || horizontal.maxDistance <= 0) return null;
    const x = rootX + width * (1 - Math.min(threshold, horizontal.maxDistance) / horizontal.maxDistance);
    const mark = { kind, height: threshold, x1: x, x2: x, y1: cutTop === cutBottom ? cutTop - 10 : cutTop, y2: cutTop === cutBottom ? cutBottom + 10 : cutBottom, colour, width: 1,
      label: { x, y: cutTop - 8, text: String(Number(threshold.toPrecision(6))), fontSize: support.fontSize, fontFamily: support.fontFamily } };
    Object.assign(mark.label, measureText(mark.label.text, { ...support, fontFamily: mark.label.fontFamily }));
    return mark;
  };
  const cutLine = presentation.metric && presentation.policy.showCutLine ? cutMark(presentation.threshold, branch.colour, "colour") : null;
  const collapseCut = tree.presentation?.collapseCut;
  const collapseLine = collapseCut?.height !== undefined && collapseCut.showLine !== false ? cutMark(collapseCut.height, "#2876bd", "collapse") : null;
  return positionTreeLayout({
    background: config.figureStyle?.background || "white", foreground: config.figureStyle?.foreground || "black",
    cutLine, collapseLine, collapseLineForHeight: (height, clamp = false) => cutMark(height, "#2876bd", "collapse", clamp),
    annotations, branch, guide, support, branches, stems, nodes, guides, supports, triangles, scaleBar,
    rootX,
    ys, previousYs,
  }, ys);
}

function positionTreeLayout(layout, ys) {
  const line = (mark) => ({ ...mark, y1: ys.get(mark.nodeUid), y2: ys.get(mark.nodeUid) });
  const frame = {
    ...layout,
    branches: layout.branches.map(line),
    stems: layout.stems.map((stem) => ({
      ...stem,
      y1: Math.min(...stem.children.map((uid) => ys.get(uid))),
      y2: Math.max(...stem.children.map((uid) => ys.get(uid))),
    })),
    nodes: layout.nodes.map((node) => ({ ...node, y: ys.get(node.uid) })),
    triangles: layout.triangles.map((triangle) => ({ ...triangle, y: ys.get(triangle.uid),
      y1: Math.min(...triangle.leaves.map((uid) => ys.get(uid))) - (triangle.halfHeight || 0),
      y2: Math.max(...triangle.leaves.map((uid) => ys.get(uid))) + (triangle.halfHeight || 0) })),
    guides: layout.guides.map(line),
    supports: layout.supports.map((label) => ({ ...label, y: ys.get(label.uid) - 4 })),
    annotations: layout.annotations.map((label) => ({ ...label, y: ys.get(label.uid) + 6 })),
  };
  Object.defineProperty(frame, "collapseLineForHeight", { value: layout.collapseLineForHeight, enumerable: false });
  const points = [];
  const includeLine = (mark, width = mark.style?.width || 1) => {
    const half = width / 2;
    const extendX = mark.x1 === mark.x2 || mark.lineCap === "square" ? half : 0;
    const extendY = mark.y1 === mark.y2 || mark.lineCap === "square" ? half : 0;
    points.push([Math.min(mark.x1, mark.x2) - extendX, Math.min(mark.y1, mark.y2) - extendY],
      [Math.max(mark.x1, mark.x2) + extendX, Math.max(mark.y1, mark.y2) + extendY]);
  };
  for (const mark of [...frame.branches, ...frame.stems]) includeLine(mark);
  for (const mark of frame.guides) includeLine(mark, frame.guide.width);
  for (const triangle of frame.triangles) {
    const half = triangle.style.width / 2;
    points.push([triangle.x - half, Math.min(triangle.y, triangle.y1) - half],
      [triangle.x2 + half, Math.max(triangle.y, triangle.y2) + half]);
  }
  for (const node of frame.nodes) {
    const radius = node.radius + frame.branch.width / 2;
    points.push([node.x - radius, node.y - radius], [node.x + radius, node.y + radius]);
  }
  for (const label of frame.annotations) points.push([label.x - (label.overhang || 0), label.y], [label.x + label.width, label.y + label.height]);
  for (const label of frame.supports) points.push([label.x - label.width, label.y - label.height], [label.x + (label.overhang || 0), label.y]);
  for (const cut of [frame.cutLine, frame.collapseLine].filter(Boolean)) {
    includeLine(cut, cut.width);
    const label = cut.label;
    points.push([label.x - label.width / 2, label.y - label.height], [label.x + label.width / 2, label.y]);
  }
  if (frame.scaleBar) {
    for (const mark of frame.scaleBar.lines) includeLine(mark, frame.scaleBar.strokeWidth);
    const label = frame.scaleBar.label;
    points.push([label.x - label.width / 2, label.y], [label.x + label.width / 2, label.y + label.height]);
  }
  frame.bounds = {
    minX: Math.min(...points.map(([x]) => x)), maxX: Math.max(...points.map(([x]) => x)),
    minY: Math.min(...points.map(([, y]) => y)), maxY: Math.max(...points.map(([, y]) => y)),
  };
  return frame;
}

/** Interpolate node identities, then rebuild stems so swapped branches fold. */
function interpolateTreeLayout(layout, progress = 1) {
  if (!layout?.previousYs || progress >= 1) return layout;
  const ys = new Map();
  for (const [uid, target] of layout.ys) {
    const from = layout.previousYs.get(uid) ?? target;
    ys.set(uid, from + (target - from) * progress);
  }
  return positionTreeLayout(layout, ys);
}

function hitTestTreeNode(layout, point) {
  for (const node of layout?.nodes || []) {
    if (Math.hypot(point.x - node.x, point.y - node.y) <= node.hitRadius) {
      return { action: "tree-node", nodeUid: node.uid };
    }
  }
  for (const triangle of layout?.triangles || []) {
    const ratio = (point.x - triangle.x) / (triangle.x2 - triangle.x);
    if (ratio >= 0 && ratio <= 1 &&
        point.y >= triangle.y + ratio * (triangle.y1 - triangle.y) &&
        point.y <= triangle.y + ratio * (triangle.y2 - triangle.y)) {
      return { action: "tree-node", nodeUid: triangle.uid };
    }
  }
  return null;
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

function getGeneLabelLayout(gene, { scaleX, shape, label }) {
  const start = scaleX(gene.start), end = scaleX(gene.end);
  const x = start + (end - start) * label.start;
  let y;

  if (label.position === "middle") {
    y = shape.tipHeight + shape.bodyHeight / 2;
  } else if (label.position === "bottom") {
    y = 2 * shape.tipHeight + shape.bodyHeight + label.spacing;
  } else {
    y = -label.spacing;
  }

  return {
    x,
    y,
    rotation: ["start", "middle"].includes(label.anchor)
      ? -label.rotation
      : label.rotation,
  };
}

const DEFAULT_CELL_WIDTH = 100;
const DEFAULT_CELL_HEIGHT = 50;

function cellKey(x, y) {
  return `${x},${y}`;
}

function validBounds(bounds) {
  return (
    bounds &&
    Number.isFinite(bounds.minX) &&
    Number.isFinite(bounds.maxX) &&
    Number.isFinite(bounds.minY) &&
    Number.isFinite(bounds.maxY)
  );
}

function intersects(one, two) {
  return (
    one.minX <= two.maxX &&
    one.maxX >= two.minX &&
    one.minY <= two.maxY &&
    one.maxY >= two.minY
  );
}

function cellsForBounds(bounds, { cellWidth, cellHeight }) {
  if (!validBounds(bounds)) return [];
  const cells = [];
  const minColumn = Math.floor(bounds.minX / cellWidth);
  const maxColumn = Math.floor(bounds.maxX / cellWidth);
  const minRow = Math.floor(bounds.minY / cellHeight);
  const maxRow = Math.floor(bounds.maxY / cellHeight);
  for (let column = minColumn; column <= maxColumn; column += 1) {
    for (let row = minRow; row <= maxRow; row += 1) cells.push(cellKey(column, row));
  }
  return cells;
}

/**
 * Index world-space rectangular extents in a uniform grid. The index stores
 * IDs only; callers retain ownership of the scene records and draw order.
 */
function createSpatialIndex(
  records,
  { cellWidth = DEFAULT_CELL_WIDTH, cellHeight = DEFAULT_CELL_HEIGHT, sparseOrder = false } = {}
) {
  const cells = new Map();
  const boundsById = new Map();
  const orderById = new Map();
  let order = 0;
  for (const [id, bounds, explicitOrder] of records) {
    // Retain painter order even for currently invisible records. A scene
    // patch may reveal their bounds later (e.g. a newly adjacent link).
    if (!sparseOrder || validBounds(bounds)) orderById.set(id, explicitOrder ?? order);
    order += 1;
    if (!validBounds(bounds)) continue;
    boundsById.set(id, bounds);
    for (const key of cellsForBounds(bounds, { cellWidth, cellHeight })) {
      if (!cells.has(key)) cells.set(key, new Set());
      cells.get(key).add(id);
    }
  }
  return { cells, boundsById, orderById, cellWidth, cellHeight, sparseOrder };
}

/**
 * Return a copy of an index with a small set of existing records moved or
 * removed. Scene patches use this to retain spatial lookup for untouched
 * records instead of rebuilding an index for the entire chart.
 */
function patchSpatialIndex(index, entries) {
  if (!index || !entries?.length) return index;
  const cells = new Map(index.cells);
  const boundsById = new Map(index.boundsById);
  const orderById = index.sparseOrder ? new Map(index.orderById) : index.orderById;
  const changedCells = new Set();
  const mutableCell = (key) => {
    if (!changedCells.has(key) || !cells.has(key)) {
      cells.set(key, new Set(cells.get(key)));
      changedCells.add(key);
    }
    return cells.get(key);
  };

  for (const [id, bounds, order] of entries) {
    const oldBounds = boundsById.get(id);
    for (const key of cellsForBounds(oldBounds, index)) {
      const cell = mutableCell(key);
      cell.delete(id);
      if (cell.size === 0) cells.delete(key);
    }
    if (!validBounds(bounds)) {
      boundsById.delete(id);
      if (index.sparseOrder) orderById.delete(id);
      continue;
    }
    if (index.sparseOrder) {
      if (!validPainterOrder(order)) throw new TypeError("Sparse spatial index entries require painter order.");
      orderById.set(id, order);
    }
    boundsById.set(id, bounds);
    for (const key of cellsForBounds(bounds, index)) {
      const cell = mutableCell(key);
      cell.add(id);
    }
  }
  return { ...index, cells, boundsById, orderById };
}

/** Return candidate IDs whose exact bounds intersect a world-space viewport. */
function queryViewport(index, viewport) {
  if (!validBounds(viewport)) return new Set();
  const matches = new Set();
  const minColumn = Math.floor(viewport.minX / index.cellWidth);
  const maxColumn = Math.floor(viewport.maxX / index.cellWidth);
  const minRow = Math.floor(viewport.minY / index.cellHeight);
  const maxRow = Math.floor(viewport.maxY / index.cellHeight);
  // At overview scales, checking each record is cheaper than visiting empty grid cells.
  if ((maxColumn - minColumn + 1) * (maxRow - minRow + 1) > index.boundsById.size) {
    for (const [id, bounds] of index.boundsById) if (intersects(bounds, viewport)) matches.add(id);
    return matches;
  }
  for (let column = minColumn; column <= maxColumn; column += 1) {
    for (let row = minRow; row <= maxRow; row += 1) {
      for (const id of index.cells.get(cellKey(column, row)) || []) {
        if (intersects(index.boundsById.get(id), viewport)) matches.add(id);
      }
    }
  }
  return matches;
}

// Indexes are replaced on scene changes. Keep the last two viewports per
// index so the WebGPU surface and its Canvas overlay can share recent work.
const viewportCache = new WeakMap();

/** Return read-only viewport candidates in painter order. */
function queryViewportOrdered(index, viewport) {
  if (!validBounds(viewport)) return [];
  const cached = viewportCache.get(index) || [];
  const match = cached.find(({ bounds }) => bounds.minX === viewport.minX && bounds.maxX === viewport.maxX &&
    bounds.minY === viewport.minY && bounds.maxY === viewport.maxY);
  if (match) {
    if (cached[0] !== match) { cached.pop(); cached.unshift(match); }
    return match.ids;
  }
  const columns = Math.floor(viewport.maxX / index.cellWidth) - Math.floor(viewport.minX / index.cellWidth) + 1;
  const rows = Math.floor(viewport.maxY / index.cellHeight) - Math.floor(viewport.minY / index.cellHeight) + 1;
  // Broad views cover many grid cells and most records. Scan the cached
  // painter order once instead of deduplicating and sorting the matches.
  const ids = columns * rows > index.boundsById.size / 3
    ? allIndexedIds(index).filter((id) => intersects(index.boundsById.get(id), viewport))
    : [...queryViewport(index, viewport)].sort(
        (left, right) => comparePainterOrder(index.orderById.get(left), index.orderById.get(right))
      );
  cached.unshift({ bounds: { ...viewport }, ids });
  if (cached.length > 2) cached.pop();
  viewportCache.set(index, cached);
  return ids;
}

// Scene indexes are replaced, not mutated, when geometry changes. Cache the
// complete drawable set so an overview or full-scene paint need not enumerate
// every retained link on each frame.
const orderedIdsCache = new WeakMap();
function allIndexedIds(index) {
  let ids = orderedIdsCache.get(index);
  if (!ids) {
    ids = [...index.boundsById.keys()].sort((a, b) => comparePainterOrder(index.orderById.get(a), index.orderById.get(b)));
    orderedIdsCache.set(index, ids);
  }
  return ids;
}

function pointCandidates(index, point) {
  return [...queryViewport(index, {
    minX: point.x,
    maxX: point.x,
    minY: point.y,
    maxY: point.y,
  })].filter((id) => {
    const bounds = index.boundsById.get(id);
    return (
      point.x >= bounds.minX &&
      point.x <= bounds.maxX &&
      point.y >= bounds.minY &&
      point.y <= bounds.maxY
    );
  });
}

/** Return point candidates in the order they were added to the index. */
function queryPointOrdered(index, point) {
  return pointCandidates(index, point).sort(
    (left, right) => comparePainterOrder(index.orderById.get(left), index.orderById.get(right))
  );
}

/** Figure content excludes the hover region and trim handles. */
function locusContentBounds(locus, { shape, trimIndicatorStyle = {}, scaleGenes = true, featureSize = 1, domainSettings = null }, geometry = locus) {
  const { x = 0, y = 0 } = geometry.offsets || {};
  const { fontSize } = resolveTrimIndicatorStyle(trimIndicatorStyle);
  const bounds = {
    minX: geometry.worldStart ?? locus.worldStart + x,
    maxX: geometry.worldEnd ?? locus.worldEnd + x,
    minY: locus.y + y,
    maxY: Math.max(
      locus.y + y + shape.tipHeight * 2 + shape.bodyHeight,
      ...(geometry.trimIndicators || locus.trimIndicators || [])
        .map((indicator) => locus.y + y + indicator.y + fontSize + 1)
    ),
  };
  if (domainSettings?.show !== false && domainSettings?.style === "overlay" && locus.genes?.some((gene) => gene.visible && gene.source.domains?.some((domain) => domainVisible(domain, domainSettings)))) {
    const centre = locus.y + y + shape.tipHeight + shape.bodyHeight / 2;
    const half = (shape.bodyHeight + 2 * shape.tipHeight) * (domainSettings.height ?? 1) / 2 + (domainSettings.borderWidth || 0) / 2;
    bounds.minY = Math.min(bounds.minY, centre - half); bounds.maxY = Math.max(bounds.maxY, centre + half);
  }
  const features = scaleGenes ? sbolFeatureBounds(sbolFeatureGlyphs(locus, { shape, size: featureSize })) : null;
  if (features) {
    bounds.minX = Math.min(bounds.minX, features.minX + x); bounds.maxX = Math.max(bounds.maxX, features.maxX + x);
    bounds.minY = Math.min(bounds.minY, features.minY + y); bounds.maxY = Math.max(bounds.maxY, features.maxY + y);
  }
  return bounds;
}

function xDistance(scaleX, start, end) {
  return scaleX(end) - scaleX(start);
}

function getLocusScaleValues(clusters, { scaleX, locusOffset, spacing, locusState }) {
  const domain = [], range = [];
  for (const cluster of clusters) {
    let value = 1, start, end;
    for (const [index, locus] of cluster.loci.entries()) {
      if (index > 0) value = range[range.length - 1] + end - start + spacing;
      const offset = locusOffset(locus.uid) || 0;
      const state = locusState ? locusState(locus) : locus;
      start = scaleX(state.start ?? locus.start);
      end = scaleX(state.end ?? locus.end);
      domain.push(locus.uid);
      range.push(value - start + offset);
    }
  }
  return { domain, range };
}

function worldPolygon(points, x, y) {
  return points.map((point, index) => point + (index % 2 === 0 ? x : y));
}

function boundsFromPoints(points) {
  let minX = Infinity;
  let maxX = -Infinity;
  let minY = Infinity;
  let maxY = -Infinity;
  for (let index = 0; index < points.length; index += 2) {
    minX = Math.min(minX, points[index]);
    maxX = Math.max(maxX, points[index]);
    minY = Math.min(minY, points[index + 1]);
    maxY = Math.max(maxY, points[index + 1]);
  }
  return { minX, maxX, minY, maxY };
}

function boundsFromLinkAnchors(anchors) {
  if (!anchors) return null;
  const [ax1, ax2, ay, bx1, bx2, by] = anchors;
  return {
    minX: Math.min(ax1, ax2, bx1, bx2),
    maxX: Math.max(ax1, ax2, bx1, bx2),
    minY: Math.min(ay, by),
    maxY: Math.max(ay, by),
  };
}

function boundsFromRegions(regions) {
  if (!regions.length) return null;
  return {
    minX: Math.min(...regions.map((region) => region.x)),
    maxX: Math.max(...regions.map((region) => region.x + region.width)),
    minY: Math.min(...regions.map((region) => region.y)),
    maxY: Math.max(...regions.map((region) => region.y + region.height)),
  };
}

function formatKilobases(basePairs) {
  return `${+(basePairs / 1000).toFixed(1)}kb`;
}

function legendPositionForBounds(bounds, legend) {
  if (legend.placement === "bottom") {
    return {
      // Lower chrome shares the fixed chart baseline. Unlike a right-side
      // legend it must not slide horizontally when a locus is dragged.
      x: 0,
      y: bounds.maxY + legend.bottomOffset + legend.marginTop,
    };
  }
  return { x: bounds.maxX + legend.marginLeft, y: 0 };
}

function extendBounds(bounds, minX, maxX, minY, maxY) {
  return includeBounds(bounds, { minX, maxX, minY, maxY });
}

/** Measure rendered chrome content, preserving column spacing between entries. */
function figureBoundsForChrome(bounds, chrome, measureText = null) {
  if (!bounds || !chrome) return bounds;
  let figureBounds = { ...bounds };
  const { legend, scaleBar, colourBar } = chrome;
  if (legend?.visible && legend.items.length) {
    const content = legendContentBounds(legend, measureText);
    figureBounds = extendBounds(figureBounds,
      legend.position.x + content.minX, legend.position.x + content.maxX,
      legend.position.y + content.minY, legend.position.y + content.maxY);
  }
  if (scaleBar?.visible) {
    figureBounds = extendBounds(
      figureBounds,
      scaleBar.position.x,
      scaleBar.position.x + scaleBar.length,
      scaleBar.position.y,
      scaleBar.position.y + scaleBar.height + scaleBar.fontSize + 5
    );
  }
  if (colourBar?.visible) {
    figureBounds = extendBounds(
      figureBounds,
      colourBar.position.x,
      colourBar.position.x + colourBar.width,
      colourBar.position.y,
      colourBar.position.y + colourBar.height + colourBar.fontSize + 5
    );
  }
  return figureBounds;
}

function buildChrome(bounds, genes, chrome, measureText = null) {
  if (!bounds || !chrome) return null;

  const visibleGroupIds = new Set(), domains = new Map();
  for (const gene of genes.values()) {
    if (!gene.visible) continue;
    if (chrome.legend.showDomains && chrome.legend.domains?.show !== false) for (const domain of gene.source.domains || []) {
      if (!domainVisible(domain, chrome.legend.domainSettings)) continue;
      const colour = domainColour(domain, chrome.legend.domainColours), id = domain.accession || domain.name || "Domain";
      const key = JSON.stringify([id, colour, domainSource(domain)]);
      if (!domains.has(key)) domains.set(key, { ...domain, colour, key });
    }
    const groupUid = chrome.legend.groupForGene(gene.source.uid);
    if (groupUid !== null) visibleGroupIds.add(groupUid);
  }

  const groups = chrome.legend.groups.filter(
    (group) => chrome.legend.groupSettings?.show !== false && !group.hidden && visibleGroupIds.has(group.uid)
  );
  const scaleBarLength = chrome.scaleBar.coordinateFor(chrome.scaleBar.basePair);
  const scaleBar = {
    textColour: chrome.scaleBar.textColour,
    visible: chrome.scaleBar.show,
    position: {
      x: chrome.scaleBar.x,
      y: bounds.maxY + chrome.scaleBar.marginTop,
    },
    length: scaleBarLength,
    basePair: chrome.scaleBar.basePair,
    height: chrome.scaleBar.height,
    middle: chrome.scaleBar.height / 2,
    label: formatKilobases(chrome.scaleBar.basePair),
    colour: chrome.scaleBar.colour,
    strokeWidth: chrome.scaleBar.strokeWidth,
    fontSize: chrome.scaleBar.fontSize,
    fontFamily: chrome.scaleBar.fontFamily,
  };

  const identityDomain = chrome.colourBar.domain || [0, 1];
  const colourBar = {
    textColour: chrome.colourBar.textColour,
    visible: chrome.colourBar.show && !chrome.link.groupColour && chrome.link.show,
    position: {
      x: chrome.colourBar.x,
      y: bounds.maxY + chrome.colourBar.marginTop,
    },
    width: chrome.colourBar.width,
    height: chrome.colourBar.height,
    fontSize: chrome.colourBar.fontSize,
    fontFamily: chrome.colourBar.fontFamily,
    startColour: chrome.colourBar.scoreColour(identityDomain[0]),
    endColour: chrome.colourBar.scoreColour(identityDomain[1]),
    label: "Identity (%)",
    startLabel: `${Math.round(identityDomain[0] * 100)}`,
    endLabel: `${Math.round(identityDomain[1] * 100)}`,
  };

  // Bottom legends share the lower chart edge with the scale and colour bars.
  // Stack them rather than letting the first legend entry cover those bars.
  const bottomOffset = Math.max(
    scaleBar.visible
      ? scaleBar.position.y - bounds.maxY + scaleBar.height + scaleBar.fontSize + 8
      : 0,
    colourBar.visible
      ? colourBar.position.y - bounds.maxY + colourBar.height + colourBar.fontSize + 8
      : 0
  );
  const columns = Math.min(
    Math.max(groups.length, domains.size, 1),
    Math.max(1, Math.floor(Number(chrome.legend.columns) || 1))
  );
  const columnWidth = Number(chrome.legend.columnWidth) || 160;
  const rows = Math.ceil(Math.max(groups.length, domains.size ? 1 : 0) / columns);
  const fontSize = Number(chrome.legend.fontSize) || 14;
  const subtitleFontSize = Number(chrome.legend.subtitleFontSize) || Math.max(10, Math.round(fontSize * 0.72));
  const hasSubtitles = groups.some((group) => Boolean(group.subtitle));
  const entryHeight = hasSubtitles
    ? Math.max(Number(chrome.legend.entryHeight) || 18, fontSize + subtitleFontSize + 4)
    : Number(chrome.legend.entryHeight) || 18;
  const totalHeight = entryHeight * rows;
  const step = rows > 1 ? totalHeight / (rows - 0.5) : totalHeight;
  const baseRadius = step / 4, radius = baseRadius * (chrome.legend.symbolScale ?? 1);
  const borderWidth = chrome.legend.symbolBorderWidth ?? 0, borderPadding = borderWidth / 2;
  const symbolY = hasSubtitles ? entryHeight / 2 : baseRadius;
  const halfWidth = chrome.legend.symbol === "arrow" ? radius * 1.5 : radius;
  const symbolBounds = { minX: -halfWidth - borderPadding, maxX: halfWidth + borderPadding,
    minY: symbolY - radius - borderPadding, maxY: symbolY + radius + borderPadding };
  const symbol = chrome.legend.symbol === "square" ? { type: "polygon", bounds: symbolBounds,
    points: [-radius, symbolY - radius, radius, symbolY - radius, radius, symbolY + radius, -radius, symbolY + radius] }
    : chrome.legend.symbol === "arrow" ? { type: "polygon", bounds: symbolBounds,
      points: getGenePolygonCoordinates({ start: -halfWidth, end: halfWidth, strand: 1 }, {
        scaleX: (value) => value, shape: { bodyHeight: radius, tipHeight: radius / 2, tipLength: radius },
      }).map((value, i) => i % 2 ? value + symbolY - radius : value) }
    : { type: "circle", x: 0, y: symbolY, radius, bounds: symbolBounds };
  symbol.strokeWidth = borderWidth; symbol.stroke = chrome.legend.symbolBorderColour;
  const placement = chrome.legend.placement === "bottom" ? "bottom" : "right";
  const legend = {
    symbol,
    textColour: chrome.legend.textColour, subtitleColour: chrome.legend.subtitleColour,
    visible: chrome.legend.show,
    placement,
    columns,
    columnWidth,
    marginLeft: chrome.legend.marginLeft,
    marginTop: chrome.legend.marginTop,
    bottomOffset,
    position: legendPositionForBounds(bounds, {
      ...chrome.legend,
      placement,
      bottomOffset,
    }),
    entryHeight,
    fontSize,
    subtitleFontSize,
    hasSubtitles,
    fontFamily: chrome.legend.fontFamily,
    headings: [],
    items: groups.map((group, index) => {
      const column = Math.floor(index / rows);
      const row = index % rows;
      return {
      uid: group.uid,
      source: group,
      label: group.label,
      colour: chrome.legend.colourForGroup(group.uid),
      x: column * columnWidth,
      y: row * step,
      textX: halfWidth + borderPadding + 6,
      textY: hasSubtitles ? entryHeight / 2 - subtitleFontSize * 0.42 : baseRadius + 1,
      ...(group.subtitle ? { subtitle: group.subtitle, subtitleY: entryHeight / 2 + fontSize * 0.48 } : {}),
      };
    }),
  };

  if (domains.size) {
    // Size each section's columns independently to its longest label, keeping
    // the configured width as the minimum rather than letting text overlap.
    const spaceSection = (items, sectionRows, sectionWidth, indent, slotWidth) => {
      const columnFor = (item, index) => item.column ?? Math.floor(index / sectionRows);
      const count = items.reduce((max, item, index) => Math.max(max, columnFor(item, index) + 1), 0);
      const widths = Array(count).fill(sectionWidth);
      for (let index = 0; index < items.length; index++) {
        const item = items[index], column = columnFor(item, index);
        const labelWidth = textDimensions(item.label, { fontSize: item.fontSize || fontSize, fontFamily: chrome.legend.fontFamily }, measureText).width;
        const subtitleWidth = textDimensions(item.subtitle, { fontSize: subtitleFontSize, fontFamily: chrome.legend.fontFamily }, measureText).width;
        widths[column] = Math.max(widths[column], slotWidth + 6 + Math.max(labelWidth, subtitleWidth) + 16);
      }
      const positions = widths.map((_, index) => widths.slice(0, index).reduce((sum, width) => sum + width, 0));
      items.forEach((item, index) => { item.x = positions[columnFor(item, index)] + indent; item.textX = slotWidth + 6 - indent; });
    };
    const headingHeight = Math.max(20, fontSize * 1.5);
    let offset = 0;
    if (groups.length) {
      legend.headings.push({ label: "Groups", x: 0, y: fontSize / 2 });
      for (const item of legend.items) item.y += headingHeight;
      offset = headingHeight + rows * step + 8;
    }
    legend.headings.push({ label: "Domains", x: 0, y: offset + fontSize / 2 });
    offset += headingHeight;
    const settings = chrome.legend.domains || {};
    const domainColumns = Math.min(domains.size, Math.max(1, Math.floor(settings.columns || columns)));
    const domainRows = Math.ceil(domains.size / domainColumns);
    // Fill columns top-to-bottom, distributing the remainder across the first
    // columns so every requested column is used when enough entries exist.
    const perColumn = Math.floor(domains.size / domainColumns), extra = domains.size % domainColumns;
    const domainCell = (index) => {
      const longCount = (perColumn + 1) * extra;
      if (index < longCount) return { column: Math.floor(index / (perColumn + 1)), row: index % (perColumn + 1) };
      const rest = index - longCount;
      return { column: extra + Math.floor(rest / perColumn), row: rest % perColumn };
    };
    const domainHeight = settings.entryHeight || entryHeight;
    const domainStep = domainRows > 1 ? domainHeight * domainRows / (domainRows - 0.5) : domainHeight;
    const domainBaseRadius = domainStep / 4, domainRadius = domainBaseRadius * (settings.symbolScale ?? 1);
    const domainBorder = settings.symbolBorderWidth ?? borderWidth, pad = domainBorder / 2;
    const domainHalfWidth = ["arrow", "rectangle"].includes(settings.symbol) ? domainRadius * 1.5 : domainRadius;
    const domainBounds = { minX: -domainHalfWidth - pad, maxX: domainHalfWidth + pad, minY: domainBaseRadius - domainRadius - pad, maxY: domainBaseRadius + domainRadius + pad };
    const domainSymbol = ["square", "rectangle"].includes(settings.symbol) ? { type: "polygon", bounds: domainBounds,
      points: [-domainHalfWidth, domainBaseRadius - domainRadius, domainHalfWidth, domainBaseRadius - domainRadius, domainHalfWidth, domainBaseRadius + domainRadius, -domainHalfWidth, domainBaseRadius + domainRadius] }
      : settings.symbol === "arrow" ? { type: "polygon", bounds: domainBounds,
        points: getGenePolygonCoordinates({ start: -domainHalfWidth, end: domainHalfWidth, strand: 1 }, {
          scaleX: (value) => value, shape: { bodyHeight: domainRadius, tipHeight: domainRadius / 2, tipLength: domainRadius },
        }).map((value, i) => i % 2 ? value + domainBaseRadius - domainRadius : value) }
      : { type: "circle", x: 0, y: domainBaseRadius, radius: domainRadius, bounds: domainBounds };
    domainSymbol.strokeWidth = domainBorder; domainSymbol.stroke = settings.symbolBorderColour;
    const domainItems = [...domains.values()].map((domain, index) => {
      const { column, row } = domainCell(index);
      return ({
      uid: `domain:${domain.key}`, kind: "domain", source: domain,
      label: `${domain.name && domain.accession && domain.name !== domain.accession ? `${domain.name} (${domain.accession})` : domain.name || domain.accession || "Domain"}${settings.showSource !== false && domain.source ? ` · ${domain.source}` : ""}`,
      colour: domain.colour, column, x: column * (settings.columnWidth || columnWidth),
      y: offset + row * domainStep, textX: domainHalfWidth + pad + 6,
      textY: domainBaseRadius + 1, fontSize: settings.fontSize || fontSize, symbol: domainSymbol,
    }); });
    // Anchor both sections at the left edge of their symbols and give their
    // labels a common start, regardless of symbol shape or scale.
    const groupIndent = -symbol.bounds.minX, domainIndent = -domainSymbol.bounds.minX;
    const slotWidth = Math.max(groups.length ? symbol.bounds.maxX - symbol.bounds.minX : 0, domainSymbol.bounds.maxX - domainSymbol.bounds.minX);
    if (groups.length) spaceSection(legend.items, rows, columnWidth, groupIndent, slotWidth);
    spaceSection(domainItems, domainRows, settings.columnWidth || columnWidth, domainIndent, slotWidth);
    legend.items.push(...domainItems);
  }
  return { legend, scaleBar, colourBar, geneLabelGroups: chrome.legend.groups };
}

function createLocusLayout(locus, clusterLayout, {
  scaleX,
  getLocusState,
  getGeneState,
  locusOffset,
  shape,
  geneMidpoint,
  clusterSpacing = 40,
}) {
  const state = { ...getLocusState(locus) };
  const localX = locusOffset(locus.uid);
  const start = scaleX(state.start);
  const end = scaleX(state.end);
  const worldX = clusterLayout.x + localX;
  const paddingY = Math.max(0, Math.min(10, clusterSpacing / 4));
  const height = shape.tipHeight * 2 + shape.bodyHeight;
  return {
    source: locus,
    cluster: clusterLayout.source,
    state,
    localX,
    x: worldX,
    y: clusterLayout.y,
    worldStart: worldX + start,
    worldEnd: worldX + end,
    bounds: {
      minX: worldX + start,
      maxX: worldX + end,
      minY: clusterLayout.y - paddingY,
      maxY: clusterLayout.y + height + paddingY,
    },
    track: {
      // The physical extent is unchanged by a flip, but retaining the
      // endpoint orientation lets renderers animate the bar collapsing
      // through its midpoint and growing out in the reversed direction.
      x1: state.flipped ? end : start,
      x2: state.flipped ? start : end,
      y: geneMidpoint,
    },
    hover: {
      x: start,
      y: -paddingY,
      width: end - start,
      height: height + paddingY * 2,
      leftHandleX: start - 8,
      rightHandleX: end,
    },
    trimIndicators: createTrimIndicators({ locus, state, getGeneState, scaleX, shape }),
    genes: [],
  };
}

function extendLocusBoundsForTrimIndicators(locus, trimIndicatorStyle, scaleGenes = true, shape = null, featureSize = 1) {
  const { fontSize } = resolveTrimIndicatorStyle(trimIndicatorStyle);
  const maxY = Math.max(
    locus.y + locus.hover.y + locus.hover.height,
    ...locus.trimIndicators.map((indicator) => locus.y + indicator.y + fontSize + 1)
  );
  locus.bounds = { ...locus.bounds, maxY };
  if (scaleGenes) locus.bounds = includeBounds(locus.bounds, sbolFeatureBounds(sbolFeatureGlyphs(locus, { shape, size: featureSize })));
  return locus;
}

function createGeneLayout(gene, locusLayout, { scaleX, getGeneState, shape, label }) {
  const display = { ...gene, ...getGeneState(gene) };
  const visible =
    display.start >= locusLayout.state.start && display.end <= locusLayout.state.end + 1;
  const localPolygon = getGenePolygonCoordinates(display, { scaleX, shape });
  const polygon = worldPolygon(localPolygon, locusLayout.x, locusLayout.y);
  return {
    source: gene,
    display,
    locus: locusLayout,
    visible,
    localPolygon,
    polygon,
    bounds: boundsFromPoints(polygon),
    label: getGeneLabelLayout(display, { scaleX, shape, label }),
  };
}

function createClusterLayout(cluster, options, loci) {
  const clusterLayout = { source: cluster, x: options.clusterOffset(cluster.uid),
    y: options.clusterPosition(cluster.uid), loci: [] };
  for (const locus of cluster.loci) {
    const locusLayout = createLocusLayout(locus, clusterLayout, options);
    loci.set(locus.uid, locusLayout);
    clusterLayout.loci.push(locusLayout);
  }
  return clusterLayout;
}

function populateClusterGenes(cluster, options, genes) {
  for (const locusLayout of cluster.loci) {
    for (const gene of locusLayout.source.genes) {
      const geneLayout = createGeneLayout(gene, locusLayout, options);
      genes.set(gene.uid, geneLayout);
      locusLayout.genes.push(geneLayout);
    }
  }
}

function* linkSourcesForPair(left, right, linksByClusterPair, linkById) {
  const key = clusterPairKey(left, right);
  if (linksByClusterPair.records) {
    for (const source of linksByClusterPair.records(key)) yield [linkById.order(source.uid), source];
  } else for (const uid of linksByClusterPair.get(key) || []) {
    const source = linkById.get(uid);
    if (source) yield [linkById.order(uid), source];
  }
}

function* adjacentLinkSources(clusterOrder, linksByClusterPair, linkById) {
  for (let i = 1; i < clusterOrder.length; i++) {
    yield* linkSourcesForPair(clusterOrder[i - 1], clusterOrder[i], linksByClusterPair, linkById);
  }
}

function createLinkLayout(source, order, {
  genes, loci, areClustersAdjacent, scaleX, scaleGenes = true, link, linkVisible = () => true,
}) {
  const query = projectLinkEndpoint(source.query, { genes, loci, scaleX, scaleGenes });
  const target = projectLinkEndpoint(source.target, { genes, loci, scaleX, scaleGenes });
  const allowed = linkVisible(source);
  if (!query || !target || !areClustersAdjacent(query.locus.cluster.uid, target.locus.cluster.uid)) {
    return new UndrawableLinkLayout(source, order, allowed);
  }
  const targetAnchors = source.orientation === -1 && (source.query.kind === "span" || source.target.kind === "span")
    ? [target.anchors[1], target.anchors[0], target.anchors[2]] : target.anchors;
  const anchors = offsetLinkRows(orderLinkAnchors(query.anchors, targetAnchors), link.rowInset);
  return {
    source,
    order,
    // Renderer policy (group membership, best-only reduction, hidden links)
    // is resolved once by the runtime. Keeping it on the retained record lets
    // all renderers, including dynamic cluster-drag previews, agree on it.
    allowed,
    anchors,
    bounds: boundsFromLinkAnchors(anchors),
    labelPosition: anchors ? getLinkLabelPosition(anchors, link.labelPosition) : null,
    visible:
      Boolean(anchors) &&
      allowed &&
      !source.hidden &&
      source.identity >= link.threshold &&
      query?.visible &&
      target?.visible,
  };
}

function createLocusHitRegions(locus) {
  const { source, worldStart, worldEnd, y, hover } = locus;
  const move = {
    type: "rect",
    action: "move-locus",
    locusUid: source.uid,
    x: worldStart,
    y: y + hover.y,
    width: worldEnd - worldStart,
    height: hover.height,
  };
  const trimLeft = {
    type: "rect",
    action: "trim-locus-left",
    locusUid: source.uid,
    x: worldStart + hover.leftHandleX - hover.x,
    y: y + hover.y,
    width: hover.x - hover.leftHandleX,
    height: hover.height,
  };
  const trimRight = {
    type: "rect",
    action: "trim-locus-right",
    locusUid: source.uid,
    x: worldEnd,
    y: y + hover.y,
    width: 8,
    height: hover.height,
  };
  return { move, trimLeft, trimRight };
}

function createGeneHitRegion(gene) {
  if (!gene.visible) return null;
  return {
    type: "polygon",
    action: "gene",
    geneUid: gene.source.uid,
    points: gene.polygon,
  };
}

function buildHitRegions(loci, genes) {
  const locusRegions = new Map();
  const geneRegions = new Map();

  for (const locus of loci.values()) {
    const regions = createLocusHitRegions(locus);
    locusRegions.set(locus.source.uid, regions);
  }

  for (const gene of genes.values()) {
    const region = createGeneHitRegion(gene);
    if (!region) continue;
    geneRegions.set(gene.source.uid, region);
  }

  return { loci: locusRegions, genes: geneRegions };
}

function adjacencyForOrder(order, fallback) {
  if (!order) return fallback;
  const positions = new Map(order.map((uid, index) => [uid, index]));
  return (one, two) => Math.abs(positions.get(one) - positions.get(two)) === 1;
}

/**
 * Derive renderer-neutral, world-space geometry from chart data and state.
 * The returned records contain no DOM selections and can be consumed by SVG,
 * Canvas, or an SVG export renderer.
 */
function buildScene(
  data,
  {
    scaleX,
    scaleGenes = true,
    scaleY,
    clusterPosition = scaleY,
    clusterOffset,
    locusOffset,
    getLocusState,
    getGeneState,
    areClustersAdjacent,
    clusterOrder = null,
    clusterSpacing,
    shape,
    domainSettings = null,
    featureSize = 1,
    label,
    link,
    linkVisible = () => true,
    linkIndexes = null,
    clusterLabel = () => "",
    alignLabels = true,
    labelAlignment = "right",
    clusterLabelWidth = () => 0,
    trimIndicatorStyle = {},
    chrome = null,
    fontFamily = "sans-serif",
    measureText = null,
    textMetricsRevision = 0,
    annotationsEnabled = false,
    rowCountBar = false,
    tree = null,
    theme = null,
  }
) {
  const clusters = new Map();
  const loci = new Map();
  const genes = new Map();
  const geometryLinks = new Map();
  const linksByClusterPair = linkIndexes?.linksByClusterPair || new Map();
  const linksByGene = linkIndexes?.linksByGeneId || new Map();
  const linksByLocus = linkIndexes?.linksByLocusId || new Map();
  areClustersAdjacent = adjacencyForOrder(clusterOrder, areClustersAdjacent);
  const geneMidpoint = shape.tipHeight + shape.bodyHeight / 2;
  const rowOptions = { scaleX, getLocusState, getGeneState, locusOffset, shape, label,
    geneMidpoint, clusterSpacing, clusterOffset, clusterPosition };
  for (const cluster of data.clusters) {
    const clusterLayout = createClusterLayout(cluster, rowOptions, loci);
    populateClusterGenes(clusterLayout, rowOptions, genes);
    clusters.set(cluster.uid, clusterLayout);
  }

  const arrangedTrimIndicators = arrangeTrimIndicators(loci.values(), new Map(), trimIndicatorStyle);
  for (const locus of loci.values()) {
    locus.rawTrimIndicators = locus.trimIndicators;
    locus.trimIndicators = arrangedTrimIndicators.get(locus.source.uid) || [];
    extendLocusBoundsForTrimIndicators(locus, trimIndicatorStyle, scaleGenes, shape, featureSize);
  }
  const bounds = sceneBounds(loci, { shape, trimIndicatorStyle, scaleGenes, featureSize, domainSettings });
  for (const cluster of clusters.values()) {
    cluster.bounds = boundsForLoci(cluster.loci);
  }
  for (const [uid, info] of clusterInfos(clusters, bounds, { alignLabels, clusterLabel, labelAlignment, clusterLabelWidth })) {
    clusters.get(uid).info = info;
  }

  const lazyLinks = Boolean(clusterOrder && linkIndexes?.linksByClusterPair && linkIndexes?.linkById?.order);
  const sources = lazyLinks
    ? adjacentLinkSources(clusterOrder, linksByClusterPair, linkIndexes.linkById) : data.links.entries();
  for (const [order, source] of sources) {
    const linkLayout = createLinkLayout(source, order, {
      genes, loci, areClustersAdjacent, scaleX, scaleGenes, link, linkVisible,
    });
    geometryLinks.set(source.uid, linkLayout);
    if (!linkIndexes?.linksByGeneId) for (const uid of new Set([endpointGeneId(source.query), endpointGeneId(source.target)])) {
      if (uid === undefined) continue;
      if (!linksByGene.has(uid)) linksByGene.set(uid, []);
      linksByGene.get(uid).push(source);
    }
    if (!linkIndexes?.linksByLocusId) for (const endpoint of [source.query, source.target]) {
      if (endpoint.kind !== "span") continue;
      const links = linksByLocus.get(endpoint.locusId) || [];
      if (links.at(-1) !== source) links.push(source);
      linksByLocus.set(endpoint.locusId, links);
    }
    if (!linkIndexes?.linksByClusterPair) {
      const query = endpointLocus(source.query, { genes, loci });
      const target = endpointLocus(source.target, { genes, loci });
      if (query && target) {
        const key = clusterPairKey(query.cluster.uid, target.cluster.uid);
        const pairLinks = linksByClusterPair.get(key) || [];
        pairLinks.push(source.uid);
        linksByClusterPair.set(key, pairLinks);
      }
    }
  }
  const links = lazyLinks ? new LazyLinkRecords(linkIndexes.linkById, geometryLinks, linkVisible) : geometryLinks;

  const hitRegions = buildHitRegions(loci, genes);
  const chromeLayout = buildChrome(bounds, genes, chrome, measureText);
  const annotations = projectSceneAnnotations(data.annotationPanels, clusters, bounds, chromeLayout,
    { annotationsEnabled, rowCountBar, fontFamily, rowOffset: geneMidpoint, measureText, textMetricsRevision, theme, tree });
  const scene = {
    clusters,
    loci,
    genes,
    links,
    linksByClusterPair,
    linksByGene,
    linksByLocus,
    clusterOrder: clusterOrder ? [...clusterOrder] : null,
    bounds,
    ...annotations,
    index: {
      genes: createSpatialIndex([...genes].map(([uid, gene]) => [uid, gene.bounds])),
      loci: createSpatialIndex([...loci].map(([uid, locus]) => [uid, locus.bounds])),
      links: createSpatialIndex((function* () {
        for (const [uid, link] of geometryLinks) yield [uid, link.bounds, link.order];
      })(), { sparseOrder: true }),
      hitLoci: createSpatialIndex(
        [...hitRegions.loci].map(([uid, regions]) => [
          uid,
          boundsFromRegions([regions.move, regions.trimLeft, regions.trimRight]),
        ])
      ),
    },
    hitRegions,
    chrome: chromeLayout,
  };
  return scene;
}

function translateBounds(bounds, x, y = 0) {
  if (!bounds) return bounds;
  return {
    minX: bounds.minX + x, maxX: bounds.maxX + x,
    minY: bounds.minY + y, maxY: bounds.maxY + y,
  };
}

function boundsForLoci(loci) {
  let bounds = null;
  for (const locus of loci) bounds = includeBounds(bounds, locus.bounds);
  return bounds;
}

function sceneBounds(loci, options) {
  let bounds = null;
  for (const locus of loci.values()) {
    const next = locusContentBounds(locus, options);
    bounds = includeBounds(bounds, next);
  }
  return bounds;
}

function clusterInfos(clusters, bounds, { alignLabels = true, clusterLabel = () => "",
  labelAlignment = "right", clusterLabelWidth = () => 0 }) {
  return layoutClusterLabels(clusters.values(), { alignLabels, labelAlignment, contentStart: bounds?.minX,
    textFor: (cluster) => clusterLabel(cluster.source),
    widthFor: (cluster, text) => clusterLabelWidth(cluster.source, text) });
}

function updateSpatialIndex(index, changedEntries, entriesForRebuild) {
  // Dense changes (e.g. a large reorder) are cheaper to rebuild than to patch
  // cell by cell. Construct the complete entry list only on that path.
  return changedEntries.length > (index?.boundsById.size || 0) / 4
    ? createSpatialIndex(entriesForRebuild(), { cellWidth: index?.cellWidth, cellHeight: index?.cellHeight,
      sparseOrder: index?.sparseOrder })
    : patchSpatialIndex(index, changedEntries);
}

function repositionChrome(chrome, bounds, previousBounds) {
  if (!chrome || !bounds) return null;
  const dy = bounds.maxY - previousBounds.maxY;
  return {
    ...chrome,
    legend: { ...chrome.legend, position: legendPositionForBounds(bounds, chrome.legend) },
    scaleBar: { ...chrome.scaleBar, position: {
      ...chrome.scaleBar.position, y: chrome.scaleBar.position.y + dy,
    } },
    colourBar: { ...chrome.colourBar, position: {
      ...chrome.colourBar.position, y: chrome.colourBar.position.y + dy,
    } },
  };
}

const emptyAnnotationPanels = Object.freeze([]);
const generatedCountPanel = Symbol("generated count panel");

// Data/configuration builds project cells; geometry-only commits retain them.
// This is the single placement path for both kinds of scene update.
function projectSceneAnnotations(definitions, clusters, bounds, chrome, options, previous = null) {
  const userPanels = (definitions || []).filter((panel) => !panel[generatedCountPanel]);
  const annotationPanelData = options.annotationsEnabled ? [...userPanels] : [];
  if (options.rowCountBar && clusters.size) {
    const ids = new Set(userPanels.map((panel) => panel.uid));
    let uid = "represented-row-count";
    while (ids.has(uid)) uid += "-";
    annotationPanelData.push({ uid, type: "bar", title: "Rows represented", columns: ["Count"],
      values: Object.fromEntries([...clusters].map(([id, cluster]) => [id, [cluster.source?.[collapsedRowCount] ?? 1]])),
      [generatedCountPanel]: true });
  }
  const visible = annotationPanelData?.some((panel) => panel.show !== false);
  const annotationChromeRight = visible ? annotationChromeRightEdge(chrome, options.measureText) : -Infinity;
  const annotationAnchorX = Math.max(bounds?.maxX ?? 0, annotationChromeRight);
  let annotationPanels = emptyAnnotationPanels;
  if (visible) {
    // One reuse policy handles geometry commits, presentation and font changes.
    annotationPanels = layoutAnnotationPanels(annotationPanelData, clusters, bounds,
      { ...options, anchorX: annotationAnchorX, previousPanels: previous?.annotationPanels });
  }
  const annotationBounds = annotationFigureBounds(bounds, annotationPanels, clusters);
  placeLegendAfterAnnotations(chrome, annotationPanels, annotationBounds, options.measureText);
  return { annotationPanelData, annotationPanels, annotationAnchorX, annotationChromeRight,
    figureBounds: figureBoundsForChrome(annotationBounds, chrome, options.measureText) };
}

/** Tree and annotation edits retain biological geometry and spatial indexes. */
function patchPresentationScene(scene, definitions, options, { refreshClusterLabels = false } = {}) {
  let clusters = scene.clusters;
  if (refreshClusterLabels) {
    clusters = new Map(scene.clusters);
    for (const [uid, info] of clusterInfos(clusters, scene.bounds, options)) {
      clusters.set(uid, { ...clusters.get(uid), info });
    }
  }
  const chrome = repositionChrome(scene.chrome, scene.bounds, scene.bounds);
  return { ...scene, clusters, chrome,
    ...projectSceneAnnotations(definitions, clusters, scene.bounds, chrome,
      { ...options, rowOffset: options.shape.tipHeight + options.shape.bodyHeight / 2 }, scene),
    changes: { presentationOnly: true, clusterLabels: refreshClusterLabels } };
}

function placeLegendAfterAnnotations(chrome, panels, annotationBounds, measureText) {
  const legend = chrome?.legend;
  if (!legend || !annotationBounds) return;
  if (legend.placement === "right" && panels.length) {
    const right = Math.max(...panels.map((panel) => panel.x + panel.horizontalBounds.maxX));
    legend.position = { ...legend.position, x: right + legend.marginLeft };
  } else if (legend.placement === "bottom") {
    // Stack below keys and axes as well as scale bars, independently of width.
    legend.position = { ...legend.position,
      y: Math.max(legend.position.y, annotationBounds.maxY + legend.marginTop) - legendTopExtent(legend, measureText) };
  }
}

/**
 * Commit geometry edits to an existing renderer-neutral scene. IDs and data
 * membership must be unchanged; use buildScene for data/configuration changes.
 * Explicit loci cover flips/trims, clusters cover translations/reorders, and
 * the caller supplies current authoritative state/scales rather than deltas.
 * Unchanged records are shared. All changed links, bounds, labels, chrome and
 * hit indexes are finalized once, including for batch edits.
 */
function patchScene(scene, { loci: locusIds = [], clusters: clusterIds = [] } = {}, options) {
  if (!scene) return scene;
  options = { ...options, areClustersAdjacent: adjacencyForOrder(options.clusterOrder, options.areClustersAdjacent) };
  const {
    scaleX, shape, label, getGeneState, getLocusState, locusOffset,
    clusterOffset = (uid) => scene.clusters.get(uid).x,
    clusterPosition = (uid) => scene.clusters.get(uid).y,
    trimIndicatorStyle = {},
  } = options;
  const requestedLoci = new Set(locusIds);
  const requestedClusters = new Set(clusterIds);
  for (const uid of requestedClusters) {
    for (const locus of scene.clusters.get(uid)?.loci || []) requestedLoci.add(locus.source.uid);
  }
  for (const uid of requestedLoci) {
    const locus = scene.loci.get(uid);
    if (locus) requestedClusters.add(locus.cluster.uid);
  }
  if (!requestedLoci.size) return scene;

  const clusters = new Map(scene.clusters);
  const loci = new Map(scene.loci);
  const genes = new Map(scene.genes);
  const changedLoci = new Set();
  const changedGenes = new Set();
  let visibilityChanged = false;
  const geneMidpoint = shape.tipHeight + shape.bodyHeight / 2;
  for (const uid of requestedClusters) {
    const previous = clusters.get(uid);
    if (previous) clusters.set(uid, {
      ...previous, x: clusterOffset(uid), y: clusterPosition(uid), loci: [...previous.loci],
    });
  }
  for (const uid of requestedLoci) {
    const previous = scene.loci.get(uid);
    if (!previous) continue;
    const cluster = clusters.get(previous.cluster.uid);
    const state = getLocusState(previous.source);
    const localX = locusOffset(uid);
    const dx = cluster.x + localX - previous.x, dy = cluster.y - previous.y;
    const translated = state.start === previous.state.start && state.end === previous.state.end &&
      state.flipped === previous.state.flipped;
    const locus = translated ? {
      ...previous, state: { ...state }, localX, x: previous.x + dx, y: previous.y + dy,
      worldStart: previous.worldStart + dx, worldEnd: previous.worldEnd + dx,
      bounds: translateBounds(previous.bounds, dx, dy),
      genes: [],
      trimIndicators: previous.rawTrimIndicators || previous.trimIndicators,
    } : createLocusLayout(previous.source, cluster, { ...options, geneMidpoint });
    locus.rawTrimIndicators = locus.trimIndicators;
    for (const source of locus.source.genes) {
      const previousGene = scene.genes.get(source.uid);
      const gene = translated && previousGene ? {
        ...previousGene, locus,
        polygon: worldPolygon(previousGene.polygon, dx, dy),
        bounds: translateBounds(previousGene.bounds, dx, dy),
      } : createGeneLayout(source, locus, { scaleX, getGeneState, shape, label });
      if (gene.visible !== previousGene?.visible) visibilityChanged = true;
      genes.set(source.uid, gene);
      locus.genes.push(gene);
      changedGenes.add(source.uid);
    }
    loci.set(uid, locus);
    changedLoci.add(uid);
  }

  // Moving a trimmed locus can also change a neighbour's indicator placement.
  // Reflow the small indicator set from its original local rows, retaining all
  // other locus/gene geometry when only an indicator row changes.
  const rawIndicators = new Map([...loci].map(([uid, locus]) =>
    [uid, locus.rawTrimIndicators || locus.trimIndicators]
  ));
  const arranged = arrangeTrimIndicators(loci.values(), rawIndicators, trimIndicatorStyle);
  for (const [uid, previous] of loci) {
    const indicators = arranged.get(uid) || [];
    if (!changedLoci.has(uid) && JSON.stringify(indicators) === JSON.stringify(previous.trimIndicators)) continue;
    const locus = changedLoci.has(uid) ? previous : { ...previous, genes: [] };
    locus.rawTrimIndicators = rawIndicators.get(uid);
    locus.trimIndicators = indicators;
    extendLocusBoundsForTrimIndicators(locus, trimIndicatorStyle, options.scaleGenes, options.shape, options.featureSize);
    if (!changedLoci.has(uid)) {
      for (const previousGene of previous.genes) {
        const gene = { ...previousGene, locus };
        genes.set(gene.source.uid, gene);
        locus.genes.push(gene);
      }
      loci.set(uid, locus);
      requestedClusters.add(locus.cluster.uid);
      const cluster = clusters.get(locus.cluster.uid);
      if (cluster === scene.clusters.get(locus.cluster.uid)) clusters.set(locus.cluster.uid, { ...cluster });
    }
    changedLoci.add(uid);
  }
  for (const uid of requestedClusters) {
    const cluster = clusters.get(uid);
    if (!cluster) continue;
    cluster.loci = cluster.loci.map((locus) => loci.get(locus.source.uid));
    cluster.bounds = boundsForLoci(cluster.loci);
  }
  const bounds = sceneBounds(loci, options);
  for (const [uid, info] of clusterInfos(clusters, bounds, options)) {
    const cluster = clusters.get(uid);
    if (info.x !== cluster.info.x || info.locusText !== cluster.info.locusText ||
        info.width !== cluster.info.width || info.anchor !== cluster.info.anchor) {
      clusters.set(uid, { ...cluster, info });
    }
  }

  const sources = new Map();
  const nextOrder = options.clusterOrder;
  if (scene.clusterOrder && nextOrder && scene.linksByClusterPair) {
    // Only old or new adjacent pairs need committed scene geometry. GPU
    // updates collect their own nonadjacent incident links for later previews.
    const pairs = new Set();
    for (const order of [scene.clusterOrder, nextOrder]) {
      const positions = new Map(order.map((uid, i) => [uid, i]));
      for (const uid of requestedClusters) {
        const position = positions.get(uid);
        if (position === undefined) continue;
        for (const neighbour of [order[position - 1], order[position + 1]]) {
          if (neighbour !== undefined) {
            pairs.add(clusterPairKey(uid, neighbour));
          }
        }
      }
    }
    for (const pair of pairs) for (const uid of scene.linksByClusterPair.get(pair) || []) {
      const source = scene.links.get(uid)?.source;
      if (source) sources.set(uid, source);
    }
  } else {
    // Compact external scenes may not supply a pair index or row order.
    for (const uid of changedGenes) {
      for (const source of scene.linksByGene.get(uid) || []) sources.set(source.uid, source);
    }
    for (const uid of changedLoci) {
      for (const source of scene.linksByLocus?.get(uid) || []) sources.set(source.uid, source);
    }
  }
  const changedLinks = new Map();
  for (const source of sources.values()) {
    const previous = scene.links.get(source.uid);
    const query = endpointLocus(source.query, { genes, loci }), target = endpointLocus(source.target, { genes, loci });
    // A link without anchors stays unchanged when its rows are still not
    // adjacent; preview code computes its temporary anchors from the genes.
    if (previous && !previous.anchors && (!query || !target ||
        !options.areClustersAdjacent(query.cluster.uid, target.cluster.uid))) continue;
    if (previous) changedLinks.set(source.uid, createLinkLayout(source, previous.order, {
      ...options, genes, loci,
    }));
  }
  const links = patchLinkRecords(scene.links, changedLinks);
  const changedLinkBounds = [];
  for (const [uid, record] of changedLinks) {
    if (scene.links.get(uid)?.bounds || record.bounds) changedLinkBounds.push([uid, record.bounds, record.order]);
  }

  const locusRegions = new Map(scene.hitRegions.loci);
  const geneRegions = new Map(scene.hitRegions.genes);
  for (const uid of changedLoci) locusRegions.set(uid, createLocusHitRegions(loci.get(uid)));
  for (const uid of changedGenes) {
    const region = createGeneHitRegion(genes.get(uid));
    if (region) geneRegions.set(uid, region);
    else geneRegions.delete(uid);
  }
  const hitRegions = {
    loci: locusRegions, genes: geneRegions,
  };
  const entries = (records, ids, boundsFor = (record) => record.bounds) =>
    [...ids].map((uid) => [uid, boundsFor(records.get(uid))]);
  const hitBounds = (regions) => boundsFromRegions([regions.move, regions.trimLeft, regions.trimRight]);
  const chrome = visibilityChanged && options.chrome
    ? buildChrome(bounds, genes, options.chrome, options.measureText)
    : repositionChrome(scene.chrome, bounds, scene.bounds);
  const annotations = projectSceneAnnotations(scene.annotationPanelData, clusters, bounds, chrome,
    { ...options, rowOffset: geneMidpoint }, scene);
  return {
    ...scene, clusters, loci, genes, links, bounds, chrome, hitRegions, ...annotations,
    clusterOrder: nextOrder ? [...nextOrder] : scene.clusterOrder,
    changes: { loci: changedLoci, genes: changedGenes, links: new Set(sources.keys()), clusters: requestedClusters },
    index: {
      genes: updateSpatialIndex(scene.index.genes, [...changedGenes].map(uid=>[uid,genes.get(uid)?.bounds]), () => [...genes].map(([uid,gene])=>[uid,gene.bounds])),
      loci: updateSpatialIndex(scene.index.loci, entries(loci, changedLoci), () => entries(loci, loci.keys())),
      links: updateSpatialIndex(scene.index.links, changedLinkBounds,
        function* () {
          if (!scene.index.links.sparseOrder) {
            for (const [uid, record] of links) yield [uid, record.bounds, record.order];
            return;
          }
          // Sparse indexes only contain links with geometry. Rebuild from
          // their old IDs plus newly bounded links, rather than scanning the
          // complete retained link dataset after a dense row change.
          for (const uid of scene.index.links.boundsById.keys()) {
            const record = links.get(uid);
            if (record) yield [uid, record.bounds, record.order];
          }
          for (const [uid, bounds, order] of changedLinkBounds) {
            if (!scene.index.links.boundsById.has(uid)) yield [uid, bounds, order];
          }
        }),
      hitLoci: updateSpatialIndex(scene.index.hitLoci, entries(locusRegions, changedLoci, hitBounds),
        () => entries(locusRegions, locusRegions.keys(), hitBounds)),
    },
  };
}

const sceneMetrics = new WeakMap();
const treeLayouts = new WeakMap();
const textProperties = ["direction", "fontKerning", "fontStretch", "fontVariantCaps", "letterSpacing", "wordSpacing"];

/** Share native text metrics across Canvas consumers without changing their context. */
function measureCanvasText(context, scene, text, {
  font = context.font, align = context.textAlign, baseline = context.textBaseline,
} = {}) {
  let cache = sceneMetrics.get(scene);
  if (!cache) { cache = new Map(); sceneMetrics.set(scene, cache); }
  text = String(text);
  const key = JSON.stringify([font, align, baseline, ...textProperties.map((name) => context[name]), text]);
  if (cache.has(key)) return cache.get(key);
  context.save();
  let metrics;
  try {
    context.font = font;
    context.textAlign = align;
    context.textBaseline = baseline;
    metrics = context.measureText(text);
  } finally { context.restore(); }
  // Preview coordinate labels can change on every drag frame.
  if (cache.size >= 4096) cache.delete(cache.keys().next().value);
  cache.set(key, metrics);
  return metrics;
}

function canvasTextMeasurer(context, scene) {
  return (text, style) => measureCanvasText(context, scene, text, {
    font: textFont(style), align: "left", baseline: style.textBaseline || "alphabetic",
  });
}

/** Ink bounds of a displayed cluster name in committed world coordinates. */
function measureClusterNameBounds(context, scene, config, uid) {
  const cluster = scene?.clusters.get(uid), text = cluster && clusterDisplayName(cluster.source);
  if (!cluster || !text) return null;
  const label = clusterLabelLayout(config);
  const box = textBounds(text, { fontSize: config.cluster.nameFontSize,
    fontFamily: config.plot.fontFamily, fontWeight: 700,
    anchor: cluster.info.anchor, baseline: label.nameBaseline }, canvasTextMeasurer(context, scene));
  const x = cluster.x + cluster.info.x, y = cluster.y + label.nameY;
  return { minX: x + box.minX, maxX: x + box.maxX, minY: y + box.minY, maxY: y + box.maxY };
}

/** Ink bounds of a displayed gene label. */
function geneLabelBounds(gene, config, measureText, scene, preview = null) {
  const text = geneLabelText(gene.source, config.gene.label, scene);
  if (!text) return null;
  const geometry = geneGeometryForPreview(preview, gene), offsets = previewOffsetsForLocus(preview, gene.locus);
  const { x, y, rotation } = gene.label;
  const labelX = (geometry.labelX ?? gene.locus.x + x) + offsets.x;
  const labelY = gene.locus.y + y + offsets.y;
  const box = textBounds(text, { fontSize: config.gene.label.fontSize, fontFamily: config.plot.fontFamily,
    anchor: config.gene.label.anchor, baseline: geneLabelBaseline(config.gene.label.position), rotation }, measureText);
  return { minX: labelX + box.minX, maxX: labelX + box.maxX, minY: labelY + box.minY, maxY: labelY + box.maxY };
}

/** Bounds of requested visible tree marks in committed world coordinates. */
function measureTreeTargetBounds(context, tree, scene, config, targets = {}) {
  const layout = measureTreeLayout(context, tree, scene, config);
  if (!layout) return null;
  let bounds = null;
  const include = (box) => { bounds = includeBounds(bounds, box); };
  const line = (mark, width) => {
    const half = (width || 1) / 2;
    include({ minX: Math.min(mark.x1, mark.x2) - half, maxX: Math.max(mark.x1, mark.x2) + half,
      minY: Math.min(mark.y1, mark.y2) - half, maxY: Math.max(mark.y1, mark.y2) + half });
  };
  for (const branch of layout.branches) if (targets.tree || (targets.treeBranches || []).includes(branch.uid)) line(branch, branch.style.width);
  for (const stem of layout.stems) if (targets.tree || (targets.treeStems || []).includes(stem.uid)) line(stem, stem.style.width);
  for (const node of layout.nodes) if (targets.tree || (targets.treeNodes || []).includes(node.uid)) {
    const radius = Math.max(node.hitRadius, node.radius + layout.branch.width / 2);
    include({ minX: node.x - radius, maxX: node.x + radius, minY: node.y - radius, maxY: node.y + radius });
  }
  for (const triangle of layout.triangles) if (targets.tree || (targets.treeNodes || []).includes(triangle.uid)) {
    const half = (triangle.style?.width || 1) / 2;
    include({ minX: Math.min(triangle.x, triangle.x2) - half, maxX: Math.max(triangle.x, triangle.x2) + half,
      minY: Math.min(triangle.y, triangle.y1, triangle.y2) - half, maxY: Math.max(triangle.y, triangle.y1, triangle.y2) + half });
  }
  for (const guide of layout.guides) if ((targets.treeGuides || []).includes(guide.uid)) line(guide, layout.guide.width);
  for (const label of layout.annotations) if ((targets.treeAnnotations || []).includes(label.uid)) {
    include({ minX: label.x - (label.overhang || 0), maxX: label.x + label.width,
      minY: label.y, maxY: label.y + label.height });
  }
  for (const label of layout.supports) if ((targets.treeSupports || []).includes(label.uid)) {
    include({ minX: label.x - label.width, maxX: label.x + (label.overhang || 0),
      minY: label.y - label.height, maxY: label.y });
  }
  if (targets.treeScaleBar && layout.scaleBar) {
    for (const mark of layout.scaleBar.lines) line(mark, layout.scaleBar.strokeWidth);
    const label = layout.scaleBar.label;
    include({ minX: label.x - label.width / 2, maxX: label.x + label.width / 2,
      minY: label.y, maxY: label.y + label.height });
  }
  for (const cut of targets.treeCutLine ? [layout.cutLine, layout.collapseLine].filter(Boolean) : []) {
    line(cut, cut.width);
    const label = cut.label;
    include({ minX: label.x - label.width / 2, maxX: label.x + label.width / 2,
      minY: label.y - label.height, maxY: label.y });
  }
  return bounds;
}

/** Visible plot decorations in committed world coordinates. */
function measureDecorationBounds(context, scene, targets = {}, config = {}, preview = null) {
  if (!scene) return null;
  const measureText = canvasTextMeasurer(context, scene), chrome = preview?.chrome || scene.chrome;
  let bounds = null;
  const include = (box) => { bounds = includeBounds(bounds, box); };
  const includeText = (text, x, y, style) => {
    if (!text) return;
    const box = textBounds(text, style, measureText);
    include({ minX: x + box.minX, maxX: x + box.maxX, minY: y + box.minY, maxY: y + box.maxY });
  };
  const legend = chrome?.legend;
  if (legend?.visible && (targets.legend || targets.legendItems?.length || targets.legendSymbols?.length)) {
    const items = targets.legend ? legend.items : legend.items.filter((item) => (targets.legendItems || []).includes(item.uid));
    if (items.length) {
      const box = legendContentBounds({ ...legend, items, headings: targets.legend ? legend.headings : [] }, measureText);
      include({ minX: legend.position.x + box.minX, maxX: legend.position.x + box.maxX,
        minY: legend.position.y + box.minY, maxY: legend.position.y + box.maxY });
    }
    for (const item of targets.legendSymbols?.length ? legend.items : []) if (targets.legendSymbols.includes(item.uid)) {
      const box = (item.symbol || legend.symbol).bounds;
      include({ minX: legend.position.x + item.x + box.minX, maxX: legend.position.x + item.x + box.maxX,
        minY: legend.position.y + item.y + box.minY, maxY: legend.position.y + item.y + box.maxY });
    }
  }
  const scale = chrome?.scaleBar;
  if (targets.scaleBar && scale?.visible) {
    const half = scale.strokeWidth / 2;
    include({ minX: scale.position.x - half, maxX: scale.position.x + scale.length + half,
      minY: scale.position.y - half, maxY: scale.position.y + scale.height + half });
    includeText(scale.label, scale.position.x + scale.length / 2, scale.position.y + scale.height + 5,
      { fontSize: scale.fontSize, fontFamily: scale.fontFamily, anchor: "middle", baseline: "top" });
  }
  const colour = chrome?.colourBar;
  if (targets.colourBar && colour?.visible) {
    include({ minX: colour.position.x - .5, maxX: colour.position.x + colour.width + .5,
      minY: colour.position.y - .5, maxY: colour.position.y + colour.height + .5 });
    const font = { fontSize: colour.fontSize, fontFamily: colour.fontFamily, baseline: "top" };
    const y = colour.position.y + colour.height + 5;
    includeText(colour.label, colour.position.x + colour.width / 2, y, { ...font, anchor: "middle" });
    includeText(colour.startLabel, colour.position.x, y, font);
    includeText(colour.endLabel, colour.position.x + colour.width, y, { ...font, anchor: "end" });
  }
  const needsPanels = targets.annotations || targets.annotationPanels?.length || targets.annotationCells?.length || targets.annotationMarkers?.length;
  for (const panel of needsPanels ? annotationPanelsForFrame(scene, preview) : []) {
    if (targets.annotations || (targets.annotationPanels || []).includes(panel.uid)) {
      const box = annotationPanelBounds(panel);
      if (Object.values(box).every(Number.isFinite)) include(box);
    }
    for (const target of targets.annotationCells || []) {
      if (target.panelUid !== panel.uid) continue;
      const row = panel.rows.find((row) => row.uid === target.clusterUid);
      const cell = row?.cells.find((cell) => cell.columnIndex === target.columnIndex);
      if (cell) include({ minX: panel.x + cell.x, maxX: panel.x + cell.x + cell.width,
        minY: row.y + cell.y, maxY: row.y + cell.y + cell.height });
    }
    for (const target of targets.annotationMarkers || []) {
      if (target.panelUid !== panel.uid || !panel.markerGroups?.some((group) => group.uid === target.groupUid)) continue;
      const segments = new Set([...scene.clusters.keys()].map((uid) => `${target.groupUid}:${uid}`));
      for (const rect of panel.rects) if (segments.has(rect.uid)) {
        include({ minX: panel.x + rect.x, maxX: panel.x + rect.x + rect.width,
          minY: rect.y, maxY: rect.y + rect.height });
      }
      for (const text of panel.texts) if (segments.has(text.uid)) {
        includeText(text.text, panel.x + text.x, text.y,
          { fontSize: text.fontSize, fontFamily: panel.fontFamily, anchor: text.anchor });
      }
    }
  }
  for (const uid of targets.clusterLocusLabels || []) {
    const cluster = scene.clusters.get(uid), text = cluster?.info.locusText;
    if (!cluster || !text || config.cluster.hideLocusLabels) continue;
    includeText(text, cluster.x + cluster.info.x, cluster.y + 12,
      { fontSize: config.cluster.lociFontSize, fontFamily: config.plot.fontFamily,
        anchor: cluster.info.anchor, baseline: "top" });
  }
  for (const uid of targets.geneLabels || []) {
    const gene = scene.genes.get(uid);
    if (!gene?.visible || !config.gene.label.show) continue;
    include(geneLabelBounds(gene, config, measureText, scene));
  }
  for (const uid of targets.linkLabels || []) {
    const link = scene.links.get(uid);
    if (!link?.visible || !link.labelPosition || !config.link.show || !config.link.label.show) continue;
    includeText(link.source.label ?? link.source.identity.toFixed(2), link.labelPosition.x, link.labelPosition.y,
      { fontSize: config.link.label.fontSize, fontFamily: config.plot.fontFamily, anchor: "middle" });
  }
  if (config.locus.trimIndicators?.show !== false) {
    const style = resolveTrimIndicatorStyle(config.locus.trimIndicators);
    for (const uid of targets.trimIndicators || []) {
      const locus = scene.loci.get(uid);
      for (const indicator of locus?.trimIndicators || []) {
        const box = textBounds(indicator.text, { fontSize: style.fontSize, fontWeight: style.fontWeight,
          fontFamily: config.plot.fontFamily, anchor: indicator.anchor, baseline: "top" }, measureText);
        const half = style.borderWidth / 2, x = locus.x + indicator.x, y = locus.y + indicator.y;
        include({ minX: x + box.minX - half, maxX: x + box.maxX + half,
          minY: y + box.minY - half, maxY: y + box.maxY + half });
      }
    }
  }
  return bounds;
}

/** Supply native text metrics to the shared tree layout. */
function measureTreeLayout(context, tree, scene, config, options = {}) {
  if (!tree || !config.tree?.show || !scene?.clusters.size) return null;
  // Camera motion does not change world-space tree layout. Share the settled
  // layout between drawing and hit testing, but recompute live previews and
  // animations (whose objects may be updated in place).
  const settled = !options.preview && !options.previousTree && !options.previousScene &&
    (!options.targetScene || options.targetScene === scene) &&
    !options.dragging && options.trackAnchor !== false;
  const cached = treeLayouts.get(context);
  if (settled && cached?.scene === scene && cached.tree === tree && cached.config === config &&
      cached.textProperties.every((value, index) => value === context[textProperties[index]])) {
    return cached.layout;
  }
  treeLayouts.delete(context);
  // Interpolated scenes are new objects each frame, while their text metrics
  // belong to the stable target scene and remain valid across positions.
  const measureText = canvasTextMeasurer(context, options.targetScene || scene);
  const layout = layoutTree({
    ...options, tree, scene, config,
    measureText: (text, style) => textDimensions(text, style, measureText),
    measureLabel: (cluster, locusText) => clusterLabelWidth(clusterDisplayName(cluster.source), locusText, config, measureText),
  });
  if (settled) treeLayouts.set(context, { scene, tree, config, layout,
    textProperties: textProperties.map((name) => context[name]) });
  return layout;
}


/**
 * Extend structural scene bounds with measured text and tree extents for
 * figure sizing, camera fitting, and minimaps across renderers.
 */
function measureFigureBounds(context, scene, config, tree = null, { preview = null } = {}) {
  if (!scene?.bounds) return null;
  let structural = scene.bounds;
  const chrome = preview?.chrome || scene.chrome;
  const panels = annotationPanelsForFrame(scene, preview);
  if (preview) {
    structural = { minX: Infinity, maxX: -Infinity, minY: Infinity, maxY: -Infinity };
    for (const locus of scene.loci.values()) {
      const geometry = locusGeometryForPreview(preview, locus);
      const content = locusContentBounds(locus, {
        shape: config.gene.shape, trimIndicatorStyle: config.locus.trimIndicators,
        scaleGenes: config.plot.scaleGenes, featureSize: config.feature.size, domainSettings: config.gene.domains,
      }, geometry);
      includeBounds(structural, content);
    }
  }
  const measureChromeText = canvasTextMeasurer(context, scene);
  const bounds = { ...(preview ? annotationFigureBounds(figureBoundsForChrome(structural, chrome, measureChromeText),
    scene.annotationPanels || [], scene.clusters, panels) : scene.figureBounds || structural) };
  const include = (x, y) => {
    bounds.minX = Math.min(bounds.minX, x);
    bounds.maxX = Math.max(bounds.maxX, x);
    bounds.minY = Math.min(bounds.minY, y);
    bounds.maxY = Math.max(bounds.maxY, y);
  };
  const includeText = (text, x, y, { fontSize, fontFamily = config.plot.fontFamily,
    fontWeight = 400, align = "left", baseline = "alphabetic", rotation = 0, border = 0 }) => {
    if (!text) return;
    const anchor = ["right", "end"].includes(align) ? "end" : ["center", "middle"].includes(align) ? "middle" : "start";
    const box = textBounds(text, { fontSize, fontFamily, fontWeight, anchor, baseline, rotation }, measureChromeText);
    include(x + box.minX - border / 2, y + box.minY - border / 2);
    include(x + box.maxX + border / 2, y + box.maxY + border / 2);
  };

  // Structural scene bounds already enclose loci, gene polygons and ribbons.
  // Add stroke extent without walking every homology link when labels are off.
  const halfStroke = Math.max(config.gene.shape.strokeWidth || 0, config.locus.trackBar.stroke || 0,
    config.link.show ? config.link.strokeWidth || 0 : 0) / 2;
  include(structural.minX - halfStroke, structural.minY - halfStroke);
  include(structural.maxX + halfStroke, structural.maxY + halfStroke);
  const label = clusterLabelLayout(config);
  for (const cluster of scene.clusters.values()) {
    const x = cluster.x + cluster.info.x + clusterLabelOffsetForPreview(preview, cluster.source.uid);
    const y = cluster.y + clusterOffsetForPreview(preview, cluster.source.uid);
    const align = cluster.info.anchor === "start" ? "left" : "right";
    includeText(clusterDisplayName(cluster.source), x, y + label.nameY,
      { fontSize: config.cluster.nameFontSize, fontWeight: 700, align, baseline: label.nameBaseline });
    includeText(clusterLabelTextForPreview(preview, cluster.source.uid, cluster.info.locusText), x, y + 12,
      { fontSize: config.cluster.lociFontSize, align, baseline: "top" });
  }
  if (config.gene.label.show) {
    for (const gene of scene.genes.values()) {
      if (!geneVisibleForPreview(preview, gene)) continue;
      includeBounds(bounds, geneLabelBounds(gene, config, measureChromeText, scene, preview));
    }
  }
  if (config.link.show && config.link.label.show) {
    const candidates = scene.index?.links?.boundsById
      ? (function* () { for (const uid of allIndexedIds(scene.index.links)) yield scene.links.get(uid); })()
      : scene.links.values();
    for (const link of candidates) {
      if (!link) continue;
      const geometry = linkGeometryForPreview(scene, link, preview, config);
      if (!geometry.visible || !link.labelPosition) continue;
      const anchors = geometry.anchors;
      const position = preview && anchors ? getLinkLabelPosition(anchors, config.link.label.position) : link.labelPosition;
      includeText(link.source.label ?? link.source.identity.toFixed(2), position.x, position.y,
        { fontSize: config.link.label.fontSize, align: "center" });
    }
  }
  if (config.locus.trimIndicators?.show !== false) {
    const style = resolveTrimIndicatorStyle(config.locus.trimIndicators);
    for (const locus of scene.loci.values()) {
      const geometry = locusGeometryForPreview(preview, locus);
      const { x = 0, y = 0 } = geometry.offsets;
      for (const indicator of geometry.trimIndicators || locus.trimIndicators || []) {
        includeText(indicator.text, locus.x + indicator.x + x, locus.y + indicator.y + y,
          { fontSize: style.fontSize, fontWeight: style.fontWeight, align: indicator.anchor, baseline: "top", border: style.borderWidth });
      }
    }
  }
  const treeLayout = measureTreeLayout(context, tree, scene, config, { preview, trackAnchor: Boolean(preview) });
  if (treeLayout) {
    include(treeLayout.bounds.minX, treeLayout.bounds.minY);
    include(treeLayout.bounds.maxX, treeLayout.bounds.maxY);
  }
  for (const panel of panels) {
    for (const item of panel.texts) includeText(item.text, panel.x + item.x, item.y,
      { fontSize: item.fontSize, fontFamily: panel.fontFamily, fontWeight: item.weight || 400,
        align: item.anchor === "end" ? "right" : item.anchor === "middle" ? "center" : "left", rotation: item.rotation || 0 });
  }
  includeBounds(bounds, measureDecorationBounds(context, scene,
    { legend: true, scaleBar: true, colourBar: true }, config, preview));
  return bounds;
}

const recordTargets = new Set(["genes", "links", "loci", "clusters", "figure"]);

/** One backdrop shared by all renderers; camera changes only update its transform. */
function createFigureSurface() {
  let context = null, measuredScene = null, measuredConfig = null, measuredTree = null, measuredBounds = null, measuredPreview = null;
  const measurementContext = (container) => {
    if (!container) return null;
    return context ||= container.ownerDocument.createElement("canvas").getContext("2d");
  };

  function bounds(container, scene, config, tree, preview = null) {
    if (!container || !scene?.bounds) return null;
    // Keep the frame conservative while loci move; the committed scene supplies
    // the exact bounds on release. Avoid remeasuring all labels on every frame.
    if (preview?.type === "locus-offsets") {
      const extent = bounds(container, scene, config, tree);
      if (!extent) return null;
      let min = 0, max = 0;
      for (const values of [preview.locusOffsets?.values(), preview.clusterLabelOffsets?.values()]) {
        if (values) for (const value of values) { min = Math.min(min, value); max = Math.max(max, value); }
      }
      const legendShift = (preview.chrome?.legend?.position?.x ?? 0) - (scene.chrome?.legend?.position?.x ?? 0);
      const annotationShift = annotationOffsetForPreview(scene, preview);
      extent.minX += Math.min(min, legendShift, annotationShift);
      extent.maxX += Math.max(max, legendShift, annotationShift);
      return extent;
    }
    // Reordering moves rows within the figure without changing its extent.
    if (preview?.type === "cluster-drag") preview = null;
    if (scene !== measuredScene || config !== measuredConfig || tree !== measuredTree || preview !== measuredPreview) {
      context = measurementContext(container);
      measuredBounds = measureFigureBounds(context, scene, config, tree, { preview });
      measuredScene = scene;
      measuredConfig = config;
      measuredTree = tree;
      measuredPreview = preview;
    }
    return { ...measuredBounds };
  }

  function update(container, scene, config, tree, camera, preview = null) {
    const extent = bounds(container.node(), scene, config, tree, preview);
    if (!extent) return;
    const padding = 20;
    const { x, y, k } = camera;
    const width = extent.maxX - extent.minX + padding * 2;
    const height = extent.maxY - extent.minY + padding * 2;
    const left = x + (extent.minX - padding) * k;
    const top = y + (extent.minY - padding) * k;
    const showFrame = config.plot.showFigureFrame !== false;
    container.selectAll("div.clusterMapFigureSurface").data([extent]).join(
      (enter) => enter.insert("div", ":first-child")
        .attr("class", "clusterMapFigureSurface").attr("aria-hidden", "true")
    )
      .classed("clusterMapFigureSurface--frameless", !showFrame)
      .style("width", `${width}px`)
      .style("height", `${height}px`)
      .style("background", config.plot.background)
      .style("transform", `translate(${left}px, ${top}px) scale(${k})`);
    const label = container.selectAll("div.clusterMapFigureDimensions").data([extent]).join(
      (enter) => enter.append("div").attr("class", "clusterMapFigureDimensions")
        .attr("title", "Figure width × height at 100% zoom, including padding. SVG output is resolution independent.")
    ).style("transform", `translate(${left}px, ${top - 24}px)`)
      .style("display", showFrame ? null : "none");
    const text = `${Math.round(width).toLocaleString("en-US")} × ${Math.round(height).toLocaleString("en-US")} px`;
    if (label.text() !== text) label.text(text);
  }

  function clear() {
    context = measuredScene = measuredConfig = measuredTree = measuredBounds = measuredPreview = null;
  }

  return { bounds, update, clear,
    targetBounds(container, scene, config, tree, targets) {
      if (!scene || !Object.entries(targets).some(([key, value]) =>
        !recordTargets.has(key) && (value === true || Array.isArray(value) && value.length))) return null;
      const ctx = measurementContext(container);
      if (!ctx) return null;
      let result = null;
      for (const uid of targets.clusterLabels || []) {
        result = includeBounds(result, measureClusterNameBounds(ctx, scene, config, uid));
      }
      if (Object.keys(targets).some((key) => key.startsWith("tree") && (targets[key] === true || targets[key]?.length))) {
        result = includeBounds(result, measureTreeTargetBounds(ctx, tree, scene, config, targets));
      }
      return includeBounds(result, measureDecorationBounds(ctx, scene, targets, config));
    } };
}

const measurementContexts = new WeakMap();

function positionLines(selection, lines) {
  selection.data(lines, (line) => line.uid)
    .attr("x1", (line) => line.x1).attr("y1", (line) => line.y1)
    .attr("x2", (line) => line.x2).attr("y2", (line) => line.y2);
}

function positionBranches(selection, lines) {
  selection.data(lines, (line) => line.uid)
    .attr("d", (line) => `M${line.x1},${line.y1}H${line.x2}`);
}

function paintCutMarks(selection) {
  selection.selectAll("line").data((mark) => [mark]).join("line")
    .attr("x1", (mark) => mark.x1).attr("x2", (mark) => mark.x2)
    .attr("y1", (mark) => mark.y1).attr("y2", (mark) => mark.y2)
    .attr("stroke", (mark) => mark.colour).attr("stroke-width", (mark) => mark.width).attr("stroke-dasharray", "4 3");
  selection.selectAll("text").data((mark) => [mark]).join("text")
    .attr("x", (mark) => mark.label.x).attr("y", (mark) => mark.label.y)
    .attr("font-size", (mark) => `${mark.label.fontSize}px`).attr("font-family", (mark) => mark.label.fontFamily)
    .attr("text-anchor", "middle").attr("fill", (mark) => mark.colour).text((mark) => mark.label.text);
}

/** Move only the live collapse cut line, leaving the chart and tree rows untouched. */
function previewSvgCollapseLine(plot, height) {
  const tree = plot.select("g.phylogenetic-tree"), node = tree.node();
  const createMark = node?.__collapseCutMark;
  if (!createMark) return false;
  const mark = height === null ? null : createMark(height, true);
  const cut = tree.selectAll('g.tree-cut[data-cut-kind="collapse"]')
    .data(mark ? [mark] : [], (entry) => entry.kind)
    .join((enter) => enter.append("g").attr("class", "tree-cut").attr("pointer-events", "none"))
    .attr("data-cut-kind", "collapse");
  if (mark) paintCutMarks(cut);
  return true;
}

const trianglePoints = (mark) => `${mark.x},${mark.y} ${mark.x2},${mark.y1} ${mark.x2},${mark.y2}`;

/** SVG owns DOM joins and transitions; the shared layout supplies every frame. */
function renderSvgTree(plot, tree, scene, config, interactions, transition, animate, motion = {}) {
  if (!tree || !config.tree?.show || !scene?.clusters.size) {
    plot.selectAll("g.phylogenetic-tree").remove();
    return;
  }
  let context = measurementContexts.get(plot.node());
  if (!context) {
    context = plot.node().ownerDocument.createElement("canvas").getContext("2d");
    measurementContexts.set(plot.node(), context);
  }
  const layout = measureTreeLayout(context, tree, scene, config, {
    preview: motion.preview, previousTree: motion.previousTree, previousScene: motion.previousScene,
    dragging: motion.preview ? motion.preview.type === "cluster-drag" : interactions.isDragging?.() || false,
  });
  const group = plot.selectAll("g.phylogenetic-tree").data(layout ? [layout] : []).join("g")
    .attr("class", "phylogenetic-tree").interrupt();
  if (!layout) return;
  group.node().__collapseCutMark = layout.collapseLineForHeight;
  const branchMarks = (tag, className, records) => group.selectAll(`${tag}.${className}`)
    .data(records, (mark) => mark.uid).join(tag).attr("class", className)
    .attr("fill", "none").attr("stroke", (mark) => mark.style.colour).attr("stroke-width", (mark) => mark.style.width)
    .attr("stroke-linecap", (mark) => mark.lineCap || "butt");
  const cut = group.selectAll("g.tree-cut").data([layout.cutLine, layout.collapseLine].filter(Boolean), (mark) => mark.kind).join("g")
    .attr("class", "tree-cut").attr("data-cut-kind", (mark) => mark.kind).attr("pointer-events", "none");
  paintCutMarks(cut);
  const branches = branchMarks("path", "tree-branch", layout.branches);
  const stems = branchMarks("line", "tree-stem", layout.stems);
  const guides = group.selectAll("line.tree-leaf-guide").data(layout.guides, (guide) => guide.uid).join("line")
    .attr("class", "tree-leaf-guide")
    .attr("stroke", layout.guide.colour).attr("stroke-width", layout.guide.width)
    .attr("stroke-dasharray", layout.guide.dash.join(" ")).attr("pointer-events", "none");
  const interactive = (selection) => {
    const hint = (node) => `Tree node ${node.uid}: ${node.rowCollapsed ? "expand rows" : "collapse rows"}; press right arrow for actions or open context menu`;
    return selection.attr("cursor", "pointer")
    .attr("tabindex", 0).attr("role", "button").attr("aria-label", hint)
    .attr("aria-expanded", (node) => String(!node.rowCollapsed))
    .on("pointerenter focus", (event, node) => interactions.showTreeActions?.(event, node.uid))
    .on("pointerleave blur", () => interactions.hideTreeActions?.())
    .on("contextmenu", (event, node) => interactions.showTreeMenu?.(event, node.uid))
    .on("keydown", (event, node) => {
      if (event.key === "ArrowRight") { event.preventDefault(); interactions.focusTreeActions?.(); }
      else if (event.key === "ContextMenu" || (event.shiftKey && event.key === "F10")) interactions.showTreeMenu?.(event, node.uid);
      else if (event.key === "Enter" || event.key === " ") { event.preventDefault(); event.stopPropagation(); interactions.activateTreeNode?.(node.uid); }
    })
    .on("click", (event, node) => { event.stopPropagation(); interactions.activateTreeNode?.(node.uid); });
  };
  const triangles = interactive(group.selectAll("polygon.tree-subtree").data(layout.triangles, (mark) => mark.uid).join("polygon")
    .attr("class", "tree-subtree").attr("fill", (mark) => mark.style.colour).attr("fill-opacity", 0.12)
    .attr("stroke", (mark) => mark.style.colour).attr("stroke-width", (mark) => mark.style.width).attr("stroke-linejoin", "round"));
  const nodes = interactive(group.selectAll("circle.tree-node").data(layout.nodes, (node) => node.uid).join("circle")
    .attr("class", "tree-node").attr("r", (node) => node.radius)
    .attr("fill", layout.background).attr("stroke", layout.branch.colour).attr("stroke-width", layout.branch.width));
  const supports = group.selectAll("text.tree-support").data(layout.supports, (label) => label.uid).join("text")
    .attr("class", "tree-support").attr("fill", layout.support.colour)
    .attr("font-size", `${layout.support.fontSize}px`).style("font-family", layout.support.fontFamily)
    .attr("text-anchor", "end").attr("dominant-baseline", "text-after-edge")
    .text((label) => label.text);
  const annotations = group.selectAll("text.tree-annotation").data(layout.annotations, (label) => label.uid).join("text")
    .attr("class", "tree-annotation").attr("dominant-baseline", "hanging")
    .attr("font-family", (label) => label.fontFamily).attr("font-size", (label) => label.fontSize)
    .attr("font-weight", (label) => label.fontWeight).attr("font-style", (label) => label.fontStyle)
    .attr("fill", (label) => label.colour).text((label) => label.text);
  const scale = group.selectAll("g.tree-scale-bar").data(layout.scaleBar ? [layout.scaleBar] : []).join("g")
    .attr("class", "tree-scale-bar");
  scale.selectAll("line").data((bar) => bar.lines).join("line")
    .attr("x1", (line) => line.x1).attr("y1", (line) => line.y1)
    .attr("x2", (line) => line.x2).attr("y2", (line) => line.y2)
    .attr("stroke", layout.scaleBar?.colour).attr("stroke-width", layout.scaleBar?.strokeWidth);
  scale.selectAll("text").data((bar) => [bar.label]).join("text")
    .attr("x", (label) => label.x).attr("y", (label) => label.y)
    .attr("text-anchor", "middle").attr("dominant-baseline", "hanging")
    .attr("font-size", `${layout.scaleBar?.fontSize}px`).attr("font-family", layout.scaleBar?.fontFamily)
    .attr("fill", layout.foreground).text((label) => label.text);
  const paintFrame = (frame) => {
    positionBranches(branches, frame.branches);
    positionLines(stems, frame.stems);
    positionLines(guides, frame.guides);
    nodes.data(frame.nodes, (node) => node.uid).attr("cx", (node) => node.x).attr("cy", (node) => node.y);
    triangles.data(frame.triangles, (mark) => mark.uid).attr("points", trianglePoints);
    annotations.data(frame.annotations, (label) => label.uid).attr("x", (label) => label.x).attr("y", (label) => label.y);
    supports.data(frame.supports, (label) => label.uid).attr("x", (label) => label.x).attr("y", (label) => label.y);
  };
  paintFrame(interpolateTreeLayout(layout, animate ? 0 : 1));
  if (animate && layout.previousYs) {
    // One shared frame per tick keeps stems, labels, and nodes on the same clock.
    group.transition(transition).tween("tree.geometry", () =>
      (amount) => paintFrame(interpolateTreeLayout(layout, amount)));
  }
}

/** Own the raster collapse guide and its world-space measurement cache. */
function createCollapseLineOverlay() {
  let canvas = null, layout = null;
  function clear() {
    canvas?.remove(); canvas = null; layout = null;
  }
  function paint({ host, surface, tree, scene, config, cut, preview = false, camera,
    refresh = false, pixelRatio = globalThis.devicePixelRatio || 1 }) {
    if (!host || !surface) { clear(); return; }
    if (canvas?.parentNode !== host) {
      clear();
      canvas = host.ownerDocument.createElement("canvas");
      canvas.className = "clusterMapCollapseLine";
      host.appendChild(canvas);
    }
    const viewport = surface.getBoundingClientRect(), origin = host.getBoundingClientRect();
    Object.assign(canvas.style, { left: `${viewport.left - origin.left}px`, top: `${viewport.top - origin.top}px`,
      width: `${viewport.width}px`, height: `${viewport.height}px` });
    const width = Math.round(viewport.width * pixelRatio), height = Math.round(viewport.height * pixelRatio);
    if (canvas.width !== width) canvas.width = width;
    if (canvas.height !== height) canvas.height = height;
    const context = canvas.getContext("2d");
    context.setTransform(pixelRatio, 0, 0, pixelRatio, 0, 0);
    context.clearRect(0, 0, viewport.width, viewport.height);
    if (refresh) layout = measureTreeLayout(context, tree, scene, config);
    const mark = cut?.height !== undefined && cut.showLine !== false
      ? layout?.collapseLineForHeight(cut.height, Boolean(preview)) : null;
    if (!mark) return;
    context.translate(camera.x, camera.y); context.scale(camera.k, camera.k);
    context.strokeStyle = mark.colour; context.lineWidth = mark.width; context.setLineDash([4, 3]);
    context.beginPath(); context.moveTo(mark.x1, mark.y1); context.lineTo(mark.x2, mark.y2); context.stroke();
    context.setLineDash([]); context.fillStyle = mark.colour;
    context.font = `${mark.label.fontSize}px ${mark.label.fontFamily}`;
    context.textAlign = "center"; context.textBaseline = "bottom";
    context.fillText(mark.label.text, mark.label.x, mark.label.y);
  }
  return { paint, clear, get canvas() { return canvas; } };
}

/** Validate an externally supplied row view against the committed cluster IDs. */
function normalizeOrganizationView(view, clusters) {
  const fail = (message) => { throw new TypeError(`Invalid organization view: ${message}.`); };
  if (!view || typeof view !== "object" || Array.isArray(view)) fail("expected an object");
  if (typeof view.id !== "string" || !view.id) fail("id must be nonempty text");
  if (typeof view.label !== "string" || !view.label) fail("label must be nonempty text");
  const ids = new Set(clusters.map((cluster) => cluster.uid));
  if (!Array.isArray(view.order) || view.order.length !== ids.size || new Set(view.order).size !== ids.size || view.order.some((id) => !ids.has(id))) fail("order must contain every cluster exactly once");
  if (view.groups !== undefined && !Array.isArray(view.groups)) fail("groups must be an array");
  const positions = new Map(view.order.map((id, i) => [id, i])), groupIds = new Set(), members = new Set();
  const groups = (view.groups || []).map((group) => {
    if (!group || typeof group !== "object" || typeof group.id !== "string" || !group.id || groupIds.has(group.id)) fail("groups require unique nonempty IDs");
    groupIds.add(group.id);
    if (group.label !== undefined && typeof group.label !== "string") fail("group labels must be text");
    if (!Array.isArray(group.members) || !group.members.length) fail("groups require members");
    const sorted = [...group.members].sort((a, b) => positions.get(a) - positions.get(b));
    for (const [i, id] of sorted.entries()) {
      if (!isRecordId(id) || !ids.has(id) || members.has(id)) fail("group members must be unique known clusters");
      if (i && positions.get(id) !== positions.get(sorted[i - 1]) + 1) fail("group members must be contiguous in order");
      members.add(id);
    }
    if (!sorted.includes(group.representative)) fail("representative must be a group member");
    return { id: group.id, ...(group.label === undefined ? {} : { label: group.label }), representative: group.representative, members: sorted };
  });
  const expanded = view.expanded ?? [];
  if (!Array.isArray(expanded) || new Set(expanded).size !== expanded.length || expanded.some((id) => !groupIds.has(id))) fail("expanded must contain unique group IDs");
  return { id: view.id, label: view.label, ...(view.description === undefined ? {} : { description: String(view.description) }), order: [...view.order], groups, expanded: [...expanded] };
}

/** Resolve groups against currently available rows without modifying the view. */
function organizationRows(view, available) {
  const hidden = new Set(), counts = new Map(), expanded = new Set(view.expanded);
  for (const group of view.groups) {
    if (expanded.has(group.id)) continue;
    const visible = group.members.filter((id) => available.has(id));
    if (!visible.length) continue;
    const representative = visible.includes(group.representative) ? group.representative : visible[0];
    counts.set(representative, visible.length);
    for (const id of visible) if (id !== representative) hidden.add(id);
  }
  return { hidden, counts };
}

/** Prune absent leaves and collapse unary ancestors without changing source records. */
function visibleTree(tree, clusterIds, aliases = new Map(), collapsedRows = new Map()) {
  if (!tree) return tree;
  const nodes = treeMetrics(tree).nodes;
  const retained = new Map();
  const visit = (uid) => {
    const node = nodes.get(uid);
    if (!node.children) {
      if (!clusterIds.has(node.cluster)) return null;
      retained.set(uid, node);
      return node;
    }
    const children = node.children.map(visit).filter(Boolean);
    if (!children.length) return null;
    if (children.length === 1 && !collapsedRows.has(uid)) {
      const child = { ...children[0] };
      if (uid !== tree.root) {
        if (Number.isFinite(node.branchLength) && Number.isFinite(child.branchLength)) child.branchLength += node.branchLength;
        else delete child.branchLength;
      }
      aliases.set(uid, child.uid);
      retained.set(child.uid, child);
      return child;
    }
    const result = { ...node, children: children.map((child) => child.uid) };
    retained.set(uid, result);
    return result;
  };
  let root = visit(tree.root);
  if (!root) return null;
  if (root.uid !== tree.root) {
    root = { ...root };
    delete root.branchLength;
    delete root.support;
    retained.set(root.uid, root);
  }
  const presentation = tree.presentation && { ...tree.presentation };
  if (presentation) {
    const styles = new Map(Object.entries(presentation.nodes || {}).filter(([uid]) => retained.has(uid)));
    const subtrees = new Map();
    const inherit = (uid) => {
      const target = aliases.get(uid) ?? uid, record = presentation.subtrees?.[uid];
      if (record && retained.has(target)) {
        const previous = subtrees.get(target);
        subtrees.set(target, { ...previous, ...record,
          ...(record.branch ? { branch: { ...previous?.branch, ...record.branch } } : {}) });
      }
      for (const child of nodes.get(uid).children || []) inherit(child);
    };
    inherit(tree.root);
    for (const [uid, style] of subtrees) if (!retained.get(uid).children) {
      if (style.branch) styles.set(uid, { ...styles.get(uid), branch: { ...style.branch, ...styles.get(uid)?.branch } });
      subtrees.delete(uid);
    }
    if (root.uid !== tree.root && styles.has(root.uid)) {
      const { branch, ...style } = styles.get(root.uid);
      styles.set(root.uid, style);
    }
    if (presentation.nodes || styles.size) presentation.nodes = Object.fromEntries(styles);
    if (presentation.subtrees) presentation.subtrees = Object.fromEntries(subtrees);
  }
  return { ...tree, root: root.uid,
    nodes: tree.nodes.filter((node) => retained.has(node.uid)).map((node) => retained.get(node.uid)),
    ...(presentation ? { presentation } : {}) };
}

/** Resolve active row collapses against the source tree and user exclusions. */
function collapsedTreeRows(tree, available) {
  const result = new Map(), hidden = new Set();
  if (!tree) return { result, hidden };
  const nodes = treeMetrics(tree).nodes, settings = tree.presentation?.subtrees || {};
  const leaves = (uid, result) => {
    const node = nodes.get(uid);
    if (node.children) node.children.forEach((child) => leaves(child, result));
    else if (available.has(node.cluster)) result.push(node.cluster);
  };
  const visit = (uid) => {
    const node = nodes.get(uid), setting = settings[uid];
    if (node.children && setting?.rowsCollapsed) {
      const members = [];
      leaves(uid, members);
      if (!members.length) return;
      const representative = members.includes(setting.rowRepresentative) ? setting.rowRepresentative : members[0];
      result.set(uid, { representative, count: members.length });
      for (const member of members) if (member !== representative) hidden.add(member);
    } else for (const child of node.children || []) visit(child);
  };
  visit(tree.root);
  return { result, hidden };
}

/** A display view; source records and saved annotation values remain intact. */
function visibleChartData(data, state, organization = null) {
  const hasRowCollapse = Object.values(data.tree?.presentation?.subtrees || {}).some((entry) => entry.rowsCollapsed);
  if (!organization && !state.excludedClusters.size && !state.excludedLoci.size && !hasRowCollapse && !state.minimumGenes) return data;
  let clusters = data.clusters.filter((cluster) => !state.excludedClusters.has(cluster.uid)).map((cluster) => {
    const loci = cluster.loci.filter((locus) => !state.excludedLoci.has(locus.uid));
    return loci.length === cluster.loci.length ? cluster : { ...cluster, loci };
  }).filter((cluster) => cluster.loci.reduce((count, locus) => count + locus.genes.length, 0) >= (state.minimumGenes ?? 0));
  const available = new Set(clusters.map((cluster) => cluster.uid));
  const treeRows = !organization && hasRowCollapse ? collapsedTreeRows(data.tree, available) : { result: new Map(), hidden: new Set() };
  const collapsedRows = treeRows.result;
  const { hidden, counts } = organization ? organizationRows(organization, available) : { hidden: treeRows.hidden, counts: new Map([...collapsedRows.values()].map(({ representative, count }) => [representative, count])) };
  clusters = clusters.filter((cluster) => !hidden.has(cluster.uid)).map((cluster) => counts.has(cluster.uid)
    ? { ...cluster, [collapsedRowCount]: counts.get(cluster.uid) } : cluster);
  if (organization) {
    const positions = new Map(organization.order.map((uid, index) => [uid, index]));
    clusters.sort((a, b) => (positions.get(a.uid) ?? Infinity) - (positions.get(b.uid) ?? Infinity));
  }
  const clusterIds = new Set(clusters.map((cluster) => cluster.uid));
  const rowIds = new Set(clusters.map((cluster) => String(cluster.uid)));
  const geneIds = new Set(clusters.flatMap((cluster) => cluster.loci.flatMap((locus) => locus.genes.map((gene) => gene.uid))));
  const locusIds = new Set(clusters.flatMap((cluster) => cluster.loci.map((locus) => locus.uid)));
  const aliases = new Map();
  const tree = organization ? null : visibleTree(data.tree, clusterIds, aliases, collapsedRows);
  const nodeIds = new Set(tree?.nodes.map((node) => node.uid));
  const hasEndpoint = (endpoint) => endpoint.kind === "span"
    ? locusIds.has(endpoint.locusId) : geneIds.has(endpointGeneId(endpoint));
  const links = data.links instanceof FactorisedMatches || data.links instanceof MixedLinkStore ? data.links : data.links instanceof CompactLinkStore
    ? data.links.filterEndpoints(geneIds, locusIds)
    : data.links.filter((link) => hasEndpoint(link.query) && hasEndpoint(link.target));
  return { ...data, clusters, tree,
    links,
    groups: data.groups?.map((group) => ({ ...group, genes: group.genes?.filter((uid) => geneIds.has(uid)) })),
    annotationPanels: data.annotationPanels?.map((panel) => panel.type === "groups"
      ? { ...panel, groups: panel.groups.flatMap((group) => {
        if (group.nodeUid !== undefined) {
          const nodeUid = aliases.get(group.nodeUid) ?? group.nodeUid;
          return nodeIds.has(nodeUid) ? [{ ...group, nodeUid }] : [];
        }
        const ids = group.clusterIds.filter((uid) => clusterIds.has(uid));
        return ids.length ? [{ ...group, clusterIds: ids }] : [];
      }) }
      : { ...panel, values: Object.fromEntries(Object.entries(panel.values).filter(([uid]) =>
        rowIds.has(uid))) }).filter((panel) => panel.type !== "groups" || panel.groups.length),
  };
}

/** Cubic-in-out animation; returns a cancellation function. */
function animate(duration, update, complete) {
  const startedAt = performance.now();
  let cancelled = false;
  const tick = (now) => {
    if (cancelled) return;
    const elapsed = duration ? Math.min(1, (now - startedAt) / duration) : 1;
    update(elapsed < 0.5 ? 4 * elapsed * elapsed * elapsed : 1 - Math.pow(-2 * elapsed + 2, 3) / 2);
    if (cancelled) return;
    if (elapsed < 1) frame = requestAnimationFrame(tick);
    else { frame = null; complete?.(); }
  };
  let frame = requestAnimationFrame(tick);
  return () => { cancelled = true; if (frame !== null) cancelAnimationFrame(frame); frame = null; };
}

/** Allow a queued preview to paint before preparing its committed scene. */
function afterPaint(action) {
  let cancelled = false;
  let frame = requestAnimationFrame(() => {
    if (cancelled) return;
    frame = requestAnimationFrame(() => {
      frame = null;
      if (!cancelled) action();
    });
  });
  return () => { cancelled = true; if (frame !== null) cancelAnimationFrame(frame); frame = null; };
}

/** Own displayed scenes, transient geometry and their scheduled work. */
function createScenePlayback({ canvasBackend, options, canPaint, paint, prepareFlip, commitFlip,
  setGpuScene, onFlipComplete, animate: animate$1 = animate, defer = afterPaint,
  requestFrame = (callback) => requestAnimationFrame(callback), cancelFrame = (id) => cancelAnimationFrame(id) }) {
  let scene = null, animation = null, flip = null, preview = null, paintFrame = null, deferredCommit = null;
  const cancelPaint = () => {
    if (paintFrame) cancelFrame(paintFrame.id);
    paintFrame = null;
  };
  const schedulePaint = () => {
    if (paintFrame || !canPaint()) return;
    const pending = paintFrame = {};
    pending.id = requestFrame(() => {
      if (paintFrame !== pending) return;
      paintFrame = null;
      paint();
    });
  };
  const cancelCommit = () => {
    const pending = deferredCommit;
    deferredCommit = null;
    pending?.cancel?.();
  };
  const stopAnimation = () => {
    const pending = animation;
    animation = null;
    if (pending?.flipPreview && preview === pending.flipPreview) preview = null;
    pending?.cancel?.();
  };
  const adopt = (target, renderer, sourceScene) => {
    if (isRasterRenderer(renderer)) scene = target;
    if (isWebGpuRenderer(renderer)) setGpuScene(target, sourceScene);
  };
  const prepare = (pending) => {
    if (!pending.targetScene) {
      pending.targetScene = prepareFlip(pending.locus, pending.sourceScene);
      commitFlip();
    }
    return pending.targetScene;
  };
  const finishFlip = (pending = flip) => {
    if (!pending || pending !== flip) return;
    pending.cancel?.(); pending.cancel = null;
    const target = prepare(pending);
    // Committing notifies hosts, which may replace or destroy the figure.
    if (pending !== flip) return;
    adopt(target, pending.renderer, pending.sourceScene);
    preview = null; flip = null;
    canvasBackend.clearFlip();
    schedulePaint();
    onFlipComplete(target);
  };
  return {
    get scene() { return scene; },
    get animation() { return animation; },
    get flip() { return flip; },
    get preview() { return preview; },
    // Interaction handlers supply sparse drag/trim/feature projections.
    set preview(value) { preview = value; },
    get busy() { return Boolean(animation || flip || paintFrame || deferredCommit); },
    clearScene() { scene = null; },
    cancelPaint,
    schedulePaint,
    cancelCommit,
    deferCommit(action) {
      cancelCommit();
      const pending = deferredCommit = {};
      pending.cancel = defer(() => {
        if (deferredCommit !== pending) return;
        deferredCommit = null;
        action();
      });
    },
    stopAnimation,
    finishFlip,
    startFlip(locus, sourceScene) {
      const { renderer, duration, labelTextFor } = options();
      if (renderer === "canvas") sourceScene = animation?.previousScene || scene || sourceScene;
      stopAnimation();
      const pending = flip = { locus, sourceScene, targetScene: null, renderer, cancel: null,
        clusterLabelText: labelTextFor(locus.clusterUid) };
      if (renderer === "canvas") {
        pending.cancel = canvasBackend.animateFlip(locus.uid, sourceScene, {
          duration,
          onPrepare: () => pending === flip ? prepare(pending) : null,
          onUpdate: (progress, immediate) => {
            if (pending !== flip) return;
            preview = createLocusFlipPreview(sourceScene, locus.uid, { progress, clusterLabelText: pending.clusterLabelText });
            if (immediate) paint(); else schedulePaint();
          },
          onComplete: () => { if (pending === flip) { finishFlip(pending); paint(); } },
        });
      } else if (!duration) finishFlip(pending);
      else pending.cancel = animate$1(duration, (progress) => {
        if (pending !== flip) return;
        preview = createLocusFlipPreview(sourceScene, locus.uid, { progress, clusterLabelText: labelTextFor(locus.clusterUid) });
        if (isWebGpuRenderer(renderer)) scene = sourceScene;
        schedulePaint();
      }, () => finishFlip(pending));
    },
    transitionTo(target, { animate: enabled, sourceScene, treeMotion, flippedLoci } = {}) {
      const { renderer, duration, labelTextFor, alignLabels, labelWidthFor } = options();
      const gpu = isWebGpuRenderer(renderer);
      const previousScene = gpu ? scene : animation?.previousScene || scene;
      stopAnimation();
      const flipPreview = gpu && previousScene === sourceScene && flippedLoci?.length
        ? createLocusFlipTransition(previousScene, target, flippedLoci, {
            clusterLabelTexts: new Map(flippedLoci.flatMap((uid) => {
              const cluster = previousScene.loci.get(uid)?.cluster.uid;
              return cluster === undefined ? [] : [[cluster, labelTextFor(cluster)]];
            })),
          }) : null;
      const finish = () => {
        if (animation?.flipPreview && preview === animation.flipPreview) preview = null;
        animation = null;
        adopt(target, renderer, sourceScene);
        paint();
      };
      if (!enabled || !previousScene || !duration) { finish(); return; }
      if (!gpu) scene = target;
      const pending = animation = { renderer, previousScene, targetScene: target, progress: 0, cancel: null,
        tree: treeMotion ? { ...treeMotion, targetScene: target } : null };
      pending.cancel = animate$1(duration, (progress) => {
        // Adopt the target once, in completion, to preserve retained geometry.
        if (animation !== pending || progress >= 1) return;
        pending.progress = progress;
        if (flipPreview) {
          preview = pending.flipPreview = locusFlipTransitionFrame(previousScene, flipPreview, progress, { alignLabels, labelWidthFor });
          scene = previousScene;
        } else if (gpu) scene = interpolateScene(previousScene, target, progress);
        paint();
      }, () => { if (animation === pending) finish(); });
    },
    cancel() {
      cancelPaint();
      const pending = flip;
      flip = null;
      pending?.cancel?.();
      cancelCommit();
      stopAnimation();
      preview = null;
      canvasBackend.clearFlip();
    },
  };
}

var xhtml = "http://www.w3.org/1999/xhtml";

var namespaces = {
  svg: "http://www.w3.org/2000/svg",
  xhtml: xhtml,
  xlink: "http://www.w3.org/1999/xlink",
  xml: "http://www.w3.org/XML/1998/namespace",
  xmlns: "http://www.w3.org/2000/xmlns/"
};

function namespace(name) {
  var prefix = name += "", i = prefix.indexOf(":");
  if (i >= 0 && (prefix = name.slice(0, i)) !== "xmlns") name = name.slice(i + 1);
  return namespaces.hasOwnProperty(prefix) ? {space: namespaces[prefix], local: name} : name; // eslint-disable-line no-prototype-builtins
}

function creatorInherit(name) {
  return function() {
    var document = this.ownerDocument,
        uri = this.namespaceURI;
    return uri === xhtml && document.documentElement.namespaceURI === xhtml
        ? document.createElement(name)
        : document.createElementNS(uri, name);
  };
}

function creatorFixed(fullname) {
  return function() {
    return this.ownerDocument.createElementNS(fullname.space, fullname.local);
  };
}

function creator(name) {
  var fullname = namespace(name);
  return (fullname.local
      ? creatorFixed
      : creatorInherit)(fullname);
}

function none() {}

function selector(selector) {
  return selector == null ? none : function() {
    return this.querySelector(selector);
  };
}

function selection_select(select) {
  if (typeof select !== "function") select = selector(select);

  for (var groups = this._groups, m = groups.length, subgroups = new Array(m), j = 0; j < m; ++j) {
    for (var group = groups[j], n = group.length, subgroup = subgroups[j] = new Array(n), node, subnode, i = 0; i < n; ++i) {
      if ((node = group[i]) && (subnode = select.call(node, node.__data__, i, group))) {
        if ("__data__" in node) subnode.__data__ = node.__data__;
        subgroup[i] = subnode;
      }
    }
  }

  return new Selection$1(subgroups, this._parents);
}

// Given something array like (or null), returns something that is strictly an
// array. This is used to ensure that array-like objects passed to d3.selectAll
// or selection.selectAll are converted into proper arrays when creating a
// selection; we don’t ever want to create a selection backed by a live
// HTMLCollection or NodeList. However, note that selection.selectAll will use a
// static NodeList as a group, since it safely derived from querySelectorAll.
function array(x) {
  return x == null ? [] : Array.isArray(x) ? x : Array.from(x);
}

function empty() {
  return [];
}

function selectorAll(selector) {
  return selector == null ? empty : function() {
    return this.querySelectorAll(selector);
  };
}

function arrayAll(select) {
  return function() {
    return array(select.apply(this, arguments));
  };
}

function selection_selectAll(select) {
  if (typeof select === "function") select = arrayAll(select);
  else select = selectorAll(select);

  for (var groups = this._groups, m = groups.length, subgroups = [], parents = [], j = 0; j < m; ++j) {
    for (var group = groups[j], n = group.length, node, i = 0; i < n; ++i) {
      if (node = group[i]) {
        subgroups.push(select.call(node, node.__data__, i, group));
        parents.push(node);
      }
    }
  }

  return new Selection$1(subgroups, parents);
}

function matcher(selector) {
  return function() {
    return this.matches(selector);
  };
}

function childMatcher(selector) {
  return function(node) {
    return node.matches(selector);
  };
}

var find = Array.prototype.find;

function childFind(match) {
  return function() {
    return find.call(this.children, match);
  };
}

function childFirst() {
  return this.firstElementChild;
}

function selection_selectChild(match) {
  return this.select(match == null ? childFirst
      : childFind(typeof match === "function" ? match : childMatcher(match)));
}

var filter = Array.prototype.filter;

function children() {
  return Array.from(this.children);
}

function childrenFilter(match) {
  return function() {
    return filter.call(this.children, match);
  };
}

function selection_selectChildren(match) {
  return this.selectAll(match == null ? children
      : childrenFilter(typeof match === "function" ? match : childMatcher(match)));
}

function selection_filter(match) {
  if (typeof match !== "function") match = matcher(match);

  for (var groups = this._groups, m = groups.length, subgroups = new Array(m), j = 0; j < m; ++j) {
    for (var group = groups[j], n = group.length, subgroup = subgroups[j] = [], node, i = 0; i < n; ++i) {
      if ((node = group[i]) && match.call(node, node.__data__, i, group)) {
        subgroup.push(node);
      }
    }
  }

  return new Selection$1(subgroups, this._parents);
}

function sparse(update) {
  return new Array(update.length);
}

function selection_enter() {
  return new Selection$1(this._enter || this._groups.map(sparse), this._parents);
}

function EnterNode(parent, datum) {
  this.ownerDocument = parent.ownerDocument;
  this.namespaceURI = parent.namespaceURI;
  this._next = null;
  this._parent = parent;
  this.__data__ = datum;
}

EnterNode.prototype = {
  constructor: EnterNode,
  appendChild: function(child) { return this._parent.insertBefore(child, this._next); },
  insertBefore: function(child, next) { return this._parent.insertBefore(child, next); },
  querySelector: function(selector) { return this._parent.querySelector(selector); },
  querySelectorAll: function(selector) { return this._parent.querySelectorAll(selector); }
};

function constant$2(x) {
  return function() {
    return x;
  };
}

function bindIndex(parent, group, enter, update, exit, data) {
  var i = 0,
      node,
      groupLength = group.length,
      dataLength = data.length;

  // Put any non-null nodes that fit into update.
  // Put any null nodes into enter.
  // Put any remaining data into enter.
  for (; i < dataLength; ++i) {
    if (node = group[i]) {
      node.__data__ = data[i];
      update[i] = node;
    } else {
      enter[i] = new EnterNode(parent, data[i]);
    }
  }

  // Put any non-null nodes that don’t fit into exit.
  for (; i < groupLength; ++i) {
    if (node = group[i]) {
      exit[i] = node;
    }
  }
}

function bindKey(parent, group, enter, update, exit, data, key) {
  var i,
      node,
      nodeByKeyValue = new Map,
      groupLength = group.length,
      dataLength = data.length,
      keyValues = new Array(groupLength),
      keyValue;

  // Compute the key for each node.
  // If multiple nodes have the same key, the duplicates are added to exit.
  for (i = 0; i < groupLength; ++i) {
    if (node = group[i]) {
      keyValues[i] = keyValue = key.call(node, node.__data__, i, group) + "";
      if (nodeByKeyValue.has(keyValue)) {
        exit[i] = node;
      } else {
        nodeByKeyValue.set(keyValue, node);
      }
    }
  }

  // Compute the key for each datum.
  // If there a node associated with this key, join and add it to update.
  // If there is not (or the key is a duplicate), add it to enter.
  for (i = 0; i < dataLength; ++i) {
    keyValue = key.call(parent, data[i], i, data) + "";
    if (node = nodeByKeyValue.get(keyValue)) {
      update[i] = node;
      node.__data__ = data[i];
      nodeByKeyValue.delete(keyValue);
    } else {
      enter[i] = new EnterNode(parent, data[i]);
    }
  }

  // Add any remaining nodes that were not bound to data to exit.
  for (i = 0; i < groupLength; ++i) {
    if ((node = group[i]) && (nodeByKeyValue.get(keyValues[i]) === node)) {
      exit[i] = node;
    }
  }
}

function datum(node) {
  return node.__data__;
}

function selection_data(value, key) {
  if (!arguments.length) return Array.from(this, datum);

  var bind = key ? bindKey : bindIndex,
      parents = this._parents,
      groups = this._groups;

  if (typeof value !== "function") value = constant$2(value);

  for (var m = groups.length, update = new Array(m), enter = new Array(m), exit = new Array(m), j = 0; j < m; ++j) {
    var parent = parents[j],
        group = groups[j],
        groupLength = group.length,
        data = arraylike(value.call(parent, parent && parent.__data__, j, parents)),
        dataLength = data.length,
        enterGroup = enter[j] = new Array(dataLength),
        updateGroup = update[j] = new Array(dataLength),
        exitGroup = exit[j] = new Array(groupLength);

    bind(parent, group, enterGroup, updateGroup, exitGroup, data, key);

    // Now connect the enter nodes to their following update node, such that
    // appendChild can insert the materialized enter node before this node,
    // rather than at the end of the parent node.
    for (var i0 = 0, i1 = 0, previous, next; i0 < dataLength; ++i0) {
      if (previous = enterGroup[i0]) {
        if (i0 >= i1) i1 = i0 + 1;
        while (!(next = updateGroup[i1]) && ++i1 < dataLength);
        previous._next = next || null;
      }
    }
  }

  update = new Selection$1(update, parents);
  update._enter = enter;
  update._exit = exit;
  return update;
}

// Given some data, this returns an array-like view of it: an object that
// exposes a length property and allows numeric indexing. Note that unlike
// selectAll, this isn’t worried about “live” collections because the resulting
// array will only be used briefly while data is being bound. (It is possible to
// cause the data to change while iterating by using a key function, but please
// don’t; we’d rather avoid a gratuitous copy.)
function arraylike(data) {
  return typeof data === "object" && "length" in data
    ? data // Array, TypedArray, NodeList, array-like
    : Array.from(data); // Map, Set, iterable, string, or anything else
}

function selection_exit() {
  return new Selection$1(this._exit || this._groups.map(sparse), this._parents);
}

function selection_join(onenter, onupdate, onexit) {
  var enter = this.enter(), update = this, exit = this.exit();
  if (typeof onenter === "function") {
    enter = onenter(enter);
    if (enter) enter = enter.selection();
  } else {
    enter = enter.append(onenter + "");
  }
  if (onupdate != null) {
    update = onupdate(update);
    if (update) update = update.selection();
  }
  if (onexit == null) exit.remove(); else onexit(exit);
  return enter && update ? enter.merge(update).order() : update;
}

function selection_merge(context) {
  var selection = context.selection ? context.selection() : context;

  for (var groups0 = this._groups, groups1 = selection._groups, m0 = groups0.length, m1 = groups1.length, m = Math.min(m0, m1), merges = new Array(m0), j = 0; j < m; ++j) {
    for (var group0 = groups0[j], group1 = groups1[j], n = group0.length, merge = merges[j] = new Array(n), node, i = 0; i < n; ++i) {
      if (node = group0[i] || group1[i]) {
        merge[i] = node;
      }
    }
  }

  for (; j < m0; ++j) {
    merges[j] = groups0[j];
  }

  return new Selection$1(merges, this._parents);
}

function selection_order() {

  for (var groups = this._groups, j = -1, m = groups.length; ++j < m;) {
    for (var group = groups[j], i = group.length - 1, next = group[i], node; --i >= 0;) {
      if (node = group[i]) {
        if (next && node.compareDocumentPosition(next) ^ 4) next.parentNode.insertBefore(node, next);
        next = node;
      }
    }
  }

  return this;
}

function selection_sort(compare) {
  if (!compare) compare = ascending;

  function compareNode(a, b) {
    return a && b ? compare(a.__data__, b.__data__) : !a - !b;
  }

  for (var groups = this._groups, m = groups.length, sortgroups = new Array(m), j = 0; j < m; ++j) {
    for (var group = groups[j], n = group.length, sortgroup = sortgroups[j] = new Array(n), node, i = 0; i < n; ++i) {
      if (node = group[i]) {
        sortgroup[i] = node;
      }
    }
    sortgroup.sort(compareNode);
  }

  return new Selection$1(sortgroups, this._parents).order();
}

function ascending(a, b) {
  return a < b ? -1 : a > b ? 1 : a >= b ? 0 : NaN;
}

function selection_call() {
  var callback = arguments[0];
  arguments[0] = this;
  callback.apply(null, arguments);
  return this;
}

function selection_nodes() {
  return Array.from(this);
}

function selection_node() {

  for (var groups = this._groups, j = 0, m = groups.length; j < m; ++j) {
    for (var group = groups[j], i = 0, n = group.length; i < n; ++i) {
      var node = group[i];
      if (node) return node;
    }
  }

  return null;
}

function selection_size() {
  let size = 0;
  for (const node of this) ++size; // eslint-disable-line no-unused-vars
  return size;
}

function selection_empty() {
  return !this.node();
}

function selection_each(callback) {

  for (var groups = this._groups, j = 0, m = groups.length; j < m; ++j) {
    for (var group = groups[j], i = 0, n = group.length, node; i < n; ++i) {
      if (node = group[i]) callback.call(node, node.__data__, i, group);
    }
  }

  return this;
}

function attrRemove$1(name) {
  return function() {
    this.removeAttribute(name);
  };
}

function attrRemoveNS$1(fullname) {
  return function() {
    this.removeAttributeNS(fullname.space, fullname.local);
  };
}

function attrConstant$1(name, value) {
  return function() {
    this.setAttribute(name, value);
  };
}

function attrConstantNS$1(fullname, value) {
  return function() {
    this.setAttributeNS(fullname.space, fullname.local, value);
  };
}

function attrFunction$1(name, value) {
  return function() {
    var v = value.apply(this, arguments);
    if (v == null) this.removeAttribute(name);
    else this.setAttribute(name, v);
  };
}

function attrFunctionNS$1(fullname, value) {
  return function() {
    var v = value.apply(this, arguments);
    if (v == null) this.removeAttributeNS(fullname.space, fullname.local);
    else this.setAttributeNS(fullname.space, fullname.local, v);
  };
}

function selection_attr(name, value) {
  var fullname = namespace(name);

  if (arguments.length < 2) {
    var node = this.node();
    return fullname.local
        ? node.getAttributeNS(fullname.space, fullname.local)
        : node.getAttribute(fullname);
  }

  return this.each((value == null
      ? (fullname.local ? attrRemoveNS$1 : attrRemove$1) : (typeof value === "function"
      ? (fullname.local ? attrFunctionNS$1 : attrFunction$1)
      : (fullname.local ? attrConstantNS$1 : attrConstant$1)))(fullname, value));
}

function defaultView(node) {
  return (node.ownerDocument && node.ownerDocument.defaultView) // node is a Node
      || (node.document && node) // node is a Window
      || node.defaultView; // node is a Document
}

function styleRemove$1(name) {
  return function() {
    this.style.removeProperty(name);
  };
}

function styleConstant$1(name, value, priority) {
  return function() {
    this.style.setProperty(name, value, priority);
  };
}

function styleFunction$1(name, value, priority) {
  return function() {
    var v = value.apply(this, arguments);
    if (v == null) this.style.removeProperty(name);
    else this.style.setProperty(name, v, priority);
  };
}

function selection_style(name, value, priority) {
  return arguments.length > 1
      ? this.each((value == null
            ? styleRemove$1 : typeof value === "function"
            ? styleFunction$1
            : styleConstant$1)(name, value, priority == null ? "" : priority))
      : styleValue(this.node(), name);
}

function styleValue(node, name) {
  return node.style.getPropertyValue(name)
      || defaultView(node).getComputedStyle(node, null).getPropertyValue(name);
}

function propertyRemove(name) {
  return function() {
    delete this[name];
  };
}

function propertyConstant(name, value) {
  return function() {
    this[name] = value;
  };
}

function propertyFunction(name, value) {
  return function() {
    var v = value.apply(this, arguments);
    if (v == null) delete this[name];
    else this[name] = v;
  };
}

function selection_property(name, value) {
  return arguments.length > 1
      ? this.each((value == null
          ? propertyRemove : typeof value === "function"
          ? propertyFunction
          : propertyConstant)(name, value))
      : this.node()[name];
}

function classArray(string) {
  return string.trim().split(/^|\s+/);
}

function classList(node) {
  return node.classList || new ClassList(node);
}

function ClassList(node) {
  this._node = node;
  this._names = classArray(node.getAttribute("class") || "");
}

ClassList.prototype = {
  add: function(name) {
    var i = this._names.indexOf(name);
    if (i < 0) {
      this._names.push(name);
      this._node.setAttribute("class", this._names.join(" "));
    }
  },
  remove: function(name) {
    var i = this._names.indexOf(name);
    if (i >= 0) {
      this._names.splice(i, 1);
      this._node.setAttribute("class", this._names.join(" "));
    }
  },
  contains: function(name) {
    return this._names.indexOf(name) >= 0;
  }
};

function classedAdd(node, names) {
  var list = classList(node), i = -1, n = names.length;
  while (++i < n) list.add(names[i]);
}

function classedRemove(node, names) {
  var list = classList(node), i = -1, n = names.length;
  while (++i < n) list.remove(names[i]);
}

function classedTrue(names) {
  return function() {
    classedAdd(this, names);
  };
}

function classedFalse(names) {
  return function() {
    classedRemove(this, names);
  };
}

function classedFunction(names, value) {
  return function() {
    (value.apply(this, arguments) ? classedAdd : classedRemove)(this, names);
  };
}

function selection_classed(name, value) {
  var names = classArray(name + "");

  if (arguments.length < 2) {
    var list = classList(this.node()), i = -1, n = names.length;
    while (++i < n) if (!list.contains(names[i])) return false;
    return true;
  }

  return this.each((typeof value === "function"
      ? classedFunction : value
      ? classedTrue
      : classedFalse)(names, value));
}

function textRemove() {
  this.textContent = "";
}

function textConstant$1(value) {
  return function() {
    this.textContent = value;
  };
}

function textFunction$1(value) {
  return function() {
    var v = value.apply(this, arguments);
    this.textContent = v == null ? "" : v;
  };
}

function selection_text(value) {
  return arguments.length
      ? this.each(value == null
          ? textRemove : (typeof value === "function"
          ? textFunction$1
          : textConstant$1)(value))
      : this.node().textContent;
}

function htmlRemove() {
  this.innerHTML = "";
}

function htmlConstant(value) {
  return function() {
    this.innerHTML = value;
  };
}

function htmlFunction(value) {
  return function() {
    var v = value.apply(this, arguments);
    this.innerHTML = v == null ? "" : v;
  };
}

function selection_html(value) {
  return arguments.length
      ? this.each(value == null
          ? htmlRemove : (typeof value === "function"
          ? htmlFunction
          : htmlConstant)(value))
      : this.node().innerHTML;
}

function raise() {
  if (this.nextSibling) this.parentNode.appendChild(this);
}

function selection_raise() {
  return this.each(raise);
}

function lower() {
  if (this.previousSibling) this.parentNode.insertBefore(this, this.parentNode.firstChild);
}

function selection_lower() {
  return this.each(lower);
}

function selection_append(name) {
  var create = typeof name === "function" ? name : creator(name);
  return this.select(function() {
    return this.appendChild(create.apply(this, arguments));
  });
}

function constantNull() {
  return null;
}

function selection_insert(name, before) {
  var create = typeof name === "function" ? name : creator(name),
      select = before == null ? constantNull : typeof before === "function" ? before : selector(before);
  return this.select(function() {
    return this.insertBefore(create.apply(this, arguments), select.apply(this, arguments) || null);
  });
}

function remove() {
  var parent = this.parentNode;
  if (parent) parent.removeChild(this);
}

function selection_remove() {
  return this.each(remove);
}

function selection_cloneShallow() {
  var clone = this.cloneNode(false), parent = this.parentNode;
  return parent ? parent.insertBefore(clone, this.nextSibling) : clone;
}

function selection_cloneDeep() {
  var clone = this.cloneNode(true), parent = this.parentNode;
  return parent ? parent.insertBefore(clone, this.nextSibling) : clone;
}

function selection_clone(deep) {
  return this.select(deep ? selection_cloneDeep : selection_cloneShallow);
}

function selection_datum(value) {
  return arguments.length
      ? this.property("__data__", value)
      : this.node().__data__;
}

function contextListener(listener) {
  return function(event) {
    listener.call(this, event, this.__data__);
  };
}

function parseTypenames$1(typenames) {
  return typenames.trim().split(/^|\s+/).map(function(t) {
    var name = "", i = t.indexOf(".");
    if (i >= 0) name = t.slice(i + 1), t = t.slice(0, i);
    return {type: t, name: name};
  });
}

function onRemove(typename) {
  return function() {
    var on = this.__on;
    if (!on) return;
    for (var j = 0, i = -1, m = on.length, o; j < m; ++j) {
      if (o = on[j], (!typename.type || o.type === typename.type) && o.name === typename.name) {
        this.removeEventListener(o.type, o.listener, o.options);
      } else {
        on[++i] = o;
      }
    }
    if (++i) on.length = i;
    else delete this.__on;
  };
}

function onAdd(typename, value, options) {
  return function() {
    var on = this.__on, o, listener = contextListener(value);
    if (on) for (var j = 0, m = on.length; j < m; ++j) {
      if ((o = on[j]).type === typename.type && o.name === typename.name) {
        this.removeEventListener(o.type, o.listener, o.options);
        this.addEventListener(o.type, o.listener = listener, o.options = options);
        o.value = value;
        return;
      }
    }
    this.addEventListener(typename.type, listener, options);
    o = {type: typename.type, name: typename.name, value: value, listener: listener, options: options};
    if (!on) this.__on = [o];
    else on.push(o);
  };
}

function selection_on(typename, value, options) {
  var typenames = parseTypenames$1(typename + ""), i, n = typenames.length, t;

  if (arguments.length < 2) {
    var on = this.node().__on;
    if (on) for (var j = 0, m = on.length, o; j < m; ++j) {
      for (i = 0, o = on[j]; i < n; ++i) {
        if ((t = typenames[i]).type === o.type && t.name === o.name) {
          return o.value;
        }
      }
    }
    return;
  }

  on = value ? onAdd : onRemove;
  for (i = 0; i < n; ++i) this.each(on(typenames[i], value, options));
  return this;
}

function dispatchEvent(node, type, params) {
  var window = defaultView(node),
      event = window.CustomEvent;

  if (typeof event === "function") {
    event = new event(type, params);
  } else {
    event = window.document.createEvent("Event");
    if (params) event.initEvent(type, params.bubbles, params.cancelable), event.detail = params.detail;
    else event.initEvent(type, false, false);
  }

  node.dispatchEvent(event);
}

function dispatchConstant(type, params) {
  return function() {
    return dispatchEvent(this, type, params);
  };
}

function dispatchFunction(type, params) {
  return function() {
    return dispatchEvent(this, type, params.apply(this, arguments));
  };
}

function selection_dispatch(type, params) {
  return this.each((typeof params === "function"
      ? dispatchFunction
      : dispatchConstant)(type, params));
}

function* selection_iterator() {
  for (var groups = this._groups, j = 0, m = groups.length; j < m; ++j) {
    for (var group = groups[j], i = 0, n = group.length, node; i < n; ++i) {
      if (node = group[i]) yield node;
    }
  }
}

var root = [null];

function Selection$1(groups, parents) {
  this._groups = groups;
  this._parents = parents;
}

function selection() {
  return new Selection$1([[document.documentElement]], root);
}

function selection_selection() {
  return this;
}

Selection$1.prototype = selection.prototype = {
  constructor: Selection$1,
  select: selection_select,
  selectAll: selection_selectAll,
  selectChild: selection_selectChild,
  selectChildren: selection_selectChildren,
  filter: selection_filter,
  data: selection_data,
  enter: selection_enter,
  exit: selection_exit,
  join: selection_join,
  merge: selection_merge,
  selection: selection_selection,
  order: selection_order,
  sort: selection_sort,
  call: selection_call,
  nodes: selection_nodes,
  node: selection_node,
  size: selection_size,
  empty: selection_empty,
  each: selection_each,
  attr: selection_attr,
  style: selection_style,
  property: selection_property,
  classed: selection_classed,
  text: selection_text,
  html: selection_html,
  raise: selection_raise,
  lower: selection_lower,
  append: selection_append,
  insert: selection_insert,
  remove: selection_remove,
  clone: selection_clone,
  datum: selection_datum,
  on: selection_on,
  dispatch: selection_dispatch,
  [Symbol.iterator]: selection_iterator
};

function select(selector) {
  return typeof selector === "string"
      ? new Selection$1([[document.querySelector(selector)]], [document.documentElement])
      : new Selection$1([[selector]], root);
}

function create$1(name) {
  return select(creator(name).call(document.documentElement));
}

function sourceEvent(event) {
  let sourceEvent;
  while (sourceEvent = event.sourceEvent) event = sourceEvent;
  return event;
}

function pointer(event, node) {
  event = sourceEvent(event);
  if (node === undefined) node = event.currentTarget;
  if (node) {
    var svg = node.ownerSVGElement || node;
    if (svg.createSVGPoint) {
      var point = svg.createSVGPoint();
      point.x = event.clientX, point.y = event.clientY;
      point = point.matrixTransform(node.getScreenCTM().inverse());
      return [point.x, point.y];
    }
    if (node.getBoundingClientRect) {
      var rect = node.getBoundingClientRect();
      return [event.clientX - rect.left - node.clientLeft, event.clientY - rect.top - node.clientTop];
    }
  }
  return [event.pageX, event.pageY];
}

var noop = {value: () => {}};

function dispatch() {
  for (var i = 0, n = arguments.length, _ = {}, t; i < n; ++i) {
    if (!(t = arguments[i] + "") || (t in _) || /[\s.]/.test(t)) throw new Error("illegal type: " + t);
    _[t] = [];
  }
  return new Dispatch(_);
}

function Dispatch(_) {
  this._ = _;
}

function parseTypenames(typenames, types) {
  return typenames.trim().split(/^|\s+/).map(function(t) {
    var name = "", i = t.indexOf(".");
    if (i >= 0) name = t.slice(i + 1), t = t.slice(0, i);
    if (t && !types.hasOwnProperty(t)) throw new Error("unknown type: " + t);
    return {type: t, name: name};
  });
}

Dispatch.prototype = dispatch.prototype = {
  constructor: Dispatch,
  on: function(typename, callback) {
    var _ = this._,
        T = parseTypenames(typename + "", _),
        t,
        i = -1,
        n = T.length;

    // If no callback was specified, return the callback of the given type and name.
    if (arguments.length < 2) {
      while (++i < n) if ((t = (typename = T[i]).type) && (t = get$1(_[t], typename.name))) return t;
      return;
    }

    // If a type was specified, set the callback for the given type and name.
    // Otherwise, if a null callback was specified, remove callbacks of the given name.
    if (callback != null && typeof callback !== "function") throw new Error("invalid callback: " + callback);
    while (++i < n) {
      if (t = (typename = T[i]).type) _[t] = set$1(_[t], typename.name, callback);
      else if (callback == null) for (t in _) _[t] = set$1(_[t], typename.name, null);
    }

    return this;
  },
  copy: function() {
    var copy = {}, _ = this._;
    for (var t in _) copy[t] = _[t].slice();
    return new Dispatch(copy);
  },
  call: function(type, that) {
    if ((n = arguments.length - 2) > 0) for (var args = new Array(n), i = 0, n, t; i < n; ++i) args[i] = arguments[i + 2];
    if (!this._.hasOwnProperty(type)) throw new Error("unknown type: " + type);
    for (t = this._[type], i = 0, n = t.length; i < n; ++i) t[i].value.apply(that, args);
  },
  apply: function(type, that, args) {
    if (!this._.hasOwnProperty(type)) throw new Error("unknown type: " + type);
    for (var t = this._[type], i = 0, n = t.length; i < n; ++i) t[i].value.apply(that, args);
  }
};

function get$1(type, name) {
  for (var i = 0, n = type.length, c; i < n; ++i) {
    if ((c = type[i]).name === name) {
      return c.value;
    }
  }
}

function set$1(type, name, callback) {
  for (var i = 0, n = type.length; i < n; ++i) {
    if (type[i].name === name) {
      type[i] = noop, type = type.slice(0, i).concat(type.slice(i + 1));
      break;
    }
  }
  if (callback != null) type.push({name: name, value: callback});
  return type;
}

var frame = 0, // is an animation frame pending?
    timeout$1 = 0, // is a timeout pending?
    interval = 0, // are any timers active?
    pokeDelay = 1000, // how frequently we check for clock skew
    taskHead,
    taskTail,
    clockLast = 0,
    clockNow = 0,
    clockSkew = 0,
    clock = typeof performance === "object" && performance.now ? performance : Date,
    setFrame = typeof window === "object" && window.requestAnimationFrame ? window.requestAnimationFrame.bind(window) : function(f) { setTimeout(f, 17); };

function now() {
  return clockNow || (setFrame(clearNow), clockNow = clock.now() + clockSkew);
}

function clearNow() {
  clockNow = 0;
}

function Timer() {
  this._call =
  this._time =
  this._next = null;
}

Timer.prototype = timer.prototype = {
  constructor: Timer,
  restart: function(callback, delay, time) {
    if (typeof callback !== "function") throw new TypeError("callback is not a function");
    time = (time == null ? now() : +time) + (delay == null ? 0 : +delay);
    if (!this._next && taskTail !== this) {
      if (taskTail) taskTail._next = this;
      else taskHead = this;
      taskTail = this;
    }
    this._call = callback;
    this._time = time;
    sleep();
  },
  stop: function() {
    if (this._call) {
      this._call = null;
      this._time = Infinity;
      sleep();
    }
  }
};

function timer(callback, delay, time) {
  var t = new Timer;
  t.restart(callback, delay, time);
  return t;
}

function timerFlush() {
  now(); // Get the current time, if not already set.
  ++frame; // Pretend we’ve set an alarm, if we haven’t already.
  var t = taskHead, e;
  while (t) {
    if ((e = clockNow - t._time) >= 0) t._call.call(undefined, e);
    t = t._next;
  }
  --frame;
}

function wake() {
  clockNow = (clockLast = clock.now()) + clockSkew;
  frame = timeout$1 = 0;
  try {
    timerFlush();
  } finally {
    frame = 0;
    nap();
    clockNow = 0;
  }
}

function poke() {
  var now = clock.now(), delay = now - clockLast;
  if (delay > pokeDelay) clockSkew -= delay, clockLast = now;
}

function nap() {
  var t0, t1 = taskHead, t2, time = Infinity;
  while (t1) {
    if (t1._call) {
      if (time > t1._time) time = t1._time;
      t0 = t1, t1 = t1._next;
    } else {
      t2 = t1._next, t1._next = null;
      t1 = t0 ? t0._next = t2 : taskHead = t2;
    }
  }
  taskTail = t0;
  sleep(time);
}

function sleep(time) {
  if (frame) return; // Soonest alarm already set, or will be.
  if (timeout$1) timeout$1 = clearTimeout(timeout$1);
  var delay = time - clockNow; // Strictly less than if we recomputed clockNow.
  if (delay > 24) {
    if (time < Infinity) timeout$1 = setTimeout(wake, time - clock.now() - clockSkew);
    if (interval) interval = clearInterval(interval);
  } else {
    if (!interval) clockLast = clock.now(), interval = setInterval(poke, pokeDelay);
    frame = 1, setFrame(wake);
  }
}

function timeout(callback, delay, time) {
  var t = new Timer;
  delay = delay == null ? 0 : +delay;
  t.restart(elapsed => {
    t.stop();
    callback(elapsed + delay);
  }, delay, time);
  return t;
}

var emptyOn = dispatch("start", "end", "cancel", "interrupt");
var emptyTween = [];

var CREATED = 0;
var SCHEDULED = 1;
var STARTING = 2;
var STARTED = 3;
var RUNNING = 4;
var ENDING = 5;
var ENDED = 6;

function schedule(node, name, id, index, group, timing) {
  var schedules = node.__transition;
  if (!schedules) node.__transition = {};
  else if (id in schedules) return;
  create(node, id, {
    name: name,
    index: index, // For context during callback.
    group: group, // For context during callback.
    on: emptyOn,
    tween: emptyTween,
    time: timing.time,
    delay: timing.delay,
    duration: timing.duration,
    ease: timing.ease,
    timer: null,
    state: CREATED
  });
}

function init(node, id) {
  var schedule = get(node, id);
  if (schedule.state > CREATED) throw new Error("too late; already scheduled");
  return schedule;
}

function set(node, id) {
  var schedule = get(node, id);
  if (schedule.state > STARTED) throw new Error("too late; already running");
  return schedule;
}

function get(node, id) {
  var schedule = node.__transition;
  if (!schedule || !(schedule = schedule[id])) throw new Error("transition not found");
  return schedule;
}

function create(node, id, self) {
  var schedules = node.__transition,
      tween;

  // Initialize the self timer when the transition is created.
  // Note the actual delay is not known until the first callback!
  schedules[id] = self;
  self.timer = timer(schedule, 0, self.time);

  function schedule(elapsed) {
    self.state = SCHEDULED;
    self.timer.restart(start, self.delay, self.time);

    // If the elapsed delay is less than our first sleep, start immediately.
    if (self.delay <= elapsed) start(elapsed - self.delay);
  }

  function start(elapsed) {
    var i, j, n, o;

    // If the state is not SCHEDULED, then we previously errored on start.
    if (self.state !== SCHEDULED) return stop();

    for (i in schedules) {
      o = schedules[i];
      if (o.name !== self.name) continue;

      // While this element already has a starting transition during this frame,
      // defer starting an interrupting transition until that transition has a
      // chance to tick (and possibly end); see d3/d3-transition#54!
      if (o.state === STARTED) return timeout(start);

      // Interrupt the active transition, if any.
      if (o.state === RUNNING) {
        o.state = ENDED;
        o.timer.stop();
        o.on.call("interrupt", node, node.__data__, o.index, o.group);
        delete schedules[i];
      }

      // Cancel any pre-empted transitions.
      else if (+i < id) {
        o.state = ENDED;
        o.timer.stop();
        o.on.call("cancel", node, node.__data__, o.index, o.group);
        delete schedules[i];
      }
    }

    // Defer the first tick to end of the current frame; see d3/d3#1576.
    // Note the transition may be canceled after start and before the first tick!
    // Note this must be scheduled before the start event; see d3/d3-transition#16!
    // Assuming this is successful, subsequent callbacks go straight to tick.
    timeout(function() {
      if (self.state === STARTED) {
        self.state = RUNNING;
        self.timer.restart(tick, self.delay, self.time);
        tick(elapsed);
      }
    });

    // Dispatch the start event.
    // Note this must be done before the tween are initialized.
    self.state = STARTING;
    self.on.call("start", node, node.__data__, self.index, self.group);
    if (self.state !== STARTING) return; // interrupted
    self.state = STARTED;

    // Initialize the tween, deleting null tween.
    tween = new Array(n = self.tween.length);
    for (i = 0, j = -1; i < n; ++i) {
      if (o = self.tween[i].value.call(node, node.__data__, self.index, self.group)) {
        tween[++j] = o;
      }
    }
    tween.length = j + 1;
  }

  function tick(elapsed) {
    var t = elapsed < self.duration ? self.ease.call(null, elapsed / self.duration) : (self.timer.restart(stop), self.state = ENDING, 1),
        i = -1,
        n = tween.length;

    while (++i < n) {
      tween[i].call(node, t);
    }

    // Dispatch the end event.
    if (self.state === ENDING) {
      self.on.call("end", node, node.__data__, self.index, self.group);
      stop();
    }
  }

  function stop() {
    self.state = ENDED;
    self.timer.stop();
    delete schedules[id];
    for (var i in schedules) return; // eslint-disable-line no-unused-vars
    delete node.__transition;
  }
}

function interrupt(node, name) {
  var schedules = node.__transition,
      schedule,
      active,
      empty = true,
      i;

  if (!schedules) return;

  name = name == null ? null : name + "";

  for (i in schedules) {
    if ((schedule = schedules[i]).name !== name) { empty = false; continue; }
    active = schedule.state > STARTING && schedule.state < ENDING;
    schedule.state = ENDED;
    schedule.timer.stop();
    schedule.on.call(active ? "interrupt" : "cancel", node, node.__data__, schedule.index, schedule.group);
    delete schedules[i];
  }

  if (empty) delete node.__transition;
}

function selection_interrupt(name) {
  return this.each(function() {
    interrupt(this, name);
  });
}

function tweenRemove(id, name) {
  var tween0, tween1;
  return function() {
    var schedule = set(this, id),
        tween = schedule.tween;

    // If this node shared tween with the previous node,
    // just assign the updated shared tween and we’re done!
    // Otherwise, copy-on-write.
    if (tween !== tween0) {
      tween1 = tween0 = tween;
      for (var i = 0, n = tween1.length; i < n; ++i) {
        if (tween1[i].name === name) {
          tween1 = tween1.slice();
          tween1.splice(i, 1);
          break;
        }
      }
    }

    schedule.tween = tween1;
  };
}

function tweenFunction(id, name, value) {
  var tween0, tween1;
  if (typeof value !== "function") throw new Error;
  return function() {
    var schedule = set(this, id),
        tween = schedule.tween;

    // If this node shared tween with the previous node,
    // just assign the updated shared tween and we’re done!
    // Otherwise, copy-on-write.
    if (tween !== tween0) {
      tween1 = (tween0 = tween).slice();
      for (var t = {name: name, value: value}, i = 0, n = tween1.length; i < n; ++i) {
        if (tween1[i].name === name) {
          tween1[i] = t;
          break;
        }
      }
      if (i === n) tween1.push(t);
    }

    schedule.tween = tween1;
  };
}

function transition_tween(name, value) {
  var id = this._id;

  name += "";

  if (arguments.length < 2) {
    var tween = get(this.node(), id).tween;
    for (var i = 0, n = tween.length, t; i < n; ++i) {
      if ((t = tween[i]).name === name) {
        return t.value;
      }
    }
    return null;
  }

  return this.each((value == null ? tweenRemove : tweenFunction)(id, name, value));
}

function tweenValue(transition, name, value) {
  var id = transition._id;

  transition.each(function() {
    var schedule = set(this, id);
    (schedule.value || (schedule.value = {}))[name] = value.apply(this, arguments);
  });

  return function(node) {
    return get(node, id).value[name];
  };
}

function interpolate(a, b) {
  var c;
  return (typeof b === "number" ? interpolateNumber$1
      : b instanceof color ? interpolateRgb
      : (c = color(b)) ? (b = c, interpolateRgb)
      : interpolateString)(a, b);
}

function attrRemove(name) {
  return function() {
    this.removeAttribute(name);
  };
}

function attrRemoveNS(fullname) {
  return function() {
    this.removeAttributeNS(fullname.space, fullname.local);
  };
}

function attrConstant(name, interpolate, value1) {
  var string00,
      string1 = value1 + "",
      interpolate0;
  return function() {
    var string0 = this.getAttribute(name);
    return string0 === string1 ? null
        : string0 === string00 ? interpolate0
        : interpolate0 = interpolate(string00 = string0, value1);
  };
}

function attrConstantNS(fullname, interpolate, value1) {
  var string00,
      string1 = value1 + "",
      interpolate0;
  return function() {
    var string0 = this.getAttributeNS(fullname.space, fullname.local);
    return string0 === string1 ? null
        : string0 === string00 ? interpolate0
        : interpolate0 = interpolate(string00 = string0, value1);
  };
}

function attrFunction(name, interpolate, value) {
  var string00,
      string10,
      interpolate0;
  return function() {
    var string0, value1 = value(this), string1;
    if (value1 == null) return void this.removeAttribute(name);
    string0 = this.getAttribute(name);
    string1 = value1 + "";
    return string0 === string1 ? null
        : string0 === string00 && string1 === string10 ? interpolate0
        : (string10 = string1, interpolate0 = interpolate(string00 = string0, value1));
  };
}

function attrFunctionNS(fullname, interpolate, value) {
  var string00,
      string10,
      interpolate0;
  return function() {
    var string0, value1 = value(this), string1;
    if (value1 == null) return void this.removeAttributeNS(fullname.space, fullname.local);
    string0 = this.getAttributeNS(fullname.space, fullname.local);
    string1 = value1 + "";
    return string0 === string1 ? null
        : string0 === string00 && string1 === string10 ? interpolate0
        : (string10 = string1, interpolate0 = interpolate(string00 = string0, value1));
  };
}

function transition_attr(name, value) {
  var fullname = namespace(name), i = fullname === "transform" ? interpolateTransformSvg : interpolate;
  return this.attrTween(name, typeof value === "function"
      ? (fullname.local ? attrFunctionNS : attrFunction)(fullname, i, tweenValue(this, "attr." + name, value))
      : value == null ? (fullname.local ? attrRemoveNS : attrRemove)(fullname)
      : (fullname.local ? attrConstantNS : attrConstant)(fullname, i, value));
}

function attrInterpolate(name, i) {
  return function(t) {
    this.setAttribute(name, i.call(this, t));
  };
}

function attrInterpolateNS(fullname, i) {
  return function(t) {
    this.setAttributeNS(fullname.space, fullname.local, i.call(this, t));
  };
}

function attrTweenNS(fullname, value) {
  var t0, i0;
  function tween() {
    var i = value.apply(this, arguments);
    if (i !== i0) t0 = (i0 = i) && attrInterpolateNS(fullname, i);
    return t0;
  }
  tween._value = value;
  return tween;
}

function attrTween(name, value) {
  var t0, i0;
  function tween() {
    var i = value.apply(this, arguments);
    if (i !== i0) t0 = (i0 = i) && attrInterpolate(name, i);
    return t0;
  }
  tween._value = value;
  return tween;
}

function transition_attrTween(name, value) {
  var key = "attr." + name;
  if (arguments.length < 2) return (key = this.tween(key)) && key._value;
  if (value == null) return this.tween(key, null);
  if (typeof value !== "function") throw new Error;
  var fullname = namespace(name);
  return this.tween(key, (fullname.local ? attrTweenNS : attrTween)(fullname, value));
}

function delayFunction(id, value) {
  return function() {
    init(this, id).delay = +value.apply(this, arguments);
  };
}

function delayConstant(id, value) {
  return value = +value, function() {
    init(this, id).delay = value;
  };
}

function transition_delay(value) {
  var id = this._id;

  return arguments.length
      ? this.each((typeof value === "function"
          ? delayFunction
          : delayConstant)(id, value))
      : get(this.node(), id).delay;
}

function durationFunction(id, value) {
  return function() {
    set(this, id).duration = +value.apply(this, arguments);
  };
}

function durationConstant(id, value) {
  return value = +value, function() {
    set(this, id).duration = value;
  };
}

function transition_duration(value) {
  var id = this._id;

  return arguments.length
      ? this.each((typeof value === "function"
          ? durationFunction
          : durationConstant)(id, value))
      : get(this.node(), id).duration;
}

function easeConstant(id, value) {
  if (typeof value !== "function") throw new Error;
  return function() {
    set(this, id).ease = value;
  };
}

function transition_ease(value) {
  var id = this._id;

  return arguments.length
      ? this.each(easeConstant(id, value))
      : get(this.node(), id).ease;
}

function easeVarying(id, value) {
  return function() {
    var v = value.apply(this, arguments);
    if (typeof v !== "function") throw new Error;
    set(this, id).ease = v;
  };
}

function transition_easeVarying(value) {
  if (typeof value !== "function") throw new Error;
  return this.each(easeVarying(this._id, value));
}

function transition_filter(match) {
  if (typeof match !== "function") match = matcher(match);

  for (var groups = this._groups, m = groups.length, subgroups = new Array(m), j = 0; j < m; ++j) {
    for (var group = groups[j], n = group.length, subgroup = subgroups[j] = [], node, i = 0; i < n; ++i) {
      if ((node = group[i]) && match.call(node, node.__data__, i, group)) {
        subgroup.push(node);
      }
    }
  }

  return new Transition(subgroups, this._parents, this._name, this._id);
}

function transition_merge(transition) {
  if (transition._id !== this._id) throw new Error;

  for (var groups0 = this._groups, groups1 = transition._groups, m0 = groups0.length, m1 = groups1.length, m = Math.min(m0, m1), merges = new Array(m0), j = 0; j < m; ++j) {
    for (var group0 = groups0[j], group1 = groups1[j], n = group0.length, merge = merges[j] = new Array(n), node, i = 0; i < n; ++i) {
      if (node = group0[i] || group1[i]) {
        merge[i] = node;
      }
    }
  }

  for (; j < m0; ++j) {
    merges[j] = groups0[j];
  }

  return new Transition(merges, this._parents, this._name, this._id);
}

function start(name) {
  return (name + "").trim().split(/^|\s+/).every(function(t) {
    var i = t.indexOf(".");
    if (i >= 0) t = t.slice(0, i);
    return !t || t === "start";
  });
}

function onFunction(id, name, listener) {
  var on0, on1, sit = start(name) ? init : set;
  return function() {
    var schedule = sit(this, id),
        on = schedule.on;

    // If this node shared a dispatch with the previous node,
    // just assign the updated shared dispatch and we’re done!
    // Otherwise, copy-on-write.
    if (on !== on0) (on1 = (on0 = on).copy()).on(name, listener);

    schedule.on = on1;
  };
}

function transition_on(name, listener) {
  var id = this._id;

  return arguments.length < 2
      ? get(this.node(), id).on.on(name)
      : this.each(onFunction(id, name, listener));
}

function removeFunction(id) {
  return function() {
    var parent = this.parentNode;
    for (var i in this.__transition) if (+i !== id) return;
    if (parent) parent.removeChild(this);
  };
}

function transition_remove() {
  return this.on("end.remove", removeFunction(this._id));
}

function transition_select(select) {
  var name = this._name,
      id = this._id;

  if (typeof select !== "function") select = selector(select);

  for (var groups = this._groups, m = groups.length, subgroups = new Array(m), j = 0; j < m; ++j) {
    for (var group = groups[j], n = group.length, subgroup = subgroups[j] = new Array(n), node, subnode, i = 0; i < n; ++i) {
      if ((node = group[i]) && (subnode = select.call(node, node.__data__, i, group))) {
        if ("__data__" in node) subnode.__data__ = node.__data__;
        subgroup[i] = subnode;
        schedule(subgroup[i], name, id, i, subgroup, get(node, id));
      }
    }
  }

  return new Transition(subgroups, this._parents, name, id);
}

function transition_selectAll(select) {
  var name = this._name,
      id = this._id;

  if (typeof select !== "function") select = selectorAll(select);

  for (var groups = this._groups, m = groups.length, subgroups = [], parents = [], j = 0; j < m; ++j) {
    for (var group = groups[j], n = group.length, node, i = 0; i < n; ++i) {
      if (node = group[i]) {
        for (var children = select.call(node, node.__data__, i, group), child, inherit = get(node, id), k = 0, l = children.length; k < l; ++k) {
          if (child = children[k]) {
            schedule(child, name, id, k, children, inherit);
          }
        }
        subgroups.push(children);
        parents.push(node);
      }
    }
  }

  return new Transition(subgroups, parents, name, id);
}

var Selection = selection.prototype.constructor;

function transition_selection() {
  return new Selection(this._groups, this._parents);
}

function styleNull(name, interpolate) {
  var string00,
      string10,
      interpolate0;
  return function() {
    var string0 = styleValue(this, name),
        string1 = (this.style.removeProperty(name), styleValue(this, name));
    return string0 === string1 ? null
        : string0 === string00 && string1 === string10 ? interpolate0
        : interpolate0 = interpolate(string00 = string0, string10 = string1);
  };
}

function styleRemove(name) {
  return function() {
    this.style.removeProperty(name);
  };
}

function styleConstant(name, interpolate, value1) {
  var string00,
      string1 = value1 + "",
      interpolate0;
  return function() {
    var string0 = styleValue(this, name);
    return string0 === string1 ? null
        : string0 === string00 ? interpolate0
        : interpolate0 = interpolate(string00 = string0, value1);
  };
}

function styleFunction(name, interpolate, value) {
  var string00,
      string10,
      interpolate0;
  return function() {
    var string0 = styleValue(this, name),
        value1 = value(this),
        string1 = value1 + "";
    if (value1 == null) string1 = value1 = (this.style.removeProperty(name), styleValue(this, name));
    return string0 === string1 ? null
        : string0 === string00 && string1 === string10 ? interpolate0
        : (string10 = string1, interpolate0 = interpolate(string00 = string0, value1));
  };
}

function styleMaybeRemove(id, name) {
  var on0, on1, listener0, key = "style." + name, event = "end." + key, remove;
  return function() {
    var schedule = set(this, id),
        on = schedule.on,
        listener = schedule.value[key] == null ? remove || (remove = styleRemove(name)) : undefined;

    // If this node shared a dispatch with the previous node,
    // just assign the updated shared dispatch and we’re done!
    // Otherwise, copy-on-write.
    if (on !== on0 || listener0 !== listener) (on1 = (on0 = on).copy()).on(event, listener0 = listener);

    schedule.on = on1;
  };
}

function transition_style(name, value, priority) {
  var i = (name += "") === "transform" ? interpolateTransformCss : interpolate;
  return value == null ? this
      .styleTween(name, styleNull(name, i))
      .on("end.style." + name, styleRemove(name))
    : typeof value === "function" ? this
      .styleTween(name, styleFunction(name, i, tweenValue(this, "style." + name, value)))
      .each(styleMaybeRemove(this._id, name))
    : this
      .styleTween(name, styleConstant(name, i, value), priority)
      .on("end.style." + name, null);
}

function styleInterpolate(name, i, priority) {
  return function(t) {
    this.style.setProperty(name, i.call(this, t), priority);
  };
}

function styleTween(name, value, priority) {
  var t, i0;
  function tween() {
    var i = value.apply(this, arguments);
    if (i !== i0) t = (i0 = i) && styleInterpolate(name, i, priority);
    return t;
  }
  tween._value = value;
  return tween;
}

function transition_styleTween(name, value, priority) {
  var key = "style." + (name += "");
  if (arguments.length < 2) return (key = this.tween(key)) && key._value;
  if (value == null) return this.tween(key, null);
  if (typeof value !== "function") throw new Error;
  return this.tween(key, styleTween(name, value, priority == null ? "" : priority));
}

function textConstant(value) {
  return function() {
    this.textContent = value;
  };
}

function textFunction(value) {
  return function() {
    var value1 = value(this);
    this.textContent = value1 == null ? "" : value1;
  };
}

function transition_text(value) {
  return this.tween("text", typeof value === "function"
      ? textFunction(tweenValue(this, "text", value))
      : textConstant(value == null ? "" : value + ""));
}

function textInterpolate(i) {
  return function(t) {
    this.textContent = i.call(this, t);
  };
}

function textTween(value) {
  var t0, i0;
  function tween() {
    var i = value.apply(this, arguments);
    if (i !== i0) t0 = (i0 = i) && textInterpolate(i);
    return t0;
  }
  tween._value = value;
  return tween;
}

function transition_textTween(value) {
  var key = "text";
  if (arguments.length < 1) return (key = this.tween(key)) && key._value;
  if (value == null) return this.tween(key, null);
  if (typeof value !== "function") throw new Error;
  return this.tween(key, textTween(value));
}

function transition_transition() {
  var name = this._name,
      id0 = this._id,
      id1 = newId();

  for (var groups = this._groups, m = groups.length, j = 0; j < m; ++j) {
    for (var group = groups[j], n = group.length, node, i = 0; i < n; ++i) {
      if (node = group[i]) {
        var inherit = get(node, id0);
        schedule(node, name, id1, i, group, {
          time: inherit.time + inherit.delay + inherit.duration,
          delay: 0,
          duration: inherit.duration,
          ease: inherit.ease
        });
      }
    }
  }

  return new Transition(groups, this._parents, name, id1);
}

function transition_end() {
  var on0, on1, that = this, id = that._id, size = that.size();
  return new Promise(function(resolve, reject) {
    var cancel = {value: reject},
        end = {value: function() { if (--size === 0) resolve(); }};

    that.each(function() {
      var schedule = set(this, id),
          on = schedule.on;

      // If this node shared a dispatch with the previous node,
      // just assign the updated shared dispatch and we’re done!
      // Otherwise, copy-on-write.
      if (on !== on0) {
        on1 = (on0 = on).copy();
        on1._.cancel.push(cancel);
        on1._.interrupt.push(cancel);
        on1._.end.push(end);
      }

      schedule.on = on1;
    });

    // The selection was empty, resolve end immediately
    if (size === 0) resolve();
  });
}

var id = 0;

function Transition(groups, parents, name, id) {
  this._groups = groups;
  this._parents = parents;
  this._name = name;
  this._id = id;
}

function transition(name) {
  return selection().transition(name);
}

function newId() {
  return ++id;
}

var selection_prototype = selection.prototype;

Transition.prototype = transition.prototype = {
  constructor: Transition,
  select: transition_select,
  selectAll: transition_selectAll,
  selectChild: selection_prototype.selectChild,
  selectChildren: selection_prototype.selectChildren,
  filter: transition_filter,
  merge: transition_merge,
  selection: transition_selection,
  transition: transition_transition,
  call: selection_prototype.call,
  nodes: selection_prototype.nodes,
  node: selection_prototype.node,
  size: selection_prototype.size,
  empty: selection_prototype.empty,
  each: selection_prototype.each,
  on: transition_on,
  attr: transition_attr,
  attrTween: transition_attrTween,
  style: transition_style,
  styleTween: transition_styleTween,
  text: transition_text,
  textTween: transition_textTween,
  remove: transition_remove,
  tween: transition_tween,
  delay: transition_delay,
  duration: transition_duration,
  ease: transition_ease,
  easeVarying: transition_easeVarying,
  end: transition_end,
  [Symbol.iterator]: selection_prototype[Symbol.iterator]
};

function cubicInOut(t) {
  return ((t *= 2) <= 1 ? t * t * t : (t -= 2) * t * t + 2) / 2;
}

var defaultTiming = {
  time: null, // Set on use.
  delay: 0,
  duration: 250,
  ease: cubicInOut
};

function inherit(node, id) {
  var timing;
  while (!(timing = node.__transition) || !(timing = timing[id])) {
    if (!(node = node.parentNode)) {
      throw new Error(`transition ${id} not found`);
    }
  }
  return timing;
}

function selection_transition(name) {
  var id,
      timing;

  if (name instanceof Transition) {
    id = name._id, name = name._name;
  } else {
    id = newId(), (timing = defaultTiming).time = now(), name = name == null ? null : name + "";
  }

  for (var groups = this._groups, m = groups.length, j = 0; j < m; ++j) {
    for (var group = groups[j], n = group.length, node, i = 0; i < n; ++i) {
      if (node = group[i]) {
        schedule(node, name, id, i, group, timing || inherit(node, id));
      }
    }
  }

  return new Transition(groups, this._parents, name, id);
}

selection.prototype.interrupt = selection_interrupt;
selection.prototype.transition = selection_transition;

// These are typically used in conjunction with noevent to ensure that we can
// preventDefault on the event.
const nonpassive = {passive: false};
const nonpassivecapture = {capture: true, passive: false};

function nopropagation$1(event) {
  event.stopImmediatePropagation();
}

function noevent$1(event) {
  event.preventDefault();
  event.stopImmediatePropagation();
}

function dragDisable(view) {
  var root = view.document.documentElement,
      selection = select(view).on("dragstart.drag", noevent$1, nonpassivecapture);
  if ("onselectstart" in root) {
    selection.on("selectstart.drag", noevent$1, nonpassivecapture);
  } else {
    root.__noselect = root.style.MozUserSelect;
    root.style.MozUserSelect = "none";
  }
}

function yesdrag(view, noclick) {
  var root = view.document.documentElement,
      selection = select(view).on("dragstart.drag", null);
  if (noclick) {
    selection.on("click.drag", noevent$1, nonpassivecapture);
    setTimeout(function() { selection.on("click.drag", null); }, 0);
  }
  if ("onselectstart" in root) {
    selection.on("selectstart.drag", null);
  } else {
    root.style.MozUserSelect = root.__noselect;
    delete root.__noselect;
  }
}

var constant$1 = x => () => x;

function DragEvent(type, {
  sourceEvent,
  subject,
  target,
  identifier,
  active,
  x, y, dx, dy,
  dispatch
}) {
  Object.defineProperties(this, {
    type: {value: type, enumerable: true, configurable: true},
    sourceEvent: {value: sourceEvent, enumerable: true, configurable: true},
    subject: {value: subject, enumerable: true, configurable: true},
    target: {value: target, enumerable: true, configurable: true},
    identifier: {value: identifier, enumerable: true, configurable: true},
    active: {value: active, enumerable: true, configurable: true},
    x: {value: x, enumerable: true, configurable: true},
    y: {value: y, enumerable: true, configurable: true},
    dx: {value: dx, enumerable: true, configurable: true},
    dy: {value: dy, enumerable: true, configurable: true},
    _: {value: dispatch}
  });
}

DragEvent.prototype.on = function() {
  var value = this._.on.apply(this._, arguments);
  return value === this._ ? this : value;
};

// Ignore right-click, since that should open the context menu.
function defaultFilter$1(event) {
  return !event.ctrlKey && !event.button;
}

function defaultContainer() {
  return this.parentNode;
}

function defaultSubject(event, d) {
  return d == null ? {x: event.x, y: event.y} : d;
}

function defaultTouchable$1() {
  return navigator.maxTouchPoints || ("ontouchstart" in this);
}

function drag() {
  var filter = defaultFilter$1,
      container = defaultContainer,
      subject = defaultSubject,
      touchable = defaultTouchable$1,
      gestures = {},
      listeners = dispatch("start", "drag", "end"),
      active = 0,
      mousedownx,
      mousedowny,
      mousemoving,
      touchending,
      clickDistance2 = 0;

  function drag(selection) {
    selection
        .on("mousedown.drag", mousedowned)
      .filter(touchable)
        .on("touchstart.drag", touchstarted)
        .on("touchmove.drag", touchmoved, nonpassive)
        .on("touchend.drag touchcancel.drag", touchended)
        .style("touch-action", "none")
        .style("-webkit-tap-highlight-color", "rgba(0,0,0,0)");
  }

  function mousedowned(event, d) {
    if (touchending || !filter.call(this, event, d)) return;
    var gesture = beforestart(this, container.call(this, event, d), event, d, "mouse");
    if (!gesture) return;
    select(event.view)
      .on("mousemove.drag", mousemoved, nonpassivecapture)
      .on("mouseup.drag", mouseupped, nonpassivecapture);
    dragDisable(event.view);
    nopropagation$1(event);
    mousemoving = false;
    mousedownx = event.clientX;
    mousedowny = event.clientY;
    gesture("start", event);
  }

  function mousemoved(event) {
    noevent$1(event);
    if (!mousemoving) {
      var dx = event.clientX - mousedownx, dy = event.clientY - mousedowny;
      mousemoving = dx * dx + dy * dy > clickDistance2;
    }
    gestures.mouse("drag", event);
  }

  function mouseupped(event) {
    select(event.view).on("mousemove.drag mouseup.drag", null);
    yesdrag(event.view, mousemoving);
    noevent$1(event);
    gestures.mouse("end", event);
  }

  function touchstarted(event, d) {
    if (!filter.call(this, event, d)) return;
    var touches = event.changedTouches,
        c = container.call(this, event, d),
        n = touches.length, i, gesture;

    for (i = 0; i < n; ++i) {
      if (gesture = beforestart(this, c, event, d, touches[i].identifier, touches[i])) {
        nopropagation$1(event);
        gesture("start", event, touches[i]);
      }
    }
  }

  function touchmoved(event) {
    var touches = event.changedTouches,
        n = touches.length, i, gesture;

    for (i = 0; i < n; ++i) {
      if (gesture = gestures[touches[i].identifier]) {
        noevent$1(event);
        gesture("drag", event, touches[i]);
      }
    }
  }

  function touchended(event) {
    var touches = event.changedTouches,
        n = touches.length, i, gesture;

    if (touchending) clearTimeout(touchending);
    touchending = setTimeout(function() { touchending = null; }, 500); // Ghost clicks are delayed!
    for (i = 0; i < n; ++i) {
      if (gesture = gestures[touches[i].identifier]) {
        nopropagation$1(event);
        gesture("end", event, touches[i]);
      }
    }
  }

  function beforestart(that, container, event, d, identifier, touch) {
    var dispatch = listeners.copy(),
        p = pointer(touch || event, container), dx, dy,
        s;

    if ((s = subject.call(that, new DragEvent("beforestart", {
        sourceEvent: event,
        target: drag,
        identifier,
        active,
        x: p[0],
        y: p[1],
        dx: 0,
        dy: 0,
        dispatch
      }), d)) == null) return;

    dx = s.x - p[0] || 0;
    dy = s.y - p[1] || 0;

    return function gesture(type, event, touch) {
      var p0 = p, n;
      switch (type) {
        case "start": gestures[identifier] = gesture, n = active++; break;
        case "end": delete gestures[identifier], --active; // falls through
        case "drag": p = pointer(touch || event, container), n = active; break;
      }
      dispatch.call(
        type,
        that,
        new DragEvent(type, {
          sourceEvent: event,
          subject: s,
          target: drag,
          identifier,
          active: n,
          x: p[0] + dx,
          y: p[1] + dy,
          dx: p[0] - p0[0],
          dy: p[1] - p0[1],
          dispatch
        }),
        d
      );
    };
  }

  drag.filter = function(_) {
    return arguments.length ? (filter = typeof _ === "function" ? _ : constant$1(!!_), drag) : filter;
  };

  drag.container = function(_) {
    return arguments.length ? (container = typeof _ === "function" ? _ : constant$1(_), drag) : container;
  };

  drag.subject = function(_) {
    return arguments.length ? (subject = typeof _ === "function" ? _ : constant$1(_), drag) : subject;
  };

  drag.touchable = function(_) {
    return arguments.length ? (touchable = typeof _ === "function" ? _ : constant$1(!!_), drag) : touchable;
  };

  drag.on = function() {
    var value = listeners.on.apply(listeners, arguments);
    return value === listeners ? drag : value;
  };

  drag.clickDistance = function(_) {
    return arguments.length ? (clickDistance2 = (_ = +_) * _, drag) : Math.sqrt(clickDistance2);
  };

  return drag;
}

var constant = x => () => x;

function ZoomEvent(type, {
  sourceEvent,
  target,
  transform,
  dispatch
}) {
  Object.defineProperties(this, {
    type: {value: type, enumerable: true, configurable: true},
    sourceEvent: {value: sourceEvent, enumerable: true, configurable: true},
    target: {value: target, enumerable: true, configurable: true},
    transform: {value: transform, enumerable: true, configurable: true},
    _: {value: dispatch}
  });
}

function Transform(k, x, y) {
  this.k = k;
  this.x = x;
  this.y = y;
}

Transform.prototype = {
  constructor: Transform,
  scale: function(k) {
    return k === 1 ? this : new Transform(this.k * k, this.x, this.y);
  },
  translate: function(x, y) {
    return x === 0 & y === 0 ? this : new Transform(this.k, this.x + this.k * x, this.y + this.k * y);
  },
  apply: function(point) {
    return [point[0] * this.k + this.x, point[1] * this.k + this.y];
  },
  applyX: function(x) {
    return x * this.k + this.x;
  },
  applyY: function(y) {
    return y * this.k + this.y;
  },
  invert: function(location) {
    return [(location[0] - this.x) / this.k, (location[1] - this.y) / this.k];
  },
  invertX: function(x) {
    return (x - this.x) / this.k;
  },
  invertY: function(y) {
    return (y - this.y) / this.k;
  },
  rescaleX: function(x) {
    return x.copy().domain(x.range().map(this.invertX, this).map(x.invert, x));
  },
  rescaleY: function(y) {
    return y.copy().domain(y.range().map(this.invertY, this).map(y.invert, y));
  },
  toString: function() {
    return "translate(" + this.x + "," + this.y + ") scale(" + this.k + ")";
  }
};

var identity = new Transform(1, 0, 0);

transform.prototype = Transform.prototype;

function transform(node) {
  while (!node.__zoom) if (!(node = node.parentNode)) return identity;
  return node.__zoom;
}

function nopropagation(event) {
  event.stopImmediatePropagation();
}

function noevent(event) {
  event.preventDefault();
  event.stopImmediatePropagation();
}

// Ignore right-click, since that should open the context menu.
// except for pinch-to-zoom, which is sent as a wheel+ctrlKey event
function defaultFilter(event) {
  return (!event.ctrlKey || event.type === 'wheel') && !event.button;
}

function defaultExtent() {
  var e = this;
  if (e instanceof SVGElement) {
    e = e.ownerSVGElement || e;
    if (e.hasAttribute("viewBox")) {
      e = e.viewBox.baseVal;
      return [[e.x, e.y], [e.x + e.width, e.y + e.height]];
    }
    return [[0, 0], [e.width.baseVal.value, e.height.baseVal.value]];
  }
  return [[0, 0], [e.clientWidth, e.clientHeight]];
}

function defaultTransform() {
  return this.__zoom || identity;
}

function defaultWheelDelta(event) {
  return -event.deltaY * (event.deltaMode === 1 ? 0.05 : event.deltaMode ? 1 : 0.002) * (event.ctrlKey ? 10 : 1);
}

function defaultTouchable() {
  return navigator.maxTouchPoints || ("ontouchstart" in this);
}

function defaultConstrain(transform, extent, translateExtent) {
  var dx0 = transform.invertX(extent[0][0]) - translateExtent[0][0],
      dx1 = transform.invertX(extent[1][0]) - translateExtent[1][0],
      dy0 = transform.invertY(extent[0][1]) - translateExtent[0][1],
      dy1 = transform.invertY(extent[1][1]) - translateExtent[1][1];
  return transform.translate(
    dx1 > dx0 ? (dx0 + dx1) / 2 : Math.min(0, dx0) || Math.max(0, dx1),
    dy1 > dy0 ? (dy0 + dy1) / 2 : Math.min(0, dy0) || Math.max(0, dy1)
  );
}

function createZoom() {
  var filter = defaultFilter,
      extent = defaultExtent,
      constrain = defaultConstrain,
      wheelDelta = defaultWheelDelta,
      touchable = defaultTouchable,
      scaleExtent = [0, Infinity],
      translateExtent = [[-Infinity, -Infinity], [Infinity, Infinity]],
      duration = 250,
      interpolate = interpolateZoom,
      listeners = dispatch("start", "zoom", "end"),
      touchstarting,
      touchfirst,
      touchending,
      touchDelay = 500,
      wheelDelay = 150,
      clickDistance2 = 0,
      tapDistance = 10;

  function zoom(selection) {
    selection
        .property("__zoom", defaultTransform)
        .on("wheel.zoom", wheeled, {passive: false})
        .on("mousedown.zoom", mousedowned)
        .on("dblclick.zoom", dblclicked)
      .filter(touchable)
        .on("touchstart.zoom", touchstarted)
        .on("touchmove.zoom", touchmoved)
        .on("touchend.zoom touchcancel.zoom", touchended)
        .style("-webkit-tap-highlight-color", "rgba(0,0,0,0)");
  }

  zoom.transform = function(collection, transform, point, event) {
    var selection = collection.selection ? collection.selection() : collection;
    selection.property("__zoom", defaultTransform);
    if (collection !== selection) {
      schedule(collection, transform, point, event);
    } else {
      selection.interrupt().each(function() {
        gesture(this, arguments)
          .event(event)
          .start()
          .zoom(null, typeof transform === "function" ? transform.apply(this, arguments) : transform)
          .end();
      });
    }
  };

  zoom.scaleBy = function(selection, k, p, event) {
    zoom.scaleTo(selection, function() {
      var k0 = this.__zoom.k,
          k1 = typeof k === "function" ? k.apply(this, arguments) : k;
      return k0 * k1;
    }, p, event);
  };

  zoom.scaleTo = function(selection, k, p, event) {
    zoom.transform(selection, function() {
      var e = extent.apply(this, arguments),
          t0 = this.__zoom,
          p0 = p == null ? centroid(e) : typeof p === "function" ? p.apply(this, arguments) : p,
          p1 = t0.invert(p0),
          k1 = typeof k === "function" ? k.apply(this, arguments) : k;
      return constrain(translate(scale(t0, k1), p0, p1), e, translateExtent);
    }, p, event);
  };

  zoom.translateBy = function(selection, x, y, event) {
    zoom.transform(selection, function() {
      return constrain(this.__zoom.translate(
        typeof x === "function" ? x.apply(this, arguments) : x,
        typeof y === "function" ? y.apply(this, arguments) : y
      ), extent.apply(this, arguments), translateExtent);
    }, null, event);
  };

  zoom.translateTo = function(selection, x, y, p, event) {
    zoom.transform(selection, function() {
      var e = extent.apply(this, arguments),
          t = this.__zoom,
          p0 = p == null ? centroid(e) : typeof p === "function" ? p.apply(this, arguments) : p;
      return constrain(identity.translate(p0[0], p0[1]).scale(t.k).translate(
        typeof x === "function" ? -x.apply(this, arguments) : -x,
        typeof y === "function" ? -y.apply(this, arguments) : -y
      ), e, translateExtent);
    }, p, event);
  };

  function scale(transform, k) {
    k = Math.max(scaleExtent[0], Math.min(scaleExtent[1], k));
    return k === transform.k ? transform : new Transform(k, transform.x, transform.y);
  }

  function translate(transform, p0, p1) {
    var x = p0[0] - p1[0] * transform.k, y = p0[1] - p1[1] * transform.k;
    return x === transform.x && y === transform.y ? transform : new Transform(transform.k, x, y);
  }

  function centroid(extent) {
    return [(+extent[0][0] + +extent[1][0]) / 2, (+extent[0][1] + +extent[1][1]) / 2];
  }

  function schedule(transition, transform, point, event) {
    transition
        .on("start.zoom", function() { gesture(this, arguments).event(event).start(); })
        .on("interrupt.zoom end.zoom", function() { gesture(this, arguments).event(event).end(); })
        .tween("zoom", function() {
          var that = this,
              args = arguments,
              g = gesture(that, args).event(event),
              e = extent.apply(that, args),
              p = point == null ? centroid(e) : typeof point === "function" ? point.apply(that, args) : point,
              w = Math.max(e[1][0] - e[0][0], e[1][1] - e[0][1]),
              a = that.__zoom,
              b = typeof transform === "function" ? transform.apply(that, args) : transform,
              i = interpolate(a.invert(p).concat(w / a.k), b.invert(p).concat(w / b.k));
          return function(t) {
            if (t === 1) t = b; // Avoid rounding error on end.
            else { var l = i(t), k = w / l[2]; t = new Transform(k, p[0] - l[0] * k, p[1] - l[1] * k); }
            g.zoom(null, t);
          };
        });
  }

  function gesture(that, args, clean) {
    return (!clean && that.__zooming) || new Gesture(that, args);
  }

  function Gesture(that, args) {
    this.that = that;
    this.args = args;
    this.active = 0;
    this.sourceEvent = null;
    this.extent = extent.apply(that, args);
    this.taps = 0;
  }

  Gesture.prototype = {
    event: function(event) {
      if (event) this.sourceEvent = event;
      return this;
    },
    start: function() {
      if (++this.active === 1) {
        this.that.__zooming = this;
        this.emit("start");
      }
      return this;
    },
    zoom: function(key, transform) {
      if (this.mouse && key !== "mouse") this.mouse[1] = transform.invert(this.mouse[0]);
      if (this.touch0 && key !== "touch") this.touch0[1] = transform.invert(this.touch0[0]);
      if (this.touch1 && key !== "touch") this.touch1[1] = transform.invert(this.touch1[0]);
      this.that.__zoom = transform;
      this.emit("zoom");
      return this;
    },
    end: function() {
      if (--this.active === 0) {
        delete this.that.__zooming;
        this.emit("end");
      }
      return this;
    },
    emit: function(type) {
      var d = select(this.that).datum();
      listeners.call(
        type,
        this.that,
        new ZoomEvent(type, {
          sourceEvent: this.sourceEvent,
          target: zoom,
          type,
          transform: this.that.__zoom,
          dispatch: listeners
        }),
        d
      );
    }
  };

  function wheeled(event, ...args) {
    if (!filter.apply(this, arguments)) return;
    var g = gesture(this, args).event(event),
        t = this.__zoom,
        k = Math.max(scaleExtent[0], Math.min(scaleExtent[1], t.k * Math.pow(2, wheelDelta.apply(this, arguments)))),
        p = pointer(event);

    // If the mouse is in the same location as before, reuse it.
    // If there were recent wheel events, reset the wheel idle timeout.
    if (g.wheel) {
      if (g.mouse[0][0] !== p[0] || g.mouse[0][1] !== p[1]) {
        g.mouse[1] = t.invert(g.mouse[0] = p);
      }
      clearTimeout(g.wheel);
    }

    // If this wheel event won’t trigger a transform change, ignore it.
    else if (t.k === k) return;

    // Otherwise, capture the mouse point and location at the start.
    else {
      g.mouse = [p, t.invert(p)];
      interrupt(this);
      g.start();
    }

    noevent(event);
    g.wheel = setTimeout(wheelidled, wheelDelay);
    g.zoom("mouse", constrain(translate(scale(t, k), g.mouse[0], g.mouse[1]), g.extent, translateExtent));

    function wheelidled() {
      g.wheel = null;
      g.end();
    }
  }

  function mousedowned(event, ...args) {
    if (touchending || !filter.apply(this, arguments)) return;
    var currentTarget = event.currentTarget,
        g = gesture(this, args, true).event(event),
        v = select(event.view).on("mousemove.zoom", mousemoved, true).on("mouseup.zoom", mouseupped, true),
        p = pointer(event, currentTarget),
        x0 = event.clientX,
        y0 = event.clientY;

    dragDisable(event.view);
    nopropagation(event);
    g.mouse = [p, this.__zoom.invert(p)];
    interrupt(this);
    g.start();

    function mousemoved(event) {
      noevent(event);
      if (!g.moved) {
        var dx = event.clientX - x0, dy = event.clientY - y0;
        g.moved = dx * dx + dy * dy > clickDistance2;
      }
      g.event(event)
       .zoom("mouse", constrain(translate(g.that.__zoom, g.mouse[0] = pointer(event, currentTarget), g.mouse[1]), g.extent, translateExtent));
    }

    function mouseupped(event) {
      v.on("mousemove.zoom mouseup.zoom", null);
      yesdrag(event.view, g.moved);
      noevent(event);
      g.event(event).end();
    }
  }

  function dblclicked(event, ...args) {
    if (!filter.apply(this, arguments)) return;
    var t0 = this.__zoom,
        p0 = pointer(event.changedTouches ? event.changedTouches[0] : event, this),
        p1 = t0.invert(p0),
        k1 = t0.k * (event.shiftKey ? 0.5 : 2),
        t1 = constrain(translate(scale(t0, k1), p0, p1), extent.apply(this, args), translateExtent);

    noevent(event);
    if (duration > 0) select(this).transition().duration(duration).call(schedule, t1, p0, event);
    else select(this).call(zoom.transform, t1, p0, event);
  }

  function touchstarted(event, ...args) {
    if (!filter.apply(this, arguments)) return;
    var touches = event.touches,
        n = touches.length,
        g = gesture(this, args, event.changedTouches.length === n).event(event),
        started, i, t, p;

    nopropagation(event);
    for (i = 0; i < n; ++i) {
      t = touches[i], p = pointer(t, this);
      p = [p, this.__zoom.invert(p), t.identifier];
      if (!g.touch0) g.touch0 = p, started = true, g.taps = 1 + !!touchstarting;
      else if (!g.touch1 && g.touch0[2] !== p[2]) g.touch1 = p, g.taps = 0;
    }

    if (touchstarting) touchstarting = clearTimeout(touchstarting);

    if (started) {
      if (g.taps < 2) touchfirst = p[0], touchstarting = setTimeout(function() { touchstarting = null; }, touchDelay);
      interrupt(this);
      g.start();
    }
  }

  function touchmoved(event, ...args) {
    if (!this.__zooming) return;
    var g = gesture(this, args).event(event),
        touches = event.changedTouches,
        n = touches.length, i, t, p, l;

    noevent(event);
    for (i = 0; i < n; ++i) {
      t = touches[i], p = pointer(t, this);
      if (g.touch0 && g.touch0[2] === t.identifier) g.touch0[0] = p;
      else if (g.touch1 && g.touch1[2] === t.identifier) g.touch1[0] = p;
    }
    t = g.that.__zoom;
    if (g.touch1) {
      var p0 = g.touch0[0], l0 = g.touch0[1],
          p1 = g.touch1[0], l1 = g.touch1[1],
          dp = (dp = p1[0] - p0[0]) * dp + (dp = p1[1] - p0[1]) * dp,
          dl = (dl = l1[0] - l0[0]) * dl + (dl = l1[1] - l0[1]) * dl;
      t = scale(t, Math.sqrt(dp / dl));
      p = [(p0[0] + p1[0]) / 2, (p0[1] + p1[1]) / 2];
      l = [(l0[0] + l1[0]) / 2, (l0[1] + l1[1]) / 2];
    }
    else if (g.touch0) p = g.touch0[0], l = g.touch0[1];
    else return;

    g.zoom("touch", constrain(translate(t, p, l), g.extent, translateExtent));
  }

  function touchended(event, ...args) {
    if (!this.__zooming) return;
    var g = gesture(this, args).event(event),
        touches = event.changedTouches,
        n = touches.length, i, t;

    nopropagation(event);
    if (touchending) clearTimeout(touchending);
    touchending = setTimeout(function() { touchending = null; }, touchDelay);
    for (i = 0; i < n; ++i) {
      t = touches[i];
      if (g.touch0 && g.touch0[2] === t.identifier) delete g.touch0;
      else if (g.touch1 && g.touch1[2] === t.identifier) delete g.touch1;
    }
    if (g.touch1 && !g.touch0) g.touch0 = g.touch1, delete g.touch1;
    if (g.touch0) g.touch0[1] = this.__zoom.invert(g.touch0[0]);
    else {
      g.end();
      // If this was a dbltap, reroute to the (optional) dblclick.zoom handler.
      if (g.taps === 2) {
        t = pointer(t, this);
        if (Math.hypot(touchfirst[0] - t[0], touchfirst[1] - t[1]) < tapDistance) {
          var p = select(this).on("dblclick.zoom");
          if (p) p.apply(this, arguments);
        }
      }
    }
  }

  zoom.wheelDelta = function(_) {
    return arguments.length ? (wheelDelta = typeof _ === "function" ? _ : constant(+_), zoom) : wheelDelta;
  };

  zoom.filter = function(_) {
    return arguments.length ? (filter = typeof _ === "function" ? _ : constant(!!_), zoom) : filter;
  };

  zoom.touchable = function(_) {
    return arguments.length ? (touchable = typeof _ === "function" ? _ : constant(!!_), zoom) : touchable;
  };

  zoom.extent = function(_) {
    return arguments.length ? (extent = typeof _ === "function" ? _ : constant([[+_[0][0], +_[0][1]], [+_[1][0], +_[1][1]]]), zoom) : extent;
  };

  zoom.scaleExtent = function(_) {
    return arguments.length ? (scaleExtent[0] = +_[0], scaleExtent[1] = +_[1], zoom) : [scaleExtent[0], scaleExtent[1]];
  };

  zoom.translateExtent = function(_) {
    return arguments.length ? (translateExtent[0][0] = +_[0][0], translateExtent[1][0] = +_[1][0], translateExtent[0][1] = +_[0][1], translateExtent[1][1] = +_[1][1], zoom) : [[translateExtent[0][0], translateExtent[0][1]], [translateExtent[1][0], translateExtent[1][1]]];
  };

  zoom.constrain = function(_) {
    return arguments.length ? (constrain = _, zoom) : constrain;
  };

  zoom.duration = function(_) {
    return arguments.length ? (duration = +_, zoom) : duration;
  };

  zoom.interpolate = function(_) {
    return arguments.length ? (interpolate = _, zoom) : interpolate;
  };

  zoom.on = function() {
    var value = listeners.on.apply(listeners, arguments);
    return value === listeners ? zoom : value;
  };

  zoom.clickDistance = function(_) {
    return arguments.length ? (clickDistance2 = (_ = +_) * _, zoom) : Math.sqrt(clickDistance2);
  };

  zoom.tapDistance = function(_) {
    return arguments.length ? (tapDistance = +_, zoom) : tapDistance;
  };

  return zoom;
}

// Map the current hierarchy to immutable analysis ranks. The displayed row
// order can change without changing which directed links exist.
function factorisedLinkIndex(source, clusters) {
  const rankByCluster = new Map(), clusterByRank = new Map(), visibleGenes = new Set();
  for (const cluster of clusters) for (const locus of cluster.loci) for (const gene of locus.genes) {
    const rank = source.clusterRankForGene(gene.uid);
    if (rank === undefined) continue;
    if ((rankByCluster.has(cluster.uid) && rankByCluster.get(cluster.uid) !== rank) ||
        (clusterByRank.has(rank) && clusterByRank.get(rank) !== cluster.uid)) {
      throw new TypeError("Factorised gene cluster does not match the analysis order.");
    }
    rankByCluster.set(cluster.uid, rank); clusterByRank.set(rank, cluster.uid); visibleGenes.add(gene.uid);
  }
  const visible = (link) => visibleGenes.has(link.query.uid) && visibleGenes.has(link.target.uid);
  function views(source) {
    const rebind = (next) => source.sharesBase(next) ? views(next) : factorisedLinkIndex(next, clusters);
    const adapter = {
      *linksForClusters(left, right) {
        const a = rankByCluster.get(left), b = rankByCluster.get(right);
        if (a === undefined || b === undefined) return;
        for (const link of source.linksForClusters(a, b)) if (visible(link)) yield link;
      },
      *linksForGene(uid) {
        if (!visibleGenes.has(uid)) return;
        for (const link of source.linksForGene(uid)) if (visible(link)) yield link;
      },
    };
    const byGene = {
      records: (uid) => adapter.linksForGene(uid),
      get: (uid) => {
        const links = [...adapter.linksForGene(uid)];
        return links.length ? links : undefined;
      },
      withStore: (next) => rebind(next).linksByGeneId,
    };
    const byPair = {
      *records(key) {
        if (typeof key !== "string") return;
        let pair;
        try { pair = JSON.parse(key); } catch { return; }
        if (Array.isArray(pair) && pair.length === 2) yield* adapter.linksForClusters(...pair);
      },
      get: (key) => {
        const links = [...byPair.records(key)].map((link) => link.uid);
        return links.length ? links : undefined;
      },
      withStore: (next) => rebind(next).linksByClusterPair,
    };
    const byLocus = { get: () => undefined, *records() {}, withStore: () => byLocus };
    return { ...adapter, linksByGeneId: byGene, linksByClusterPair: byPair, linksByLocusId: byLocus };
  }
  return views(source);
}

function linkIndexView(map, current, records) {
  return {
    get size() { return map.size; },
    has: (key) => map.has(key),
    get: (key) => { const entry = map.get(key); return entry && Array.from(entry.values,
      (position) => records ? current.getAt(position) : current.uidAt(position)); },
    *records(key) {
      const entry = map.get(key);
      if (entry) for (const position of entry.values) yield current.getAt(position);
    },
    keys: () => map.keys(),
    *positionLists() { for (const entry of map.values()) yield entry.values; },
    withStore: (next) => linkIndexView(map, next, records),
  };
}

// Store numeric positions rather than link objects or generated UID strings.
// Materialize only a requested gene/pair's records in source order.
function linkIndexes(store, clusterForGene, clusterForLocus) {
  // Resolve endpoint dictionaries once. Multiple dictionary entries may name
  // the same ID, so they share a single index entry and count.
  const dictionary = (count, idAt, clusterForId) => {
    const entries = new Map(), ordered = new Map();
    const columns = Array.from({ length: count }, (_, position) => {
      const id = idAt(position);
      if (!entries.has(id)) entries.set(id, { id, ordered, cluster: clusterForId.get(id), count: 0 });
      return entries.get(id);
    });
    return { ordered, columns };
  };
  const gene = dictionary(store.geneCount, (i) => store.geneAt(i), clusterForGene);
  const locus = dictionary(store.locusCount, (i) => store.locusAt(i), clusterForLocus);
  const pairs = new Map(), pairCache = new Map();
  const pairFor = (left, right) => {
    if (left.cluster === undefined || right.cluster === undefined) return null;
    let targets = pairCache.get(left.cluster), entry = targets?.get(right.cluster);
    if (!entry) {
      const key = clusterPairKey(left.cluster, right.cluster);
      entry = pairs.get(key);
      if (!entry) { entry = { count: 0 }; pairs.set(key, entry); }
      if (!targets) { targets = new Map(); pairCache.set(left.cluster, targets); }
      targets.set(right.cluster, entry);
    }
    return entry;
  };
  const endpoints = [null, null, null];
  const readEndpoints = (position) => {
    const kinds = store.hasSpans ? store.endpointKindsAt(position) : 0;
    const query = (kinds & 1 ? locus : gene).columns[store.queryIndexAt(position)];
    const target = (kinds & 2 ? locus : gene).columns[store.targetIndexAt(position)];
    endpoints[0] = query; endpoints[1] = target; endpoints[2] = pairFor(query, target);
  };
  for (let i = 0; i < store.size; i++) {
    readEndpoints(i);
    const query = endpoints[0], target = endpoints[1], pair = endpoints[2];
    if (query.count++ === 0) query.ordered.set(query.id, query);
    if (target !== query && target.count++ === 0) target.ordered.set(target.id, target);
    if (pair) pair.count++;
  }
  for (const map of [gene.ordered, locus.ordered, pairs]) for (const entry of map.values()) {
    entry.values = new Uint32Array(entry.count);
    entry.count = 0;
  }
  for (let i = 0; i < store.size; i++) {
    readEndpoints(i);
    const query = endpoints[0], target = endpoints[1], pair = endpoints[2];
    query.values[query.count++] = i;
    if (target !== query) target.values[target.count++] = i;
    if (pair) pair.values[pair.count++] = i;
  }
  pairCache.clear();
  const genes = gene.ordered, loci = locus.ordered;
  return { linksByGeneId: linkIndexView(genes, store, true), linksByLocusId: linkIndexView(loci, store, true), linksByClusterPair: linkIndexView(pairs, store, false) };
}

function createChartIndex(data) {
  const clusterById = new Map();
  const locusById = new Map();
  const geneById = new Map();
  const groupById = new Map();
  const linkById = data.links instanceof CompactLinkStore || data.links instanceof FactorisedMatches || data.links instanceof MixedLinkStore
    ? data.links : linkStoreFromRecords(data.links);
  const clusterForGene = new Map();
  const clusterForLocus = new Map();

  for (const cluster of data.clusters) {
    clusterById.set(cluster.uid, cluster);

    for (const locus of cluster.loci) {
      locusById.set(locus.uid, locus);
      clusterForLocus.set(locus.uid, cluster.uid);
      for (const gene of locus.genes) {
        geneById.set(gene.uid, gene);
        clusterForGene.set(gene.uid, cluster.uid);
      }
    }
  }

  const indexesFor = (store) => {
    if (store instanceof FactorisedMatches) return factorisedLinkIndex(store, data.clusters);
    if (!(store instanceof MixedLinkStore)) return linkIndexes(store, clusterForGene, clusterForLocus);
    const factor = factorisedLinkIndex(store.matches, data.clusters);
    const explicit = linkIndexes(store.links, clusterForGene, clusterForLocus);
    const merge = (name, left = factor[name], right = explicit[name]) => ({
      get(key) {
        const a = left.get(key), b = right.get(key);
        return a && b ? [...a, ...b] : a || b;
      },
      *records(key) { yield* left.records(key); yield* right.records(key); },
      withStore: (next) => merge(name, left.withStore(next.matches), right.withStore(next.links)),
    });
    return { linksByGeneId: merge("linksByGeneId"), linksByLocusId: merge("linksByLocusId"), linksByClusterPair: merge("linksByClusterPair") };
  };
  const { linksByGeneId, linksByLocusId, linksByClusterPair } = indexesFor(linkById);

  for (const group of data.groups || []) groupById.set(group.uid, group);

  return { clusterById, locusById, geneById, groupById, linkById, linksByGeneId, linksByLocusId, linksByClusterPair };
}

function recordForId(records, uid) {
  if (!records) return;
  const exact = records.get(uid);
  if (exact) return exact;
  const text = String(uid);
  for (const [key, record] of records) if (String(key) === text) return record;
}

function selectionRange(orderedIds, anchor, id, range = false) {
  const start = orderedIds.indexOf(anchor), end = orderedIds.indexOf(id);
  const ranged = range && start >= 0 && end >= 0;
  return {
    ids: ranged ? orderedIds.slice(Math.min(start, end), Math.max(start, end) + 1) : [id],
    anchor: range && start >= 0 ? anchor : id,
    ranged,
  };
}

const sameIds = (left, right) => left.size === right.size && [...left].every((id) => right.has(id));

/** Own transient selection, its range anchor and scoped gene/link highlights. */
function createPlotSelection({ getIndex, getSourceIndex = getIndex, getState, getOrder }) {
  let kind = "loci", ids = new Set(), anchor = null;
  let genes = new Set(), links = new Set(), highlightOwner = null;
  const empty = new Set();
  const visibleIds = (type, values) => {
    const index = getIndex(), state = getState();
    const records = type === "clusters" ? index?.clusterById : index?.locusById;
    if (!records) return new Set(values);
    const result = new Set();
    for (const value of values) {
      const record = recordForId(records, value);
      if (record && !state?.excludedClusters.has(type === "clusters" ? record.uid : record.clusterUid) &&
          (type === "clusters" || !state?.excludedLoci.has(record.uid))) result.add(record.uid);
    }
    return result;
  };
  const select = (value) => {
    const { kind: nextKind = "loci", ids: values = [] } = value || {};
    if (!["loci", "clusters"].includes(nextKind)) throw new TypeError("Selection kind must be loci or clusters.");
    const next = visibleIds(nextKind, values);
    if (kind === nextKind && sameIds(next, ids)) return false;
    if (kind !== nextKind || !next.size) anchor = null;
    kind = nextKind; ids = next;
    return true;
  };
  const selectedLoci = () => kind === "loci" ? ids : new Set([...ids].flatMap((uid) =>
    getIndex()?.clusterById.get(uid)?.loci.map((locus) => locus.uid) || []));
  return {
    get kind() { return kind; },
    get locusIds() { return kind === "loci" ? ids : empty; },
    get clusterIds() { return kind === "clusters" ? ids : empty; },
    get linkHighlights() { return links; },
    selection: () => ({ kind, ids: [...ids] }),
    highlights: () => [...genes],
    select,
    selectedLoci,
    geneHighlights() {
      if (kind === "clusters" || !ids.size) return genes;
      const result = new Set(genes);
      for (const uid of ids) for (const gene of getSourceIndex()?.locusById.get(uid)?.genes || []) result.add(gene.uid);
      return result;
    },
    toggle(type, uid, { range = false, subtract = false } = {}) {
      const clusters = getOrder();
      const order = type === "clusters" ? clusters : clusters.flatMap((id) => getIndex().clusterById.get(id).loci.map((locus) => locus.uid));
      const selected = selectionRange(order, kind === type ? anchor : null, uid, range);
      const next = new Set(kind === type ? ids : []);
      if (selected.ranged) {
        for (const id of selected.ids) { if (subtract) next.delete(id); else next.add(id); }
      } else if (subtract || next.has(uid)) next.delete(uid);
      else next.add(uid);
      const changed = select({ kind: type, ids: next });
      // Finish the gesture state before the coordinator notifies host listeners.
      if (ids.size) anchor = selected.anchor;
      return changed;
    },
    reconcile() {
      const next = visibleIds(kind, ids), changed = !sameIds(next, ids);
      if (changed) ids = next;
      if (!ids.size || (anchor !== null && !visibleIds(kind, [anchor]).size)) anchor = null;
      return changed;
    },
    highlight(value, { owner = null } = {}) {
      const scoped = value && typeof value === "object" && !Array.isArray(value) && typeof value[Symbol.iterator] !== "function";
      const nextGenes = new Set(scoped ? value.genes || [] : value || []);
      const nextLinks = new Set(scoped ? value.links || [] : []);
      const clearing = !nextGenes.size && !nextLinks.size;
      if (clearing && owner !== null && highlightOwner !== owner) return false;
      highlightOwner = clearing ? null : owner;
      if (sameIds(nextGenes, genes) && sameIds(nextLinks, links)) return false;
      genes = nextGenes; links = nextLinks;
      return true;
    },
    reset() {
      ids = new Set(); anchor = null;
      genes = new Set(); links = new Set(); highlightOwner = null;
    },
  };
}

const svgViews = new WeakMap();

const sameView = (one, two) => one.length === two.length && one.every((panel, i) => {
  const next = two[i];
  return panel.uid === next.uid && sameArray(panel.texts, next.texts) && sameArray(panel.rects, next.rects) &&
    panel.rows.length === next.rows.length && panel.rows.every((row, index) =>
      row.uid === next.rows[index].uid && row.firstCell === next.rows[index].firstCell && row.lastCell === next.rows[index].lastCell);
});

/** Camera motion only changes SVG joins when the visible row/column set changes. */
function updateSvgAnnotationViewport(plot, scene, preview, viewport) {
  if (!scene || plot.empty()) return;
  const panels = annotationPanelsInViewport(scene, preview, viewport), before = svgViews.get(plot.node());
  if (before?.scene === scene && before.preview === preview && sameView(before.panels, panels)) return;
  renderSvgAnnotations(plot, scene, { preview, panels });
}

function renderSvgAnnotations(plot, scene, { preview = null, transition = null, animate = false,
  viewport = null, panels: projected = null } = {}) {
  const view = projected || annotationPanelsInViewport(scene, preview, animate ? null : viewport);
  if (animate) svgViews.delete(plot.node());
  else svgViews.set(plot.node(), { scene, preview, panels: view });
  if (!scene.annotationPanels?.length) {
    plot.selectAll("g.annotationPanels").remove();
    return;
  }
  const moving = (selection) => animate ? selection.transition(transition) : selection.interrupt();
  const panels = plot.selectAll("g.annotationPanels").data([null]).join("g")
    .attr("class", "annotationPanels").attr("pointer-events", "none")
    .selectAll("g.annotationPanel").data(view, (panel) => panel.uid)
    .join("g").attr("class", "annotationPanel")
    .attr("font-family", (panel) => panel.fontFamily);
  moving(panels).attr("transform", (panel) => `translate(${panel.x},0)`);
  panels.each(function (panel) {
    const group = select(this);
    const background = group.selectAll("g.annotationGrid").data([null]).join("g")
      .attr("class", "annotationGrid").lower().selectAll("rect").data(panel.rects.filter((item) => item.background)).join("rect");
    const rows = group.selectAll("g.annotationRow").data(panel.rows, (row) => row.uid).join("g")
      .attr("class", "annotationRow");
    moving(rows).attr("transform", (row) => `translate(0,${row.y})`);
    const cells = rows.selectAll("rect").data((row) =>
      row.cells.slice(row.firstCell ?? 0, row.lastCell ?? row.cells.length).flatMap((cell) => cell.rects)).join("rect");
    const key = group.selectAll("g.annotationKey").data([null]).join("g")
      .attr("class", "annotationKey").selectAll("rect").data(panel.rects.filter((item) => !item.background)).join("rect");
    for (const rects of [background, cells, key]) moving(rects)
      .attr("class", (item) => item.kind ? `annotation-${item.kind}` : null)
      .attr("x", (item) => item.x).attr("y", (item) => item.y)
      .attr("width", (item) => item.width).attr("height", (item) => item.height).attr("fill", (item) => item.fill);
    const texts = group.selectAll("text").data(panel.texts).join("text")
      .text((item) => item.text).attr("text-anchor", (item) => item.anchor)
      .attr("font-size", (item) => item.fontSize)
      .attr("font-weight", (item) => item.weight || 400).attr("fill", panel.textColour);
    moving(texts).attr("transform", (item) => `translate(${item.x},${item.y}) rotate(${item.rotation || 0})`);
  });
}

function drawCanvasAnnotations(context, scene, preview = null, { showGeometry = true, showLabels = true, viewport = null } = {}) {
  for (const panel of annotationPanelsInViewport(scene, preview, viewport, { geometry: showGeometry, labels: showLabels })) {
    context.save();
    context.translate(panel.x, 0);
    const rect = (item) => {
      context.fillStyle = item.fill;
      context.fillRect(item.x, item.y, item.width, item.height);
    };
    if (showGeometry) {
      for (const item of panel.rects) if (item.background) rect(item);
      for (const row of panel.rows) {
        context.save(); context.translate(0, row.y);
        for (let i = row.firstCell ?? 0; i < (row.lastCell ?? row.cells.length); i++) {
          for (const part of row.cells[i].rects) rect(part);
        }
        context.restore();
      }
      for (const item of panel.rects) if (!item.background) rect(item);
    }
    for (const item of showLabels ? panel.texts : []) {
      context.save();
      context.translate(item.x, item.y);
      context.rotate((item.rotation || 0) * Math.PI / 180);
      context.font = `${item.weight || 400} ${item.fontSize}px ${panel.fontFamily}`;
      context.fillStyle = panel.textColour;
      context.textAlign = item.anchor === "end" ? "right" : item.anchor === "middle" ? "center" : "left";
      context.textBaseline = "alphabetic";
      context.fillText(item.text, 0, 0);
      context.restore();
    }
    context.restore();
  }
}

const fail$1 = (message) => { throw new TypeError(`Invalid chart operation: ${message}`); };
const own = (value, key) => Object.prototype.hasOwnProperty.call(value, key);
const object = (value) => value && typeof value === "object" && !Array.isArray(value);
const types = new Set(["tree.presentation.update", "tree.presentation.reset", "tree.presentation.restore"]);
const isTreePresentationOperation = (operation) => types.has(operation?.type);
const isTreeTopologyOperation = (operation) => ["tree.reroot", "tree.reroot.reset", "tree.ladderize", "tree.restore"].includes(operation?.type);
const isTreeOperation = (operation) => isTreePresentationOperation(operation) || isTreeTopologyOperation(operation);

function normalizeTreeOperation(tree, operation) {
  if (!tree) fail$1("tree edits require a loaded tree.");
  if (isTreeTopologyOperation(operation)) {
    if (operation.type === "tree.ladderize") {
      const nodeId = operation.nodeId ?? tree.root;
      if (typeof nodeId !== "string" || !treeMetrics(tree).nodes.get(nodeId)?.children) fail$1("ladderization requires a known internal node.");
      if (!["ascending", "descending"].includes(operation.direction)) fail$1("ladderization direction must be ascending or descending.");
      return { type: operation.type, nodeId, direction: operation.direction };
    }
    if (operation.type === "tree.reroot") {
      if (typeof operation.nodeId !== "string" || !operation.nodeId.trim()) fail$1("rerooting requires a nodeId.");
      return { type: operation.type, nodeId: operation.nodeId };
    }
    if (operation.type === "tree.restore") {
      if (!object(operation.tree)) fail$1("tree.restore requires a tree.");
      return { type: operation.type, tree: structuredClone(operation.tree) };
    }
    return { type: operation.type };
  }
  if (operation.type === "tree.presentation.restore") {
    return { type: operation.type, ...(own(operation, "presentation") ? { presentation: structuredClone(operation.presentation) } : {}) };
  }
  const { type, scope } = operation;
  if (!["tree", "node", "subtree", "manual"].includes(scope)) fail$1("unknown tree presentation scope.");
  if (scope === "manual" && type !== "tree.presentation.reset") fail$1("manual scope is only for resetting all manual styles.");
  if (scope === "tree" && type === "tree.presentation.reset") fail$1("use manual scope to reset all manual styles; update colouring to reset its policy.");
  let ids;
  if (["node", "subtree"].includes(scope)) {
    if (!Array.isArray(operation.ids) || !operation.ids.length) fail$1(`${scope} scope requires node IDs.`);
    ids = [...new Set(operation.ids)];
    const nodes = treeMetrics(tree).nodes;
    for (const uid of ids) {
      if (!nodes.has(uid)) fail$1(`unknown tree node '${uid}'.`);
      if (scope === "subtree" && !nodes.get(uid).children) fail$1(`subtree '${uid}' is not internal.`);
    }
  } else if (operation.ids !== undefined) fail$1(`${scope} scope does not accept ids.`);
  const result = { type, scope, ...(ids ? { ids } : {}) };
  if (type === "tree.presentation.update") {
    if (!object(operation.changes) || !Object.keys(operation.changes).length) fail$1("tree presentation updates require changes.");
    const allowed = scope === "tree" ? ["colouring", "collapseCut"] : scope === "subtree" ? ["branch", "collapsed", "rowsCollapsed", "rowRepresentative"] : ["branch", "label"];
    if (Object.keys(operation.changes).some((key) => !allowed.includes(key))) fail$1("unsupported tree presentation update field.");
    const fields = { branch: ["colour", "width"], label: ["text", "colour", "fontSize", "fontWeight", "fontStyle"], colouring: ["mode", "cutHeight", "palette", "showCutLine"], collapseCut: ["height", "showLine"] };
    for (const [key, value] of Object.entries(operation.changes)) {
      if (value === null) continue;
      if (key === "collapsed" || key === "rowsCollapsed") {
        if (typeof value !== "boolean") fail$1(`${key} must be boolean.`);
        continue;
      }
      if (key === "rowRepresentative") continue; // Validated against the subtree after the update.
      if (!object(value) || Object.keys(value).some((field) => !fields[key].includes(field))) {
        fail$1(`unsupported ${key} fields in tree presentation update.`);
      }
    }
    result.changes = structuredClone(operation.changes);
  }
  return result;
}

// Construct own properties rather than assigning UID keys onto prototypes.
function mergeSparse(previous, changes) {
  const entries = new Map(Object.entries(object(previous) ? previous : {}));
  for (const [key, value] of Object.entries(changes)) {
    if (value === null) entries.delete(key);
    else if (object(value)) {
      const merged = mergeSparse(entries.get(key), value);
      if (Object.keys(merged).length) entries.set(key, merged);
      else entries.delete(key);
    } else entries.set(key, structuredClone(value));
  }
  return Object.fromEntries(entries);
}

// Sort by descendant tip count, retaining the existing relative order of ties.
function ladderize(tree, nodeId, direction) {
  const copy = structuredClone(tree), nodes = new Map(copy.nodes.map((node) => [node.uid, node]));
  const visit = (uid) => {
    const node = nodes.get(uid);
    if (!node.children) return 1;
    const entries = node.children.map((child, index) => ({ child, index, count: visit(child) }));
    entries.sort((a, b) => (direction === "ascending" ? a.count - b.count : b.count - a.count) || a.index - b.index);
    node.children = entries.map(({ child }) => child);
    return entries.reduce((sum, entry) => sum + entry.count, 0);
  };
  visit(nodeId);
  return copy;
}

function applyTreeOperation(tree, operation) {
  if (isTreeTopologyOperation(operation)) {
    const next = operation.type === "tree.ladderize" ? ladderize(tree, operation.nodeId, operation.direction)
      : operation.type === "tree.reroot" ? rerootTree(tree, operation.nodeId)
      : operation.type === "tree.reroot.reset" ? resetTreeRoot(tree) : structuredClone(operation.tree);
    for (const key of Object.keys(tree)) delete tree[key];
    Object.assign(tree, next);
    invalidateTreeTopology(tree);
    return;
  }
  if (operation.type === "tree.presentation.restore") {
    if (own(operation, "presentation")) tree.presentation = structuredClone(operation.presentation);
    else delete tree.presentation;
  } else {
    let presentation = structuredClone(tree.presentation || {});
    if (operation.scope === "manual") {
      delete presentation.nodes;
      delete presentation.subtrees;
    } else if (operation.scope === "tree") presentation = mergeSparse(presentation, operation.changes);
    else {
      const key = operation.scope === "node" ? "nodes" : "subtrees";
      const records = new Map(Object.entries(presentation[key] || {}));
      for (const uid of operation.ids) {
        if (operation.type === "tree.presentation.reset") records.delete(uid);
        else {
          const record = mergeSparse(records.get(uid), operation.changes);
          if (Object.keys(record).length) records.set(uid, record);
          else records.delete(uid);
        }
      }
      if (records.size) presentation[key] = Object.fromEntries(records);
      else delete presentation[key];
    }
    if (Object.keys(presentation).length) tree.presentation = presentation;
    else delete tree.presentation;
  }
  invalidateTreePresentation(tree);
}

function inverseTreeOperation(tree, operation = null) {
  if (isTreeTopologyOperation(operation)) return { type: "tree.restore", tree: structuredClone(tree) };
  return { type: "tree.presentation.restore", ...(own(tree, "presentation") ? { presentation: structuredClone(tree.presentation) } : {}) };
}

function validateTreeOperationBatch(tree, operations, config, clusters) {
  if (!operations.some(isTreeOperation)) return;
  const structural = operations.some(isTreeTopologyOperation);
  const draft = structural ? structuredClone(tree) : { ...tree, ...(own(tree, "presentation") ? { presentation: structuredClone(tree.presentation) } : {}) };
  for (const operation of operations.filter(isTreeOperation)) {
    applyTreeOperation(draft, operation);
    if (structural) validateTree(draft, clusters);
    validateTreePresentation(draft, config);
  }
}

/** Own plot editing controls and overlays for one mounted chart at a time. */
function createPlotEditingUi({ chart, getData, getScene, getPreview, getCamera, getConfig, isBusy,
  otherMenuOpen, hideTreeActions, load = () => import('./annotationOverlay.mjs?v=4f248ed40b92') }) {
  let container = null, surface = null, generation = 0;
  let annotationOverlay = null, annotationUiContext = null, annotationUiLoad = null;
  let annotationPointer = null;
  let plotOverlay = null, plotUiContext = null, plotUiLoad = null, plotUiTrigger = null, plotSettingsToolbar = null;
  let figureControlScene = null, figureControlRows = [], figureControlLabels = new Map();
  let figureControlRegions = {}, figureControlTimer = null, detachFigureHover = () => {}, hideFigureControls = () => {};
  const isOpen = () => Boolean(plotOverlay?.isOpen || annotationOverlay?.isOpen);
  const clearPlotUiTrigger = () => {
    if (plotUiTrigger) plotUiTrigger.surface.removeEventListener("pointermove", plotUiTrigger.handler);
    plotUiTrigger = null;
  };
  const onEditMenuOpen = () => {
    annotationPointer = null;
    hideFigureControls(); hideTreeActions(); plotOverlay?.clearHover(); annotationOverlay?.clearHover();
  };
  const claimEditHover = (owner) => {
    if (otherMenuOpen()) return false;
    if (owner === "decoration" && (annotationOverlay?.hasHover || annotationOverlay?.isOpen)) return false;
    if (owner === "annotation" && plotOverlay?.isOpen) return false;
    hideFigureControls();
    if (owner === "annotation") plotOverlay?.clearHover();
    return true;
  };
  function loadPlotUi() {
    if (!plotUiContext || !container) return Promise.resolve(null);
    if (plotOverlay) return Promise.resolve(plotOverlay);
    if (plotUiLoad) return plotUiLoad;
    clearPlotUiTrigger();
    const mounted = generation;
    const pending = Promise.resolve().then(load).then(({ createPlotOverlay }) => {
      if (mounted !== generation || !plotUiContext || !container) return null;
      plotOverlay = createPlotOverlay({ container, chart });
      plotOverlay.update(plotUiContext);
      return plotOverlay;
    }).catch((error) => {
      if (mounted === generation) console.error("Could not load plot editing controls", error);
      return null;
    }).finally(() => { if (plotUiLoad === pending) plotUiLoad = null; });
    plotUiLoad = pending;
    return pending;
  }
  function usePlotUi(action) {
    const mounted = generation;
    return loadPlotUi().then((overlay) => {
      if (overlay && mounted === generation && overlay === plotOverlay) action(overlay);
    });
  }
  function updateAnnotations(enabled) {
    if (!enabled) {
      annotationPointer = null;
      annotationUiContext = null;
      annotationOverlay?.dispose(); annotationOverlay = null;
      return;
    }
    annotationUiContext = { surfaces: [surface], getScene, getPreview, getCamera, isBusy, claimEditHover, onEditMenuOpen };
    if (annotationOverlay) { annotationOverlay.update(annotationUiContext); return; }
    if (annotationUiLoad) return;
    const mounted = generation;
    const pending = Promise.resolve().then(load).then(({ createAnnotationOverlay }) => {
      if (mounted !== generation || !annotationUiContext || !container) return;
      annotationOverlay = createAnnotationOverlay({ container, annotationApi: {
        ANNOTATION_DEFAULTS, ANNOTATION_PALETTES, resolveAnnotationScale,
        annotationPanelsForFrame, annotationPanelBounds, hitTestAnnotationCell },
        editData: (panelUid) => !container.dispatchEvent(new CustomEvent("clustermap:edit-annotation", {
          bubbles: true, cancelable: true, detail: { chart, panelUid },
        })),
        getData, patch: (operations) => chart.patch(operations) });
      annotationOverlay.update(annotationUiContext);
      if (annotationPointer?.surface === surface) annotationOverlay.move(annotationPointer.event);
      annotationPointer = null;
    }).catch((error) => {
      if (mounted === generation) console.error("Could not load optional annotation controls", error);
    }).finally(() => { if (annotationUiLoad === pending) annotationUiLoad = null; });
    annotationUiLoad = pending;
  }
  function createToolbar() {
    const host = container, mounted = generation;
    const toolbar = container.ownerDocument.createElement("div");
    toolbar.className = "cm-plot-settings-toolbar";
    toolbar.setAttribute("role", "group"); toolbar.setAttribute("aria-label", "Figure settings");
    for (const kind of ["labels", "plot"]) {
      const button = container.ownerDocument.createElement("button");
      button.type = "button"; button.textContent = kind === "labels" ? "Edit labels" : "Edit plot"; button.dataset.kind = kind;
      button.setAttribute("aria-label", `Edit ${kind === "labels" ? "cluster labels" : "plot"}`);
      button.setAttribute("aria-haspopup", "dialog");
      button.onclick = () => { if (mounted === generation) usePlotUi((overlay) => overlay.open(kind, button)); };
      toolbar.append(button);
    }
    const reveal = (kind) => {
      if (mounted !== generation) return;
      clearTimeout(figureControlTimer); figureControlTimer = null;
      for (const button of toolbar.querySelectorAll("button")) button.toggleAttribute("data-revealed", button.dataset.kind === kind);
    };
    hideFigureControls = () => reveal(null);
    const hideLater = () => {
      if (mounted !== generation) return;
      clearTimeout(figureControlTimer); figureControlTimer = setTimeout(() => reveal(null), 350);
    };
    let touchStart = null;
    const regionAt = (event) => {
      const button = event.target.closest?.(".cm-plot-settings-toolbar button");
      if (button) return button.dataset.kind;
      const contains = (rect) => rect && event.clientX >= rect.left && event.clientX <= rect.right && event.clientY >= rect.top && event.clientY <= rect.bottom;
      return contains(figureControlRegions.labels) ? "labels" : contains(figureControlRegions.plot) ? "plot" : null;
    };
    const hover = (event) => {
      if (mounted !== generation) return;
      if (annotationUiContext && !annotationOverlay) annotationPointer = !event.buttons && !isBusy() && surface?.contains(event.target) ? {
        surface, event: { currentTarget: surface, clientX: event.clientX, clientY: event.clientY, buttons: event.buttons },
      } : null;
      if (event.pointerType === "touch") {
        if (touchStart && Math.hypot(event.clientX - touchStart.x, event.clientY - touchStart.y) > 8) { touchStart = null; reveal(null); }
        return;
      }
      if (isOpen() || otherMenuOpen()) { reveal(null); return; }
      const button = event.target.closest?.(".cm-plot-settings-toolbar button");
      if (button) { plotOverlay?.clearHover(); annotationOverlay?.clearHover(); reveal(button.dataset.kind); return; }
      if (event.buttons || event.shiftKey || event.ctrlKey || event.metaKey || event.altKey) { reveal(null); return; }
      if (plotOverlay?.hasHover || annotationOverlay?.hasHover) { reveal(null); return; }
      const kind = regionAt(event);
      if (kind) reveal(kind); else hideLater();
    };
    const touch = (event) => {
      if (mounted !== generation) return;
      annotationPointer = null;
      if (event.pointerType !== "touch" || isOpen() || otherMenuOpen()) return;
      touchStart = { x: event.clientX, y: event.clientY };
      const kind = regionAt(event);
      if (kind) { plotOverlay?.clearHover(); annotationOverlay?.clearHover(); }
      reveal(kind);
    };
    const touchEnd = () => { touchStart = null; };
    const touchCancel = () => { touchStart = null; reveal(null); };
    const leave = (event) => {
      if (mounted !== generation) return;
      annotationPointer = null;
      if (event.pointerType !== "touch") hideLater();
    };
    host.addEventListener("pointermove", hover);
    host.addEventListener("pointerleave", leave);
    host.addEventListener("pointerdown", touch);
    host.addEventListener("pointerup", touchEnd);
    host.addEventListener("pointercancel", touchCancel);
    detachFigureHover = () => {
      clearTimeout(figureControlTimer); hideFigureControls = () => {}; host.removeEventListener("pointermove", hover); host.removeEventListener("pointerleave", leave);
      host.removeEventListener("pointerdown", touch); host.removeEventListener("pointerup", touchEnd); host.removeEventListener("pointercancel", touchCancel);
    };
    host.append(toolbar); plotSettingsToolbar = toolbar;
  }

  // Anchor the controls to whole visible regions, independently of individual rows.
  function position() {
    const scene = getScene();
    if (!plotSettingsToolbar || plotSettingsToolbar.hidden || !scene?.bounds || !surface?.isConnected || !getCamera()) return;
    const box = surface.getBoundingClientRect(), host = container.getBoundingClientRect(), camera = getCamera();
    if (!box.width || !box.height || !camera.k) return;
    if (figureControlScene !== scene) {
      figureControlScene = scene;
      figureControlRows = [...scene.clusters.values()].sort((a, b) => a.y - b.y);
      figureControlLabels.clear();
    }
    const labels = plotSettingsToolbar.querySelector('[data-kind="labels"]');
    const plot = plotSettingsToolbar.querySelector('[data-kind="plot"]');
    const bounds = scene.bounds;
    const x1 = box.left + camera.x + bounds.minX * camera.k, x2 = box.left + camera.x + bounds.maxX * camera.k;
    const y1 = box.top + camera.y + bounds.minY * camera.k, y2 = box.top + camera.y + bounds.maxY * camera.k;
    const position = (button, right, top, left = null) => {
      button.hidden = false;
      const width = button.offsetWidth, height = button.offsetHeight;
      let x = Math.max(box.left + 4, Math.min(right - width, box.right - width - 4));
      let y = Math.max(box.top + 4, Math.min(top - height - 4, box.bottom - height - 4));
      // If there is no room above a label column, put the control beside it
      // rather than covering the first label's click and drag target.
      if (left !== null && top - height - 4 < box.top + 4) {
        if (right + width + 8 <= box.right) x = right + 4;
        else if (left - width - 8 >= box.left) x = left - width - 4;
      }
      const root = container, nearby = root.parentElement || root;
      const obstacles = [root.querySelector("canvas.clusterMapMinimap"), nearby.querySelector(".cm-plot-selection-toolbar")];
      for (const element of obstacles) {
        const other = element?.getBoundingClientRect();
        if (!other?.width || !other.height || x >= other.right || x + width <= other.left || y >= other.bottom || y + height <= other.top) continue;
        if (other.bottom + height + 4 <= box.bottom) y = other.bottom + 4;
        else if (other.left - width - 4 >= box.left) x = other.left - width - 4;
      }
      if (left !== null && y + height > top && x < right && x + width > left) {
        if (right + width + 8 <= box.right) x = right + 4;
        else if (left - width - 8 >= box.left) x = left - width - 4;
      }
      button.style.left = `${x - host.left}px`; button.style.top = `${y - host.top}px`;
    };
    plot.hidden = x2 < box.left || x1 > box.right || y2 < box.top || y1 > box.bottom;
    figureControlRegions.plot = plot.hidden ? null : { left: Math.max(x1, box.left), right: Math.min(x2, box.right),
      top: Math.max(y1, box.top), bottom: Math.min(y2, box.bottom) };
    if (!plot.hidden) position(plot, Math.min(x2, box.right - 4), Math.max(y1, box.top));
    const label = clusterLabelLayout(getConfig());
    const minY = -camera.y / camera.k - label.bottom;
    const maxY = box.height / camera.k - camera.y / camera.k - label.top;
    let low = 0, high = figureControlRows.length;
    while (low < high) { const mid = (low + high) >>> 1; if (figureControlRows[mid].y < minY) low = mid + 1; else high = mid; }
    let end = low;
    while (end < figureControlRows.length && figureControlRows[end].y <= maxY) end++;
    let labelBounds = null, labelLeft = Infinity, labelRight = -Infinity;
    // Sample visible rows to find the column edges, and cache measurements in
    // world coordinates so panning does not repeatedly measure text.
    const step = Math.max(1, Math.ceil((end - low) / 16));
    for (let i = low; i < end; i += step) {
      const row = figureControlRows[i];
      const anchor = box.left + camera.x + (row.x + row.info.x) * camera.k;
      if ((row.info.anchor === "end" && anchor < box.left) || (row.info.anchor === "start" && anchor > box.right)) continue;
      let world = figureControlLabels.get(row.source.uid);
      if (!world) {
        const measured = chart.screenBounds({ clusterLabels: [row.source.uid] });
        if (!measured) continue;
        world = { left: (measured.left - box.left - camera.x) / camera.k, right: (measured.right - box.left - camera.x) / camera.k,
          top: (measured.top - box.top - camera.y) / camera.k };
        figureControlLabels.set(row.source.uid, world);
      }
      const candidate = { left: box.left + camera.x + world.left * camera.k, right: box.left + camera.x + world.right * camera.k,
        top: box.top + camera.y + world.top * camera.k };
      if (candidate.right < box.left || candidate.left > box.right) continue;
      labelBounds ||= candidate;
      labelLeft = Math.min(labelLeft, candidate.left); labelRight = Math.max(labelRight, candidate.right);
    }
    labels.hidden = !labelBounds;
    figureControlRegions.labels = labels.hidden ? null : { left: Math.max(box.left, labelLeft - 8), right: Math.min(box.right, labelRight + 8),
      top: Math.max(box.top, box.top + camera.y + (figureControlRows[low].y + label.top) * camera.k),
      bottom: Math.min(box.bottom, box.top + camera.y + (figureControlRows[end - 1].y + label.bottom) * camera.k) };
    if (labelBounds) position(labels, Math.min(labelRight, box.right - 4), Math.max(labelBounds.top, box.top), labelLeft);
  }


  function dispose() {
    generation++;
    clearPlotUiTrigger();
    annotationUiContext = plotUiContext = null;
    annotationPointer = null;
    annotationUiLoad = plotUiLoad = null;
    annotationOverlay?.dispose(); annotationOverlay = null;
    plotOverlay?.dispose(); plotOverlay = null;
    detachFigureHover(); detachFigureHover = () => {};
    hideFigureControls = () => {};
    figureControlTimer = null;
    plotSettingsToolbar?.remove(); plotSettingsToolbar = null;
    figureControlScene = null; figureControlRows = []; figureControlLabels.clear(); figureControlRegions = {};
    container = surface = null;
  }
  return {
    get isOpen() { return isOpen(); },
    position,
    refresh() { annotationPointer = null; annotationOverlay?.refresh(); plotOverlay?.refresh(); },
    dispose,
    placeSequenceFeature(button) { usePlotUi((overlay) => overlay.startFeaturePlacement(button)); },
    update(next) {
      if (container !== next.container) { dispose(); container = next.container; }
      if (surface !== next.surface) annotationPointer = null;
      surface = next.surface;
      updateAnnotations(next.annotationsEnabled && next.data.clusters?.length);
      plotUiContext = { surface, getScene, getCamera, isBusy, claimEditHover, onEditMenuOpen };
      if (!plotSettingsToolbar) createToolbar();
      plotSettingsToolbar.hidden = !next.data.clusters?.length;
      position();
      if (plotOverlay) plotOverlay.update(plotUiContext);
      else if (!plotUiLoad && next.data.clusters?.some((cluster) => cluster.loci?.some((locus) => locus.features?.length))) loadPlotUi();
      else if (!plotUiLoad && plotUiTrigger?.surface !== surface) {
        clearPlotUiTrigger();
        const target = surface, mounted = generation;
        const handler = (event) => {
          if (mounted !== generation || surface !== target) return;
          clearPlotUiTrigger();
          const point = { clientX: event.clientX, clientY: event.clientY, buttons: event.buttons,
            shiftKey: event.shiftKey, ctrlKey: event.ctrlKey, metaKey: event.metaKey, altKey: event.altKey };
          loadPlotUi().then((overlay) => { if (overlay && mounted === generation && surface === target) overlay.move(point); });
        };
        plotUiTrigger = { surface: target, handler };
        target.addEventListener("pointermove", handler);
      }
    },
  };
}

/** Rollup embeds these files; unbundled browser modules load them by URL. */

function installStyle(root, id, css) {
  if (root.querySelector(`style[id="${id}"]`)) return;
  const style = (root.ownerDocument || root).createElement("style");
  style.id = id; style.textContent = css;
  (root.head || root).append(style);
}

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

function resolveTheme(mode = "auto") {
  const dark = mode === "dark" || mode === "auto" && globalThis.matchMedia?.("(prefers-color-scheme: dark)").matches;
  return { mode: dark ? "dark" : "light", ...uiPalettes[dark ? "dark" : "light"] };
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

const css$1 = uiAppearanceStyles(":where(.cm-chart,.cm-ui)") + lightControlStyles +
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

/** Scoped CSS keeps multiple independently themed charts on one page possible. */
function applyTheme(element, mode = "auto") {
  if (!element) return;
  element.classList.add("cm-chart");
  element.dataset.clustermapTheme = resolveTheme(mode).mode;
  applyUiAppearance(element, mode);
  installStyle(element.getRootNode(), "clustermap-theme-style", css$1);
}

/** Shared fixed-height row window for scrollable data editors. */
const DATA_ROW_HEIGHT = 34;

const DATA_EDITOR_CSS = `
${uiAppearanceStyles(":where(.cm-ui)")}
.cm-data-ui .cm-data-icon-button { display:inline-grid; place-items:center; width:var(--cm-icon-size,28px); min-width:var(--cm-icon-size,28px); min-height:var(--cm-icon-size,28px); padding:0; border:0; background:transparent; color:var(--cm-muted,var(--_cm-muted,#64748b)); line-height:1; }
.cm-data-ui .cm-data-icon-button:hover:not(:disabled) { background:var(--cm-hover,var(--_cm-hover,#e3ecf8)); color:var(--cm-accent,var(--_cm-accent,#1677ff)); }
.cm-data-icon-button svg { width:16px; height:16px; fill:none; stroke:currentColor; stroke-width:1.8; stroke-linecap:round; stroke-linejoin:round; }
.cm-data-toolbar { display:flex; flex-wrap:wrap; align-items:center; gap:8px; flex-shrink:0; }
.cm-data-error { color:var(--cm-danger,var(--_cm-danger,#b42318)); font-size:12px; margin:6px 0; }
.cm-data-error:empty { display:none; }
.cm-data-panel { display:flex; flex-direction:column; flex:1; min-width:0; min-height:0; gap:8px; }
.cm-data-tools { flex-shrink:0; }
.cm-data-actions { display:flex; align-items:center; gap:6px; flex-shrink:0; }
.cm-data-head { box-sizing:border-box; height:32px; border-bottom:1px solid var(--cm-border,var(--_cm-border,#dbe2eb)); background:var(--cm-subtle,var(--_cm-subtle,#f3f6fa)); color:var(--cm-muted,var(--_cm-muted,#556274)); font-size:11px; line-height:20px; font-weight:650; text-align:left; }
.cm-data-row { --cm-row-background:var(--cm-surface,var(--_cm-surface,#fff)); box-sizing:border-box; height:${DATA_ROW_HEIGHT}px; border-bottom:1px solid var(--cm-border,var(--_cm-border,#eee)); background:var(--cm-row-background); font-size:13px; line-height:20px; }
.cm-data-row > :is(th,td) { height:${DATA_ROW_HEIGHT}px; box-sizing:border-box; background:var(--cm-row-background); border-bottom:1px solid var(--cm-border,var(--_cm-border,#eee)); }
.cm-data-row:hover { --cm-row-background:var(--cm-hover,var(--_cm-hover,#e3ecf8)); }
.cm-data-row.is-selected { --cm-row-background:var(--cm-selection,var(--_cm-selection,#d6e6fc)); }
.cm-data-row:is(:hover,.is-selected) { --cm-edit-icon-width:20px; }
.cm-data-cell { box-sizing:border-box; padding:0 8px; text-align:left; vertical-align:middle; min-width:0; overflow:hidden; text-overflow:ellipsis; white-space:nowrap; }
.cm-data-cell--select { width:32px; min-width:32px; padding:0; text-align:center; }
span.cm-data-cell--select { display:flex; align-items:center; justify-content:center; }
.cm-data-cell--select input { display:block; margin:auto; }
.cm-data-cell > input[type=color] { display:block; }
`;

function installDataEditorStyle(root) { installStyle(root, "cm-data-editor-style", (root.host ? controlStyles : lightControlStyles) + DATA_EDITOR_CSS); }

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

const css = ".cm-tree-controls { --_cm-control-height:26px; --_cm-control-padding:3px 7px; --_cm-control-radius:4px; width:280px; max-width:calc(100vw - 40px); max-height:75vh; overflow:auto; font:inherit; font-size:12px; line-height:1.4; color:inherit; text-align:left; }\n.cm-tree-controls * { box-sizing:border-box; }\n.cm-tree-controls .cm-tree-content { display:flex; flex-direction:column; align-items:stretch; gap:10px; }\n.cm-tree-controls .cm-tree-content > * { min-width:0; }\n.cm-tree-controls .cm-tree-primary { display:flex; flex-wrap:wrap; align-items:center; gap:8px; }\n.cm-tree-controls .cm-tree-primary > .cm-tree-row { flex-basis:100%; margin-top:2px; }\n.cm-tree-controls .cm-tree-row { display:flex; align-items:center; gap:6px; margin:0; }\n.cm-tree-controls .cm-tree-row > span { flex:1; min-width:0; }\n.cm-tree-controls input[type=number] { width:52px; min-width:0; }\n.cm-tree-controls input[type=color] { width:24px; height:20px; }\n.cm-tree-controls input[type=checkbox] { width:12px; height:12px; margin:0; }\n.cm-tree-controls .cm-tree-heading { font-size:12px; font-weight:600; margin-bottom:2px; overflow:hidden; text-overflow:ellipsis; white-space:nowrap; }\n.cm-tree-controls details { border-top:1px solid var(--cm-border,var(--_cm-border,#e5e9ef)); }\n.cm-tree-controls details[open] { padding-bottom:2px; }\n.cm-tree-controls .cm-tree-branch-head, .cm-tree-controls .cm-tree-branch-row { display:grid; grid-template-columns:minmax(0,1fr) 32px 52px 26px; column-gap:8px; align-items:center; }\n.cm-tree-controls .cm-tree-branch-head { margin-top:7px; color:var(--cm-muted,var(--_cm-muted,#687586)); font-size:10px; }\n.cm-tree-controls .cm-tree-branch-row { margin-top:6px; }\n.cm-tree-controls .cm-tree-branch-row input[type=color] { justify-self:center; }\n.cm-tree-controls .cm-tree-reset { width:26px; min-height:26px; padding:0; }\n.cm-tree-controls .cm-tree-wide { display:block; }\n.cm-tree-controls .cm-tree-wide > span { display:block; margin:5px 0; }\n.cm-tree-controls .cm-tree-wide input { width:100%; }\n.cm-tree-controls .cm-tree-format { display:flex; align-items:center; flex-wrap:wrap; gap:8px; margin-top:8px; }\n.cm-tree-controls .cm-tree-format .cm-tree-row { gap:4px; }\n.cm-tree-controls .cm-tree-separator { border:0; border-top:1px solid var(--cm-border,var(--_cm-border,#e5e9ef)); margin:6px 0; }\n.cm-tree-controls .cm-tree-actions { display:flex; gap:8px; padding-top:9px; border-top:1px solid var(--cm-border,var(--_cm-border,#e5e9ef)); }\n.cm-tree-controls [role=status]:empty { display:none; }\n.cm-tree-controls [role=status] { color:var(--cm-danger,var(--_cm-danger,#a13c46)); margin:6px 0 0; }\n\n.cm-tree-controls .cm-tree-scope { margin:0 0 6px; color:var(--cm-muted,var(--_cm-muted,#687586)); font-size:11px; }\n\n.cm-tree-controls .cm-tree-ladder { display:flex; align-items:center; gap:6px; flex-wrap:wrap; }\n.cm-tree-controls .cm-tree-ladder > span { flex:1; min-width:100%; font-weight:600; }\n";

/** Controls for a single tree node and its subtree. */
function createTreeControls({ tree, config, patch, rotate, clusters = [], nodeUid = null,
  onResize, document: doc = globalThis.document, styleRoot = doc }) {
  installDataEditorStyle(styleRoot);
  installStyle(styleRoot, "clustermap-tree-controls-style", css);
  const ui = createControls(doc);
  const element = (tag, parent, text, className) => ui.el(tag, text, parent, className);
  const container = element("div", null, undefined, "cm-ui cm-data-ui cm-tree-controls");
  const message = element("p"); message.setAttribute("role", "status");
  const run = createActionRunner((text) => { message.textContent = text; });
  const button = (parent, title, action, className) => ui.button(parent, title, () => run(action), className);
  const input = (parent, title, type, value, options = {}) => {
    const row = ui.row(parent, title); row.className = "cm-tree-row";
    return ui.input(row, title, value, type, options);
  };
  const nodesById = treeMetrics(tree).nodes;
  const clusterNames = new Map(clusters.map((cluster) => [cluster.uid, cluster.name || cluster.label || cluster.uid]));
  const descriptions = new Map();
  const describe = (uid) => {
    if (descriptions.has(uid)) return descriptions.get(uid);
    const node = nodesById.get(uid);
    const children = node.children?.map(describe);
    const info = children ? { count: children.reduce((sum, child) => sum + child.count, 0), labels: children.flatMap((child) => child.labels).slice(0, 2) }
      : { count: 1, labels: [node.label || clusterNames.get(node.cluster) || node.cluster] };
    descriptions.set(uid, info);
    return info;
  };
  const titleFor = (uid) => {
    const node = nodesById.get(uid);
    if (node.label) return node.label;
    const { count, labels } = describe(uid);
    return uid === tree.root ? `All ${count} clusters` : `${labels.join(" + ")}${count > 2 ? ` + ${count - 2} more` : ""}`;
  };
  const uid = nodesById.has(nodeUid) ? nodeUid : tree.root;
  const host = element("div", container, undefined, "cm-tree-content");

  const colourInput = (parent, title, value, fallback, onChange) => {
    const picker = element("input", parent); picker.type = "color";
    const initial = color(value || fallback)?.formatHex() || "#555555";
    let override = value ?? null;
    const refresh = () => {
      picker.value = color(override || fallback)?.formatHex() || initial;
      picker.title = `${title}${override === null ? " (inherited)" : ""}`;
    };
    picker.setAttribute("aria-label", title); refresh();
    picker.oninput = () => {
      if (picker.value === override) return;
      run(() => { onChange(picker.value); override = picker.value; picker.title = title; });
    };
    picker.onchange = picker.oninput;
    return { reset: () => { override = null; refresh(); } };
  };
  const liveNumber = (control, onChange) => {
    let previous = control.value === "" ? null : Number(control.value);
    control.oninput = () => {
      if (!control.validity.valid) return;
      const next = control.value === "" ? null : Number(control.value);
      if (next === previous) return;
      run(() => { onChange(next); previous = next; });
    };
    control.onchange = control.oninput;
    return (value = "") => { control.value = value; previous = value === "" ? null : Number(value); };
  };
  const resetButton = (parent, title, action) => {
    const control = button(parent, "↺", action, "cm-tree-reset");
    control.title = title; control.setAttribute("aria-label", title); return control;
  };
  function renderNode() {
    if (!host || !uid) return;
    host.replaceChildren();
    host.setAttribute("role", "group"); host.setAttribute("aria-label", "Tree node settings");
    const heading = element("div", host, titleFor(uid), "cm-tree-heading"); heading.title = heading.textContent;
    const primary = element("div", host, undefined, "cm-tree-primary");
    if (canRerootTree(tree)) {
      const root = button(primary, "Root here", () => patch([{ type: "tree.reroot", nodeId: uid }]));
      root.disabled = uid === tree.root;
      root.title = "Root on the branch above this node";
      const resetRoot = button(primary, "Reset rooting", () => patch([{ type: "tree.reroot.reset" }]));
      resetRoot.disabled = !tree.rooting;
    }
    const scope = element("p", host, nodesById.get(uid).children ? "Changes apply to this clade." : "Changes apply to this branch.", "cm-tree-scope");
    scope.setAttribute("role", "note");
    if (!nodesById.get(uid).children) { onResize?.(); return; }
    button(primary, "Rotate branches", () => rotate(uid));
    const ladder = element("div", host, undefined, "cm-tree-ladder");
    element("span", ladder, "Ladderize clade");
    const small = button(ladder, "Small first", () => patch([{ type: "tree.ladderize", nodeId: uid, direction: "ascending" }]));
    small.title = "Order smaller descendant clades first";
    const large = button(ladder, "Large first", () => patch([{ type: "tree.ladderize", nodeId: uid, direction: "descending" }]));
    large.title = "Order larger descendant clades first";
    const collapsed = input(primary, "Collapse subtree", "checkbox", tree.presentation?.subtrees?.[uid]?.collapsed);
    collapsed.onchange = () => {
      if (!run(() => patch([{ type: "tree.presentation.update", scope: "subtree", ids: [uid],
        changes: { collapsed: collapsed.checked || null } }]))) collapsed.checked = !collapsed.checked;
    };
    const rowsCollapsed = input(primary, "Collapse rows", "checkbox", tree.presentation?.subtrees?.[uid]?.rowsCollapsed);
    rowsCollapsed.onchange = () => {
      if (!run(() => patch([{ type: "tree.presentation.update", scope: "subtree", ids: [uid],
        changes: { rowsCollapsed: rowsCollapsed.checked || null } }]))) rowsCollapsed.checked = !rowsCollapsed.checked;
    };
    const styleDetails = element("details", host);
    element("summary", styleDetails, "Style clade…");
    styleDetails.ontoggle = () => onResize?.();
    const styleColumns = element("div", styleDetails, undefined, "cm-tree-branch-head");
    styleColumns.setAttribute("aria-hidden", "true");
    element("span", styleColumns, ""); element("span", styleColumns, "Colour");
    element("span", styleColumns, "Width"); element("span", styleColumns, "");
    const inheritedBranch = (scope) => {
      const collection = scope === "subtree" ? "subtrees" : "nodes";
      const records = tree.presentation?.[collection] || {};
      const record = { ...records[uid] }; delete record.branch;
      const inherited = resolveTreePresentation({ ...tree, presentation: {
        ...tree.presentation, [collection]: { ...records, [uid]: record },
      } }, config);
      return (scope === "subtree" ? inherited.stems : inherited.branches).get(uid) || inherited.base;
    };
    const branchControls = (scope, title, style, fallback) => {
      const row = element("div", styleDetails, undefined, "cm-tree-branch-row");
      const name = element("span", row, title);
      name.title = scope === "subtree" ? "Branches within this clade, excluding its incoming branch." : "Only the horizontal branch entering this node.";
      const update = (branch) => patch([{ type: "tree.presentation.update", scope, ids: [uid], changes: { branch } }]);
      const colour = colourInput(row, `${title} colour`, style?.colour, fallback.colour, (colour) => update({ colour }));
      const width = element("input", row); width.type = "number";
      Object.assign(width, { min: "0.1", step: "any", value: style?.width ?? fallback.width });
      width.setAttribute("aria-label", `${title} thickness`); width.title = "Thickness (px); leave blank to inherit";
      const clearWidth = liveNumber(width, (width) => update({ width }));
      width.onblur = () => {
        if (width.value !== "") return;
        const current = resolveTreePresentation(tree, config);
        clearWidth((scope === "subtree" ? current.stems : current.branches).get(uid)?.width ?? current.base.width);
      };
      resetButton(row, `Reset ${title.toLowerCase()} style`, () => { update(null); colour.reset(); clearWidth(fallback.width); });
    };
    branchControls("subtree", "Subtree", tree.presentation?.subtrees?.[uid]?.branch, inheritedBranch("subtree"));
    const record = tree.presentation?.nodes?.[uid] || {};
    if (uid !== tree.root) branchControls("node", "Incoming branch", record.branch, inheritedBranch("node"));
    const labelDetails = element("details", host);
    element("summary", labelDetails, "Label clade…");
    labelDetails.ontoggle = () => onResize?.();
    const label = record.label || {};
    const text = input(labelDetails, "Label", "text", label.text, { placeholder: "Clade label" });
    text.setAttribute("aria-label", "Annotation text"); text.parentElement.classList.add("cm-tree-wide");
    const updateLabel = (label) => patch([{ type: "tree.presentation.update", scope: "node", ids: [uid], changes: { label } }]);
    let previousText = text.value;
    text.oninput = () => {
      if (text.value === previousText) return;
      run(() => { updateLabel({ text: text.value || null }); previousText = text.value; });
    };
    const formatting = element("div", labelDetails, undefined, "cm-tree-format");
    const colour = colourInput(formatting, "Text colour", label.colour, "#333", (colour) => updateLabel({ colour }));
    const size = element("input", formatting); size.type = "number";
    Object.assign(size, { min: "1", step: "any", value: label.fontSize ?? "", placeholder: "10" });
    size.setAttribute("aria-label", "Text size"); size.title = "Text size (px); leave blank to inherit";
    const bold = input(formatting, "Bold", "checkbox", label.fontWeight === 700);
    const italic = input(formatting, "Italic", "checkbox", label.fontStyle === "italic");
    const clearSize = liveNumber(size, (fontSize) => updateLabel({ fontSize }));
    bold.onchange = () => run(() => updateLabel({ fontWeight: bold.checked ? 700 : null }));
    italic.onchange = () => run(() => updateLabel({ fontStyle: italic.checked ? "italic" : null }));
    resetButton(formatting, "Clear label and formatting", () => {
      updateLabel(null);
      text.value = ""; previousText = ""; colour.reset(); clearSize(); bold.checked = false; italic.checked = false;
    });
    const actions = element("div", host, undefined, "cm-tree-actions");
    const resetNode = button(actions, "Reset node and clade settings", () => {
      if (tree.presentation?.subtrees?.[uid] || tree.presentation?.nodes?.[uid]) {
        patch([
          { type: "tree.presentation.reset", scope: "subtree", ids: [uid] },
          { type: "tree.presentation.reset", scope: "node", ids: [uid] },
        ]);
      }
      renderNode();
      host.querySelector(".cm-tree-actions button")?.focus({ preventScroll: true });
    });
    resetNode.title = "Reset this node's subtree style, collapse, incoming branch and label; keep descendant overrides and automatic colouring.";
    onResize?.();
  }
  renderNode();
  container.append(message);
  return container;
}

// Top-layer menus remain above host application panels and ancestor stacking contexts.
// Manual popovers retain the existing outside-click and Escape handling.
function showTopLayer(element) {
  if (typeof element?.showPopover !== "function") return;
  element.setAttribute("popover", "manual");
  if (!element.matches(":popover-open")) element.showPopover();
}

function hideTopLayer(element) {
  if (typeof element?.hidePopover === "function" && element.matches(":popover-open")) element.hidePopover();
}

/** Shared eye glyph for domain visibility controls. */
function visibilityIcon(document, hidden = false) {
  const namespace = "http://www.w3.org/2000/svg";
  const svg = document.createElementNS(namespace, "svg");
  svg.setAttribute("viewBox", "0 0 24 24"); svg.setAttribute("aria-hidden", "true");
  const eye = document.createElementNS(namespace, "path"); eye.setAttribute("d", "M2 12s3.5-6 10-6 10 6 10 6-3.5 6-10 6S2 12 2 12Z");
  const pupil = document.createElementNS(namespace, "circle"); pupil.setAttribute("cx", "12"); pupil.setAttribute("cy", "12"); pupil.setAttribute("r", "3");
  const slash = document.createElementNS(namespace, "path"); slash.setAttribute("d", "M4 4l16 16"); slash.setAttribute("data-visibility-slash", "");
  if (!hidden) slash.setAttribute("display", "none");
  svg.append(eye, pupil, slash); return svg;
}

// Browser-only tooltip lifecycle shared by any chart renderer. Menu content is

function createHtmlOverlay({
  tooltip,
  scales,
  actions,
  eventNamespace = ".clusterMapTooltip",
}) {
  const windowRef = tooltip.node()?.ownerDocument?.defaultView;
  const clickEvent = `click${eventNamespace}`;
  const keyEvent = `keydown${eventNamespace}`;
  let focusTarget = null;
  let treeMenu = false;
  let menuTree = null;

  const hide = (returnFocus = false) => {
    if (windowRef) select(windowRef).on(clickEvent, null).on(keyEvent, null);
    hideTopLayer(tooltip.node());
    tooltip.style("opacity", 0).style("pointer-events", "none").attr("aria-hidden", "true").property("inert", true);
    const wasTreeMenu = treeMenu;
    treeMenu = false;
    menuTree = null;
    if (returnFocus && focusTarget?.isConnected) focusTarget.focus?.({ preventScroll: true });
    focusTarget = null;
    if (wasTreeMenu) tooltip.html("");
  };

  const dismissOnOutsideClick = (event) => {
    const node = tooltip.node();
    if (event.button !== undefined && event.button !== 0) return;
    if (!node || event.target === node || node.contains(event.target) || event.composedPath?.().includes(node)) return;
    hide();
  };

  const position = (event) => {
    const bounds = tooltip.node().getBoundingClientRect();
    const rect = event.target?.getBoundingClientRect?.();
    const x = event.clientX ?? (rect ? rect.x + rect.width / 2 : 0);
    const y = event.clientY ?? (rect ? rect.y + rect.height : 0);
    tooltip
      .interrupt()
      .style("left", `${Math.max(8, Math.min(x - bounds.width / 2, (windowRef?.innerWidth || Infinity) - bounds.width - 8))}px`)
      .style("top", `${Math.max(8, Math.min(y + 12, (windowRef?.innerHeight || Infinity) - bounds.height - 8))}px`)
      .style("opacity", 1)
      .style("pointer-events", "all");
  };
  const show = (event, contents) => {
    prepareUi(contents.node());
    tooltip.html("").append(() => contents.node());
    tooltip.attr("aria-hidden", null).property("inert", false).style("position", "fixed");
    showTopLayer(tooltip.node());
    position(event);
    // Register as soon as the menu opens. Waiting until the pointer enters
    // the tooltip leaves context menus unable to dismiss on an outside click.
    if (windowRef) select(windowRef).on(clickEvent, dismissOnOutsideClick, { capture: true }).on(keyEvent, (key) => {
      if (key.key === "Escape") { key.preventDefault(); hide(treeMenu); }
    });
  };

  const geneContents = (gene, originEvent) => {
    const div = create$1("div").attr("class", "tooltip-contents cm-gene-tooltip");
    div.append("label").attr("for", "gene-label-input").text("Edit label");
    const text = div.append("input").attr("id", "gene-label-input").attr("type", "text")
      .attr("value", gene.label || gene.name || gene.uid);
    div.append("label").attr("for", "gene-qualifiers-input").text("Gene qualifiers");
    const select = div.append("select").attr("id", "gene-qualifiers-input").attr("multiple", true)
      .attr("size", 4);
    const names = gene.names || {};
    select.selectAll("option").data(Object.keys(names)).join("option")
      .text((key) => `${names[key]} [${key}]`).attr("value", (key) => names[key]);
    if (gene.domains?.length) {
      const domainColours = actions.domainColours();
      div.append("strong").text("Domains");
      div.append("small").attr("class", "cm-domain-help").text(`Gene offsets: 0-based, end exclusive · ${(gene.bio || gene).end - (gene.bio || gene).start} nt`);
      const list = div.append("div").attr("class", "cm-gene-domains");
      const orderDomains = (a, b) => a.domain.start - b.domain.start || a.domain.end - b.domain.end || a.index - b.index;
      const entries = gene.domains.map((domain, index) => ({ domain, index })).sort(orderDomains);
      entries.forEach(({ domain, index }) => {
        const card = list.append("div").datum({ domain, index }).attr("class", "cm-gene-domain-card");
        const section = card.append("details").attr("class", "cm-gene-domain");
        section.on("toggle", () => { if (!tooltip.property("inert")) position(originEvent); });
        const summary = section.append("summary");
        const title = summary.append("span").attr("class", "cm-domain-title");
        const setTitle = () => { const value = [domain.name, domain.accession, domain.source].filter(Boolean).join(" · ") || "Domain"; title.text(value).attr("title", value); };
        setTitle();
        const swatch = summary.append("span").attr("class", "cm-domain-swatch").attr("aria-hidden", "true")
          .style("background-color", actions.domainColour(domain, domainColours));
        const visibility = card.append("button").attr("type", "button").attr("class", "cm-domain-visibility");
        const icon = visibilityIcon(tooltip.node().ownerDocument, Boolean(domain.hidden));
        visibility.node().append(icon);
        const slash = icon.querySelector("[data-visibility-slash]");
        const updateVisibility = () => {
          const label = `${domain.hidden ? "Show" : "Hide"} ${domain.name || domain.accession || "domain"}`;
          visibility.attr("aria-label", label).attr("title", label);
          if (domain.hidden) slash.removeAttribute("display"); else slash.setAttribute("display", "none");
          card.classed("cm-domain-hidden", Boolean(domain.hidden));
        };
        updateVisibility();
        const fields = section.append("div").attr("class", "cm-gene-domain-fields");
        const status = fields.append("small").attr("class", "cm-domain-error").attr("role", "alert");
        const addField = (key, label, type, value) => {
          const row = fields.insert("label", ".cm-domain-error"); row.append("span").text(label);
          const input = row.append("input").attr("type", type).attr("aria-label", `${label} for ${domain.name || domain.accession || "domain"}`)
            .property("value", value ?? "");
          if (type === "number") input.attr("min", 0).attr("max", (gene.bio || gene).end - (gene.bio || gene).start).attr("step", 1).attr("required", true);
          input.on("change", (event) => {
            const raw = event.target.value;
            const next = type === "number" ? (raw === "" ? NaN : Number(raw)) : raw.trim() || null;
            try {
              actions.updateDomain(gene, index, { [key]: next }); status.text("");
              setTitle();
              swatch.style("background-color", actions.domainColour(domain, actions.domainColours()));
              updateVisibility();
              if (key === "start" || key === "end") list.selectAll(".cm-gene-domain-card").sort(orderDomains);
            } catch (error) { status.text(error.message); }
          });
        };
        addField("name", "Name", "text", domain.name);
        addField("accession", "Accession", "text", domain.accession);
        addField("source", "Source", "text", domain.source);
        addField("start", "Start", "number", domain.start);
        addField("end", "End", "number", domain.end);
        visibility.on("click", (event) => {
          event.stopPropagation();
          try { actions.updateDomain(gene, index, { hidden: !domain.hidden }); status.text(""); updateVisibility(); }
          catch (error) { status.text(error.message); }
        });
        const colourRow = fields.insert("label", ".cm-domain-error"); colourRow.append("span").text("Colour");
        const picker = color(actions.domainColour(domain, domainColours));
        colourRow.append("input").attr("type", "color").attr("aria-label", `Colour for ${domain.name || domain.accession || "domain"}`)
          .property("value", picker ? picker.formatHex() : "#000000")
          .on("change", (event) => { try { actions.updateDomain(gene, index, { colour: event.target.value }); swatch.style("background-color", event.target.value); status.text(""); } catch (error) { status.text(error.message); } });
      });
    }
    const groupId = scales.group(gene.uid);
    const group = div.append("div").attr("class", "cm-gene-property").style("margin-top", "2px");
    group.append("span").text("Similarity group: ");
    group.append("span").text(scales.name(groupId)).style("color", scales.colour(groupId)).style("font-weight", "bold");
    const colour = color(gene.colour || scales.colour(groupId));
    const pickerColour = colour ? colour.formatHex() : "#000000";
    const geneColour = div.append("label").attr("class", "cm-gene-property");
    geneColour.append("span").text("Choose gene colour:");
    geneColour.append("input")
      .attr("type", "color").attr("value", pickerColour).property("value", pickerColour)
      .on("change", (event) => actions.updateGene(gene, { colour: event.target.value }));
    const anchor = div.append("div").attr("class", "cm-gene-anchor").attr("role", "group").attr("aria-label", "Anchor on gene");
    anchor.append("span").text("Anchor on gene:");
    anchor.append("div").attr("class", "cm-gene-anchor-buttons").selectAll("button")
      .data([["left", "Left"], ["centre", "Centre"], ["right", "Right"]]).join("button")
      .attr("type", "button").text((option) => option[1]).on("click", (event, option) => actions.anchorGene(gene, option[0]));
    if (typeof actions.revealGene === "function") {
      div.append("button").text("Reveal in data editor").on("click", () => {
        actions.revealGene(gene);
        hide();
      });
    }
    text.on("input", (event) => { actions.updateGene(gene, { label: event.target.value }); select.attr("value", null); });
    select.on("change", (event) => { actions.updateGene(gene, { label: event.target.value }); text.attr("value", event.target.value); });
    return div;
  };

  const groupContents = (group) => {
    const div = create$1("div").attr("class", "tooltip-contents");
    div.append("label").text("Edit label");
    const text = div.append("input").attr("type", "text").attr("value", group.label || group.uid);
    div.append("label").text("Merge with...");
    const groups = actions.getGroups();
    const select = div.append("select").attr("multiple", true);
    select.selectAll("option").data(groups.filter((candidate) => candidate.uid !== group.uid)).join("option")
      .text((candidate) => candidate.label).attr("value", (candidate) => candidate.uid);
    div.append("button").text("Merge!").on("click", () => {
      const sourceIds = [...select.node().options]
        .filter((option) => option.selected)
        .map((option) => groups.find((candidate) => String(candidate.uid) === option.value)?.uid)
        .filter((uid) => uid !== undefined);
      if (sourceIds.length) actions.mergeGroups(group, sourceIds);
    });
    const colour = color(group.colour);
    const pickerColour = colour ? colour.formatHex() : "#000000";
    div.append("label").text("Choose group colour: ").append("input")
      .attr("type", "color").attr("value", pickerColour).property("value", pickerColour)
      .on("change", (event) => actions.updateGroup(group, { colour: event.target.value }));
    div.append("button").text("Hide group").on("click", () => actions.updateGroup(group, { hidden: true }));
    if (typeof actions.revealGroup === "function") {
      div.append("button").text("Reveal in data editor").on("click", () => {
        actions.revealGroup(group);
        hide();
      });
    }
    text.on("input", (event) => actions.updateGroup(group, { label: event.target.value }));
    return div;
  };

  const domainContents = (domain) => {
    const div = create$1("div").attr("class", "tooltip-contents");
    const targets = actions.domainTargets(domain);
    div.append("label").attr("for", "domain-legend-name").text("Domain name");
    div.append("input").attr("id", "domain-legend-name").attr("type", "text").property("value", domain.name || "")
      .on("change", (event) => actions.updateDomains(targets, { name: event.target.value.trim() || null }));
    if (domain.accession) div.append("div").text(`Accession: ${domain.accession}`);
    const row = div.append("label").attr("class", "cm-gene-property");
    row.append("span").text("Domain colour:");
    const value = color(domain.colour);
    row.append("input").attr("type", "color").attr("aria-label", "Domain colour")
      .property("value", value ? value.formatHex() : "#000000")
      .on("change", (event) => actions.updateDomains(targets, { colour: event.target.value }));
    div.append("button").text("Hide domain").on("click", () => { actions.updateDomains(targets, { hidden: true }); hide(); });
    return div;
  };

  return {
    node: tooltip.node(),
    hide,
    get isOpen() { return !tooltip.property("inert") && Number.parseFloat(tooltip.style("opacity")) > 0; },
    isMenuOpenFor: (tree) => !tooltip.property("inert") && (!treeMenu || menuTree === tree),
    enter: () => {
      tooltip
        .interrupt()
        .attr("aria-hidden", null).property("inert", false)
        .style("opacity", 1)
        .style("pointer-events", "all");
      // A chart must never replace another chart's window listener. The
      // namespace is supplied by the chart runtime and removed on dismissal.
      if (windowRef) select(windowRef).on(clickEvent, dismissOnOutsideClick, { capture: true });
    },
    // Menus remain open until an explicit outside click or Escape.
    leave: () => {},
    show,
    showGeneMenu: (event, gene) => { event.preventDefault(); show(event, geneContents(gene, event)); },
    showGroupMenu: (event, group) => { event.preventDefault(); show(event, groupContents(group)); },
    showDomainMenu: (event, domain) => { event.preventDefault(); show(event, domainContents(domain)); },
    showTreeMenu: (event, uid) => {
      event.preventDefault(); event.stopPropagation();
      focusTarget = event.target;
      const options = actions.treeControls();
      menuTree = options.tree;
      const controls = createTreeControls({ ...options, nodeUid: uid,
        document: tooltip.node().ownerDocument, styleRoot: tooltip.node().getRootNode(),
        onResize: () => { if (treeMenu) position(event); } });
      show(event, select(controls));
      treeMenu = true;
      if (windowRef) {
        select(windowRef).on(clickEvent, dismissOnOutsideClick, { capture: true }).on(keyEvent, (key) => {
          if (key.key === "Escape" && treeMenu) { key.preventDefault(); hide(true); }
        });
      }
      controls.querySelector("button, input, select")?.focus({ preventScroll: true });
    },
    dispose: () => {
      tooltip.interrupt();
      hide(treeMenu);
    },
  };
}

function plotSelectionOptions({ shiftKey, ctrlKey, metaKey, altKey }) {
  return { range: Boolean(shiftKey && (ctrlKey || metaKey || altKey)), subtract: Boolean(shiftKey && altKey) };
}

// Translates renderer-independent pointer coordinates into chart-state actions.
// Renderers only need to forward pointer events in chart-world coordinates.
function createInteractionController({
  clusterRows,
  getClusterOrder,
  getClusterPosition,
  getTree = () => null,
  getLocusOffset,
  selectedLocusIds = () => [],
  selectedClusterIds = () => [],
  setDragging,
  previewClusterDrag,
  commitClusterOrder,
  previewLocusOffsets,
  commitLocusOffset,
  previewLocusTrim,
  commitLocusTrim,
  cancelInteraction = () => {},
  flipLocus,
}) {
  let clusterDrag = null;
  let locusDrag = null;

  const clamp = (value, [min, max]) => Math.min(max, Math.max(min, value));

  return {
    beginClusterDrag(uid, pointerY) {
      const order = [...getClusterOrder()];
      const selected = new Set(selectedClusterIds());
      // Dragging a selected cluster moves every selected cluster as one
      // ordered block. A cluster outside the selection keeps the familiar
      // single-row drag behaviour.
      const uids = selected.has(uid)
        ? order.filter((clusterUid) => selected.has(clusterUid))
        : [uid];
      const remaining = order.filter((clusterUid) => !uids.includes(clusterUid));
      const draggedIndex = uids.indexOf(uid);
      const legalInsertions = [];
      for (let insertion = 0; insertion <= remaining.length; insertion += 1) {
        const candidate = [
          ...remaining.slice(0, insertion),
          ...uids,
          ...remaining.slice(insertion),
        ];
        if (isTreeOrderCompatible(getTree(), candidate)) legalInsertions.push(insertion);
      }
      clusterDrag = {
        uid,
        uids,
        draggedIndex,
        legalInsertions,
        remaining,
        positions: new Map(uids.map((clusterUid) => [
          clusterUid,
          getClusterPosition(clusterUid),
        ])),
        pointerOffset: getClusterPosition(uid) - pointerY,
      };
      setDragging(true);
    },

    moveClusterDrag(pointerY) {
      if (!clusterDrag?.legalInsertions.length) return;
      const range = clusterRows();
      const selectedYs = [...clusterDrag.positions.values()];
      const anchorY = clusterDrag.positions.get(clusterDrag.uid);
      const rowMin = Math.min(...range);
      const rowMax = Math.max(...range);
      const extentMin = rowMin + anchorY - Math.min(...selectedYs);
      const extentMax = rowMax - (Math.max(...selectedYs) - anchorY);
      const legalTargets = clusterDrag.legalInsertions.map((insertion) => ({
        insertion,
        y: range[insertion + clusterDrag.draggedIndex],
      })).filter((candidate) => candidate.y >= extentMin && candidate.y <= extentMax);
      if (!legalTargets.length) return;
      const legalMin = Math.min(...legalTargets.map((candidate) => candidate.y));
      const legalMax = Math.max(...legalTargets.map((candidate) => candidate.y));
      // Keep the whole selected set inside the plot and stop at the first or
      // last tree-compatible insertion. Using only the dragged row's range
      // lets a multi-row selection overrun either boundary.
      const allowedY = [Math.max(legalMin, extentMin), Math.min(legalMax, extentMax)];
      const rawY = clamp(pointerY + clusterDrag.pointerOffset, allowedY);
      const target = legalTargets.reduce((closest, candidate) =>
        Math.abs(candidate.y - rawY) < Math.abs(closest.y - rawY) ? candidate : closest
      , legalTargets[0]);
      const previous = legalTargets
        .filter((candidate) => candidate.y < target.y)
        .at(-1);
      const next = legalTargets.find((candidate) => candidate.y > target.y);
      const minY = previous ? (previous.y + target.y) / 2 : legalMin;
      const maxY = next ? (next.y + target.y) / 2 : legalMax;
      const y = clamp(rawY, [
        Math.max(Math.min(minY, maxY), allowedY[0]),
        Math.min(Math.max(minY, maxY), allowedY[1]),
      ]);
      const { remaining } = clusterDrag;
      const order = [
        ...remaining.slice(0, target.insertion),
        ...clusterDrag.uids,
        ...remaining.slice(target.insertion),
      ];
      const delta = y - clusterDrag.positions.get(clusterDrag.uid);
      const positions = new Map(
        [...clusterDrag.positions].map(([uid, position]) => [uid, position + delta])
      );
      previewClusterDrag(clusterDrag.uid, y, order, positions);
    },

    endClusterDrag() {
      if (!clusterDrag) return;
      clusterDrag = null;
      setDragging(false);
      commitClusterOrder();
    },

    cancelClusterDrag() {
      if (!clusterDrag) return;
      clusterDrag = null;
      setDragging(false);
      cancelInteraction();
    },

    beginLocusDrag(uid, pointerX) {
      const selected = new Set(selectedLocusIds());
      const locusUids = selected.has(uid) ? [...selected] : [uid];
      locusDrag = {
        uids: locusUids,
        pointerStart: pointerX,
        initialOffsets: new Map(locusUids.map((locusUid) => [locusUid, getLocusOffset(locusUid)])),
      };
      setDragging(true);
    },

    moveLocusDrag(pointerX) {
      if (!locusDrag) return;
      const delta = pointerX - locusDrag.pointerStart;
      const offsets = new Map(
        locusDrag.uids.map((uid) => [uid, locusDrag.initialOffsets.get(uid) + delta])
      );
      previewLocusOffsets(offsets);
    },

    endLocusDrag() {
      if (!locusDrag) return;
      const { uids } = locusDrag;
      locusDrag = null;
      setDragging(false);
      commitLocusOffset(uids.length === 1 ? uids[0] : uids);
    },

    cancelLocusDrag() {
      if (!locusDrag) return;
      locusDrag = null;
      setDragging(false);
      cancelInteraction();
    },

    beginLocusTrim() {
      setDragging(true);
    },

    moveLocusTrim(locus, edge, pointerX) {
      previewLocusTrim(locus, edge, pointerX);
    },

    endLocusTrim(locus) {
      setDragging(false);
      commitLocusTrim(locus);
    },

    cancelLocusTrim() {
      setDragging(false);
      cancelInteraction();
    },

    flipLocus,
  };
}

function linkColours(source, scales, config) {
  const { asLine } = config.link;
  const query = endpointGeneId(source.query), target = endpointGeneId(source.target);
  const groupColour = config.link.groupColour && query !== undefined && target !== undefined;
  const colour = source.colour || (groupColour
    ? scales.colour(scales.group(query)) : scales.score(source.identity));
  let fill = colour;
  if (!source.colour && groupColour) {
    const { r, g, b } = color(colour).rgb();
    // Group fills blend 40% white.
    fill = rgb(102 + 0.6 * r, 102 + 0.6 * g, 102 + 0.6 * b);
  }
  const stroke = asLine ? fill : source.colour || (groupColour ? colour : config.figureStyle?.outline || "black");
  return { fill, stroke };
}

function containsRect({ x, y, width, height }, point) {
  return (
    point.x >= x &&
    point.x <= x + width &&
    point.y >= y &&
    point.y <= y + height
  );
}

function pointOnSegment(point, start, end) {
  const cross =
    (point.y - start.y) * (end.x - start.x) -
    (point.x - start.x) * (end.y - start.y);
  if (Math.abs(cross) > Number.EPSILON) return false;
  return (
    point.x >= Math.min(start.x, end.x) &&
    point.x <= Math.max(start.x, end.x) &&
    point.y >= Math.min(start.y, end.y) &&
    point.y <= Math.max(start.y, end.y)
  );
}

function nearSegment(point, start, end, margin) {
  const dx = end.x - start.x, dy = end.y - start.y, length = dx * dx + dy * dy;
  const t = length ? Math.max(0, Math.min(1, ((point.x - start.x) * dx + (point.y - start.y) * dy) / length)) : 0;
  return Math.hypot(point.x - start.x - t * dx, point.y - start.y - t * dy) <= margin;
}

function containsPolygon({ points, strokeWidth = 0 }, point) {
  let inside = false;
  for (let index = 0, previous = points.length - 2; index < points.length; previous = index, index += 2) {
    const start = { x: points[previous], y: points[previous + 1] };
    const end = { x: points[index], y: points[index + 1] };
    if (pointOnSegment(point, start, end) || strokeWidth > 0 && nearSegment(point, start, end, strokeWidth / 2)) return true;
    const crosses = (start.y > point.y) !== (end.y > point.y);
    if (crosses && point.x < ((end.x - start.x) * (point.y - start.y)) / (end.y - start.y) + start.x) {
      inside = !inside;
    }
  }
  return inside;
}

function containsRegion(region, point) {
  if (region.type === "circle") return Math.hypot(point.x - region.x, point.y - region.y) <= region.radius + (region.strokeWidth ?? 0) / 2;
  if (region.type === "rect") return containsRect(region, point);
  if (region.type === "polygon") return containsPolygon(region, point);
  return false;
}

/**
 * Returns the topmost semantic interaction target at a chart-world point.
 * The spatial indexes limit precise region tests to records whose extents
 * contain the pointer. Reverse painter order gives genes and trim handles
 * precedence over a locus move region.
 */
function hitTest(scene, point) {
  for (const uid of queryPointOrdered(scene.index.genes, point).reverse()) {
    const region = scene.hitRegions.genes.get(uid);
    if (region && containsRegion(region, point)) return region;
  }
  for (const uid of queryPointOrdered(scene.index.hitLoci, point).reverse()) {
    const regions = scene.hitRegions.loci.get(uid);
    for (const region of [regions?.trimRight, regions?.trimLeft, regions?.move]) {
      if (region && containsRegion(region, point)) return region;
    }
  }
  return null;
}

/** Select scene records intersecting a world-space viewport, in painter order. */
function sceneRecordsInViewport(scene, viewport, include = {}) {
  if (!viewport || !scene?.index) return null;
  // These indexes contain biological geometry. An offscreen tree, legend or
  // annotation panel does not require culling when all that geometry fits.
  const bounds = scene.bounds;
  if (bounds && viewport.minX <= bounds.minX && viewport.maxX >= bounds.maxX &&
      viewport.minY <= bounds.minY && viewport.maxY >= bounds.maxY) return null;

  return {
    links: include.links === false ? null : queryViewportOrdered(scene.index.links, viewport),
    loci: include.loci === false ? null : queryViewportOrdered(scene.index.loci, viewport),
    genes: include.genes === false ? null : queryViewportOrdered(scene.index.genes, viewport),
  };
}

function traceLines(context, lines) {
  context.beginPath();
  for (const line of lines) {
    context.moveTo(line.x1, line.y1);
    context.lineTo(line.x2, line.y2);
  }
  context.stroke();
}

/** Paint an already positioned tree frame, also used by the WebGPU overlay. */
function drawCanvasTree(context, layout, { hideCollapseLine = false } = {}) {
  if (!layout) return;
  context.save();
  context.strokeStyle = layout.guide.colour;
  context.lineWidth = layout.guide.width;
  context.setLineDash(layout.guide.dash);
  traceLines(context, layout.guides);
  context.setLineDash([]);
  for (const cut of [layout.cutLine, hideCollapseLine ? null : layout.collapseLine].filter(Boolean)) {
    context.strokeStyle = cut.colour;
    context.lineWidth = cut.width;
    context.setLineDash([4, 3]);
    traceLines(context, [cut]);
    context.setLineDash([]);
    context.fillStyle = cut.colour;
    context.font = `${cut.label.fontSize}px ${cut.label.fontFamily}`;
    context.textAlign = "center";
    context.textBaseline = "bottom";
    context.fillText(cut.label.text, cut.label.x, cut.label.y);
  }
  const groups = new Map();
  for (const mark of [...layout.stems, ...layout.branches]) {
    const key = `${mark.style.colour}:${mark.style.width}:${mark.lineCap || "butt"}`;
    if (!groups.has(key)) groups.set(key, []);
    groups.get(key).push(mark);
  }
  for (const lines of groups.values()) {
    context.strokeStyle = lines[0].style.colour;
    context.lineWidth = lines[0].style.width;
    context.lineCap = lines[0].lineCap || "butt";
    traceLines(context, lines);
  }
  for (const triangle of layout.triangles) {
    context.save();
    context.beginPath();
    context.moveTo(triangle.x, triangle.y);
    context.lineTo(triangle.x2, triangle.y1);
    context.lineTo(triangle.x2, triangle.y2);
    context.closePath();
    context.fillStyle = context.strokeStyle = triangle.style.colour;
    context.lineWidth = triangle.style.width;
    context.lineJoin = "round";
    const alpha = context.globalAlpha;
    context.globalAlpha = alpha * 0.12;
    context.fill();
    context.globalAlpha = alpha;
    context.stroke();
    context.restore();
  }
  context.lineCap = "butt";
  context.strokeStyle = layout.branch.colour;
  context.lineWidth = layout.branch.width;
  context.fillStyle = layout.background;
  for (const node of layout.nodes) {
    context.beginPath();
    context.arc(node.x, node.y, node.radius, 0, Math.PI * 2);
    context.fill();
    context.stroke();
  }
  context.fillStyle = layout.support.colour;
  context.textAlign = "right";
  context.textBaseline = "bottom";
  context.font = `${layout.support.fontSize}px ${layout.support.fontFamily}`;
  for (const label of layout.supports) context.fillText(label.text, label.x, label.y);
  for (const label of layout.annotations) {
    context.fillStyle = label.colour;
    context.textAlign = "left";
    context.textBaseline = "top";
    context.font = `${label.fontStyle} ${label.fontWeight} ${label.fontSize}px ${label.fontFamily}`;
    context.fillText(label.text, label.x, label.y);
  }
  if (layout.scaleBar) {
    const bar = layout.scaleBar;
    context.strokeStyle = bar.colour;
    context.lineWidth = bar.strokeWidth;
    traceLines(context, bar.lines);
    context.fillStyle = layout.foreground;
    context.font = `${bar.fontSize}px ${bar.fontFamily}`;
    context.textAlign = "center";
    context.textBaseline = "top";
    context.fillText(bar.label.text, bar.label.x, bar.label.y);
  }
  context.restore();
}

/**
 * Choose Canvas backing-store resolution from the view scale.  This affects
 * only raster detail: the CSS canvas size and chart-world coordinates remain
 * unchanged.  Active gestures always favour throughput over sharpness.
 */
function canvasPixelRatioForCamera({
  camera,
  moving = false,
  devicePixelRatio = globalThis.devicePixelRatio || 1,
}) {
  if (moving) return Math.min(devicePixelRatio, 1);

  const zoom = camera?.k ?? 1;
  if (zoom < 0.35) return Math.min(devicePixelRatio, 0.75);
  if (zoom < 0.6) return Math.min(devicePixelRatio, 1);
  if (zoom < 0.85) return Math.min(devicePixelRatio, 1.5);
  return devicePixelRatio;
}

/**
 * Return the portion of chart-world space covered by a Canvas. A small
 * screen-space margin prevents records from popping at its edge while panning.
 */
function canvasWorldViewport(canvas, camera, overscan = 20, dimensions = null) {
  return worldViewport(camera, dimensions || canvas.getBoundingClientRect(), overscan);
}

function clusterLabelHit(context, scene, point, config) {
  const label = clusterLabelLayout(config);
  const measureText = canvasTextMeasurer(context, scene);
  for (const cluster of [...scene.clusters.values()].reverse()) {
    if (point.y < cluster.y + label.top || point.y > cluster.y + label.bottom) continue;
    const anchorX = cluster.x + cluster.info.x;
    const width = clusterLabelWidth(clusterDisplayName(cluster.source), cluster.info.locusText, config, measureText);
    const left = cluster.info.anchor === "start" ? anchorX : anchorX - width;
    if (
      point.x >= left &&
      point.x <= left + width &&
      point.y >= cluster.y + label.top &&
      point.y <= cluster.y + label.bottom
    ) {
      return { action: "move-cluster", clusterUid: cluster.source.uid };
    }
  }
  return null;
}

function legendSymbolHit(scene, point) {
  const legend = scene.chrome?.legend;
  if (!legend?.visible || point.x < legend.position.x + legend.symbol.bounds.minX ||
      point.y < legend.position.y + legend.symbol.bounds.minY) return null;
  for (let i = legend.items.length - 1; i >= 0; i--) {
    const item = legend.items[i], x = point.x - legend.position.x - item.x, y = point.y - legend.position.y - item.y;
    const symbol = item.symbol || legend.symbol, bounds = symbol.bounds;
    if (x < bounds.minX || x > bounds.maxX || y < bounds.minY || y > bounds.maxY) continue;
    if (containsRegion(symbol, { x, y })) return item.kind === "domain" ? { action: "domain-legend", domain: item.source } : { action: "legend-colour", group: item.source };
  }
  return null;
}

function chromeHit(context, scene, point) {
  const chrome = scene.chrome;
  if (!chrome) return null;

  const { legend, scaleBar } = chrome;
  if (legend.visible) {
    context.save();
    context.font = `${legend.fontSize}px ${legend.fontFamily}`;
    const subtitleFontSize = legend.subtitleFontSize || Math.max(10, Math.round(legend.fontSize * 0.72));
    for (const item of [...legend.items].reverse()) {
      context.font = `${item.fontSize || legend.fontSize}px ${legend.fontFamily}`;
      const x = legend.position.x + item.x;
      const y = legend.position.y + item.y;
      const textX = x + item.textX;
      const labelWidth = measureCanvasText(context, scene, item.label).width;
      context.font = `${subtitleFontSize}px ${legend.fontFamily}`;
      const subtitleWidth = item.subtitle ? measureCanvasText(context, scene, item.subtitle).width : 0;
      context.font = `${legend.fontSize}px ${legend.fontFamily}`;
      const textWidth = Math.max(labelWidth, subtitleWidth);
      if (
        point.x >= textX &&
        point.x <= textX + textWidth &&
        point.y >= y + item.textY - legend.fontSize / 2 &&
        point.y <= y + (item.subtitleY ?? item.textY) + subtitleFontSize / 2
      ) {
        context.restore();
        return item.kind === "domain" ? { action: "domain-legend", domain: item.source } : { action: "legend-text", group: item.source };
      }
    }
    context.restore();
  }

  if (scaleBar.visible) {
    const x = scaleBar.position.x + scaleBar.length / 2;
    const y = scaleBar.position.y + scaleBar.height + 5;
    context.save();
    context.font = `${scaleBar.fontSize}px ${scaleBar.fontFamily}`;
    const width = measureCanvasText(context, scene, scaleBar.label).width;
    context.restore();
    if (
      point.x >= x - width / 2 &&
      point.x <= x + width / 2 &&
      point.y >= y &&
      point.y <= y + scaleBar.fontSize
    ) {
      return { action: "scale-bar" };
    }
  }

  return null;
}

function hitTestCanvas({ canvas, scene, camera, config, event, tree = null, treeDragging = false }) {
  const point = worldPoint(canvas, event, camera);
  const context = canvas.getContext("2d");
  return legendSymbolHit(scene, point) || hitTest(scene, point) || treeNodeHit(context, scene, point, config, tree, treeDragging) || clusterLabelHit(context, scene, point, config) || chromeHit(context, scene, point);
}

function treeNodeHit(context, scene, point, config, tree, dragging = false) {
  return hitTestTreeNode(measureTreeLayout(context, tree, scene, config, { dragging }), point);
}

function drawTree(context, tree, scene, config, preview, motion) {
  const layout = measureTreeLayout(context, tree, scene, config, {
    preview,
    previousTree: motion.previousTree,
    previousScene: motion.previousScene,
    targetScene: motion.targetScene || scene,
    trackAnchor: motion.trackAnchor,
  });
  drawCanvasTree(context, interpolateTreeLayout(layout, motion.progress), { hideCollapseLine: motion.hideCollapseLine });
}

function polygon(context, points) {
  context.beginPath();
  context.moveTo(points[0], points[1]);
  for (let index = 2; index < points.length; index += 2) {
    context.lineTo(points[index], points[index + 1]);
  }
  context.closePath();
}

function drawLinkLabel(context, link, config, anchors) {
  if (!config.link.label.show || !link.labelPosition) return;
  const labelPosition = getLinkLabelPosition(anchors, config.link.label.position);
  context.fillStyle = "white";
  context.font = `${config.link.label.fontSize}px ${config.plot.fontFamily}`;
  context.textAlign = "center";
  context.textBaseline = "alphabetic";
  context.fillText(link.source.label ?? link.source.identity.toFixed(2), labelPosition.x, labelPosition.y);
}

function drawLink(context, link, config, scales, { visible, anchors }, showLabel) {
  if (!visible || !anchors) return;
  context.save();
  context.globalAlpha *= link.opacity ?? 1;
  const { fill, stroke } = linkColours(link.source, scales, config);
  context.beginPath();
  traceLinkPath(context, anchors, config.link);
  if (!config.link.asLine) {
    context.fillStyle = fill;
    context.fill();
  }
  context.strokeStyle = stroke;
  context.lineWidth = config.link.strokeWidth;
  context.stroke();

  if (showLabel) drawLinkLabel(context, link, config, anchors);
  context.restore();
}

function drawLinkHighlight(context, config, { visible, anchors }) {
  if (!visible || !anchors) return;
  context.beginPath();
  traceLinkPath(context, anchors, config.link);
  if (!config.link.asLine) {
    context.fillStyle = "rgba(22, 119, 255, 0.18)";
    context.fill();
  }
  context.strokeStyle = "#1677ff";
  context.lineWidth = Math.max(2, config.link.strokeWidth + 1);
  context.stroke();
}

function drawClusterInfo(
  context,
  cluster,
  config,
  { x: offsetX = 0, y: offsetY = 0, locusText = cluster.info.locusText, selected = false } = {}
) {
  const { x, y } = cluster;
  const anchorX = x + cluster.info.x + offsetX;
  const label = clusterLabelLayout(config);
  context.fillStyle = selected ? "#1677ff" : config.figureStyle?.foreground || "black";
  context.textAlign = cluster.info.anchor || "end";
  context.font = `bold ${config.cluster.nameFontSize}px ${config.plot.fontFamily}`;
  context.textBaseline = label.nameBaseline;
  context.fillText(clusterDisplayName(cluster.source), anchorX, y + offsetY + label.nameY);
  context.font = `${config.cluster.lociFontSize}px ${config.plot.fontFamily}`;
  context.textBaseline = "top";
  context.fillText(locusText, anchorX, y + offsetY + 12);
}

function drawGene(
  context,
  gene,
  config,
  scales,
  { x: offsetX = 0, y: offsetY = 0 } = {},
  visible = gene.visible,
  geometry = {},
  showLabel = true
) {
  if (!visible) return;
  context.save();
  context.translate(offsetX, offsetY);
  if (geometry.flipAxis !== undefined) {
    // A flip preview is a uniform affine transform about the locus axis:
    // x' = axis + (x - axis) * (1 - 2p). Applying it to the context avoids
    // allocating a reflected polygon for every gene on every animation frame.
    context.save();
    context.translate(geometry.flipAxis, 0);
    context.scale(geometry.flipScale, 1);
    context.translate(-geometry.flipAxis, 0);
    polygon(context, gene.polygon);
  } else {
    polygon(context, gene.polygon);
  }
  const group = scales.group(gene.source.uid);
  context.fillStyle = domainGeneFill(gene.source, config.gene.domains, gene.source.colour || scales.colour(group));
  context.strokeStyle = config.gene.shape.stroke;
  context.lineWidth = config.gene.shape.strokeWidth;
  context.fill();
  context.stroke();
  if (geometry.flipAxis !== undefined) context.restore();

  if (showLabel) drawGeneLabel(context, gene, config, geometry);
  context.restore();
}

function drawGeneDomains(context, gene, offsets, geometry, previous = null, target = null, progress = 1, colours = null, settings = {}) {
  const marks = geneDomainPolygons(gene, { previous, target, progress, colours, settings });
  if (!marks.length) return;
  context.save(); context.translate(offsets.x || 0, offsets.y || 0);
  if (geometry.flipAxis !== undefined) {
    context.translate(geometry.flipAxis, 0); context.scale(geometry.flipScale, 1); context.translate(-geometry.flipAxis, 0);
  }
  for (const mark of marks) {
    polygon(context, mark.points); context.fillStyle = mark.colour; context.fill();
    if (settings.borderWidth > 0) { context.save(); context.strokeStyle = settings.borderColour; context.lineWidth = settings.borderWidth;
      context.lineJoin = "round"; context.stroke(); context.restore(); }
  }
  context.restore();
}

function drawGeneLabel(context, gene, config, geometry = {}, { x: offsetX = 0, y: offsetY = 0 } = {}, scene = null) {
  const text = geneLabelText(gene.source, config.gene.label, scene);
  if (!text) return;
  const { x, y, rotation } = gene.label;
  const labelX = (geometry.labelX ?? gene.locus.x + x) + offsetX;
  context.save();
  context.translate(labelX, gene.locus.y + y + offsetY);
  context.rotate((rotation * Math.PI) / 180);
  context.fillStyle = config.figureStyle?.foreground || "black";
  context.font = `${config.gene.label.fontSize}px ${config.plot.fontFamily}`;
  context.textAlign = config.gene.label.anchor === "middle" ? "center" : config.gene.label.anchor;
  context.textBaseline = geneLabelBaseline(config.gene.label.position);
  context.fillText(text, 0, 0);
  context.restore();
}

function drawGeneHighlight(context, gene, camera, geometry = {}, { x: offsetX = 0, y: offsetY = 0 } = {}) {
  context.save();
  context.translate(offsetX, offsetY);
  if (geometry.flipAxis !== undefined) {
    context.translate(geometry.flipAxis, 0);
    context.scale(geometry.flipScale, 1);
    context.translate(-geometry.flipAxis, 0);
  }
  polygon(context, gene.polygon);
  context.fillStyle = "rgba(22, 119, 255, 0.18)";
  context.fill();
  // Keep the editor-selection ring readable at every zoom level.
  context.strokeStyle = "#1677ff";
  context.lineWidth = 2.5 / camera.k;
  context.stroke();
  context.restore();
}

function drawLocusHighlight(context, locus, camera, geometry = {}) {
  const hover = geometry.hover || locus.hover;
  const offsets = geometry.offsets || {};
  const x = locus.x + hover.x + (offsets.x || 0);
  const y = locus.y + hover.y + (offsets.y || 0);
  context.save();
  context.fillStyle = "rgba(22, 119, 255, 0.12)";
  context.fillRect(x, y, hover.width, hover.height);
  context.strokeStyle = "#1677ff";
  context.lineWidth = 2 / camera.k;
  context.strokeRect(x, y, hover.width, hover.height);
  context.restore();
}

function drawLocusHover(context, scene, locusUid, geometry = {}, foreground = "black") {
  if (!locusUid) return;
  const locus = scene.loci.get(locusUid);
  if (!locus) return;

  geometry ||= {};
  const hover = geometry.hover || locus.hover;
  const offsets = geometry.offsets || {};
  const x = locus.x + hover.x + (offsets.x || 0);
  const y = locus.y + hover.y + (offsets.y || 0);
  context.fillStyle = "rgba(0, 0, 0, 0.4)";
  context.fillRect(x, y, hover.width, hover.height);
  context.fillStyle = foreground;
  context.fillRect(locus.x + hover.leftHandleX + (offsets?.x || 0), y, 8, hover.height);
  context.fillRect(locus.x + hover.rightHandleX + (offsets?.x || 0), y, 8, hover.height);
}

function drawLocusTrack(context, locus, viewport, config, geometry = {}, preview = null, glyphs = null) {
  const { x: offsetX = 0, y: offsetY = 0 } = geometry.offsets || geometry;
  const track = geometry.track || locus.track;
  // Compact test scenes and third-party scene consumers may only provide the
  // physical locus extent. Production scenes retain oriented track endpoints.
  const worldStart =
    track.x1 === undefined ? geometry.worldStart ?? locus.worldStart + offsetX : locus.x + track.x1 + offsetX;
  const worldEnd =
    track.x2 === undefined ? geometry.worldEnd ?? locus.worldEnd + offsetX : locus.x + track.x2 + offsetX;
  const start = viewport ? Math.max(Math.min(worldStart, worldEnd), viewport.minX) : Math.min(worldStart, worldEnd);
  const end = viewport ? Math.min(Math.max(worldStart, worldEnd), viewport.maxX) : Math.max(worldStart, worldEnd);
  if (end < start) return;
  context.beginPath();
  for (const [a, b] of sbolTrackSegments(locus, config, worldStart, worldEnd, preview, true, glyphs)) {
    const left = Math.max(a, start), right = Math.min(b, end);
    if (right > left) { context.moveTo(left, locus.y + track.y + offsetY); context.lineTo(right, locus.y + track.y + offsetY); }
  }
  context.strokeStyle = config.locus.trackBar.colour;
  context.lineWidth = config.locus.trackBar.stroke;
  context.stroke();
}

function drawLocusTrimIndicators(context, locus, config, geometry = {}) {
  if (config.locus.trimIndicators?.show === false) return;
  const { fontSize, fontWeight, borderWidth, borderOpacity } = resolveTrimIndicatorStyle(
    config.locus.trimIndicators
  );
  const indicators = geometry.trimIndicators || locus.trimIndicators || [];
  if (!indicators.length) return;
  const { x: offsetX = 0, y: offsetY = 0 } = geometry.offsets || geometry;
  context.save();
  context.fillStyle = "#536b88";
  context.strokeStyle = `rgba(255, 255, 255, ${borderOpacity})`;
  context.lineWidth = borderWidth;
  context.lineJoin = "round";
  context.font = `${fontWeight} ${fontSize}px ${config.plot.fontFamily}`;
  context.textBaseline = "top";
  for (const indicator of indicators) {
    context.textAlign = indicator.anchor;
    context.strokeText(indicator.text, locus.x + indicator.x + offsetX, locus.y + indicator.y + offsetY);
    context.fillText(indicator.text, locus.x + indicator.x + offsetX, locus.y + indicator.y + offsetY);
  }
  context.restore();
}

function recordsForClusterPreview(
  scene,
  preview,
  viewport,
  { includeLinks = true, includeGenes = true } = {}
) {
  const { clusters, pairs } = clusterPreviewInViewport(scene, preview, viewport, { includeLinks });

  const loci = [];
  const genes = [];
  for (const cluster of clusters) {
    for (const locus of cluster.loci) {
      const offsets = previewOffsetsForLocus(preview, locus);
      if (!boundsInViewport(locus.bounds, viewport, offsets)) continue;
      loci.push(locus);
      if (!includeGenes) continue;
      const locusGenes =
        locus.genes ||
        [...scene.genes.values()].filter((gene) => gene.locus.source?.uid === locus.source.uid);
      for (const gene of locusGenes) {
        if (
          geneVisibleForPreview(preview, gene) &&
          boundsInViewport(gene.bounds, viewport, previewOffsetsForLocus(preview, gene.locus))
        ) {
          genes.push(gene);
        }
      }
    }
  }

  const linkUids = new Set();
  for (const pair of pairs) {
    for (const uid of scene.linksByClusterPair?.get(pair) || []) linkUids.add(uid);
  }
  const links = [...linkUids]
    .map((uid) => scene.links.get(uid))
    .filter(Boolean)
    .sort((left, right) => comparePainterOrder(left.order, right.order));

  return { clusters, loci, genes, links };
}

function drawLegend(context, legend) {
  if (!legend.visible) return;
  context.save();
  context.translate(legend.position.x, legend.position.y);
  context.font = `${legend.fontSize}px ${legend.fontFamily}`;
  const subtitleFontSize = legend.subtitleFontSize || Math.max(10, Math.round(legend.fontSize * 0.72));
  context.textAlign = "start";
  context.textBaseline = "middle";
  context.fillStyle = legend.textColour || "black";
  context.font = `bold ${legend.fontSize}px ${legend.fontFamily}`;
  for (const heading of legend.headings || []) context.fillText(heading.label, heading.x, heading.y);
  context.font = `${legend.fontSize}px ${legend.fontFamily}`;
  for (const item of legend.items) {
    const symbol = item.symbol || legend.symbol;
    context.save(); context.translate(item.x, item.y);
    if (symbol.type === "circle") {
      context.beginPath(); context.arc(symbol.x, symbol.y, symbol.radius, 0, 2 * Math.PI);
    } else polygon(context, symbol.points);
    context.fillStyle = item.colour; context.fill();
    if (symbol.strokeWidth) {
      context.lineJoin = "round"; context.lineWidth = symbol.strokeWidth;
      context.strokeStyle = symbol.stroke; context.stroke();
    }
    context.restore();
    context.fillStyle = legend.textColour || "black";
    context.font = `${item.fontSize || legend.fontSize}px ${legend.fontFamily}`;
    context.fillText(item.label, item.x + item.textX, item.y + item.textY);
    if (item.subtitle) {
      context.fillStyle = legend.subtitleColour || "#566273";
      context.font = `${subtitleFontSize}px ${legend.fontFamily}`;
      context.fillText(item.subtitle, item.x + item.textX, item.y + item.subtitleY);
    }
  }
  context.restore();
}

function drawScaleBar(context, scaleBar) {
  if (!scaleBar.visible) return;
  const { x, y } = scaleBar.position;
  context.save();
  context.translate(x, y);
  context.strokeStyle = scaleBar.colour;
  context.lineWidth = scaleBar.strokeWidth;
  context.beginPath();
  context.moveTo(0, scaleBar.middle);
  context.lineTo(scaleBar.length, scaleBar.middle);
  context.moveTo(0, 0);
  context.lineTo(0, scaleBar.height);
  context.moveTo(scaleBar.length, 0);
  context.lineTo(scaleBar.length, scaleBar.height);
  context.stroke();
  context.fillStyle = scaleBar.textColour || "black";
  context.font = `${scaleBar.fontSize}px ${scaleBar.fontFamily}`;
  context.textAlign = "center";
  context.textBaseline = "top";
  context.fillText(scaleBar.label, scaleBar.length / 2, scaleBar.height + 5);
  context.restore();
}

function drawColourBar(context, colourBar) {
  if (!colourBar.visible) return;
  const { x, y } = colourBar.position;
  context.save();
  context.translate(x, y);
  const gradient = context.createLinearGradient(0, 0, colourBar.width, 0);
  gradient.addColorStop(0, colourBar.startColour);
  gradient.addColorStop(1, colourBar.endColour);
  context.fillStyle = gradient;
  context.fillRect(0, 0, colourBar.width, colourBar.height);
  context.strokeStyle = colourBar.textColour || "black";
  context.lineWidth = 1;
  context.strokeRect(0, 0, colourBar.width, colourBar.height);
  context.fillStyle = colourBar.textColour || "black";
  context.font = `${colourBar.fontSize}px ${colourBar.fontFamily}`;
  context.textBaseline = "top";
  context.textAlign = "center";
  context.fillText(colourBar.label, colourBar.width / 2, colourBar.height + 5);
  context.textAlign = "start";
  context.fillText(colourBar.startLabel, 0, colourBar.height + 5);
  context.textAlign = "end";
  context.fillText(colourBar.endLabel, colourBar.width, colourBar.height + 5);
  context.restore();
}

const trimIndicatorPresence = new WeakMap();
const domainPresence = new WeakMap();
function hasGeneDomains(genes) {
  if (!domainPresence.has(genes)) domainPresence.set(genes, [...genes.values()].some((gene) => gene.source.domains?.length));
  return domainPresence.get(genes);
}
function hasTrimIndicators(loci) {
  if (!trimIndicatorPresence.has(loci)) {
    trimIndicatorPresence.set(loci, [...loci.values()].some((locus) => locus.trimIndicators?.length));
  }
  return trimIndicatorPresence.get(loci);
}

const CANVAS_LAYERS = ["links", "linkLabels", "tracks", "features", "trimIndicators", "genes", "domains", "geneLabels", "clusterLabels", "tree", "annotations", "annotationLabels", "chrome"];

/** Draw selected layers of a renderer-neutral scene into Canvas 2D. */
function renderCanvas({
  canvas,
  scene,
  tree = null,
  previousScene = null,
  previousTree = null,
  previousTreeScene = null,
  treeTargetScene = null,
  treeProgress = 1,
  treeTrackAnchor = true,
  hideCollapseLine = false,
  progress = 1,
  camera,
  config,
  scales,
  hoverLocusUid = null,
  suppressLocusHover = false,
  pixelRatio: requestedPixelRatio = globalThis.devicePixelRatio || 1,
  dimensions = null,
  fullScene = false,
  preview = null,
  clear = true,
  include = null,
  omit = null,
  layers = CANVAS_LAYERS,
  highlightGeneIds = null,
  highlightLinkIds = null,
  highlightLocusIds = null,
  highlightClusterIds = null,
  trackOpacity = 1,
}) {
  config = figureConfig(config);
  const show = (layer) => layers.includes(layer);
  const showLinks = show("links") && config.link.show !== false, showGenes = show("genes");
  const displayScene = interpolateScene(previousScene, scene, progress);
  const showDomains = show("domains") && config.gene.domains?.show !== false && hasGeneDomains(displayScene.genes);
  const featureCache = new Map();
  const featuresFor = (locus) => {
    const uid = locus.source.uid;
    if (!featureCache.has(uid)) {
      const options = { preview, shape: config.gene.shape, size: config.feature?.size ?? 1 };
      const previous = !preview && previousScene && progress < 1 ? previousScene.loci.get(uid) : null;
      const target = previous ? scene.loci.get(uid) : locus;
      featureCache.set(uid, previous && target ? interpolateSbolFeatures(previous, target, progress, options) : sbolFeatureGlyphs(locus, options));
    }
    return featureCache.get(uid);
  };
  const showTrimIndicators = show("trimIndicators") && config.locus.trimIndicators?.show !== false &&
    (preview?.type === "locus-trim" || hasTrimIndicators(displayScene.loci));
  const showFeatures = show("features") && config.plot.scaleGenes !== false;
  const showLoci = showTrimIndicators || show("tracks") || showFeatures;
  const showGeneLabels = show("geneLabels") && config.gene.label.show;
  const showLinkLabels = show("linkLabels") && config.link.show !== false && config.link.label.show;
  const context = canvas.getContext("2d");
  const bounds = dimensions || canvas.getBoundingClientRect();
  const width = bounds.width;
  const height = bounds.height;
  const pixelRatio = requestedPixelRatio;
  const pixelWidth = Math.round(width * pixelRatio);
  const pixelHeight = Math.round(height * pixelRatio);
  if (canvas.width !== pixelWidth || canvas.height !== pixelHeight) {
    canvas.width = pixelWidth;
    canvas.height = pixelHeight;
  }

  context.setTransform(pixelRatio, 0, 0, pixelRatio, 0, 0);
  if (clear) {
    context.clearRect(0, 0, width, height);
  }
  context.save();
  context.translate(camera.x, camera.y);
  context.scale(camera.kx ?? camera.k, camera.ky ?? camera.k);

  // Animation and locus previews move geometry away from indexed bounds.
  // Use all candidates then; cluster drags have a preview-aware query below.
  const labelViewport = fullScene ? null : canvasWorldViewport(canvas, camera, 20, dimensions);
  const viewport = previousScene ? null : labelViewport;
  const clusterPreview = preview?.type === "cluster-drag";
  const visible = !preview && viewport && displayScene.index
    ? sceneRecordsInViewport(displayScene, viewport, {
        links: showLinks || showLinkLabels,
        loci: showLoci,
        genes: showGenes || showDomains || showGeneLabels,
      })
    : null;

  const recordsFor = (records, ids, type, { ignoreOmit = false } = {}) => {
    const included = include?.[type];
    const omitted = ignoreOmit ? null : omit?.[type];
    const recordIds = ids || [...records.keys()];
    return recordIds
      .filter((uid) => (!included || included.has(uid)) && !omitted?.has(uid))
      .map((uid) => records.get(uid))
      .filter(Boolean);
  };
  const previewRecords = clusterPreview
    ? recordsForClusterPreview(displayScene, preview, viewport, {
        includeLinks: showLinks || showLinkLabels,
        includeGenes: showGenes || showDomains || showGeneLabels,
      })
    : null;

  let linkIds = !(showLinks || showLinkLabels) ? null : !preview && previousScene && displayScene.animationLinkIds
    ? displayScene.animationLinkIds
    : !preview && (!previousScene || progress >= 1) && visible?.links == null && displayScene.index?.links?.boundsById
      ? allIndexedIds(displayScene.index.links)
      : visible?.links;
  if ((showLinks || showLinkLabels) && !previousScene && preview && !clusterPreview &&
      displayScene.index?.links?.boundsById &&
      ["locus-offsets", "locus-flip", "locus-trim"].includes(preview.type)) {
    linkIds = allIndexedIds(displayScene.index.links);
    if (preview.type === "locus-trim") {
      const affected = recordsForPreview(displayScene, preview)?.links;
      if (affected?.size) {
        linkIds = [...new Set([...linkIds, ...affected])]
          .filter((uid) => displayScene.links.has(uid))
          .sort((a, b) => comparePainterOrder(displayScene.links.get(a).order, displayScene.links.get(b).order));
      }
    }
  }

  for (const link of (showLinks || showLinkLabels)
    ? previewRecords?.links || recordsFor(displayScene.links, linkIds, "links")
    : []) {
    const geometry = linkGeometryForPreview(displayScene, link, preview, config);
    const anchors = geometry.anchors;
    if (!geometry.visible || !anchors) continue;
    if (
      clusterPreview &&
      (!boundsInViewport({
        minX: Math.min(anchors[0], anchors[1], anchors[3], anchors[4]),
        maxX: Math.max(anchors[0], anchors[1], anchors[3], anchors[4]),
        minY: Math.min(anchors[2], anchors[5]),
        maxY: Math.max(anchors[2], anchors[5]),
      }, viewport))
    ) {
      continue;
    }
    if (showLinks) drawLink(context, link, config, scales, geometry, showLinkLabels);
    else drawLinkLabel(context, link, config, anchors);
  }
  if (show("tree")) drawTree(context, tree, displayScene, config, preview, {
    hideCollapseLine,
    trackAnchor: treeTrackAnchor,
    previousTree,
    previousScene: previousTreeScene,
    targetScene: treeTargetScene || scene,
    progress: treeProgress,
  });
  if (highlightLinkIds?.size) {
    for (const uid of highlightLinkIds) {
      if (visible?.links && !visible.links.includes(uid)) continue;
      const link = displayScene.links.get(uid);
      if (!link) continue;
      drawLinkHighlight(context, config, linkGeometryForPreview(displayScene, link, preview, config));
    }
  }
  const loci = showLoci
    ? previewRecords?.loci || recordsFor(displayScene.loci, visible?.loci, "loci")
    : [];
  // Labels can be visible even when their loci are outside the viewport.
  // Cull by their own vertical position, including live cluster drag offsets.
  const labelClusters = show("clusterLabels") &&
    Math.max(config.cluster.nameFontSize, config.cluster.lociFontSize) * camera.k * pixelRatio >= 0.5
    ? recordsFor(displayScene.clusters, null, "clusters", { ignoreOmit: true })
    : [];
  const clusterLabel = clusterLabelLayout(config);
  for (const cluster of labelClusters) {
    const offsetY = clusterOffsetForPreview(preview, cluster.source.uid);
    if (labelViewport && (cluster.y + offsetY + clusterLabel.top > labelViewport.maxY ||
        cluster.y + offsetY + Math.max(clusterLabel.bottom, 12 + config.cluster.lociFontSize) < labelViewport.minY)) continue;
    drawClusterInfo(context, cluster, config, {
      selected: highlightClusterIds?.has(cluster.source.uid),
      x: clusterLabelOffsetForPreview(preview, cluster.source.uid),
      y: offsetY,
      locusText: clusterLabelTextForPreview(
        preview,
        cluster.source.uid,
        cluster.info.locusText
      ),
    });
  }
  if (show("tracks")) {
    context.save();
    context.globalAlpha *= trackOpacity;
    for (const locus of loci) {
      drawLocusTrack(
        context,
        locus,
        viewport,
        config,
        locusGeometryForPreview(preview, locus), preview, featuresFor(locus)
      );
    }
    context.restore();
  }
  if (showTrimIndicators) {
    for (const locus of loci) {
      drawLocusTrimIndicators(
        context,
        locus,
        config,
        locusGeometryForPreview(preview, locus)
      );
    }
  }
  if (highlightLocusIds?.size) {
    for (const uid of highlightLocusIds) {
      if (visible?.loci && !visible.loci.includes(uid)) continue;
      const locus = displayScene.loci.get(uid);
      if (locus) drawLocusHighlight(context, locus, camera, locusGeometryForPreview(preview, locus));
    }
  }
  if (!suppressLocusHover) {
    const hoveredLocus = hoverLocusUid ? displayScene.loci.get(hoverLocusUid) : null;
    drawLocusHover(
      context,
      displayScene,
      hoverLocusUid,
      hoveredLocus ? locusGeometryForPreview(preview, hoveredLocus) : null,
      config.figureStyle.foreground
    );
  }
  for (const gene of (showGenes || showDomains || showGeneLabels)
    ? previewRecords?.genes || recordsFor(displayScene.genes, visible?.genes, "genes")
    : []) {
    const offsets = previewOffsetsForLocus(preview, gene.locus);
    const visible = geneVisibleForPreview(preview, gene);
    const geometry = geneGeometryForPreview(preview, gene);
    if (showGenes) drawGene(context, gene, config, scales, offsets, visible, geometry, false);
    if (visible && showDomains) drawGeneDomains(context, gene, offsets, geometry,
      !preview && previousScene ? previousScene.genes.get(gene.source.uid) : null,
      !preview && previousScene ? scene.genes.get(gene.source.uid) : null, progress, displayScene.chrome?.legend?.domainColours, config.gene.domains);
  }
  // A label can extend into the viewport while its arrow is outside the
  // geometry index. Visit all label candidates so tiled exports cannot clip it.
  if (showGeneLabels) for (const gene of recordsFor(displayScene.genes, null, "genes")) {
    if (!geneVisibleForPreview(preview, gene)) continue;
    drawGeneLabel(context, gene, config, geneGeometryForPreview(preview, gene), previewOffsetsForLocus(preview, gene.locus), displayScene);
  }
  if (showFeatures) {
    context.save(); context.lineWidth = 1.5; context.lineCap = "round"; context.lineJoin = "round";
    for (const locus of loci) for (const glyph of featuresFor(locus)) {
      context.strokeStyle = glyph.colour || config.figureStyle.foreground;
      context.beginPath();
      for (const line of glyph.lines) line.forEach(([x, y], index) => index ? context.lineTo(x, y) : context.moveTo(x, y));
      context.stroke();
      if (glyph.text) {
        context.fillStyle = glyph.colour || config.figureStyle.foreground;
        context.font = `${glyph.text.fontSize}px ${config.plot.fontFamily}`;
        context.save(); context.translate(glyph.text.x, glyph.text.y); context.rotate(glyph.text.angle * Math.PI / 180);
        context.textAlign = { start: "left", middle: "center", end: "right" }[glyph.text.anchor];
        context.textBaseline = glyph.text.baseline === "hanging" ? "top" : "alphabetic";
        context.fillText(glyph.text.value, 0, 0); context.restore();
      }
    }
    context.restore();
  }
  if (highlightGeneIds?.size) {
    for (const uid of highlightGeneIds) {
      if (visible?.genes && !visible.genes.includes(uid)) continue;
      const gene = displayScene.genes.get(uid);
      if (!gene || !geneVisibleForPreview(preview, gene)) continue;
      drawGeneHighlight(
        context,
        gene,
        camera,
        geneGeometryForPreview(preview, gene),
        previewOffsetsForLocus(preview, gene.locus)
      );
    }
  }
  if (show("annotations") || show("annotationLabels")) drawCanvasAnnotations(context, displayScene, preview, {
    showGeometry: show("annotations"), showLabels: show("annotationLabels"), viewport,
  });
  if (show("chrome") && displayScene.chrome) {
    const chrome = preview?.chrome || displayScene.chrome;
    drawLegend(context, chrome.legend);
    drawScaleBar(context, chrome.scaleBar);
    drawColourBar(context, chrome.colourBar);
  }
  context.restore();
  return { width, height, pixelRatio };
}

const previewStates = new WeakMap();

// Owns the D3 joins for chart-world SVG. The chart controller owns the SVG
// host, camera viewport, and interaction state that causes a redraw.
function renderSvg({
  plot,
  data,
  scene,
  presentationOnly = false,
  annotationViewport = null,
  preview = null,
  previousScene = null,
  previousTree = null,
  previousTreeScene = null,
  transition,
  animate,
  config,
  scales,
  ids,
  interactions = {},
  highlightGeneIds = new Set(),
  highlightLinkIds = new Set(),
  highlightLocusIds = new Set(),
  highlightClusterIds = new Set(),
}) {
  config = figureConfig(config);
  plot.attr("fill", config.figureStyle.foreground);
  if (preview) return renderPreview({ plot, data, scene, preview, config, scales, ids, interactions,
    highlightGeneIds, highlightLinkIds, highlightLocusIds, highlightClusterIds });
  previewStates.delete(plot.node());
  const renderPresentation = () => {
    if (scene.changes?.clusterLabels) updateClusters(plot.selectAll("g.cluster"), scene, { highlightClusterIds });
    renderChrome({ plot, chrome: scene.chrome, ids, interactions });
    renderSvgAnnotations(plot, scene, { transition, animate, viewport: annotationViewport });
    renderSvgTree(plot, data.tree, scene, config, interactions, transition, animate, {
      previousTree, previousScene: previousTreeScene,
    });
  };
  if (presentationOnly) return renderPresentation();
  const linkGroup = plot
    .selectAll("g.links")
    .data([data])
    .join("g")
    .attr("class", "links");
  const clusterGroup = plot
    .selectAll("g.clusters")
    .data([data.clusters])
    .join("g")
    .attr("class", "clusters");
  const clusters = clusterGroup
    .selectAll("g.cluster")
    .data(data.clusters, (d) => d.uid)
    .join(
      (enter) => {
        enter = enter
          .append("g")
          .attr("id", ids.cluster)
          .attr("class", "cluster");
        const info = enter
          .append("g")
          .attr("id", ids.clusterInfo)
          .attr("class", "clusterInfo")
          .attr("transform", "translate(-10, 0)")
          .call(createClusterDrag({ plot, ids, interactions }))
          .on("click", (event, cluster) => {
            if (event.shiftKey || event.ctrlKey || event.metaKey) interactions.toggleClusterSelection(cluster.uid, plotSelectionOptions(event));
          })
          .on("mousedown.selection", (event) => {
            if (event.shiftKey || event.ctrlKey || event.metaKey) { event.preventDefault(); event.stopPropagation(); }
          });

        info.append("title").text("Shift-click to select clusters");
        info
          .append("text")
          .attr("class", "clusterText")
          .attr("y", 8)
          .attr("cursor", "pointer")
          .style("font-weight", "bold")
          .style("font-size", `${config.cluster.nameFontSize}px`)
          .style("font-family", config.plot.fontFamily)
          .on("click", interactions.renameCluster)
          .on("contextmenu", interactions.showClusterTreeMenu);
        info
          .append("text")
          .attr("class", "locusText")
          .attr("y", 12)
          .attr("dominant-baseline", "hanging")
          .style("text-rendering", "geometricPrecision")
          .style("font-size", `${config.cluster.lociFontSize}px`)
          .style("font-family", config.plot.fontFamily);
        info.selectAll("text").attr("text-anchor", "end");
        enter.append("g").attr("class", "loci");
        return enter;
      },
      (update) => update
    );

  const label = clusterLabelLayout(config);
  clusters.select("text.clusterText")
    .each(function (cluster) {
      const text = clusterDisplayName(cluster);
      if (this.textContent !== text) this.textContent = text;
    })
    .attr("y", label.nameY)
    .attr("dominant-baseline", label.nameBaseline === "middle" ? "central" : null)
    .style("font-size", `${config.cluster.nameFontSize}px`);
  clusters.select("text.locusText")
    .attr("y", 12)
    .attr("dominant-baseline", "hanging")
    .style("font-size", `${config.cluster.lociFontSize}px`);

  // A cluster drag can leave an in-flight transform transition on sibling
  // rows. Cancel it before the scene supplies their snapped final positions.
  const updateRender = (selection) =>
    animate ? selection.interrupt().transition(transition) : selection.interrupt();
  // Cluster labels describe committed locus state. Keep them responsive even
  // when locus geometry is still travelling through an SVG transition.
  updateClusters(clusters.interrupt(), scene, { labelsOnly: true, highlightClusterIds });
  const clusterRender = updateRender(clusters);
  updateClusters(clusterRender, scene, { highlightClusterIds });

  const loci = clusters
    .select("g.loci")
    .selectAll("g.locus")
    .data((cluster) => cluster.loci, (locus) => locus.uid)
    .join(
      (enter) => {
        enter = enter
          .append("g")
          .attr("id", ids.locus)
          .attr("class", "locus");
        enter.append("line").attr("class", "trackBar").style("fill", "#111");
        enter.append("g").attr("class", "trimIndicators").style("pointer-events", "none");
        enter
          .append("rect")
          .attr("class", "locusHighlight")
          .style("pointer-events", "none");
        const hover = enter
          .append("g")
          .attr("class", "hover hidden")
          .attr("opacity", 0);
        // Hover must remain below genes: a handle drag may finish over a gene,
        // and the overlay must not intercept that pointer-up event.
        enter.append("g").attr("class", "genes");
        enter.append("g").attr("class", "sbolFeatures").attr("pointer-events", "none");
        hover
          .append("rect")
          .attr("class", "hover")
          .attr("fill", "rgba(0, 0, 0, 0.4)")
          .call(createLocusPositionDrag({ plot, interactions }));
        hover
          .append("rect")
          .attr("class", "leftHandle")
          .attr("x", -8)
          .call(createLocusResizeDrag({ plot, interactions }));
        hover
          .append("rect")
          .attr("class", "rightHandle")
          .call(createLocusResizeDrag({ plot, interactions }));
        hover
          .selectAll(".leftHandle, .rightHandle")
          .attr("width", 8)
          .attr("cursor", "pointer");
        enter.append("title").text("Shift-click to select loci");
        enter
          .on("mousedown.selection", (event) => {
            if (event.shiftKey || event.ctrlKey || event.metaKey) { event.preventDefault(); event.stopPropagation(); }
          })
          .on("mouseenter", (event) => {
            if (!interactions.isDragging()) {
              select(event.target).select("g.hover").transition().attr("opacity", 1);
            }
          })
          .on("mouseleave", (event) => {
            if (!interactions.isDragging()) {
              select(event.target).select("g.hover").transition().attr("opacity", 0);
            }
          })
          .on("click", (event, locus) => {
            if (event.shiftKey || event.ctrlKey || event.metaKey) {
              interactions.toggleLocusSelection(locus, plotSelectionOptions(event));
            }
          })
          .on("dblclick", (event, locus) => {
            if (event.shiftKey || event.ctrlKey || event.metaKey) return;
            // The hover rectangle describes pointer affordances, not locus
            // geometry. It would otherwise remain visible while the locus
            // itself animates through a flip.
            const locusNode = event.currentTarget;
            const hover = select(locusNode).select("g.hover").interrupt().attr("opacity", 0);
            // Restore the affordance only if this locus is still under the
            // pointer after its geometry transition completes.
            if (animate && config.plot.transitionDuration) {
              hover
                .transition()
                .delay(config.plot.transitionDuration)
                .duration(0)
                .on("end", function () {
                  if (locusNode.matches(":hover")) select(this).attr("opacity", 1);
                });
            }
            interactions.flipLocus(locus);
          });
        return updateLoci(enter, scene, config, highlightLocusIds);
      },
      (update) =>
        update.call((selection) =>
          updateLoci(updateRender(selection), scene, config, highlightLocusIds)
        )
    );

  loci
    .select("g.genes")
    .selectAll("g.gene")
    .data((locus) => locus.genes, (gene) => gene.uid)
    .join(
      (enter) => {
        enter = enter
          .append("g")
          .attr("id", ids.gene)
          .attr("class", "gene")
          .attr("display", "inline");
        enter
          .append("polygon")
          .on("click", interactions.onGeneClick)
          .on("contextmenu", interactions.showGeneMenu)
          .attr("class", "genePolygon");
        enter.append("g").attr("class", "geneDomains")
          .on("click", interactions.onGeneClick)
          .on("contextmenu", interactions.showGeneMenu);
        enter
          .append("polygon")
          .attr("class", "geneHighlight")
          .style("pointer-events", "none");
        enter
          .append("text")
          .attr("class", "geneLabel")
          .attr("dy", "-0.3em")
          .style("font-family", config.plot.fontFamily);
        return updateGenes(enter, scene, config, scales, highlightGeneIds);
      },
      (update) =>
        update.call((selection) =>
          updateGenes(updateRender(selection), scene, config, scales, highlightGeneIds)
        )
    );

  // Keep allowed links even when their clusters are not currently adjacent:
  // a drag preview can reveal them without rebuilding the DOM.
  const candidates = (data.links instanceof FactorisedMatches || data.links instanceof MixedLinkStore) && scene.index?.links
    ? allIndexedIds(scene.index.links).map((uid) => scene.links.get(uid)) : scene.links.values();
  const allowedLinks = [...candidates].filter((link) => link.allowed).map((link) => link.source);
  linkGroup
    .selectAll("g.geneLinkG")
    .data(allowedLinks, ids.link)
    .join(
      (enter) => {
        enter = appendLinkGroup(enter, ids, config);
        return updateLinks(enter, scene, previousScene, config, scales, ids, highlightLinkIds);
      },
      (update) =>
        update.call((selection) => {
          selection.classed("hidden", !config.link.show);
          updateRender(selection).call(updateLinks, scene, previousScene, config, scales, ids, highlightLinkIds);
        }),
      (exit) =>
        exit.call((selection) => {
          if (animate) selection.transition(transition).attr("opacity", 0).remove();
          else selection.remove();
        })
    );

  renderPresentation();
}

function appendLinkGroup(selection, ids, config) {
  const group = selection.append("g").attr("id", ids.link).attr("class", "geneLinkG");
  group.append("path").attr("class", "geneLink");
  group.append("path").attr("class", "geneLinkHighlight").style("pointer-events", "none");
  group.append("text").text((link) => link.label ?? link.identity.toFixed(2)).attr("class", "geneLinkLabel")
    .style("fill", "white").style("text-anchor", "middle").style("font-family", config.plot.fontFamily);
  return group;
}

// Apply renderer-neutral patches to retained SVG elements. Geometry, adjacency,
// visibility, and label movement come from the same accessors as raster marks.
function renderPreview({ plot, data, scene, preview, config, scales, ids, interactions,
  highlightGeneIds, highlightLinkIds, highlightLocusIds, highlightClusterIds }) {
  const current = recordsForPreview(scene, preview, { includeClusters: true });
  // Select the node directly: selection.select() would replace its bound datum
  // with the plot datum, and UID strings need not be valid CSS identifiers.
  const element = (id) => select(plot.node().ownerDocument.getElementById(id));
  const previous = previewStates.get(plot.node());
  const affected = (kind) => new Set([
    ...current[kind], ...(previous?.scene === scene ? previous.records[kind] : []),
  ]);
  updateClusters(plot.selectAll("g.cluster").interrupt(), scene, { preview, highlightClusterIds });

  // DOM parents carry row and locus translations. Only trim/flip previews need
  // per-gene geometry; ordinary dragging never rewrites the gene polygons.
  const loci = new Map();
  for (const uid of affected("loci")) {
    const locus = scene.loci.get(uid);
    if (!locus) continue;
    const geometry = locusGeometryForPreview(preview, locus);
    loci.set(uid, { ...locus, ...geometry,
      localX: locus.localX + geometry.offsets.x,
    });
  }
  const projected = { ...scene, loci: { get: (uid) => loci.get(uid) || scene.loci.get(uid) } };
  for (const uid of loci.keys()) {
    const group = element(ids.locus({ uid })).interrupt();
    updateLoci(group, projected, config, highlightLocusIds, preview, scene);
    if (preview.type === "locus-flip") group.select("g.hover").interrupt().attr("opacity", 0);
  }
  if ([preview.type, previous?.type].some((type) => type === "locus-trim" || type === "locus-flip")) {
    const genes = new Map();
    for (const uid of affected("genes")) {
      const gene = scene.genes.get(uid);
      if (!gene) continue;
      const geometry = geneGeometryForPreview(preview, gene);
      const polygon = geometry.flipAxis === undefined ? gene.localPolygon
        : genePolygonForPreview(preview, gene, { includeClusterOffset: false })
          .map((value, index) => value - (index % 2 ? gene.locus.y : gene.locus.x));
      genes.set(uid, { ...gene, localPolygon: polygon,
        display: geometry.flipAxis !== undefined && geometry.flipScale < 0 ? { ...gene.display, strand: -gene.display.strand } : gene.display,
        visible: geneVisibleForPreview(preview, gene),
        label: geometry.labelX === undefined ? gene.label
          : { ...gene.label, x: geometry.labelX - gene.locus.x },
      });
    }
    const geneScene = { ...scene, genes: { get: (uid) => genes.get(uid) || scene.genes.get(uid) } };
    for (const uid of genes.keys()) {
      updateGenes(element(ids.gene({ uid })).interrupt(), geneScene, config, scales, highlightGeneIds);
    }
  }
  // Include last frame's records so branches/links that leave the affected set
  // are restored to their retained positions rather than left behind.
  let addedLink = false;
  for (const uid of affected("links")) {
    const link = scene.links.get(uid);
    if (!link) continue;
    const geometry = linkGeometryForPreview(scene, link, preview, config);
    const anchors = geometry.anchors;
    const visible = config.link.show && geometry.visible && anchors;
    let group = element(ids.link(link.source));
    if (group.empty() && visible) {
      group = appendLinkGroup(plot.select("g.links").selectAll(null).data([link.source]).enter(), ids, config);
      updateLinks(group, scene, null, config, scales, ids, highlightLinkIds);
      addedLink = true;
    }
    group.interrupt().attr("opacity", visible ? link.opacity ?? 1 : 0);
    if (!visible) continue;
    group.selectAll("path.geneLink,path.geneLinkHighlight").interrupt().attr("d", getLinkPath(anchors, config.link));
    if (config.link.label.show) {
      const label = getLinkLabelPosition(anchors, config.link.label.position);
      group.select("text.geneLinkLabel").attr("x", label.x).attr("y", label.y)
        .attr("opacity", 1);
    }
  }
  if (addedLink) plot.select("g.links").selectAll("g.geneLinkG")
    .sort((a, b) => comparePainterOrder(scene.links.get(a.uid).order, scene.links.get(b.uid).order));
  renderChrome({ plot, chrome: preview.chrome || scene.chrome, ids, interactions });
  renderSvgAnnotations(plot, scene, { preview });
  renderSvgTree(plot, data.tree, scene, config, interactions, null, false, { preview });
  previewStates.set(plot.node(), { scene, records: current, type: preview.type });
}

function updateClusters(selection, scene, { labelsOnly = false, preview = null, highlightClusterIds = new Set() } = {}) {
  const layout = (cluster) => scene.clusters.get(cluster.uid);
  selection.selectAll("g.clusterInfo text").attr("text-anchor", (cluster) => layout(cluster).info.anchor || "end");
  selection.selectAll("g.clusterInfo").style("fill", (cluster) => highlightClusterIds.has(cluster.uid) ? "#1677ff" : null);
  if (!labelsOnly) {
    selection.attr("transform", (cluster) => {
      const { x, y } = layout(cluster);
      return `translate(${x}, ${y + clusterOffsetForPreview(preview, cluster.uid)})`;
    });
    selection.selectAll("g.clusterInfo").attr("transform", (cluster) => {
      const { x, y } = layout(cluster).info;
      return `translate(${x + clusterLabelOffsetForPreview(preview, cluster.uid)}, ${y})`;
    });
  }
  selection.selectAll("text.locusText").each(function (cluster) {
    const text = clusterLabelTextForPreview(preview, cluster.uid, layout(cluster).info.locusText);
    if (this.textContent !== text) this.textContent = text;
  });
  return selection;
}

function createClusterDrag({ plot, ids, interactions }) {
  const clusterSelection = (uid) => plot.selectAll(`#${ids.cluster({ uid })}`);
  return drag()
    .filter((event) => !event.button && !event.shiftKey && !event.ctrlKey && !event.metaKey)
    .container(function () { return this.parentNode.parentNode; })
    .on("start", (event, cluster) => {
      clusterSelection(cluster.uid).classed("active", true).attr("cursor", "grabbing");
      interactions.beginClusterDrag(cluster.uid, event.y);
    })
    .on("drag", (event) => interactions.moveClusterDrag(event.y))
    .on("end", (_, cluster) => {
      clusterSelection(cluster.uid).classed("active", false).attr("cursor", null);
      interactions.endClusterDrag();
    });
}

function createLocusPositionDrag({ plot, interactions }) {
  return drag()
    .filter((event) => !event.button && !event.shiftKey && !event.ctrlKey && !event.metaKey)
    .container(() => plot.node())
    .on("start", (event, locus) => interactions.beginLocusDrag(locus.uid, event.x))
    .on("drag", (event) => interactions.moveLocusDrag(event.x))
    .on("end", () => interactions.endLocusDrag());
}

function createLocusResizeDrag({ plot, interactions }) {
  return drag()
    .filter((event) => !event.button && !event.shiftKey && !event.ctrlKey && !event.metaKey)
    // Trimming uses chart-world coordinates, matching Canvas and WebGPU.
    .container(() => plot.node())
    .on("start", () => interactions.beginLocusTrim())
    .on("drag", function (event, locus) {
      interactions.moveLocusTrim(locus, select(this).classed("leftHandle") ? "left" : "right", event.x);
    })
    .on("end", (_, locus) => interactions.endLocusTrim(locus));
}

function updateLoci(selection, scene, config, highlightLocusIds, preview = null, sourceScene = scene) {
  const trimIndicatorStyle = resolveTrimIndicatorStyle(config.locus.trimIndicators);
  const layout = (locus) => scene.loci.get(locus.uid);
  // D3 transitions are used for locus geometry, but annotation joins must be
  // performed on selections so entering/removing text does not depend on a
  // transition's timing.
  const base = typeof selection.selection === "function" ? selection.selection() : selection;

  selection.attr("transform", (locus) => `translate(${layout(locus).localX}, 0)`);
  selection
    .select("line.trackBar")
    .attr("x1", (locus) => layout(locus).track.x1)
    .attr("x2", (locus) => layout(locus).track.x2)
    .attr("y1", (locus) => layout(locus).track.y)
    .attr("y2", (locus) => layout(locus).track.y)
    .attr("stroke-dasharray", (locus) => {
      const source = sourceScene.loci.get(locus.uid), track = layout(locus).track;
      const start = source.x + track.x1, end = source.x + track.x2;
      let segments = sbolTrackSegments(source, config, start, end, preview, false).filter(([a, b]) => b > a);
      if (start > end) segments = segments.reverse().map(([a, b]) => [end + start - b, end + start - a]);
      let cursor = Math.min(start, end); const dash = [];
      for (const [a, b] of segments) { dash.push(0, Math.max(0, a - cursor), b - a, 0); cursor = b; }
      dash.push(0, Math.max(0, Math.max(start, end) - cursor));
      return dash.join(" ");
    })
    .style("stroke", config.locus.trackBar.colour)
    .style("stroke-width", config.locus.trackBar.stroke);
  base.select("g.sbolFeatures").each(function (locus) {
    const source = sourceScene.loci.get(locus.uid);
    const marks = config.plot.scaleGenes === false ? [] : sbolFeatureGlyphs(source, { preview, includeOffsets: false, shape: config.gene.shape, size: config.feature?.size ?? 1 });
    select(this).selectAll("path.sbolFeature").data(marks, (mark) => mark.uid).join("path")
      .attr("class", "sbolFeature").attr("data-role", (mark) => mark.role)
      .attr("fill", "none").attr("stroke", (mark) => mark.colour || config.figureStyle.foreground)
      .attr("stroke-width", 1.5).attr("stroke-linecap", "round").attr("stroke-linejoin", "round")
      .attr("d", (mark) => mark.lines.map((line) => line.map(([x, y], index) => `${index ? "L" : "M"}${x - source.x},${y - source.y}`).join("")).join(""));
    select(this).selectAll("text.sbolFeatureLabel").data(marks.filter((mark) => mark.text), (mark) => mark.uid).join("text")
      .attr("class", "sbolFeatureLabel").attr("x", (mark) => mark.text.x - source.x).attr("y", (mark) => mark.text.y - source.y)
      .attr("text-anchor", (mark) => mark.text.anchor).attr("dominant-baseline", (mark) => mark.text.baseline === "hanging" ? "hanging" : null)
      .attr("transform", (mark) => `rotate(${mark.text.angle} ${mark.text.x - source.x} ${mark.text.y - source.y})`).attr("font-size", (mark) => mark.text.fontSize).attr("font-family", config.plot.fontFamily)
      .attr("fill", (mark) => mark.colour || config.figureStyle.foreground).style("pointer-events", "none")
      .text((mark) => mark.text.value);
  });
  selection
    .select("rect.locusHighlight")
    .attr("x", (locus) => layout(locus).hover.x)
    .attr("y", (locus) => layout(locus).hover.y)
    .attr("width", (locus) => layout(locus).hover.width)
    .attr("height", (locus) => layout(locus).hover.height)
    .attr("display", (locus) => (highlightLocusIds.has(locus.uid) ? "inline" : "none"))
    .attr("fill", "rgba(22, 119, 255, 0.12)")
    .style("stroke", "#1677ff")
    .style("stroke-width", Math.max(2, config.locus.trackBar.stroke));
  selection
    .selectAll("rect.hover, rect.leftHandle, rect.rightHandle")
    .attr("y", (locus) => layout(locus).hover.y)
    .attr("height", (locus) => layout(locus).hover.height);
  selection
    .select("rect.hover")
    .attr("x", (locus) => layout(locus).hover.x)
    .attr("width", (locus) => layout(locus).hover.width);
  selection
    .select("rect.leftHandle")
    .attr("x", (locus) => layout(locus).hover.leftHandleX);
  selection
    .select("rect.rightHandle")
    .attr("x", (locus) => layout(locus).hover.rightHandleX);
  base
    .select("g.trimIndicators")
    .selectAll("text.trimIndicator")
    .data(
      (locus) => (config.locus.trimIndicators?.show === false ? [] : layout(locus).trimIndicators),
      (indicator) => indicator.side
    )
    .join("text")
    .attr("class", "trimIndicator")
    .attr("x", (indicator) => indicator.x)
    .attr("y", (indicator) => indicator.y)
    .attr("text-anchor", (indicator) => indicator.anchor)
    .attr("dominant-baseline", "hanging")
    .attr("fill", "#536b88")
    .attr("stroke", `rgba(255, 255, 255, ${trimIndicatorStyle.borderOpacity})`)
    .attr("stroke-width", trimIndicatorStyle.borderWidth)
    .attr("stroke-linejoin", "round")
    .style("paint-order", "stroke")
    .style("font-size", `${trimIndicatorStyle.fontSize}px`)
    .style("font-weight", trimIndicatorStyle.fontWeight)
    .style("font-family", config.plot.fontFamily)
    .text((indicator) => indicator.text);
  return selection;
}

function updateGenes(selection, scene, config, scales, highlightGeneIds) {
  const geneLayout = (gene) => scene.genes.get(gene.uid);
  const fill = (gene) => {
    const group = scales.group(gene.uid);
    return domainGeneFill(gene, config.gene.domains, gene.colour || scales.colour(group));
  };

  selection.attr("display", (gene) =>
    geneLayout(gene)?.visible ? "inline" : "none"
  );
  selection
    .select("polygon.genePolygon")
    .attr("class", (gene) => {
      const group = scales.group(gene.uid);
      return group === null ? "genePolygon" : `genePolygon group-${group}`;
    })
    .attr("points", (gene) => geneLayout(gene)?.localPolygon.join(" ") || "")
    .attr("fill", fill)
    .style("stroke", config.gene.shape.stroke)
    .style("stroke-width", config.gene.shape.strokeWidth);
  selection.select("g.geneDomains").each(function (source) {
    const layout = geneLayout(source);
    const marks = config.gene.domains?.show === false || !layout ? [] : geneDomainPolygons(layout, { local: true, colours: scene.chrome?.legend?.domainColours, settings: config.gene.domains });
    const polygons = select(this).selectAll("polygon.geneDomain").data(marks, (mark) => mark.key).join("polygon")
      .attr("class", "geneDomain").attr("points", (mark) => mark.points.join(" "))
      .attr("fill", (mark) => mark.colour).attr("stroke", config.gene.domains.borderColour).attr("stroke-opacity", 1)
      .attr("stroke-width", config.gene.domains.borderWidth).attr("stroke-linejoin", "round");
    polygons.selectAll("title").data((mark) => [mark]).join("title")
      .text((mark) => [mark.source.name || mark.source.accession || "Domain", mark.source.source].filter(Boolean).join(" · "));
  });
  selection
    .select("polygon.geneHighlight")
    .attr("points", (gene) => geneLayout(gene)?.localPolygon.join(" ") || "")
    .attr("display", (gene) => (highlightGeneIds.has(gene.uid) ? "inline" : "none"))
    .attr("fill", "rgba(22, 119, 255, 0.18)")
    .style("stroke", "#1677ff")
    .style("stroke-width", Math.max(2, config.gene.shape.strokeWidth))
    .style("pointer-events", "none");
  selection
    .select("text.geneLabel")
    .text((gene) => geneLabelText(gene, config.gene.label, scene))
    .attr("dy", null)
    .attr("dominant-baseline", { top: "text-after-edge", middle: "central", bottom: "text-before-edge" }[config.gene.label.position])
    .attr("display", (gene) => geneLabelText(gene, config.gene.label, scene) ? "inherit" : "none")
    .attr("transform", (gene) => {
      const label = geneLayout(gene)?.label;
      return label ? `translate(${label.x}, ${label.y}) rotate(${label.rotation})` : null;
    })
    .attr("font-size", config.gene.label.fontSize)
    .attr("text-anchor", config.gene.label.anchor);
  return selection;
}

function updateLinks(selection, scene, previousScene, config, scales, ids, highlightLinkIds) {
  const linkLayout = (link) => scene.links.get(link.uid);
  const fill = (link) => config.link.asLine ? "none" : linkColours(link, scales, config).fill;
  const stroke = (link) => linkColours(link, scales, config).stroke;

  const opacity = (link) => interpolateLinkOpacity(
    previousScene?.links.get(link.uid),
    linkLayout(link),
    1,
    config.link.show
  );
  if (typeof selection.attrTween === "function") {
    selection.attrTween("opacity", function (link) {
      const previous = previousScene?.links.get(link.uid);
      const next = linkLayout(link);
      return (amount) => interpolateLinkOpacity(previous, next, amount, config.link.show);
    });
  } else {
    selection.attr("opacity", opacity);
  }
  const paths = selection.selectAll("path.geneLink,path.geneLinkHighlight");
  if (typeof paths.attrTween === "function") paths.attrTween("d", (link) => {
    const previous = previousScene?.links.get(link.uid), next = linkLayout(link);
    return (amount) => getLinkPath(
      interpolateLinkAnchors(previousScene, previous, scene, next, amount), config.link
    );
  });
  else paths.attr("d", (link) => getLinkPath(linkLayout(link)?.anchors, config.link));
  selection.select("path.geneLink")
    .style("fill", fill)
    .style("stroke", stroke)
    .style("stroke-width", `${config.link.strokeWidth}px`);
  selection.select("path.geneLinkHighlight")
    .attr("display", (link) => (highlightLinkIds.has(link.uid) ? "inline" : "none"))
    .style("fill", config.link.asLine ? "none" : "rgba(22, 119, 255, 0.18)")
    .style("stroke", "#1677ff")
    .style("stroke-width", `${Math.max(2, config.link.strokeWidth + 1)}px`)
    .style("pointer-events", "none");
  selection
    .select("text.geneLinkLabel")
    .text((link) => link.label ?? link.identity.toFixed(2))
    .attr("display", (link) =>
      config.link.label.show && linkLayout(link)?.visible ? null : "none"
    )
    .attr("filter", config.link.label.background ? `url(#${ids.filter})` : null)
    .style("font-size", `${config.link.label.fontSize}px`)
    .attr("x", (link) => linkLayout(link)?.labelPosition?.x)
    .attr("y", (link) => linkLayout(link)?.labelPosition?.y);
  return selection;
}

function renderChrome({ plot, chrome, ids, interactions }) {
  if (!chrome) return;
  const transform = ({ x, y }) => `translate(${x}, ${y})`;
  renderLegend({ plot, legend: chrome.legend, interactions, transform });
  renderScaleBar({ plot, scaleBar: chrome.scaleBar, interactions, transform });
  renderColourBar({ plot, colourBar: chrome.colourBar, ids, transform });
}

function renderLegend({ plot, legend, interactions, transform }) {
  const key = plot
    .selectAll("g.legend")
    .data(legend.visible ? [legend] : [])
    .join("g")
    .attr("class", "legend")
    .attr("transform", () => transform(legend.position));

  key.selectAll("text.legend-heading").data(legend.headings || []).join("text")
    .attr("class", "legend-heading").attr("x", (heading) => heading.x).attr("y", (heading) => heading.y)
    .attr("fill", legend.textColour).attr("dominant-baseline", "middle").attr("font-weight", "bold")
    .style("font-family", legend.fontFamily).style("font-size", `${legend.fontSize}px`).text((heading) => heading.label);
  const items = key
    .selectAll("g.element")
    .data(legend.items, (item) => JSON.stringify([item.kind || "group", item.uid]))
    .join((enter) => {
      const item = enter.append("g").attr("class", "element");
      item
        .append("text")
        .attr("class", "legend-label")
        .attr("text-anchor", "start")
        .style("dominant-baseline", "middle");
      item
        .append("text")
        .attr("class", "legend-subtitle")
        .attr("text-anchor", "start")
        .style("dominant-baseline", "middle");
      return item;
    });

  items.attr("transform", (item) => `translate(${item.x}, ${item.y})`);
  const circles = items.selectAll("circle.legend-symbol").data((item) => (item.symbol || legend.symbol).type === "circle" ? [item] : []).join("circle").lower()
    .attr("cx", (item) => (item.symbol || legend.symbol).x).attr("cy", (item) => (item.symbol || legend.symbol).y).attr("r", (item) => (item.symbol || legend.symbol).radius);
  const polygons = items.selectAll("polygon.legend-symbol").data((item) => (item.symbol || legend.symbol).type === "polygon" ? [item] : []).join("polygon").lower()
    .attr("points", (item) => (item.symbol || legend.symbol).points);
  for (const symbols of [circles, polygons]) symbols
    .attr("class", (item) => `legend-symbol group-${item.uid}`)
    .attr("stroke", (item) => (item.symbol || legend.symbol).strokeWidth ? (item.symbol || legend.symbol).stroke : "none")
    .attr("stroke-width", (item) => (item.symbol || legend.symbol).strokeWidth).attr("stroke-linejoin", "round")
    .attr("fill", (item) => item.colour)
    .attr("cursor", "pointer")
    .on("click", (event, item) => item.kind === "domain" ? interactions.domainLegendMenu(event, item.source) : interactions.legendColour(event, item.source))
    .on("contextmenu", (event, item) => { if (item.kind === "domain") interactions.domainLegendMenu(event, item.source); });
  const updateLegendText = (text) => text
    .attr("x", (item) => item.textX)
    .style("font-family", legend.fontFamily)
    .attr("cursor", "pointer")
    .on("click", (event, item) => item.kind === "domain" ? interactions.domainLegendMenu(event, item.source) : interactions.legendText(event, item.source))
    .on("contextmenu", (event, item) => item.kind === "domain" ? interactions.domainLegendMenu(event, item.source) : interactions.legendMenu(event, item.source));
  items.select("text.legend-label").call(updateLegendText)
    .text((item) => item.label)
    .attr("y", (item) => item.textY)
    .style("font-size", (item) => `${item.fontSize || legend.fontSize}px`);
  items.select("text.legend-subtitle").call(updateLegendText)
    .text((item) => item.subtitle)
    .attr("y", (item) => item.subtitleY ?? item.textY)
    .attr("opacity", (item) => item.subtitle ? 0.72 : 0)
    .style("font-size", `${legend.subtitleFontSize}px`);
}

function renderScaleBar({ plot, scaleBar, interactions, transform }) {
  const bar = plot
    .selectAll("g.scaleBar")
    .data(scaleBar.visible ? [scaleBar] : [])
    .join((enter) => {
      const group = enter.append("g").attr("class", "scaleBar");
      group.append("line").attr("class", "flatBar");
      group.append("line").attr("class", "leftBar");
      group.append("line").attr("class", "rightBar");
      group.append("text").attr("class", "barText").attr("text-anchor", "middle");
      return group;
    })
    .attr("transform", () => transform(scaleBar.position));

  bar
    .select("line.flatBar")
    .attr("x2", scaleBar.length)
    .attr("y1", scaleBar.middle)
    .attr("y2", scaleBar.middle);
  bar.select("line.leftBar").attr("y2", scaleBar.height);
  bar
    .select("line.rightBar")
    .attr("x1", scaleBar.length)
    .attr("x2", scaleBar.length)
    .attr("y2", scaleBar.height);
  bar
    .select("text.barText")
    .text(scaleBar.label)
    .attr("x", scaleBar.length / 2)
    .attr("y", scaleBar.height + 5)
    .style("dominant-baseline", "hanging")
    .style("font-size", `${scaleBar.fontSize}px`)
    .style("font-family", scaleBar.fontFamily)
    .attr("cursor", "pointer")
    .on("click", () => interactions.setScaleBarLength());
  bar
    .selectAll("line")
    .style("stroke", scaleBar.colour)
    .style("stroke-width", scaleBar.strokeWidth);
}

function renderColourBar({ plot, colourBar, ids, transform }) {
  const bar = plot
    .selectAll("g.colourBar")
    .data(colourBar.visible ? [colourBar] : [])
    .join((enter) => {
      const group = enter.append("g").attr("class", "colourBar");
      const gradient = group
        .append("defs")
        .append("linearGradient")
        .attr("id", ids.colourGradient)
        .attr("x1", "0%")
        .attr("x2", "100%");
      gradient.append("stop").attr("class", "startStop").attr("offset", "0%");
      gradient.append("stop").attr("class", "endStop").attr("offset", "100%");
      const parts = group.append("g").attr("class", "cbarParts");
      parts.append("rect").attr("class", "colourBarBG");
      parts.append("rect").attr("class", "colourBarFill");
      parts.append("text").attr("class", "labelText").attr("text-anchor", "middle");
      parts.append("text").attr("class", "startText").attr("text-anchor", "start");
      parts.append("text").attr("class", "endText").attr("text-anchor", "end");
      return group;
    })
    .attr("transform", () => transform(colourBar.position));

  bar.select(".startStop").attr("stop-color", colourBar.startColour);
  bar.select(".endStop").attr("stop-color", colourBar.endColour);
  bar
    .select(".colourBarBG")
    .attr("width", colourBar.width)
    .attr("height", colourBar.height)
    .style("fill", "white")
    .style("stroke", colourBar.textColour || "black")
    .style("stroke-width", "1px");
  bar
    .select(".colourBarFill")
    .attr("width", colourBar.width)
    .attr("height", colourBar.height)
    .style("fill", `url(#${ids.colourGradient})`);
  bar
    .select(".labelText")
    .text(colourBar.label)
    .attr("x", colourBar.width / 2)
    .attr("y", colourBar.height + 5);
  bar
    .select(".startText")
    .text(colourBar.startLabel)
    .attr("y", colourBar.height + 5);
  bar
    .select(".endText")
    .text(colourBar.endLabel)
    .attr("x", colourBar.width)
    .attr("y", colourBar.height + 5);
  bar
    .selectAll("text")
    .style("font-family", colourBar.fontFamily)
    .style("font-size", `${colourBar.fontSize}px`)
    .style("dominant-baseline", "hanging");
}

function clamp(value, minimum, maximum) {
  return Math.max(minimum, Math.min(maximum, value));
}

/** Project the complete chart bounds into a fixed-size screen-space minimap. */
function createMinimapProjection({ bounds, width, height, padding = 4 }) {
  if (!bounds || !width || !height) return null;
  const worldWidth = Math.max(1, bounds.maxX - bounds.minX);
  const worldHeight = Math.max(1, bounds.maxY - bounds.minY);
  const availableWidth = Math.max(1, width - padding * 2);
  const availableHeight = Math.max(1, height - padding * 2);
  const scaleX = availableWidth / worldWidth;
  const scaleY = availableHeight / worldHeight;
  const frame = { x: padding, y: padding, width: worldWidth * scaleX, height: worldHeight * scaleY };
  return {
    bounds, width, height, scaleX, scaleY, frame,
    x: frame.x - bounds.minX * scaleX,
    y: frame.y - bounds.minY * scaleY,
  };
}

/** Use track geometry when individual minimap rows are subpixel-sized. */
function minimapUsesTracksOnly(scene, options, projection, clusterSpacing) {
  return Boolean(scene && !options.showLinks && projection && projection.scaleY * clusterSpacing < 0.5);
}

/** Return the main viewport rectangle in minimap screen coordinates. */
function minimapViewport(projection, camera, viewport) {
  if (!projection || !camera || !viewport) return null;
  const { minX, maxX, minY, maxY } = worldViewport(camera, viewport, 0);
  const { scaleX, scaleY, x, y, frame } = projection;
  const left = clamp(x + minX * scaleX, frame.x, frame.x + frame.width);
  const right = clamp(x + maxX * scaleX, frame.x, frame.x + frame.width);
  const top = clamp(y + minY * scaleY, frame.y, frame.y + frame.height);
  const bottom = clamp(y + maxY * scaleY, frame.y, frame.y + frame.height);
  return { x: left, y: top, width: right - left, height: bottom - top };
}

/** Centre the existing camera scale on a point selected in the minimap. */
function cameraForMinimapPoint(projection, point, viewport, camera) {
  const worldX = clamp(
    (point.x - projection.x) / projection.scaleX,
    projection.bounds.minX,
    projection.bounds.maxX
  );
  const worldY = clamp(
    (point.y - projection.y) / projection.scaleY,
    projection.bounds.minY,
    projection.bounds.maxY
  );
  return {
    ...camera,
    x: viewport.width / 2 - worldX * camera.k,
    y: viewport.height / 2 - worldY * camera.k,
  };
}

/** Composite a cached overview raster with the live main-camera viewport. */
function renderCanvasMinimap({
  canvas,
  baseCanvas = null,
  projection,
  camera,
  viewport,
  pixelRatio = globalThis.devicePixelRatio || 1,
}) {
  if (!projection) return null;
  const { width, height, frame } = projection;
  const pixelWidth = Math.round(width * pixelRatio);
  const pixelHeight = Math.round(height * pixelRatio);
  if (canvas.width !== pixelWidth || canvas.height !== pixelHeight) {
    canvas.width = pixelWidth;
    canvas.height = pixelHeight;
  }
  const context = canvas.getContext("2d");
  context.setTransform(pixelRatio, 0, 0, pixelRatio, 0, 0);
  context.clearRect(0, 0, width, height);
  if (baseCanvas) context.drawImage(baseCanvas, 0, 0, width, height);
  else {
    context.fillStyle = "white";
    context.fillRect(0, 0, width, height);
  }
  context.strokeStyle = "rgba(0, 0, 0, 0.55)";
  context.lineWidth = 1;
  context.strokeRect(frame.x, frame.y, frame.width, frame.height);
  const visible = minimapViewport(projection, camera, viewport);
  if (visible && visible.width > 0 && visible.height > 0) {
    // Keep the indicator visible even when thousands of rows share a pixel.
    const indicatorWidth = Math.min(frame.width, Math.max(3, visible.width));
    const indicatorHeight = Math.min(frame.height, Math.max(3, visible.height));
    const left = clamp(visible.x + (visible.width - indicatorWidth) / 2, frame.x, frame.x + frame.width - indicatorWidth);
    const top = clamp(visible.y + (visible.height - indicatorHeight) / 2, frame.y, frame.y + frame.height - indicatorHeight);
    context.fillStyle = "rgba(30, 120, 255, 0.16)";
    context.fillRect(left, top, indicatorWidth, indicatorHeight);
    context.strokeStyle = "rgb(30, 120, 255)";
    context.strokeRect(left, top, indicatorWidth, indicatorHeight);
  }
  return { width, height, pixelRatio, viewport: visible };
}

/** Own overview rendering, deferred work and navigation of the shared camera. */
function createRasterMinimap({
  getView,
  measureBounds,
  beginMotion,
  endMotion,
  render = renderCanvas,
  requestFrame = globalThis.requestAnimationFrame,
  cancelFrame = globalThis.cancelAnimationFrame,
  createCanvas = () => document.createElement("canvas"),
} = {}) {
  let baseCanvas = null;
  let projection = null;
  let baseFrame = null;
  let gesture = false;
  let binding = null;
  let revision = 0;

  const cameraForPointer = ({ event, minimap, surface, camera }) => {
    if (!projection || !minimap || !surface) return null;
    const minimapBounds = minimap.getBoundingClientRect();
    const surfaceBounds = surface.getBoundingClientRect();
    return cameraForMinimapPoint(
      projection,
      { x: event.clientX - minimapBounds.left, y: event.clientY - minimapBounds.top },
      { width: surfaceBounds.width, height: surfaceBounds.height },
      camera
    );
  };

  const owner = {
    clear() {
      revision++;
      if (baseFrame !== null) cancelFrame(baseFrame);
      baseFrame = projection = null;
      gesture = false;
      binding?.on(".minimap", null); binding = null;
    },

    paint() {
      const { minimap: canvas, surface, camera } = getView();
      if (!canvas || !surface || !projection) return null;
      const bounds = surface.getBoundingClientRect();
      return renderCanvasMinimap({ canvas, baseCanvas, projection, camera,
        viewport: { width: bounds.width, height: bounds.height } });
    },

    schedule(scene) {
      const { minimap: canvas, tree, config, scales } = getView();
      const options = config.plot.minimap;
      if (!canvas || !options?.show || !scene?.bounds) return;
      const bounds = tree && config.tree.show ? measureBounds(scene) : scene.figureBounds || scene.bounds;
      const nextProjection = createMinimapProjection({ bounds, width: options.width, height: options.height });
      if (bounds !== scene.figureBounds) scene = { ...scene, figureBounds: bounds };
      if (baseFrame !== null) cancelFrame(baseFrame);
      const scheduled = ++revision;
      baseFrame = requestFrame(() => {
        if (scheduled !== revision) return;
        baseFrame = null;
        if (!nextProjection || !canvas.isConnected) return;
        if (!baseCanvas) baseCanvas = createCanvas();
        // Subpixel rows use tracks so the overview does not project every gene.
        const tracksOnly = minimapUsesTracksOnly(scene, options, nextProjection, config.cluster.spacing);
        const pixelRatio = globalThis.devicePixelRatio || 1;
        const overviewConfig = tracksOnly ? { ...config, locus: { ...config.locus,
          trackBar: { ...config.locus.trackBar,
            stroke: Math.max(config.locus.trackBar.stroke, 1 / (nextProjection.scaleY * pixelRatio)) } } } : config;
        render({ canvas: baseCanvas, scene, tree, treeTrackAnchor: false,
          camera: { x: nextProjection.x, y: nextProjection.y, k: nextProjection.scaleY,
            kx: nextProjection.scaleX, ky: nextProjection.scaleY },
          config: overviewConfig, scales, dimensions: nextProjection, fullScene: true,
          trackOpacity: tracksOnly ? Math.min(1, 0.5 * nextProjection.frame.height * pixelRatio / scene.clusters.size) : 1,
          layers: CANVAS_LAYERS.filter((layer) => layer !== "geneLabels" && layer !== "chrome" &&
            (!tracksOnly || layer !== "genes") && (options.showLinks || layer !== "links" && layer !== "linkLabels")),
          pixelRatio });
        projection = nextProjection;
        owner.paint();
      });
    },

    cameraForPointer,

    bind(selection) {
      if (binding?.node() === selection.node()) return;
      binding?.on(".minimap", null); binding = selection;
      gesture = false;
      const move = (minimap, event) => {
        const { surface, camera: currentCamera, zoom } = getView();
        const camera = cameraForPointer({ event, minimap, surface, camera: currentCamera });
        if (!camera || !surface) return;
        // Use D3's public transform so the next pan or wheel remains continuous.
        select(surface).call(zoom.transform, identity.translate(camera.x, camera.y).scale(camera.k));
        owner.paint();
      };
      selection
        .on("pointerdown.minimap", function (event) {
          if (event.button) return;
          gesture = true;
          beginMotion();
          this.setPointerCapture(event.pointerId);
          select(this).style("cursor", "grabbing");
          move(this, event);
          event.preventDefault();
        })
        .on("pointermove.minimap", function (event) {
          if (!gesture) return;
          move(this, event);
          event.preventDefault();
        })
        .on("pointerup.minimap pointercancel.minimap", function (event) {
          if (!gesture) return;
          gesture = false;
          if (this.hasPointerCapture(event.pointerId)) this.releasePointerCapture(event.pointerId);
          select(this).style("cursor", "grab");
          endMotion();
        });
    },
  };
  return owner;
}

const editable = "input, textarea, select, [contenteditable]:not([contenteditable='false'])";

function eventMatches(event, selector) {
  const path = event.composedPath?.() || [event.target];
  return path.some((node) => node?.closest?.(selector) || node?.isContentEditable);
}
const isControlEvent = (event) => eventMatches(event, `${editable}, button, summary, a[href]`);

function cursorForTarget(target) {
  if (!target) return "grab";
  if (target.action === "move-cluster") return "grab";
  if (target.action === "tree-node") return "pointer";
  if (target.action === "move-locus") return "move";
  if (target.action.startsWith("trim-locus")) return "ew-resize";
  return "pointer";
}

/**
 * Shared pointer and keyboard lifecycle for Canvas and WebGPU surfaces.
 * It owns only gesture state and event interpretation; chart state changes,
 * menus, cursor styling, and painting remain explicit callbacks.
 */
function createRasterInteraction({
  targetForEvent,
  worldPoint,
  locusForTarget,
  setHoverLocus,
  warmLocus = () => {},
  beginMotion = () => {},
  endMotion = () => {},
  setCursor = () => {},
  interactions,
  actions,
}) {
  let gesture = null;
  let panMode = false;
  let spaceDown = false;
  let activeSurface = null;
  let boundSurface = null, disposeBinding = () => {};

  const updateAffordance = (surface, target, { warm = false } = {}) => {
    const locusUid = locusForTarget(target);
    if (setHoverLocus(locusUid) || warm) warmLocus(locusUid);
    setCursor(surface, cursorForTarget(target));
    surface.title = target?.action === "move-cluster" ? "Shift-click to select clusters"
      : locusUid ? "Shift-click to select loci" : "";
  };

  const startGesture = (surface, event, target) => {
    const point = worldPoint(surface, event);
    surface.setPointerCapture(event.pointerId);
    updateAffordance(surface, target, { warm: true });
    if (target.action === "move-cluster" || target.action === "move-locus" || target.action.startsWith("trim-locus")) {
      gesture = {
        action: target.action,
        clusterUid: target.clusterUid,
        locusUid: target.locusUid,
        start: { x: event.clientX, y: event.clientY },
        moved: false,
      };
      if (target.action === "move-cluster") interactions.beginClusterDrag(target.clusterUid, point.y);
      else if (target.action === "move-locus") interactions.beginLocusDrag(target.locusUid, point.x);
      else {
        gesture.edge = target.action.endsWith("left") ? "left" : "right";
        interactions.beginLocusTrim();
      }
    } else if (target.action === "gene") {
      gesture = { action: target.action, geneUid: target.geneUid };
    } else if (target.action === "tree-node") {
      gesture = { action: target.action, nodeUid: target.nodeUid };
    } else if (target.action === "legend-colour") {
      actions.legendColour(event, target.group);
    } else if (target.action === "legend-text") {
      actions.legendText(event, target.group);
    } else if (target.action === "domain-legend") {
      actions.domainLegendMenu(event, target.domain);
    } else if (target.action === "scale-bar") {
      actions.scaleBar();
    }
  };

  const moveGesture = (surface, event) => {
    if (!gesture) {
      // D3 owns camera panning, so it has no record gesture here. Avoid hover
      // hit testing while a button is held, including drags begun elsewhere.
      if (!event.buttons) {
        const target = targetForEvent(surface, event);
        updateAffordance(surface, target);
        if (target?.action === "tree-node") actions.showTreeActions?.(event, target.nodeUid);
        else actions.hideTreeActions?.();
      }
      return;
    }
    if (gesture.start && !gesture.moved) {
      if (Math.hypot(event.clientX - gesture.start.x, event.clientY - gesture.start.y) < 2) return;
      gesture.moved = true;
      beginMotion();
    }
    const point = worldPoint(surface, event);
    if (gesture.action === "move-cluster") {
      interactions.moveClusterDrag(point.y);
    } else if (gesture.action === "move-locus") {
      interactions.moveLocusDrag(point.x);
    } else if (gesture.edge) {
      interactions.moveLocusTrim(gesture.locusUid, gesture.edge, point.x);
    }
  };

  const finishGesture = (surface, event) => {
    if (!gesture) return;
    const finished = gesture;
    gesture = null;
    if (surface.hasPointerCapture(event.pointerId)) surface.releasePointerCapture(event.pointerId);
    if (finished.action === "move-cluster") {
      if (finished.moved) interactions.endClusterDrag();
      else interactions.cancelClusterDrag();
    } else if (finished.action === "move-locus") {
      if (finished.moved) interactions.endLocusDrag();
      else interactions.cancelLocusDrag();
    } else if (finished.edge) {
      if (finished.moved) interactions.endLocusTrim(finished.locusUid);
      else interactions.cancelLocusTrim();
    } else if (finished.action === "gene") {
      actions.geneClick(event, finished.geneUid);
    } else if (finished.action === "tree-node") {
      actions.activateTreeNode?.(finished.nodeUid);
    }
    if (finished.moved) endMotion();
    updateAffordance(surface, targetForEvent(surface, event));
  };

  return {
    zoomFilter(surface, event) {
      if (gesture) return false;
      if (panMode) return event.type === "wheel" || event.button === 0;
      if (event.type === "wheel") return true;
      if (event.ctrlKey || event.button) return false;
      return !targetForEvent(surface, event);
    },

    bind(selection) {
      const surface = selection.node();
      if (surface === boundSurface) return disposeBinding;
      disposeBinding();
      boundSurface = surface;
      const windowRef = surface?.ownerDocument?.defaultView;
      const isActive = () =>
        activeSurface === surface || surface?.ownerDocument?.activeElement === surface;
      const keydown = (event) => {
        if (event.code !== "Space" || event.defaultPrevented || isControlEvent(event)) return;
        spaceDown = true;
        if (!isActive()) return;
        panMode = true;
        event.preventDefault();
        setCursor(surface, "grab");
      };
      const keyup = (event) => {
        if (event.code !== "Space") return;
        spaceDown = false;
        panMode = false;
        if (isActive()) setCursor(surface, "grab");
      };
      windowRef?.addEventListener("keydown", keydown);
      windowRef?.addEventListener("keyup", keyup);
      selection
        .on("pointerenter.canvasKeyboard", function () {
          activeSurface = this;
          const document = this.ownerDocument, focused = document?.activeElement;
          // Closing a menu can expose the canvas beneath a stationary pointer.
          // Hover must not steal focus from the editor or another UI control.
          if (!focused || focused === this || focused === document.body || focused === document.documentElement) {
            this.focus({ preventScroll: true });
          }
          if (spaceDown) {
            panMode = true;
            setCursor(this, "grab");
          }
        })
        .on("keydown.canvasKeyboard", function (event) {
          if (event.code !== "Space") return;
          spaceDown = true;
          panMode = true;
          event.preventDefault();
          setCursor(this, "grab");
        })
        .on("keyup.canvasKeyboard", function (event) {
          if (event.code !== "Space") return;
          spaceDown = false;
          panMode = false;
          setCursor(this, "grab");
        })
        .on("blur.canvasKeyboard", function () {
          panMode = false;
        })
        .on("pointerdown.canvasInteraction", function (event) {
          if (!event.button) this.focus?.({ preventScroll: true });
          if (panMode) { setHoverLocus(null); return; }
          if (gesture || event.button) return;
          const target = targetForEvent(this, event);
          if (!target) { setHoverLocus(null); return; }
          const locusUid = locusForTarget(target);
          if ((event.shiftKey || event.ctrlKey || event.metaKey) && (target.action === "move-cluster" || locusUid)) {
            const options = plotSelectionOptions(event);
            if (target.action === "move-cluster") actions.toggleClusterSelection(target.clusterUid, options);
            else actions.toggleLocusSelection(locusUid, options);
            event.preventDefault();
            return;
          }
          startGesture(this, event, target);
          event.preventDefault();
        })
        .on("pointermove.canvasInteraction", function (event) {
          if (!panMode) moveGesture(this, event);
        })
        .on("pointerleave.canvasInteraction", function (event) {
          if (activeSurface === this) activeSurface = null;
          if (!gesture && !panMode && !event.buttons) { updateAffordance(this, null); actions.hideTreeActions?.(); }
        })
        .on("pointerup.canvasInteraction pointercancel.canvasInteraction", function (event) {
          finishGesture(this, event);
        })
        .on("dblclick.canvasInteraction", function (event) {
          if (gesture || panMode || event.shiftKey || event.ctrlKey || event.metaKey) return;
          const target = targetForEvent(this, event);
          const locusUid = locusForTarget(target);
          if (locusUid) actions.flipLocus(locusUid);
        })
        .on("contextmenu.canvasInteraction", function (event) {
          if (gesture) { event.preventDefault(); return; }
          const target = targetForEvent(this, event);
          if (target?.action === "tree-node") {
            event.preventDefault(); event.stopPropagation();
            actions.treeMenu?.(event, target.nodeUid);
          } else if (target?.action === "gene") {
            event.preventDefault();
            actions.geneMenu(event, target.geneUid);
          } else if (target?.action === "move-cluster") {
            actions.clusterTreeMenu?.(event, target.clusterUid);
          } else if (target?.action === "legend-text") {
            event.preventDefault();
            actions.legendMenu(event, target.group);
          } else if (target?.action === "domain-legend") {
            event.preventDefault();
            actions.domainLegendMenu(event, target.domain);
          }
        });
      const dispose = () => {
        if (disposeBinding !== dispose) return;
        boundSurface = activeSurface = gesture = null;
        disposeBinding = () => {};
        panMode = spaceDown = false;
        windowRef?.removeEventListener("keydown", keydown);
        windowRef?.removeEventListener("keyup", keyup);
        selection.on(".canvasKeyboard", null).on(".canvasInteraction", null);
      };
      return disposeBinding = dispose;
    },
  };
}

/**
 * Coordinate raster redraw quality during active gestures. Canvas 2D may
 * temporarily favour throughput; WebGPU remains at native resolution because
 * its geometry redraw is inexpensive and a resolution jump is distracting.
 */
function createRasterMotion({
  schedulePaint,
  getCamera,
  getRenderer,
  getAdaptiveResolution = () => true,
  devicePixelRatio = () => globalThis.devicePixelRatio || 1,
  setTimer = globalThis.setTimeout,
  clearTimer = globalThis.clearTimeout,
  settleDelay = 100,
}) {
  let moving = false;
  let settleTimer = null;
  const pixelRatio = () => {
    const ratio = devicePixelRatio();
    if (getRenderer() === "webgpu" || !getAdaptiveResolution()) return ratio;
    return canvasPixelRatioForCamera({ camera: getCamera(), moving, devicePixelRatio: ratio });
  };

  return {
    begin() {
      if (settleTimer !== null) clearTimer(settleTimer);
      settleTimer = null;
      if (moving) return;
      moving = true;
      schedulePaint();
    },

    end() {
      if (settleTimer !== null) clearTimer(settleTimer);
      // D3's zoom end already debounces a wheel gesture. This short extra
      // delay avoids resizing the backing bitmap between pointer updates.
      settleTimer = setTimer(() => {
        settleTimer = null;
        if (!moving) return;
        const previousRatio = pixelRatio();
        moving = false;
        if (pixelRatio() !== previousRatio) schedulePaint();
      }, settleDelay);
    },

    pixelRatio,

    dispose() {
      if (settleTimer !== null) clearTimer(settleTimer);
      settleTimer = null;
      moving = false;
    },
  };
}

// Surface modules supply renderer-specific effects, but every chart camera
// uses the same D3 gesture contract and intentionally reserves double-click
// for locus flipping.
function bindCameraZoom({
  surface,
  zoomExtent,
  onZoom,
  onStart,
  onEnd,
}) {
  const zoom = createZoom()
    .scaleExtent(zoomExtent())
    .on("zoom", onZoom)
    .on("start", onStart)
    .on("end", onEnd);
  surface.call(zoom).on("dblclick.zoom", null);
  return zoom;
}

function updateCameraZoom(zoom, zoomExtent) {
  if (zoom) zoom.scaleExtent(zoomExtent());
}

// D3 keeps a transform on each gesture surface. The chart camera is shared by
// all renderers, so a surface created while switching renderer must adopt that
// camera before its first wheel or drag event. Otherwise its default identity
// transform would overwrite the already-visible camera on that first gesture.
function syncCameraZoom({ surface, zoom, camera }) {
  const node = surface?.node?.();
  if (!node || !zoom || !camera) return;
  const current = transform(node);
  if (current.x === camera.x && current.y === camera.y && current.k === camera.k) return;
  surface.call(
    zoom.transform,
    identity.translate(camera.x, camera.y).scale(camera.k)
  );
}

// Owns the persistent DOM surrounding an SVG chart. Scene joins and all chart

function appendLabelFilter(svg, id) {
  const filter = svg.append("defs").append("filter")
    .attr("id", id).attr("x", 0).attr("y", 0).attr("width", 1).attr("height", 1);
  filter.append("feFlood").attr("flood-color", "rgba(0, 0, 0, 0.8)");
  filter.append("feComposite").attr("in", "SourceGraphic").attr("in2", "");
}

function ensureSvgSurface({
  container,
  data,
  ids,
  zoom,
  zoomExtent,
  onZoom,
  onZoomStart,
  onZoomEnd,
}) {
  let currentZoom = zoom;
  const svg = container
    .selectAll("svg.clusterMap")
    .data([data])
    .join((enter) => {
      enter
        .append("input")
        .attr("id", ids.picker)
        .attr("class", "colourPicker")
        .attr("type", "color");

      enter
        .append("div")
        .attr("class", "cm-ui cm-popover tooltip")
        .style("opacity", 0);

      const surface = enter
        .append("svg")
        .attr("class", "clusterMap")
        .attr("id", ids.root)
        .attr("cursor", "grab")
        .attr("width", "100%")
        .attr("height", "100%")
        .attr("xmlns", "http://www.w3.org/2000/svg")
        .attr("xmlns:xhtml", "http://www.w3.org/1999/xhtml");

      appendLabelFilter(surface, ids.filter);

      // Layout measures chart content in world coordinates. The viewport is
      // the only group transformed by the persisted camera.
      const viewport = surface.append("g").attr("class", "clusterMapViewport");
      viewport.append("g").attr("class", "clusterMapG");

      currentZoom = bindCameraZoom({
        surface,
        zoomExtent,
        onZoom: (event) => onZoom(event, viewport),
        onStart: () => onZoomStart(surface),
        onEnd: () => onZoomEnd(surface),
      });
      return surface;
    });

  updateCameraZoom(currentZoom, zoomExtent);
  return {
    svg,
    tooltip: container.select("div.tooltip"),
    zoom: currentZoom,
  };
}

/** Publication output uses the live SVG renderer with interaction affordances removed. */
function exportChartSvg({
  data,
  scene,
  config,
  scales,
  ids,
  padding = 20,
  documentRef = document,
}) {
  if (!scene) throw new Error("Cannot export an SVG before the chart has rendered.");
  config = figureConfig(config);
  const namespace = "http://www.w3.org/2000/svg";
  const svgNode = documentRef.createElementNS(namespace, "svg");
  // Attach invisibly for reliable native SVG export bounds.
  select(documentRef.body)
    .append(() => svgNode)
    .style("position", "fixed")
    .style("visibility", "hidden")
    .style("pointer-events", "none");
  try {
    appendLabelFilter(select(svgNode), "filter_solid");
    const plot = select(svgNode).append("g").attr("class", "clusterMapG");
    const exportIds = { ...ids, filter: "filter_solid", colourGradient: "colour-gradient" };
    renderSvg({
      plot,
      data,
      scene,
      animate: false,
      config,
      scales,
      ids: exportIds,
    });
    // Event listeners do not serialize, but hover/trim affordances would still
    // be visible as nodes in an exported publication figure.
    plot.selectAll("g.hover").remove();
    plot.selectAll('[opacity="0"], [display="none"]').remove();
    // This is a static figure, so strip interaction affordances even when an
    // element's cursor or pointer policy was set by the live renderer.
    plot.selectAll("*").each(function () {
      this.removeAttribute("cursor");
      this.removeAttribute("tabindex");
      this.removeAttribute("role");
      this.removeAttribute("aria-label");
      this.removeAttribute("pointer-events");
      this.style.removeProperty("cursor");
      this.style.removeProperty("pointer-events");
      this.classList.remove("active");
    });
    const bounds = plot.node().getBBox();
    svgNode.removeAttribute("style");
    svgNode.setAttribute(
      "viewBox",
      `${bounds.x - padding} ${bounds.y - padding} ${bounds.width + padding * 2} ${bounds.height + padding * 2}`
    );
    svgNode.setAttribute("width", bounds.width + padding * 2);
    svgNode.setAttribute("height", bounds.height + padding * 2);
    svgNode.setAttribute("xmlns", namespace);
    select(svgNode).insert("rect", ":first-child")
      .attr("x", bounds.x - padding).attr("y", bounds.y - padding)
      .attr("width", bounds.width + padding * 2).attr("height", bounds.height + padding * 2)
      .attr("fill", config.figureStyle.background);
    return new XMLSerializer().serializeToString(svgNode);
  } finally {
    svgNode.remove();
  }
}

function validatePngOptions({ scale, maxWidth, maxHeight, padding, tileSize }) {
  if (padding !== undefined && (!Number.isFinite(padding) || padding < 0)) throw new TypeError("PNG padding must be a non-negative finite number.");
  for (const [name, value] of Object.entries({ scale, maxWidth, maxHeight })) {
    if (!Number.isFinite(value) || value <= 0 || (name !== "scale" && value < 1)) throw new TypeError(`${name} must be a positive finite number${name === "scale" ? "" : " of at least 1"}.`);
  }
  if (tileSize !== undefined && (!Number.isInteger(tileSize) || tileSize < 64 || tileSize > 4096)) throw new TypeError("PNG tileSize must be an integer between 64 and 4096.");
}

function pngDimensions(width, height, { scale, maxWidth, maxHeight }) {
  const factor = Math.min(scale, maxWidth / width, maxHeight / height);
  const pixelWidth = Math.max(1, Math.floor(width * factor)), pixelHeight = Math.max(1, Math.floor(height * factor));
  if (pixelWidth > 16384 || pixelHeight > 16384 || pixelWidth * pixelHeight > 64000000) throw new RangeError("PNG dimensions exceed the supported canvas limit.");
  return { factor, pixelWidth, pixelHeight };
}

/** Rasterize an already-serialized figure SVG to a bounded PNG Blob. */
async function rasterizeChartPng(svg, { scale = 1, maxWidth = 1600, maxHeight = 1600, documentRef = document } = {}) {
  validatePngOptions({ scale, maxWidth, maxHeight });
  const win = documentRef.defaultView;
  if (!win?.DOMParser || !win?.URL?.createObjectURL) throw new Error("PNG export requires a browser with image and canvas support.");
  const root = new win.DOMParser().parseFromString(svg, "image/svg+xml").documentElement;
  const width = Number(root.getAttribute("width")), height = Number(root.getAttribute("height"));
  if (!(width > 0) || !(height > 0) || !Number.isFinite(width) || !Number.isFinite(height)) throw new Error("PNG export requires finite, positive figure dimensions.");
  const { pixelWidth, pixelHeight } = pngDimensions(width, height, { scale, maxWidth, maxHeight });
  const canvas = documentRef.createElement("canvas"); canvas.width = pixelWidth; canvas.height = pixelHeight;
  const context = canvas.getContext("2d");
  if (!context) throw new Error("Could not create a canvas for PNG export.");
  const url = win.URL.createObjectURL(new win.Blob([svg], { type: "image/svg+xml;charset=utf-8" }));
  try {
    const image = new win.Image();
    await new Promise((resolve, reject) => {
      image.onload = resolve;
      image.onerror = () => reject(new Error("Could not decode the figure SVG for PNG export."));
      image.src = url;
    });
    context.drawImage(image, 0, 0, pixelWidth, pixelHeight);
    const png = await new Promise((resolve, reject) => {
      try { canvas.toBlob((blob) => blob ? resolve(blob) : reject(new Error("Could not encode the figure as PNG.")), "image/png"); }
      catch (error) { reject(error); }
    });
    return png;
  } finally {
    win.URL.revokeObjectURL(url);
    canvas.width = canvas.height = 0;
  }
}

/** Capture the rendered chart viewport without constructing a full figure. */
async function captureChartViewportPng({ surface, overlay = null, collapseLine = null, background = "#ffffff", scale = 1, maxWidth = 1600, maxHeight = 1600 }) {
  validatePngOptions({ scale, maxWidth, maxHeight });
  const documentRef = surface?.ownerDocument;
  if (!documentRef || !surface.isConnected) throw new Error("Cannot capture a viewport before the chart has rendered.");
  const { width, height } = surface.getBoundingClientRect();
  if (!(width > 0) || !(height > 0)) throw new Error("Cannot capture a zero-size chart viewport.");
  if (surface.localName === "svg") {
    const clone = surface.cloneNode(true);
    clone.setAttribute("width", String(width)); clone.setAttribute("height", String(height));
    clone.setAttribute("xmlns", "http://www.w3.org/2000/svg");
    clone.style.removeProperty("display");
    clone.querySelectorAll("g.hover").forEach((node) => node.remove());
    const rect = documentRef.createElementNS("http://www.w3.org/2000/svg", "rect");
    rect.setAttribute("width", String(width)); rect.setAttribute("height", String(height)); rect.setAttribute("fill", background);
    clone.insertBefore(rect, clone.firstChild);
    const svg = new documentRef.defaultView.XMLSerializer().serializeToString(clone);
    return rasterizeChartPng(svg, { scale, maxWidth, maxHeight, documentRef });
  }
  const { pixelWidth, pixelHeight } = pngDimensions(width, height, { scale, maxWidth, maxHeight });
  const canvas = documentRef.createElement("canvas"); canvas.width = pixelWidth; canvas.height = pixelHeight;
  const context = canvas.getContext("2d");
  if (!context) throw new Error("Could not create a canvas for PNG capture.");
  try {
    context.fillStyle = background; context.fillRect(0, 0, pixelWidth, pixelHeight);
    for (const layer of [surface, overlay, collapseLine]) {
      if (layer?.width && layer?.height && documentRef.defaultView.getComputedStyle(layer).display !== "none") context.drawImage(layer, 0, 0, pixelWidth, pixelHeight);
    }
    return await new Promise((resolve, reject) => {
      try { canvas.toBlob((blob) => blob ? resolve(blob) : reject(new Error("Could not encode the viewport as PNG.")), "image/png"); }
      catch (error) { reject(error); }
    });
  } finally { canvas.width = canvas.height = 0; }
}


/** Render the complete committed scene in bounded Canvas tiles. */
async function renderTiledChartPng({ documentRef, scene, tree, config, scales, bounds, padding = 20, scale = 1, maxWidth = 1600, maxHeight = 1600, tileSize = 1024 }) {
  validatePngOptions({ scale, maxWidth, maxHeight, padding, tileSize });
  if (!scene || !bounds || !documentRef) throw new Error("Cannot export a PNG before the chart has rendered.");
  const minX = bounds.minX - padding, minY = bounds.minY - padding;
  const width = bounds.maxX - bounds.minX + 2 * padding, height = bounds.maxY - bounds.minY + 2 * padding;
  if (!(width > 0) || !(height > 0) || ![minX, minY, width, height].every(Number.isFinite)) throw new Error("PNG export requires finite, positive figure dimensions.");
  const { factor, pixelWidth, pixelHeight } = pngDimensions(width, height, { scale, maxWidth, maxHeight });
  const result = documentRef.createElement("canvas"), tile = documentRef.createElement("canvas");
  result.width = pixelWidth; result.height = pixelHeight;
  const context = result.getContext("2d");
  if (!context) throw new Error("Could not create a canvas for PNG export.");
  try {
    context.fillStyle = config.figureStyle.background; context.fillRect(0, 0, pixelWidth, pixelHeight);
    // Extra pixels around each tile prevent clipped antialiasing at joins.
    const bleed = 2;
    for (let y = 0; y < pixelHeight; y += tileSize) for (let x = 0; x < pixelWidth; x += tileSize) {
      const w = Math.min(tileSize, pixelWidth - x), h = Math.min(tileSize, pixelHeight - y);
      renderCanvas({ canvas: tile, scene, tree, config, scales, pixelRatio: 1,
        dimensions: { width: w + 2 * bleed, height: h + 2 * bleed },
        camera: { x: -minX * factor - x + bleed, y: -minY * factor - y + bleed, k: factor },
        suppressLocusHover: true });
      context.drawImage(tile, bleed, bleed, w, h, x, y, w, h);
    }
    return await new Promise((resolve, reject) => {
      try { result.toBlob((blob) => blob ? resolve(blob) : reject(new Error("Could not encode the figure as PNG.")), "image/png"); }
      catch (error) { reject(error); }
    });
  } finally { result.width = result.height = tile.width = tile.height = 0; }
}

function colors(specifier) {
  var n = specifier.length / 6 | 0, colors = new Array(n), i = 0;
  while (i < n) colors[i] = "#" + specifier.slice(i * 6, ++i * 6);
  return colors;
}

var ramp = scheme => rgbBasis(scheme[scheme.length - 1]);

var scheme = new Array(3).concat(
  "f0f0f0bdbdbd636363",
  "f7f7f7cccccc969696525252",
  "f7f7f7cccccc969696636363252525",
  "f7f7f7d9d9d9bdbdbd969696636363252525",
  "f7f7f7d9d9d9bdbdbd969696737373525252252525",
  "fffffff0f0f0d9d9d9bdbdbd969696737373525252252525",
  "fffffff0f0f0d9d9d9bdbdbd969696737373525252252525000000"
).map(colors);

var interpolateGreys = ramp(scheme);

cubehelixLong(cubehelix$1(-100, 0.75, 0.35), cubehelix$1(80, 1.50, 0.8));

cubehelixLong(cubehelix$1(260, 0.75, 0.35), cubehelix$1(80, 1.50, 0.8));

var c = cubehelix$1();

function interpolateRainbow(t) {
  if (t < 0 || t > 1) t -= Math.floor(t);
  var ts = Math.abs(t - 0.5);
  c.h = 360 * t - 100;
  c.s = 1.5 - 1.5 * ts;
  c.l = 0.8 - 0.9 * ts;
  return c + "";
}

function connectedComponents(links, availableGenes) {
  const parent = new Map();
  const rank = new Map();
  const genes = [];
  const add = (uid) => {
    if (parent.has(uid)) return;
    parent.set(uid, uid);
    rank.set(uid, 0);
    genes.push(uid);
  };
  const find = (uid) => {
    let root = uid;
    while (parent.get(root) !== root) root = parent.get(root);
    while (uid !== root) {
      const next = parent.get(uid);
      parent.set(uid, root);
      uid = next;
    }
    return root;
  };
  const join = (left, right) => {
    let leftRoot = find(left);
    let rightRoot = find(right);
    if (leftRoot === rightRoot) return;
    if (rank.get(leftRoot) < rank.get(rightRoot)) [leftRoot, rightRoot] = [rightRoot, leftRoot];
    parent.set(rightRoot, leftRoot);
    if (rank.get(leftRoot) === rank.get(rightRoot)) rank.set(leftRoot, rank.get(leftRoot) + 1);
  };

  const connect = (query, target) => {
    if (query === undefined || target === undefined ||
        (availableGenes && (!availableGenes.has(query) || !availableGenes.has(target)))) return;
    add(query);
    add(target);
    join(query, target);
  };
  if (typeof links?.forEachGroupConnection === "function") {
    links.forEachGroupConnection(add, join, availableGenes);
  } else for (const link of links) {
    connect(endpointGeneId(link.query), endpointGeneId(link.target));
  }

  const components = new Map();
  for (const uid of genes) {
    const root = find(uid);
    const component = components.get(root) || [];
    component.push(uid);
    components.set(root, component);
  }
  return [...components.values()];
}

function nextGeneratedUid(used) {
  let uid = 0;
  while (used.has(uid)) uid += 1;
  used.add(uid);
  return uid;
}

function generatedGroup(usedUids, genes) {
  const uid = nextGeneratedUid(usedUids);
  return { uid, label: `Group ${uid}`, genes, hidden: false, colour: null };
}

/**
 * Build connected homology groups from link endpoints.
 *
 * Existing groups keep their uid, label, colour, and visibility when they
 * overlap a new component. Groups with no linked members are retained, which
 * preserves intentionally empty or unlinked groups from older input data.
 */
function createLinkGroups(links, oldGroups = [], availableGenes = null) {
  const previous = oldGroups || [];
  const previousByGene = new Map();
  previous.forEach((group, index) => {
    for (const uid of group.genes || []) {
      const indices = previousByGene.get(uid) || [];
      indices.push(index);
      previousByGene.set(uid, indices);
    }
  });

  const components = connectedComponents(links, availableGenes);
  const linkedGenes = new Set(components.flat());
  const usedPrevious = new Set();
  const usedUids = new Set(previous.map((group) => group.uid));
  const generated = [];
  const byPreviousIndex = new Map();

  for (const genes of components) {
    const overlaps = new Map();
    for (const uid of genes) {
      for (const index of previousByGene.get(uid) || []) {
        if (!usedPrevious.has(index)) overlaps.set(index, (overlaps.get(index) || 0) + 1);
      }
    }
    let previousIndex = null;
    let largestOverlap = 0;
    for (const [index, overlap] of overlaps) {
      if (overlap > largestOverlap) {
        previousIndex = index;
        largestOverlap = overlap;
      }
    }
    const group = previousIndex === null
      ? generatedGroup(usedUids, genes)
      : { ...previous[previousIndex], genes };
    if (previousIndex === null) generated.push(group);
    else {
      usedPrevious.add(previousIndex);
      byPreviousIndex.set(previousIndex, group);
    }
  }

  const retained = previous.flatMap((group, index) => {
    const replacement = byPreviousIndex.get(index);
    if (replacement) return [replacement];
    return (group.genes || []).some((uid) => linkedGenes.has(uid)) ? [] : [{ ...group, genes: [...(group.genes || [])] }];
  });
  return [...retained, ...generated];
}

function getGroupScaleValues(groups) {
  const domain = [];
  const range = [];

  groups.forEach((group) => {
    if (group.hidden) return;
    group.genes.forEach((gene) => {
      domain.push(gene);
      range.push(group.uid);
    });
  });

  return { domain, range };
}

function linkPassesFilter(link, { groupForGene, geneForUid, locusForUid, threshold }) {
  const query = endpointGeneId(link.query), target = endpointGeneId(link.target);
  const exists = (endpoint, gene) => gene === undefined ? locusForUid?.(endpoint.locusId) : geneForUid(gene);
  return !link.hidden && Boolean(exists(link.query, query)) && Boolean(exists(link.target, target)) &&
    !(link.identity < threshold) && (query === undefined || target === undefined ||
      (groupForGene(query) !== null && groupForGene(target) !== null));
}

// Share selection and tie semantics without changing each storage strategy's
// result representation or ordering.
function acceptBest(best, query, target, identity) {
  const queryBest = best.get(query), targetBest = best.get(target);
  if (queryBest > identity || targetBest > identity) return false;
  best.set(query, Math.max(queryBest ?? -Infinity, identity));
  best.set(target, Math.max(targetBest ?? -Infinity, identity));
  return true;
}

function bestLinkSelector(geneForUid) {
  const pairs = new Map(), cachedPairs = new Map();
  return (query, target, identity) => {
    const left = geneForUid(query).clusterUid, right = geneForUid(target).clusterUid;
    let targets = cachedPairs.get(left), entry = targets?.get(right);
    if (!entry) {
      const pair = clusterPairKey(left, right);
      let best = pairs.get(pair);
      if (!best) { best = new Map(); pairs.set(pair, best); }
      entry = { pair, best };
      if (!targets) { targets = new Map(); cachedPairs.set(left, targets); }
      targets.set(right, entry);
    }
    const { pair, best } = entry;
    return acceptBest(best, query, target, identity) ? pair : null;
  };
}

function bitsetVisibility(index, bits) {
  return { byteLength: bits.byteLength, has: (uid) => {
    const position = index.order(uid);
    return position !== undefined && Boolean(bits[position >>> 3] & (1 << (position & 7)));
  } };
}

function compactLinkVisibility(store, { groupForGene, geneForUid, locusForUid, bestOnly, threshold }, chartIndex) {
  const bits = new Uint8Array(Math.ceil(store.size / 8));
  // Reuse IDs and eligibility even if the dictionary contains duplicates.
  const byId = new Map(), genes = Array.from({ length: store.geneCount }, (_, index) => {
    const uid = store.geneAt(index);
    if (!byId.has(uid)) {
      const gene = geneForUid(uid);
      byId.set(uid, { index, gene, grouped: Boolean(gene) && groupForGene(uid) !== null });
    }
    return byId.get(uid);
  });
  const queryIndex = store.hasSpans
    ? (position) => store.queryAt(position) === undefined ? undefined : store.queryIndexAt(position)
    : (position) => store.queryIndexAt(position);
  const targetIndex = store.hasSpans
    ? (position) => store.targetAt(position) === undefined ? undefined : store.targetIndexAt(position)
    : (position) => store.targetIndexAt(position);
  const passes = (position, query, target, identity) => {
    const hasQuery = query === undefined ? locusForUid?.(store.queryLocusAt(position)) : genes[query].gene;
    const hasTarget = target === undefined ? locusForUid?.(store.targetLocusAt(position)) : genes[target].gene;
    return !store.hiddenAt(position) && Boolean(hasQuery) && Boolean(hasTarget) && !(identity < threshold) &&
      (query === undefined || target === undefined || (genes[query].grouped && genes[target].grouped));
  };
  // Homogeneous cluster IDs without separators make the index's pairs
  // equivalent to the best-match pairs. Other inputs use the global ordering.
  const pairIndex = chartIndex?.linkById === store ? chartIndex.linksByClusterPair : null;
  let clusterType = null;
  const pairOrdering = bestOnly && pairIndex?.positionLists && genes.every((entry, i) => {
    const cluster = entry.gene?.clusterUid;
    if (!entry.gene) return true;
    const type = typeof cluster;
    if ((type !== "string" && type !== "number") || (type === "string" && /[|\0]/.test(cluster)) ||
        (type === "number" && !Number.isFinite(cluster)) || (clusterType && type !== clusterType)) return false;
    clusterType = type;
    return chartIndex.geneById.get(store.geneAt(i))?.clusterUid === cluster;
  });
  if (pairOrdering) {
    let finite = true;
    for (let i = 0; i < store.size; i++) {
      const query = queryIndex(i), target = targetIndex(i), identity = store.identityAt(i);
      if (!passes(i, query, target, identity)) continue;
      if (!Number.isFinite(identity)) { finite = false; break; }
      bits[i >>> 3] |= 1 << (i & 7);
    }
    if (finite) {
      let scratch = new Uint32Array(128);
      const best = new Map();
      for (const list of pairIndex.positionLists()) {
        if (scratch.length < list.length) scratch = new Uint32Array(list.length);
        let count = 0;
        for (const position of list) if (bits[position >>> 3] & (1 << (position & 7)) &&
            queryIndex(position) !== undefined && targetIndex(position) !== undefined) scratch[count++] = position;
        if (count < 2) continue;
        const passing = scratch.subarray(0, count);
        passing.sort((a, b) => store.identityAt(b) - store.identityAt(a));
        best.clear();
        for (const position of passing) {
          const query = genes[queryIndex(position)].index, target = genes[targetIndex(position)].index;
          if (!acceptBest(best, query, target, store.identityAt(position))) bits[position >>> 3] &= ~(1 << (position & 7));
        }
      }
      return bitsetVisibility(store, bits);
    }
    bits.fill(0);
  }
  const positions = bestOnly ? new Uint32Array(store.size) : null;
  // The sort comparator otherwise resolves sparse edits on every comparison.
  const scores = bestOnly ? new Float64Array(store.size) : null;
  let count = 0;
  for (let i = 0; i < store.size; i++) {
    const query = queryIndex(i), target = targetIndex(i);
    const identity = store.identityAt(i);
    if (!passes(i, query, target, identity)) continue;
    if (positions) { positions[count++] = i; scores[i] = identity; }
    else bits[i >>> 3] |= 1 << (i & 7);
  }
  if (positions) {
    // Typed-array sorting is stable, preserving the source order of ties.
    const passing = positions.subarray(0, count);
    passing.sort((a, b) => scores[b] - scores[a]);
    const select = bestLinkSelector((index) => genes[index].gene);
    for (const position of passing) {
      const query = queryIndex(position), target = targetIndex(position), identity = store.identityAt(position);
      if (query !== undefined && target !== undefined && select(genes[query].index, genes[target].index, identity) === null) continue;
      bits[position >>> 3] |= 1 << (position & 7);
    }
  }
  return bitsetVisibility(store, bits);
}

// Keep only one pair's results, even when the source implies millions of links.
function pairVisibility(pairForLink, linksForPair, options) {
  let lastFirst, lastSecond, allowed;
  return { has(uid) {
    const pair = pairForLink(uid);
    if (!pair) return false;
    if (!allowed || pair[0] !== lastFirst || pair[1] !== lastSecond) {
      allowed = new Set(filterLinks(linksForPair(pair), options).map((link) => link.uid));
      [lastFirst, lastSecond] = pair;
    }
    return allowed.has(uid);
  } };
}

// Retain one bit per source record, rather than a Set of millions of IDs.
// The captured index makes old scenes independent of later data/index updates.
function createLinkVisibility(links, options, index, chartIndex = null) {
  if (links instanceof MixedLinkStore) {
    return pairVisibility((uid) => {
      const link = links.get(uid);
      if (!link) return undefined;
      const cluster = (endpoint) => endpoint.kind === "span" ? options.locusForUid?.(endpoint.locusId)?.clusterUid
        : options.geneForUid(endpointGeneId(endpoint))?.clusterUid;
      const query = cluster(link.query), target = cluster(link.target);
      if (query === undefined || target === undefined) return undefined;
      return [clusterPairKey(query, target)];
    }, ([pair]) => (chartIndex?.linksByClusterPair.get(pair) || []).map((id) => links.get(id)).filter(Boolean), options);
  }
  if (typeof links?.linksForClusters === "function" && typeof links?.clusterRanksForLink === "function") {
    return pairVisibility((uid) => links.clusterRanksForLink(uid),
      (pair) => links.linksForClusters(...pair), options);
  }
  if (links instanceof CompactLinkStore && links === index) return compactLinkVisibility(links, options, chartIndex);
  if (links instanceof CompactLinkStore) links = links.values();
  if (!index?.order) {
    const allowed = new Set(filterLinks(links, options).map((link) => link.uid));
    return { has: (uid) => allowed.has(uid) };
  }
  const bits = new Uint8Array(Math.ceil(index.size / 8));
  const add = (link) => {
    const position = index.order(link.uid);
    if (position !== undefined) bits[position >>> 3] |= 1 << (position & 7);
  };
  if (options.bestOnly) {
    for (const link of filterLinks(links, options)) add(link);
  } else {
    for (const link of links) if (linkPassesFilter(link, options)) add(link);
  }
  return bitsetVisibility(index, bits);
}

function filterLinks(
  links,
  { groupForGene, geneForUid, locusForUid, bestOnly, threshold }
) {
  if (links instanceof CompactLinkStore) links = links.values();
  const passing = [];
  const options = { groupForGene, geneForUid, locusForUid, threshold };
  for (const link of links) {
    // Dangling endpoints remain editable but cannot be drawn.
    if (!linkPassesFilter(link, options)) continue;
    passing.push(link);
  }
  // Threshold decides visibility regardless of whether the optional
  // best-per-cluster-pair reduction is enabled. Colour scaling is deliberately
  // independent and is resolved by the shared identity scale.
  if (!bestOnly) return passing;

  const linksByClusterPair = new Map();
  const spans = [];
  const select = bestLinkSelector(geneForUid);
  // Sort link references directly. Endpoint records can be looked up again
  // after sorting, avoiding a short-lived wrapper object for every link.
  passing.sort((a, b) => b.identity - a.identity);

  for (const link of passing) {
    const query = endpointGeneId(link.query), target = endpointGeneId(link.target);
    if (query === undefined || target === undefined) { spans.push(link); continue; }
    // Equal-scoring links intentionally survive: only a strictly better link
    // that shares an endpoint supersedes this relationship.
    const clusterPair = select(query, target, link.identity);
    if (clusterPair === null) continue;
    const selected = linksByClusterPair.get(clusterPair) || [];
    selected.push(link);
    linksByClusterPair.set(clusterPair, selected);
  }

  return [...linksByClusterPair.values()].flat().concat(spans);
}

// This is deliberately one factory per chart, not a collection of tiny API
// factories: configuration, scales, indexes, and mutable scene state must not
// leak between independently mounted maps.
function createChartRuntime({ idPrefix = "", measureText = null } = {}) {
function refreshClusterOffsetScale() {
  scales.offset.range(
    scales.offset.domain().map((uid) => getClusterOffset(chartState, uid))
  );
}

function refreshLocusOffsetScale() {
  scales.locus.range(
    scales.locus.domain().map((uid) => getLocusOffset(chartState, uid))
  );
}

function synchronizeLocusLayoutState(locus, { refresh = true } = {}) {
  const { oldStart } = synchronizeLocusState(
    chartState,
    locus,
    config.plot.scaleGenes
  );
  setLocusOffset(
    chartState,
    locus.uid,
    getCommittedLocusOffset(chartState, locus.uid) +
      xDistance(scales.x, locusState(locus).start, oldStart)
  );
  if (refresh) refreshLocusOffsetScale();
}

function synchronizeLocusLayoutStates(data, locusIds = null) {
  const loci = locusIds
    ? [...locusIds].map(lookup.locusData).filter(Boolean)
    : data.clusters.flatMap((cluster) => cluster.loci);
  for (const locus of loci) synchronizeLocusLayoutState(locus, { refresh: false });
  refreshLocusOffsetScale();
}

const config = createDefaultConfig();
let geneScaleMode = config.plot.scaleGenes;
let renderedConfig = null;
function renderConfig() {
  if (!renderedConfig) renderedConfig = figureConfig(config);
  return renderedConfig;
}
let chartIndex = null;
let chartState = null;
let currentScene = null;
let allowedLinkIds = null;
let allowedLinks = null, allowedIndex = null;
let linkFilterRevision = 0, allowedFilterRevision = -1;
let allowedThreshold = null, allowedBestOnly = null;

function invalidateLinkFilter() { linkFilterRevision++; }

// Committed edit/configuration effects are interpreted by the cache owner.
// Unknown changes or a different visible row set require a complete projection.
function applyEffects(effects = {}, { sourceScene = currentScene, reuseScene = true } = {}) {
  const refilter = effects.refilterLinks !== false || !reuseScene;
  if (refilter) invalidateLinkFilter();
  if (!reuseScene) return null;
  if (sourceScene && effects.presentationOnly && !refilter) return { sourceScene, changes: {
    presentationOnly: true, ...(effects.clusterLabels ? { clusterLabels: true } : {}),
  } };
  return refilter ? null : { changes: { reuseLinkFilter: true } };
}
let textMetricsRevision = 0;

// IDs are part of the SVG surface, so they must be unique when several maps
// are mounted on the same document. Keep the logical suffix stable: it is
// useful for debugging and for data-driven selectors within a chart.
const ids = {
  root: `${idPrefix}root-svg`,
  picker: `${idPrefix}picker`,
  filter: `${idPrefix}filter_solid`,
  colourGradient: `${idPrefix}colour-gradient`,
  cluster: (d) => `${idPrefix}cluster_${d.uid}`,
  clusterInfo: (d) => `${idPrefix}cinfo_${d.uid}`,
  locus: (d) => `${idPrefix}locus_${d.uid}`,
  gene: (d) => `${idPrefix}gene_${d.uid}`,
  link: (d) => `${idPrefix}link-${d.uid}`,
};

function setChartIndex(index) {
  chartIndex = index;
}

function setChartState(state) {
  chartState = state;
  geneScaleMode = config.plot.scaleGenes;
}

function locusState(locus) {
  return getLocusState(chartState, locus);
}

function displayGene(gene) {
  return { ...gene, ...getGeneState(chartState, gene) };
}

const lookup = {
  geneData: (uid) => chartIndex?.geneById.get(uid),
  locusData: (uid) => chartIndex?.locusById.get(uid),
  clusterData: (uid) => chartIndex?.clusterById.get(uid),
};

function validateConfiguration(options, tree = null) {
  const candidate = mergeConfig(config, options);
  validateTreePresentation(tree, candidate.tree);
  return candidate;
}

// Project preparation validates a complete candidate before installation.
function installConfiguration(candidate) {
  Object.assign(config, candidate);
  renderedConfig = null;
}
function configure(options, tree = null) {
  installConfiguration(validateConfiguration(options, tree));
}

const scales = {
  x: linear().domain([1, 1001]).range([0, config.plot.scaleFactor]),
  y: ordinal(),
  group: ordinal().unknown(null),
  colour: ordinal().unknown("#bbb"),
  name: ordinal().unknown("None"),
  score: sequential$1(interpolateGreys).domain([0, 1]),
  offset: ordinal(),
  locus: ordinal(),
};

function updateIdentityScale(data) {
  const { domain, minColour, maxColour } = config.colourBar;
  // Retain the established Greys ramp for the default endpoints.
  const defaultColours = color(minColour).formatHex() === "#ffffff" && color(maxColour).formatHex() === "#000000";
  scales.score.interpolator(defaultColours ? interpolateGreys : interpolateRgb(minColour, maxColour));
  let dataMin = Infinity, dataMax = -Infinity;
  if (domain.minMode === "data" || domain.maxMode === "data") {
    if (data.links instanceof FactorisedMatches || data.links instanceof MixedLinkStore) {
      const genes = new Set(data.clusters.flatMap((cluster) => cluster.loci.flatMap((locus) => locus.genes.map((gene) => gene.uid))));
      const loci = new Set(data.clusters.flatMap((cluster) => cluster.loci.map((locus) => locus.uid)));
      const extent = data.links.identityExtent(genes, loci);
      if (extent) [dataMin, dataMax] = extent;
    } else for (const link of data.links instanceof CompactLinkStore ? data.links.values() : data.links) {
      const identity = Number(link.identity);
      if (!Number.isFinite(identity)) continue;
      dataMin = Math.min(dataMin, identity);
      dataMax = Math.max(dataMax, identity);
    }
  }
  if (dataMin === Infinity) { dataMin = 0; dataMax = 1; }
  let min = domain.minMode === "data" ? Math.max(0, Math.min(1, dataMin)) : domain.min;
  let max = domain.maxMode === "data" ? Math.max(0, Math.min(1, dataMax)) : domain.max;
  if (min === max) {
    min = Math.max(0, min - 0.005);
    max = Math.min(1, max + 0.005);
  }
  if (min > max) [min, max] = [max, min];
  scales.score.domain([min, max]).clamp(true);
}

// Every scene variant must project the same biological state with the same
// scales and visual policy. Keep that dependency bundle in one place so a
// configuration addition cannot silently affect full builds but not retained
// flip/anchor patches (or vice versa).
function locusText(cluster) {
  if (config.cluster.hideLocusLabels) return "";
  return formatLocusText(cluster.loci, chartState, config.cluster.hideLocusCoordinates);
}

function measureClusterLabel(cluster, text) {
  return clusterLabelWidth(clusterDisplayName(cluster), text, config, measureText);
}

function locusTextForCluster(uid) {
  const cluster = lookup.clusterData(uid);
  return cluster ? locusText(cluster) : "";
}

function sceneProjectionOptions({ clusterOrder = null, tree = null } = {}) {
  const config = renderConfig();
  const allowed = allowedLinkIds;
  return {
    linkIndexes: chartIndex,
    scaleX: scales.x,
    scaleGenes: config.plot.scaleGenes,
    locusOffset: scales.locus,
    getLocusState: locusState,
    getGeneState: (gene) => getGeneState(chartState, gene),
    clusterOrder,
    clusterSpacing: config.cluster.spacing,
    shape: config.gene.shape,
    domainSettings: config.gene.domains,
    featureSize: config.feature.size,
    label: config.gene.label,
    link: {
      threshold: config.link.threshold,
      labelPosition: config.link.label.position,
      rowInset: linkRowInset(config),
    },
    linkVisible: (link) => !allowed || allowed.has(link.uid),
    clusterLabel: locusText,
    alignLabels: config.cluster.alignLabels,
    labelAlignment: config.cluster.labelAlignment,
    clusterLabelWidth: measureClusterLabel,
    trimIndicatorStyle: config.locus.trimIndicators,
    fontFamily: config.plot.fontFamily,
    measureText,
    textMetricsRevision,
    annotationsEnabled: config.annotations.enabled,
    rowCountBar: config.annotations.rowCountBar,
    tree,
    theme: config.figureStyle,
  };
}

function sceneChromeOptions(data, sourceData = data) {
  const config = renderConfig();
  const textStyle = { textColour: config.figureStyle.foreground, fontFamily: config.plot.fontFamily };
  return {
    legend: {
      ...config.legend, ...textStyle,
      subtitleColour: config.figureStyle.muted,
      placement: config.legend.position,
      groups: data.groups,
      showDomains: config.gene.domains.show,
      domainSettings: config.gene.domains,
      domainColours: domainColourMap(sourceData),
      groupForGene: scales.group,
      colourForGroup: scales.colour,
    },
    scaleBar: {
      ...config.scaleBar, ...textStyle,
      show: config.plot.scaleGenes && config.scaleBar.show,
      x: 0,
      coordinateFor: scales.x,
      strokeWidth: config.scaleBar.stroke,
    },
    colourBar: {
      ...config.colourBar, ...textStyle,
      x: config.plot.scaleGenes ? scales.x(config.scaleBar.basePair) + 20 : 0,
      scoreColour: scales.score,
      domain: scales.score.domain(),
    },
    link: {
      show: config.link.show,
      groupColour: config.link.groupColour,
    },
  };
}

let displayOrder = null;
function clusterOrderForData(data) {
  const ids = new Set(data.clusters.map((cluster) => cluster.uid));
  const order = displayOrder || getClusterOrder(chartState);
  const ordered = new Set(order);
  return [...order.filter((uid) => ids.has(uid)), ...data.clusters.map((cluster) => cluster.uid).filter((uid) => !ordered.has(uid))];
}

function updateScene(data, { sourceScene = null, changes = {}, synchronize = true, sourceData = data } = {}) {
  const modeChanged = geneScaleMode !== config.plot.scaleGenes;
  if (modeChanged) {
    sourceScene = null;
    if (config.plot.scaleGenes) for (const cluster of sourceData.clusters) for (const locus of cluster.loci) {
      restoreScaledLocusGenes(chartState, locus);
    }
  }
  if (sourceScene && changes.presentationOnly) {
    currentScene = patchPresentationScene(sourceScene, data.annotationPanels, sceneProjectionOptions({ tree: data.tree }),
      { refreshClusterLabels: Boolean(changes.clusterLabels) });
    return currentScene;
  }
  updateScales(data, { geometryOnly: Boolean(sourceScene) });
  if (synchronize || modeChanged) synchronizeLocusLayoutStates(modeChanged ? sourceData : data, sourceScene ? changes.loci || [] : null);
  geneScaleMode = config.plot.scaleGenes;
  if (!sourceScene) {
    updateGroups(data.groups);
    if (!changes.reuseLinkFilter || !allowedLinkIds || allowedLinks !== data.links || allowedIndex !== chartIndex ||
        allowedFilterRevision !== linkFilterRevision || allowedThreshold !== config.link.threshold ||
        allowedBestOnly !== config.link.bestOnly) {
      allowedLinkIds = createLinkVisibility(data.links, {
        groupForGene: scales.group,
        geneForUid: lookup.geneData,
        locusForUid: lookup.locusData,
        bestOnly: config.link.bestOnly,
        threshold: config.link.threshold,
      }, chartIndex?.linkById, chartIndex);
      allowedLinks = data.links;
      allowedIndex = chartIndex;
      allowedFilterRevision = linkFilterRevision;
      allowedThreshold = config.link.threshold;
      allowedBestOnly = config.link.bestOnly;
    }
  }
  const options = {
    ...sceneProjectionOptions({ tree: data.tree, clusterOrder: clusterOrderForData(data) }),
    scaleY: scales.y,
    clusterPosition: (uid) => getClusterPosition(chartState, uid, scales.y(uid)),
    clusterOffset: scales.offset,
    chrome: sceneChromeOptions(data, sourceData),
  };
  if (!sourceScene) {
    currentScene = buildScene(data, options);
  } else {
    const loci = new Set(changes.loci || []);
    const clusters = new Set(changes.clusters || []);
    // Packing and state changes can affect neighbours beyond the explicit edit.
    for (const [uid, cluster] of sourceScene.clusters) {
      if (cluster.x !== scales.offset(uid) || cluster.y !== options.clusterPosition(uid)) clusters.add(uid);
    }
    for (const [uid, locus] of sourceScene.loci) {
      const state = locusState(locus.source);
      if (locus.localX !== scales.locus(uid) ||
          state.start !== locus.state.start || state.end !== locus.state.end ||
          state.flipped !== locus.state.flipped) loci.add(uid);
    }
    currentScene = patchScene(sourceScene, { loci, clusters }, options);
  }
  return currentScene;
}

function getScene() {
  return currentScene;
}

function anchorGene(anchor, { flipMismatchedLoci = false, position = "centre" } = {}) {
  if (!["left", "centre", "right"].includes(position)) throw new Error("Anchor position must be left, centre or right.");
  const genes = scales.group
    .domain()
    .filter((uid) => scales.group(uid) === scales.group(anchor.uid))
    .map(lookup.geneData);

  const flippedLoci = new Set();
  let synchronizedLoci = false;
  const coordinateForGene = (gene, fraction) => {
    const display = displayGene(gene);
    return scales.x(display.start + (display.end - display.start) * fraction) +
      getLocusOffset(chartState, gene.locusUid) + scales.offset(gene.clusterUid);
  };
  const changes = anchorGeneGroup(chartState, {
    anchor,
    genes,
    locusForGene: (gene) => lookup.locusData(gene.locusUid),
    coordinateForGene: (gene) => coordinateForGene(gene, { left: 0, centre: 0.5, right: 1 }[position]),
    matchCoordinateForGene: (gene) => coordinateForGene(gene, 0.5),
    flipMismatchedLoci,
    onLocusFlipped: (locus) => {
      synchronizeLocusLayoutState(locus, { refresh: false });
      synchronizedLoci = true;
      if (flippedLoci.has(locus.uid)) flippedLoci.delete(locus.uid);
      else flippedLoci.add(locus.uid);
    },
  });

  if (synchronizedLoci) refreshLocusOffsetScale();
  refreshClusterOffsetScale();
  return { changes, flippedLoci };
}

function updateGroups(groups) {
  const { domain, range } = getGroupScaleValues(groups);
  const uids = groups.map((group) => group.uid);
  scales.group.domain(domain).range(range);
  scales.name.domain(uids).range(groups.map((group) => group.label));
  const colours = quantize(interpolateRainbow, groups.length + 1);
  groups.forEach((group, index) => {
    if (group.colour) colours[index] = group.colour;
    else group.colour = colours[index];
  });
  scales.colour.domain(uids).range(colours);
}

function rescaleRanges(oldX) {
  for (const [uid, offset] of chartState.clusterOffsets) {
    setClusterOffset(chartState, uid, scales.x(oldX.invert(offset)));
  }
  for (const [uid, offset] of chartState.locusOffsets) {
    setLocusOffset(chartState, uid, scales.x(oldX.invert(offset)));
  }
  refreshClusterOffsetScale();
  refreshLocusOffsetScale();
}

function updateScales(data, { geometryOnly = false } = {}) {
  const oldX = scales.x.copy();
  scales.x.range([0, config.plot.scaleFactor]);
  // Reproject dependent ranges only when the x-scale range actually changes.
  // Repeating invert()/scale() on every redraw accumulates small
  // floating-point errors, causing static link paths to drift after flips.
  if (oldX.range().some((value, index) => value !== scales.x.range()[index])) {
    rescaleRanges(oldX);
  }

  scales.y.domain(clusterOrderForData(data));
  const body = config.gene.shape.tipHeight * 2 + config.gene.shape.bodyHeight;
  scales.y.range(data.clusters.map((cluster, index) => index * (config.cluster.spacing + body)));

  if (!geometryOnly) updateIdentityScale(data);

  scales.offset.domain(data.clusters.map((cluster) => cluster.uid));
  refreshClusterOffsetScale();
  const { domain, range } = getLocusScaleValues(data.clusters, {
    scaleX: scales.x,
    locusOffset: () => 0,
    locusState,
    spacing: config.locus.spacing,
  });
  // A producer such as clinker may supply an initial alignment as a locus
  // offset in sequence-coordinate units. Convert it through the active x
  // scale here, rather than making callers depend on plot.scaleFactor. An
  // existing chart/project state still wins, so data refreshes never undo a
  // user drag or restored project layout.
  const suppliedOffsets = new Map(
    data.clusters.flatMap((cluster) => cluster.loci)
      .filter((locus) => Number.isFinite(locus.offset))
      .map((locus) => [locus.uid, xDistance(scales.x, 0, locus.offset)])
  );
  initializeLocusOffsets(chartState, domain.map((uid, index) => [
    uid,
    suppliedOffsets.get(uid) ?? range[index],
  ]));
  scales.locus.domain(domain);
  refreshLocusOffsetScale();
}

function reset() {
  chartIndex = chartState = currentScene = allowedLinkIds = renderedConfig = null;
  allowedLinks = allowedIndex = null;
  invalidateLinkFilter();
  allowedFilterRevision = -1;
  geneScaleMode = config.plot.scaleGenes;
  for (const scale of [scales.y, scales.group, scales.colour, scales.name, scales.offset, scales.locus]) {
    scale.domain([]).range([]);
  }
  scales.x.domain([1, 1001]).range([0, config.plot.scaleFactor]);
  scales.score.domain([0, 1]);
}

return {
  reset,
  setDisplayOrder(order) { displayOrder = order; },
  invalidateTextMetrics() { textMetricsRevision++; },
  applyEffects,
  config,
  get renderConfig() { return renderConfig(); },
  configure,
  validateConfiguration,
  installConfiguration,
  lookup,
  ids,
  locusTextForCluster,
  measureClusterLabel,
  setChartIndex,
  setChartState,
  // Project offsets are already expressed in the restored configuration scale.
  adoptConfiguredScale() { scales.x.range([0, config.plot.scaleFactor]); },
  scales,
  updateScales,
  getScene,
  updateScene,
  anchorGene,
};
}

const annotationLayers = ["annotations", "annotationLabels", "chrome"];
const biologyLayers = CANVAS_LAYERS.filter((layer) => !annotationLayers.includes(layer));
const highlightKeys = ["highlightGeneIds", "highlightLinkIds", "highlightLocusIds", "highlightClusterIds"];
const noHighlights = Object.fromEntries(highlightKeys.map((key) => [key, null]));

function recordBounds(scene, records) {
  let result = null;
  for (const [type, ids] of Object.entries(records)) for (const uid of ids) {
    result = includeBounds(result, scene[type].get(uid)?.bounds);
  }
  return result;
}

function screenFrame(bounds, dimensions, camera, padding = 12) {
  if (!bounds) return { x: 0, y: 0, width: 1, height: 1 };
  const x = Math.max(0, camera.x + bounds.minX * camera.k - padding);
  const y = Math.max(0, camera.y + bounds.minY * camera.k - padding);
  const right = Math.min(dimensions.width, camera.x + bounds.maxX * camera.k + padding);
  const bottom = Math.min(dimensions.height, camera.y + bounds.maxY * camera.k + padding);
  return { x, y, width: Math.max(1, right - x), height: Math.max(1, bottom - y) };
}

function flipRecords(scene, locusUid) {
  const locus = scene.loci.get(locusUid);
  if (!locus) return null;
  const loci = new Set([locusUid]), ownGenes = new Set(locus.genes.map((gene) => gene.source.uid));
  const genes = new Set(ownGenes), links = new Set();
  const includeLink = (link) => {
    links.add(link.uid);
    for (const endpoint of [link.query, link.target]) {
      const uid = endpointGeneId(endpoint);
      if (uid !== undefined) genes.add(uid);
    }
  };
  for (const uid of ownGenes) for (const link of scene.linksByGene.get(uid) || []) includeLink(link);
  for (const link of scene.linksByLocus?.get(locusUid) || []) includeLink(link);
  return { locus: { loci, genes: ownGenes }, dynamic: { loci, genes, links },
    stationaryGenes: new Set([...genes].filter((uid) => !ownGenes.has(uid))) };
}

/** Own Canvas resources and bitmap playback; the chart supplies scenes. */
function createCanvasBackend({ render = renderCanvas,
  requestFrame = globalThis.requestAnimationFrame, cancelFrame = globalThis.cancelAnimationFrame,
  defer = afterPaint, animate: animate$1 = animate } = {}) {
  let latest = null, cached = null, biology = null, warmFrame = null, playback = null;
  const dimensions = (request) => request.dimensions || request.canvas.getBoundingClientRect();
  const canRetainBiology = (request) => request.scene.annotationPanels?.length &&
    !request.preview && !request.previousScene && !request.previousTree &&
    (request.treeProgress ?? 1) === 1;
  const biologyMatches = (request) => {
    if (!biology || !canRetainBiology(request)) return false;
    const previous = biology.request, size = dimensions(request);
    return (previous.scene === request.scene || request.scene.changes?.presentationOnly) &&
      previous.canvas === request.canvas && previous.config === request.config &&
      previous.scales === request.scales && previous.tree === request.tree &&
      biology.treePresentation === request.tree?.presentation &&
      previous.pixelRatio === request.pixelRatio &&
      previous.hoverLocusUid === request.hoverLocusUid &&
      previous.suppressLocusHover === request.suppressLocusHover &&
      biology.highlights.every((ids, index) =>
        ids.size === (request[highlightKeys[index]]?.size || 0) &&
        [...ids].every((uid) => request[highlightKeys[index]].has(uid))) &&
      biology.bitmap.width === request.canvas.width && biology.bitmap.height === request.canvas.height &&
      biology.width === size.width && biology.height === size.height &&
      previous.camera.x === request.camera.x && previous.camera.y === request.camera.y &&
      previous.camera.k === request.camera.k &&
      ["genes", "links", "loci", "clusters"].every((key) => previous.scene[key] === request.scene[key]);
  };
  const paintAnnotations = (request, retain) => {
    const size = dimensions(request), canvas = request.canvas;
    if (retain) {
      render({ ...request, dimensions: size, layers: biologyLayers });
      const bitmap = canvas.ownerDocument.createElement("canvas");
      bitmap.width = canvas.width; bitmap.height = canvas.height;
      bitmap.getContext("2d").drawImage(canvas, 0, 0);
      biology = { request: { ...request, camera: { ...request.camera } },
        treePresentation: request.tree?.presentation,
        highlights: highlightKeys.map((key) => new Set(request[key])),
        width: size.width, height: size.height, bitmap };
    } else {
      const context = canvas.getContext("2d");
      context.save(); context.setTransform(1, 0, 0, 1, 0, 0);
      context.clearRect(0, 0, canvas.width, canvas.height);
      context.drawImage(biology.bitmap, 0, 0); context.restore();
    }
    return render({ ...request, ...noHighlights, hoverLocusUid: null, suppressLocusHover: true,
      dimensions: size, layers: annotationLayers, clear: false });
  };
  const matches = (request, scene, locusUid) => {
    if (!cached || cached.scene !== scene || cached.locusUid !== locusUid || cached.canvas !== request.canvas ||
        cached.config !== request.config || cached.tree !== request.tree || cached.pixelRatio !== request.pixelRatio) return false;
    const size = dimensions(request), camera = request.camera;
    return size.width === cached.width && size.height === cached.height &&
      camera.x === cached.camera.x && camera.y === cached.camera.y && camera.k === cached.camera.k;
  };
  const cancelWarm = () => {
    if (warmFrame !== null) cancelFrame(warmFrame);
    warmFrame = null;
  };
  const clearFlipCache = () => { cancelWarm(); cached = null; };
  const clearFlip = () => {
    playback?.cancel?.();
    playback = null;
    clearFlipCache();
  };
  const prepareFlip = (locusUid, scene = latest?.scene) => {
    cancelWarm();
    if (!latest?.canvas || !scene || matches(latest, scene, locusUid)) return;
    const records = flipRecords(scene, locusUid);
    if (!records) return;
    const { canvas, camera, config, scales, tree, pixelRatio } = latest;
    const size = dimensions(latest), document = canvas.ownerDocument;
    const baseCanvas = document.createElement("canvas"), locusCanvas = document.createElement("canvas");
    const options = { scene, camera, config, scales, tree, pixelRatio, dimensions: size, suppressLocusHover: true };
    render({ ...options, canvas: baseCanvas, omit: records.dynamic, layers: ["links", "linkLabels"] });
    render({ ...options, canvas: baseCanvas, omit: { loci: records.dynamic.loci, genes: records.dynamic.genes },
      layers: CANVAS_LAYERS.filter((layer) => layer !== "links" && layer !== "linkLabels"), clear: false });
    const locusFrame = screenFrame(recordBounds(scene, records.locus), size, camera);
    render({ ...options, canvas: locusCanvas, camera: { ...camera, x: camera.x - locusFrame.x, y: camera.y - locusFrame.y },
      dimensions: locusFrame, include: records.locus, layers: ["tracks", "trimIndicators", "genes", "domains"] });
    cached = { scene, locusUid, canvas, camera: { ...camera }, config, tree, pixelRatio,
      width: size.width, height: size.height, baseCanvas, locusCanvas, locusFrame, records,
      dirtyFrame: screenFrame(recordBounds(scene, records.dynamic), size, camera) };
  };
  const paintFlip = (request) => {
    const { canvas, camera, config, preview, pixelRatio } = request;
    const { baseCanvas, locusCanvas, locusFrame, dirtyFrame, records } = cached;
    const context = canvas.getContext("2d");
    const left = Math.max(0, Math.floor(dirtyFrame.x * pixelRatio));
    const top = Math.max(0, Math.floor(dirtyFrame.y * pixelRatio));
    const width = Math.max(1, Math.min(baseCanvas.width, Math.ceil((dirtyFrame.x + dirtyFrame.width) * pixelRatio)) - left);
    const height = Math.max(1, Math.min(baseCanvas.height, Math.ceil((dirtyFrame.y + dirtyFrame.height) * pixelRatio)) - top);
    context.setTransform(pixelRatio, 0, 0, pixelRatio, 0, 0);
    context.clearRect(left / pixelRatio, top / pixelRatio, width / pixelRatio, height / pixelRatio);
    context.drawImage(baseCanvas, left, top, width, height, left / pixelRatio, top / pixelRatio, width / pixelRatio, height / pixelRatio);
    const options = { canvas, scene: cached.scene, camera, config, preview, pixelRatio,
      scales: request.scales, suppressLocusHover: true, clear: false };
    // Ribbons stay filled during a flip and beneath both endpoint genes.
    render({ ...options, config: { ...config, link: { ...config.link, asLine: false } },
      include: { links: records.dynamic.links }, layers: ["links"] });
    const axis = preview.axes?.get(preview.locusUid);
    if (axis !== undefined) {
      const screenAxis = camera.x + axis * camera.k;
      context.save(); context.beginPath();
      context.rect(dirtyFrame.x, dirtyFrame.y, dirtyFrame.width, dirtyFrame.height); context.clip();
      context.translate(screenAxis, 0); context.scale(1 - 2 * preview.progress, 1); context.translate(-screenAxis, 0);
      context.drawImage(locusCanvas, 0, 0, locusCanvas.width, locusCanvas.height,
        locusFrame.x, locusFrame.y, locusFrame.width, locusFrame.height);
      context.restore();
    }
    if (records.stationaryGenes.size) render({ ...options, preview: null,
      include: { genes: records.stationaryGenes }, layers: ["genes", "domains", "geneLabels"] });
    // Feature glyphs are drawn live, so labels stay legible instead of being
    // mirrored as part of the cached locus bitmap during the flip.
    render({ ...options, include: { loci: records.locus.loci }, layers: ["features", "trimIndicators", "clusterLabels"] });
    return dirtyFrame;
  };

  return {
    prepareFlip,
    clearFlip,
    animateFlip(locusUid, scene, { duration, onPrepare, onUpdate, onComplete }) {
      playback?.cancel?.();
      const flip = { cancel: null };
      playback = flip;
      const cancel = () => { if (playback === flip) clearFlip(); };
      const finish = () => {
        if (playback !== flip) return;
        playback = null;
        clearFlipCache();
        onComplete();
      };
      const initialProgress = 0.12;
      onUpdate(initialProgress, false);
      if (playback !== flip) return cancel;
      flip.cancel = defer(() => {
        if (playback !== flip) return;
        flip.cancel = null;
        onPrepare();
        if (playback !== flip) return;
        prepareFlip(locusUid, scene);
        onUpdate(initialProgress, true);
        if (playback !== flip) return;
        if (!duration) { finish(); return; }
        flip.cancel = animate$1(duration, (progress) => {
          if (playback === flip) onUpdate(initialProgress + (1 - initialProgress) * progress, true);
        }, finish);
      });
      return cancel;
    },
    warmLocus(locusUid) {
      if (!locusUid || !latest || latest.preview?.type === "locus-flip") return;
      cancelWarm();
      warmFrame = requestFrame(() => { warmFrame = null; prepareFlip(locusUid); });
    },
    paint(request) {
      if (!request.canvas || !request.scene) return null;
      // Capture new stable scenes while painting them, without copying navigation frames.
      const newScene = latest?.scene !== request.scene;
      latest = { ...request };
      if (!biologyMatches(request)) biology = null;
      if (cached && !matches(latest, request.scene, cached.locusUid)) clearFlipCache();
      if (cached && request.preview?.type === "locus-flip" && cached.locusUid === request.preview.locusUid) return paintFlip(latest);
      if (biology || newScene && canRetainBiology(request)) return paintAnnotations(latest, !biology);
      return render(latest);
    },
    destroy() { clearFlip(); biology = null; latest = null; },
  };
}

const shader = /* wgsl */ `
struct Camera {
  // camera x/y, zoom, shared annotation x offset.
  transform: vec4f,
  viewport: vec2f,
  // vec4 alignment leaves two padding floats after viewport.
  // asLine, straight, stroke width, reserved.
  linkStyle: vec4f,
}
@group(0) @binding(0) var<uniform> camera: Camera;
struct ClusterOffsets {
  values: array<vec2f>,
}
@group(0) @binding(1) var<storage, read> clusterOffsets: ClusterOffsets;
struct LinkRecord {
  query: vec4f,
  mate: vec4f,
  fill: vec4f,
  stroke: vec4f,
}
struct LinkRecords {
  values: array<LinkRecord>,
}
struct LinkIndices {
  values: array<u32>,
}
@group(0) @binding(2) var<storage, read> linkRecords: LinkRecords;
@group(0) @binding(3) var<storage, read> linkIndices: LinkIndices;
struct LocusTransforms {
  // x translation, reserved, x scale, flip axis (in retained coordinates).
  values: array<vec4f>,
}
@group(0) @binding(4) var<storage, read> locusTransforms: LocusTransforms;

fn transformPoint(point: vec2f, slot: u32) -> vec2f {
  let transform = locusTransforms.values[slot];
  return vec2f(
    transform.w + (point.x - transform.w) * transform.z + transform.x,
    point.y,
  ) + clusterOffsets.values[slot];
}

fn transformEndpoint(endpoint: vec4f) -> vec4f {
  let slot = u32(endpoint.w);
  let first = transformPoint(vec2f(endpoint.x, endpoint.z), slot);
  let second = transformPoint(vec2f(endpoint.y, endpoint.z), slot);
  return vec4f(first.x, second.x, first.y, endpoint.w);
}

struct VertexInput {
  @location(0) position: vec2f,
  @location(1) colour: vec4f,
  @location(2) transformSlot: f32,
}
struct VertexOutput {
  @builtin(position) position: vec4f,
  @location(0) colour: vec4f,
}

struct RectangleInput {
  @location(0) rect: vec4f,
  @location(1) colour: vec4f,
  @location(2) rowSlot: f32,
}

@vertex fn rectangleVertex(input: RectangleInput, @builtin(vertex_index) vertexIndex: u32) -> VertexOutput {
  var corners = array<vec2f, 6>(
    vec2f(0.0, 0.0), vec2f(1.0, 0.0), vec2f(0.0, 1.0),
    vec2f(0.0, 1.0), vec2f(1.0, 0.0), vec2f(1.0, 1.0),
  );
  // Annotation columns stay aligned when a cluster moves horizontally; only
  // its row translation is inherited. Locus flips never reflect heatmaps.
  let offset = vec2f(camera.transform.w, clusterOffsets.values[u32(input.rowSlot)].y);
  let world = input.rect.xy + corners[vertexIndex] * input.rect.zw + offset;
  let screen = world * camera.transform.z + camera.transform.xy;
  var output: VertexOutput;
  output.position = vec4f(screen.x / camera.viewport.x * 2.0 - 1.0,
    1.0 - screen.y / camera.viewport.y * 2.0, 0.0, 1.0);
  output.colour = input.colour;
  return output;
}

struct StrokeInput {
  @location(0) first: vec2f,
  @location(1) second: vec2f,
  @location(2) colour: vec4f,
  @location(3) transformSlot: f32,
  @location(4) width: f32,
}

@vertex fn vertexMain(input: VertexInput) -> VertexOutput {
  let screen = transformPoint(input.position, u32(input.transformSlot))
    * camera.transform.z + camera.transform.xy;
  var output: VertexOutput;
  output.position = vec4f(
    screen.x / camera.viewport.x * 2.0 - 1.0,
    1.0 - screen.y / camera.viewport.y * 2.0,
    0.0,
    1.0
  );
  output.colour = input.colour;
  return output;
}

// WebGPU line-list primitives are always one *physical* pixel wide. Draw
// gene outlines as quads instead so their configured stroke width matches
// Canvas and SVG at every device-pixel ratio and camera scale.
fn projectStroke(
  worldFirst: vec2f,
  worldSecond: vec2f,
  width: f32,
  corner: u32,
  colour: vec4f,
) -> VertexOutput {
  let first = worldFirst * camera.transform.z + camera.transform.xy;
  let second = worldSecond * camera.transform.z + camera.transform.xy;
  let delta = second - first;
  let segmentLength = max(length(delta), 0.0001);
  let direction = delta / segmentLength;
  let normal = vec2f(-direction.y, direction.x);
  let halfWidth = width * camera.transform.z / 2.0;
  let useSecond = corner == 1u || corner == 2u || corner == 4u;
  let positiveSide = corner == 2u || corner == 4u || corner == 5u;
  // Extending each endpoint by half a stroke joins adjacent edge quads at
  // polygon corners without a CPU-side miter calculation.
  let point = select(first - direction * halfWidth, second + direction * halfWidth, useSecond);
  let screen = point + normal * select(-halfWidth, halfWidth, positiveSide);
  var output: VertexOutput;
  output.position = vec4f(
    screen.x / camera.viewport.x * 2.0 - 1.0,
    1.0 - screen.y / camera.viewport.y * 2.0,
    0.0,
    1.0
  );
  output.colour = colour;
  return output;
}

@vertex fn strokeVertex(
  input: StrokeInput,
  @builtin(vertex_index) vertexIndex: u32,
) -> VertexOutput {
  return projectStroke(
    transformPoint(input.first, u32(input.transformSlot)),
    transformPoint(input.second, u32(input.transformSlot)),
    input.width,
    vertexIndex % 6u,
    input.colour,
  );
}

@fragment fn fragmentMain(input: VertexOutput) -> @location(0) vec4f {
  return input.colour;
}

fn cubic(start: f32, controlA: f32, controlB: f32, end: f32, amount: f32) -> f32 {
  let inverse = 1.0 - amount;
  return inverse * inverse * inverse * start +
    3.0 * inverse * inverse * amount * controlA +
    3.0 * inverse * amount * amount * controlB +
    amount * amount * amount * end;
}

fn ribbonPoint(link: LinkRecord, edge: u32, amount: f32) -> vec2f {
  let query = transformEndpoint(link.query);
  let mate = transformEndpoint(link.mate);
  let queryIsTop = query.z <= mate.z;
  let top = select(mate, query, queryIsTop);
  let bottom = select(query, mate, queryIsTop);
  let inset = min(camera.linkStyle.w, abs(bottom.z - top.z) / 2.0);
  let topY = top.z + inset;
  let bottomY = bottom.z - inset;
  let topX = select(top.x, top.y, edge == 0u);
  let bottomX = select(bottom.x, bottom.y, edge == 0u);
  let middle = topY + abs(bottomY - topY) / 2.0;
  if (camera.linkStyle.y > 0.5) {
    return vec2f(
      mix(topX, bottomX, amount),
      mix(topY, bottomY, amount)
    );
  }
  return vec2f(
    cubic(topX, topX, bottomX, bottomX, amount),
    cubic(topY, middle, middle, bottomY, amount)
  );
}

fn linkCentrePoint(link: LinkRecord, amount: f32) -> vec2f {
  let query = transformEndpoint(link.query);
  let mate = transformEndpoint(link.mate);
  let queryX = (query.x + query.y) / 2.0;
  let mateX = (mate.x + mate.y) / 2.0;
  let inset = min(camera.linkStyle.w, abs(query.z - mate.z) / 2.0);
  let direction = select(-1.0, 1.0, query.z <= mate.z);
  let queryY = query.z + direction * inset;
  let mateY = mate.z - direction * inset;
  if (camera.linkStyle.y > 0.5) {
    return vec2f(mix(queryX, mateX, amount), mix(queryY, mateY, amount));
  }
  let middle = (queryY + mateY) / 2.0;
  return vec2f(
    cubic(queryX, queryX, mateX, mateX, amount),
    cubic(queryY, middle, middle, mateY, amount)
  );
}

fn projectWorld(point: vec2f, colour: vec4f) -> VertexOutput {
  let screen = point * camera.transform.z + camera.transform.xy;
  var output: VertexOutput;
  output.position = vec4f(
    screen.x / camera.viewport.x * 2.0 - 1.0,
    1.0 - screen.y / camera.viewport.y * 2.0,
    0.0,
    1.0
  );
  output.colour = colour;
  return output;
}

@vertex fn linkFillVertex(
  @builtin(vertex_index) vertexIndex: u32,
  @builtin(instance_index) instanceIndex: u32
) -> VertexOutput {
  let link = linkRecords.values[linkIndices.values[instanceIndex]];
  if (camera.linkStyle.x > 0.5) {
    return projectWorld(linkCentrePoint(link, 0.0), vec4f(link.fill.rgb, 0.0));
  }
  let segment = vertexIndex / 6u;
  let corner = vertexIndex % 6u;
  let start = f32(segment) / 10.0;
  let end = select(f32(segment + 1u) / 10.0, 1.0, camera.linkStyle.y > 0.5);
  var edge = 0u;
  var amount = start;
  if (corner == 1u || corner == 3u) {
    amount = end;
  } else if (corner == 4u) {
    edge = 1u;
    amount = end;
  } else if (corner == 2u || corner == 5u) {
    edge = 1u;
  }
  return projectWorld(ribbonPoint(link, edge, amount), link.fill);
}

@vertex fn linkEdgeVertex(
  @builtin(vertex_index) vertexIndex: u32,
  @builtin(instance_index) instanceIndex: u32
) -> VertexOutput {
  let link = linkRecords.values[linkIndices.values[instanceIndex]];
  var segment = vertexIndex / 6u;
  let corner = vertexIndex % 6u;
  if (camera.linkStyle.y > 0.5 && camera.linkStyle.x <= 0.5) {
    if (segment == 1u) { segment = 10u; }
    else if (segment == 2u) { segment = 20u; }
    else if (segment == 3u) { segment = 21u; }
  }
  if (camera.linkStyle.x > 0.5) {
    if (segment >= 10u) {
      return projectWorld(linkCentrePoint(link, 0.0), vec4f(link.stroke.rgb, 0.0));
    }
    return projectStroke(
      linkCentrePoint(link, f32(segment) / 10.0),
      linkCentrePoint(link, select(f32(segment + 1u) / 10.0, 1.0, camera.linkStyle.y > 0.5)),
      camera.linkStyle.z,
      corner,
      link.stroke,
    );
  }
  if (segment < 10u) {
    return projectStroke(
      ribbonPoint(link, 0u, f32(segment) / 10.0),
      ribbonPoint(link, 0u, select(f32(segment + 1u) / 10.0, 1.0, camera.linkStyle.y > 0.5)),
      camera.linkStyle.z,
      corner,
      link.stroke,
    );
  }
  if (segment < 20u) {
    return projectStroke(
      ribbonPoint(link, 1u, f32(segment - 10u) / 10.0),
      ribbonPoint(link, 1u, select(f32(segment - 9u) / 10.0, 1.0, camera.linkStyle.y > 0.5)),
      camera.linkStyle.z,
      corner,
      link.stroke,
    );
  }
  if (segment == 20u) {
    return projectStroke(ribbonPoint(link, 0u, 0.0), ribbonPoint(link, 1u, 0.0), camera.linkStyle.z, corner, link.stroke);
  }
  return projectStroke(ribbonPoint(link, 0u, 1.0), ribbonPoint(link, 1u, 1.0), camera.linkStyle.z, corner, link.stroke);
}`;

function rgba(value, fallback = [0.6, 0.6, 0.6, 1]) {
  const colour = color(value)?.rgb();
  return colour
    ? [Number.isFinite(colour.r) ? colour.r / 255 : 0,
      Number.isFinite(colour.g) ? colour.g / 255 : 0,
      Number.isFinite(colour.b) ? colour.b / 255 : 0, colour.opacity ?? 1]
    : fallback;
}

function pushStrokeSegment(vertices, first, second, colour, clusterSlot, width) {
  vertices.push(...first, ...second, ...colour, clusterSlot, width);
}

const GENE_TRIANGLE_INDICES = [0, 1, 6, 1, 5, 6, 1, 2, 5, 2, 4, 5, 2, 3, 4];

function pushGene(
  vertices,
  edges,
  gene,
  colour,
  points = gene.polygon,
  stroke = [0, 0, 0, 1],
  clusterSlot = 0,
  strokeWidth = 1
) {
  if (points.length !== 14) return;
  // The seven-point gene arrow is concave at its shaft/arrow junction. This
  // fixed triangulation matches the Canvas/SVG polygon without a general
  // triangulation dependency.
  for (const index of GENE_TRIANGLE_INDICES) {
    vertices.push(points[index * 2], points[index * 2 + 1], ...colour, clusterSlot);
  }
  for (let index = 0; index < 7; index += 1) {
    const next = (index + 1) % 7;
    edges.push(points[index * 2], points[index * 2 + 1], points[next * 2], points[next * 2 + 1],
      ...stroke, clusterSlot, strokeWidth);
  }
}

// A committed trim can make a gene or link invisible in the retained scene.
// Keep its GPU range while the containing locus remains trimmed: a later
// handle drag may expand the boundary and must be able to reveal it without a
// complete scene rebuild.
function locusCanChangeTrimVisibility(locus) {
  return (
    locus?.state?.start > locus?.source?.start ||
    locus?.state?.end < locus?.source?.end
  );
}

function transparent(colour) {
  return [colour[0], colour[1], colour[2], 0];
}

function geneVertices(gene, scales, preview = null, clusterSlot = 0, strokeWidth = 1, strokeColour = "black", domainSettings = null) {
  const fill = [];
  const edge = [];
  const visible = geneVisibleForPreview(preview, gene);
  const colour = rgba(domainGeneFill(gene.source, domainSettings, gene.source.colour || scales.colour(scales.group(gene.source.uid))));
  pushGene(
    fill,
    edge,
    gene,
    visible ? colour : transparent(colour),
    genePolygonForPreview(preview, gene, { includeClusterOffset: false }),
    visible ? rgba(strokeColour) : [0, 0, 0, 0],
    clusterSlot,
    strokeWidth
  );
  return { genes: new Float32Array(fill), geneEdges: new Float32Array(edge) };
}

function linkEndpointForGpu(gene, clusterSlot, offsetX = 0, offsetY = 0) {
  const forward = gene.display.strand === 1;
  return [
    (forward ? gene.bounds.minX : gene.bounds.maxX) - offsetX,
    (forward ? gene.bounds.maxX : gene.bounds.minX) - offsetX,
    gene.locus.y + gene.locus.track.y - offsetY,
    clusterSlot,
  ];
}

function linkRecordForGpu(scene, link, scales, config, locusSlots, clusterOffsetX = () => 0, clusterOffsetY = () => 0,
  values = new Float32Array(16), offset = 0) {
  const query = endpointLocus(link.source.query, scene), target = endpointLocus(link.source.target, scene);
  if (!query || !target) return null;
  const endpoint = (source, locus, reverse = false) => {
    const x = clusterOffsetX(locus.cluster.uid), y = clusterOffsetY(locus.cluster.uid);
    const slot = locusSlots.get(locus.source.uid);
    if (source.kind !== "span") {
      const values = linkEndpointForGpu(scene.genes.get(endpointGeneId(source)), slot, x, y);
      return reverse ? [values[1], values[0], values[2], values[3]] : values;
    }
    const projected = projectSceneEndpoint(source, scene);
    if (!projected) return null;
    const [a, b, row] = projected.anchors;
    return [(reverse ? b : a) - x, (reverse ? a : b) - x, row - y, slot];
  };
  const queryValues = endpoint(link.source.query, query), targetValues = endpoint(link.source.target, target,
    link.source.orientation === -1 && (link.source.query.kind === "span" || link.source.target.kind === "span"));
  if (!queryValues || !targetValues) return null;
  const colours = linkColours(link.source, scales, config);
  const fill = rgba(colours.fill), stroke = rgba(colours.stroke);
  fill[3] *= link.opacity ?? 1;
  stroke[3] *= link.opacity ?? 1;
  values.set(queryValues, offset);
  values.set(targetValues, offset + 4);
  values.set(fill, offset + 8);
  values.set(stroke, offset + 12);
  return values;
}

function sceneLinkCandidates(scene) {
  // Projected adjacent links are already indexed, including hidden trimmed
  // links. Reuse them instead of expanding every pair a second time.
  if (scene.index?.links?.boundsById && !scene.animationLinkIds?.length) {
    return allIndexedIds(scene.index.links).map((uid) => scene.links.get(uid)).filter(Boolean);
  }
  if (!scene.clusterOrder || !scene.linksByClusterPair) return [...scene.links.values()];
  const ids = new Set(scene.animationLinkIds || []);
  for (let i = 1; i < scene.clusterOrder.length; i++) {
    for (const uid of scene.linksByClusterPair.get(clusterPairKey(scene.clusterOrder[i - 1], scene.clusterOrder[i])) || []) ids.add(uid);
  }
  return [...ids].map((uid) => scene.links.get(uid)).filter(Boolean).sort((a, b) => comparePainterOrder(a.order, b.order));
}

// A row translation can reuse gene and track vertices with the same cluster
// transforms used by dragging. Reject any change in local geometry.
function animationRowOffsets(base, frame) {
  if (!base || !frame.changes || !frame.animationLinkIds ||
      base.clusters.size !== frame.clusters.size || base.loci.size !== frame.loci.size ||
      base.genes.size !== frame.genes.size) return null;
  const offsets = new Map();
  for (const [uid, cluster] of frame.clusters) {
    const before = base.clusters.get(uid);
    if (!before || !Number.isFinite(cluster.x) || !Number.isFinite(cluster.y) ||
        !Number.isFinite(before.x) || !Number.isFinite(before.y)) return null;
    offsets.set(uid, { x: cluster.x - before.x, y: cluster.y - before.y });
  }
  for (const [uid, locus] of frame.loci) {
    const before = base.loci.get(uid), offset = offsets.get(locus.cluster.uid);
    if (!before || !offset || !sameCoordinate(locus.x, before.x + offset.x) ||
        !sameCoordinate(locus.y, before.y + offset.y) ||
        !sameCoordinate(locus.track.x1, before.track.x1) || !sameCoordinate(locus.track.x2, before.track.x2) ||
        !sameCoordinate(locus.track.y, before.track.y)) return null;
  }
  for (const [uid, gene] of frame.genes) {
    const before = base.genes.get(uid), offset = offsets.get(gene.locus.cluster.uid);
    if (!before || !offset || before.source !== gene.source || before.visible !== gene.visible ||
        before.polygon.length !== gene.polygon.length) return null;
    for (let i = 0; i < gene.polygon.length; i++) {
      if (!sameCoordinate(gene.polygon[i], before.polygon[i] + (i % 2 ? offset.y : offset.x))) return null;
    }
  }
  return offsets;
}

function buildLinkRecords(scene, links, scales, config, locusSlots, device, offsetX, offsetY) {
  const retained = links.filter((link) => (link.allowed !== false || link.visible) &&
    endpointLocus(link.source.query, scene) && endpointLocus(link.source.target, scene));
  checkBufferSize(device, retained.length * 16 * 4, "link records", true);
  const values = new Float32Array(retained.length * 16), indexByUid = new Map();
  for (const link of retained) {
    const record = linkRecordForGpu(scene, link, scales, config, locusSlots, offsetX, offsetY, values, indexByUid.size * 16);
    if (!record) continue;
    if (scene.animationLinkIds && link.anchors) {
      // Interpolated scene genes retain target bounds; their polygon and link
      // anchors carry the actual in-flight geometry. Use those anchors here,
      // with no locus transform, when rebuilding for non-translation frames.
      const offset = indexByUid.size * 16;
      values.set(link.anchors.slice(0, 3), offset); values[offset + 3] = 0;
      values.set(link.anchors.slice(3, 6), offset + 4); values[offset + 7] = 0;
    }
    indexByUid.set(link.source.uid, indexByUid.size);
  }
  return { values, indexByUid };
}

function trackVertices(locus, config, preview = null, clusterSlot = 0) {
  const geometry = locusGeometryForPreview(preview, locus);
  const { x, y: previewY } = geometry.offsets || { x: 0, y: 0 };
  const y = preview?.type === "cluster-drag" ? 0 : previewY;
  const track = geometry.track || locus.track;
  const vertices = [];
  const start = locus.x + track.x1 + x, end = locus.x + track.x2 + x;
  for (const [first, second] of sbolTrackSegments(locus, config, start, end, preview)) {
    pushStrokeSegment(vertices, [first, locus.y + track.y + y], [second, locus.y + track.y + y],
      rgba(config.locus.trackBar.colour, [0.07, 0.07, 0.07, 1]), clusterSlot, config.locus.trackBar.stroke);
  }
  return new Float32Array(vertices);
}

function geometryBuffer() {
  let data = new Float32Array(0), length = 0;
  return {
    append(values) {
      const offset = length;
      length += values.length;
      if (length > data.length) {
        const next = new Float32Array(Math.max(length, 4096, Math.ceil(data.length * 1.5)));
        next.set(data.subarray(0, offset)); data = next;
      }
      data.set(values, offset);
      return { offset, length: values.length };
    },
    finish: () => data.subarray(0, length),
  };
}

function translateVertices(values, offsetX, offsetY, stride) {
  if (!offsetX && !offsetY) return values;
  const translated = new Float32Array(values);
  for (let index = 0; index < translated.length; index += stride) {
    translated[index] -= offsetX;
    translated[index + 1] -= offsetY;
    if (stride === 10) {
      translated[index + 2] -= offsetX;
      translated[index + 3] -= offsetY;
    }
  }
  return translated;
}

function buildGeometry(scene, scales, config) {
  const genes = geometryBuffer();
  const geneEdges = geometryBuffer(), tracks = geometryBuffer();
  const ranges = { genes: new Map(), loci: new Map() };
  const slots = new Map(
    [...scene.clusters.keys()].map((uid, index) => [uid, index + 1])
  );
  // Each locus gets one slot shared by its genes, track, and link endpoints.
  // Cluster slots retain committed translations; locus slots inherit them.
  const locusSlots = new Map();
  let nextSlot = slots.size + 1;
  for (const uid of scene.loci.keys()) {
    locusSlots.set(uid, nextSlot++);
  }
  for (const gene of scene.genes.values()) {
    // Retain hidden genes belonging to committed trims so a later drag can
    // reveal them by changing alpha in-place. Other hidden records stay out
    // of the dense buffer as before.
    if (!gene.visible && !locusCanChangeTrimVisibility(gene.locus)) continue;
    const vertices = geneVertices(
      gene,
      scales,
      null,
      locusSlots.get(gene.locus.source.uid),
      config.gene.shape.strokeWidth, config.gene.shape.stroke, config.gene.domains
    );
    ranges.genes.set(gene.source.uid, {
      genes: genes.append(vertices.genes),
      geneEdges: geneEdges.append(vertices.geneEdges),
    });
  }
  for (const locus of scene.loci.values()) {
    ranges.loci.set(locus.source.uid, {
      tracks: tracks.append(trackVertices(locus, config, null, locusSlots.get(locus.source.uid))),
    });
  }
  return {
    data: {
      tracks: tracks.finish(),
      genes: genes.finish(),
      geneEdges: geneEdges.finish(),
    },
    ranges,
    clusterSlots: slots,
    locusSlots,
    slotCount: nextSlot,
  };
}

function isLocusTransformPreview(preview) {
  return ["locus-offsets", "locus-flip"].includes(preview?.type);
}

function checkBufferSize(device, size, label, storage = false) {
  const limits = device.limits;
  if (size > (limits?.maxBufferSize ?? Infinity)) {
    throw new RangeError(`WebGPU ${label} buffer requires ${size} bytes, exceeding maxBufferSize ${limits.maxBufferSize}.`);
  }
  if (storage && size > (limits?.maxStorageBufferBindingSize ?? Infinity)) {
    throw new RangeError(`WebGPU ${label} buffer requires ${size} bytes, exceeding maxStorageBufferBindingSize ${limits.maxStorageBufferBindingSize}.`);
  }
}

function bufferFor(device, existing, data) {
  if (!data.byteLength) { existing?.destroy(); return null; }
  checkBufferSize(device, data.byteLength, "geometry");
  if (!existing || existing.size < data.byteLength) {
    existing?.destroy();
    existing = device.createBuffer({
      size: Math.max(data.byteLength, 4),
      usage: GPUBufferUsage.VERTEX | GPUBufferUsage.COPY_DST,
    });
  }
  device.queue.writeBuffer(existing, 0, data);
  return existing;
}

/** Create an opt-in direct WebGPU renderer for dense scene geometry. */
async function createWebGpuRenderer(canvas, options = {}) {
  if (!globalThis.navigator?.gpu) return null;
  const adapter = await navigator.gpu.requestAdapter();
  if (!adapter) return null;
  const device = await adapter.requestDevice();
  try { return await initializeWebGpuRenderer(canvas, device, options); }
  catch (error) { device.destroy(); throw error; }
}

async function initializeWebGpuRenderer(canvas, device, { onError = () => {} } = {}) {
  const context = canvas.getContext("webgpu");
  if (!context) { device.destroy(); return null; }
  const format = navigator.gpu.getPreferredCanvasFormat();
  const module = device.createShaderModule({ code: shader });
  // Browser implementations are allowed to defer WGSL validation until a
  // pipeline is created, which otherwise produces an unhelpful “pipeline is
  // invalid” message. Surface compiler locations and let clusterMap use its
  // established Canvas fallback instead.
  const diagnostics = await module.getCompilationInfo();
  const errors = diagnostics.messages.filter((message) => message.type === "error");
  if (errors.length) {
    throw new Error(
      `WebGPU shader compilation failed:\n${errors
        .map((message) => `line ${message.lineNum}:${message.linePos} ${message.message}`)
        .join("\n")}`
    );
  }
  const vertexBuffers = [{
    arrayStride: 28,
    attributes: [
      { shaderLocation: 0, offset: 0, format: "float32x2" },
      { shaderLocation: 1, offset: 8, format: "float32x4" },
      { shaderLocation: 2, offset: 24, format: "float32" },
    ],
  }];
  const strokeVertexBuffers = [{
    // first.xy, second.xy, colour.rgba, cluster slot, world-space stroke width
    arrayStride: 40,
    attributes: [
      { shaderLocation: 0, offset: 0, format: "float32x2" },
      { shaderLocation: 1, offset: 8, format: "float32x2" },
      { shaderLocation: 2, offset: 16, format: "float32x4" },
      { shaderLocation: 3, offset: 32, format: "float32" },
      { shaderLocation: 4, offset: 36, format: "float32" },
    ],
    stepMode: "instance",
  }];
  const bindGroupLayout = device.createBindGroupLayout({
    entries: [
      { binding: 0, visibility: GPUShaderStage.VERTEX, buffer: { type: "uniform" } },
      { binding: 1, visibility: GPUShaderStage.VERTEX, buffer: { type: "read-only-storage" } },
      { binding: 2, visibility: GPUShaderStage.VERTEX, buffer: { type: "read-only-storage" } },
      { binding: 3, visibility: GPUShaderStage.VERTEX, buffer: { type: "read-only-storage" } },
      { binding: 4, visibility: GPUShaderStage.VERTEX, buffer: { type: "read-only-storage" } },
    ],
  });
  const pipelineLayout = device.createPipelineLayout({ bindGroupLayouts: [bindGroupLayout] });
  // Multisampling smooths polygon edges and thin strokes at any zoom level.
  const multisample = { count: 4 };
  const target = [{
    format,
    blend: {
      color: { srcFactor: "src-alpha", dstFactor: "one-minus-src-alpha" },
      alpha: { srcFactor: "one", dstFactor: "one-minus-src-alpha" },
    },
  }];
  const createPipeline = device.createRenderPipelineAsync
    ? (descriptor) => device.createRenderPipelineAsync(descriptor)
    : (descriptor) => Promise.resolve(device.createRenderPipeline(descriptor));
  const pipeline = await createPipeline({
    layout: pipelineLayout,
    vertex: { module, entryPoint: "vertexMain", buffers: vertexBuffers },
    fragment: { module, entryPoint: "fragmentMain", targets: target },
    primitive: { topology: "triangle-list" }, multisample,
  });
  const strokePipeline = await createPipeline({
    layout: pipelineLayout,
    vertex: { module, entryPoint: "strokeVertex", buffers: strokeVertexBuffers },
    fragment: { module, entryPoint: "fragmentMain", targets: target },
    primitive: { topology: "triangle-list" }, multisample,
  });
  const linkPipeline = await createPipeline({
    layout: pipelineLayout,
    vertex: { module, entryPoint: "linkFillVertex" },
    fragment: { module, entryPoint: "fragmentMain", targets: target },
    primitive: { topology: "triangle-list" }, multisample,
  });
  const linkLinePipeline = await createPipeline({
    layout: pipelineLayout,
    vertex: { module, entryPoint: "linkEdgeVertex" },
    fragment: { module, entryPoint: "fragmentMain", targets: target },
    primitive: { topology: "triangle-list" }, multisample,
  });
  // Annotation-only pipeline: ordinary synteny charts never compile it.
  let rectanglePipeline = null;
  const rectanglePipelineDescriptor = {
    layout: pipelineLayout,
    vertex: { module, entryPoint: "rectangleVertex", buffers: [{
      arrayStride: 36,
      stepMode: "instance",
      attributes: [
        { shaderLocation: 0, offset: 0, format: "float32x4" },
        { shaderLocation: 1, offset: 16, format: "float32x4" },
        { shaderLocation: 2, offset: 32, format: "float32" },
      ],
    }] },
    fragment: { module, entryPoint: "fragmentMain", targets: target },
    primitive: { topology: "triangle-list" }, multisample,
  };
  const uniform = device.createBuffer({ size: 48, usage: GPUBufferUsage.UNIFORM | GPUBufferUsage.COPY_DST });
  let clusterOffsetBuffer = device.createBuffer({
    size: 8,
    usage: GPUBufferUsage.STORAGE | GPUBufferUsage.COPY_DST,
  });
  let clusterOffsetCapacity = 1;
  // Each cluster owns a world-space x/y translation. Reusing this tiny
  // buffer lets committed cluster moves avoid rebuilding every gene vertex.
  let clusterBaseOffsets = new Float32Array(clusterOffsetCapacity * 2);
  let linkRecordBuffer = device.createBuffer({
    // A runtime-sized WGSL array must fit at least one LinkRecord, even when
    // the chart has no links. Validation also applies to zero-instance draws.
    size: 64,
    usage: GPUBufferUsage.STORAGE | GPUBufferUsage.COPY_DST,
  });
  let linkRecordCapacity = 16;
  let previewLinkRecordBuffer = device.createBuffer({ size: 64, usage: GPUBufferUsage.STORAGE | GPUBufferUsage.COPY_DST });
  let previewLinkRecordCapacity = 16;
  let usingPreviewLinkRecords = false;
  let linkIndexBuffer = device.createBuffer({
    size: 4,
    usage: GPUBufferUsage.STORAGE | GPUBufferUsage.COPY_DST,
  });
  let linkIndexCapacity = 1;
  let locusTransformBuffer = device.createBuffer({
    size: 16,
    usage: GPUBufferUsage.STORAGE | GPUBufferUsage.COPY_DST,
  });
  let locusTransformCapacity = 1;
  const createBindGroup = () => device.createBindGroup({
    layout: bindGroupLayout,
    entries: [
      { binding: 0, resource: { buffer: uniform } },
      { binding: 1, resource: { buffer: clusterOffsetBuffer } },
      { binding: 2, resource: { buffer: usingPreviewLinkRecords ? previewLinkRecordBuffer : linkRecordBuffer } },
      { binding: 3, resource: { buffer: linkIndexBuffer } },
      { binding: 4, resource: { buffer: locusTransformBuffer } },
    ],
  });
  let bindGroup = createBindGroup();
  const geometryBuffers = { tracks: [], genes: [], geneEdges: [] };
  let previewLinkCount = 0;
  let linkIndicesCulled = false;
  let culledLinkIds = null;
  let retainedClusterGeometry = false;
  let linkRecordIndexByUid = new Map();
  let linkRecordValues = new Float32Array(0);
  let clusterPreviewIndexCache = new Map();
  let uploadedPreviewRecords = null;
  let scene = null;
  let preview = null;
  let geometry = null, geometryConfig = null, animationBaseScene = null;
  let patchedRecords = null;
  let trimLinks = null;
  let configured = false, antialiasTexture = null;
  let annotationBuffer = null, annotationKeyBuffer = null;
  let annotationCount = 0, annotationKeyCount = 0;
  let annotationPanels = null, annotationKeyPreview = null, annotationGroupRows = null;
  const annotationRows = new Map(), annotationKeys = new Map();

  const appendRectangle = (values, rect, x, y, slot = 0) => {
    values.push(x + rect.x, y + rect.y, rect.width, rect.height, ...rgba(rect.fill), slot);
  };
  const patchAnnotationCells = (panels) => {
    if (!annotationPanels || panels.length !== annotationPanels.length) return false;
    const patches = [];
    for (let i = 0; i < panels.length; i++) {
      const panel = panels[i], before = annotationPanels[i];
      if (panel.uid !== before.uid || panel.x !== before.x || panel.rowOffset !== before.rowOffset ||
          panel.rows.length !== before.rows.length) return false;
      for (let j = 0; j < panel.rows.length; j++) {
        const row = panel.rows[j], oldRow = before.rows[j];
        if (row === oldRow) continue;
        if (row.uid !== oldRow.uid || row.cells.length !== oldRow.cells.length) return false;
        const offsets = annotationRows.get(panel.uid).get(row.uid);
        const slot = geometry.clusterSlots.get(row.uid);
        const y = (animationBaseScene || scene).clusters.get(row.uid).y + panel.rowOffset - clusterBaseOffsets[slot * 2 + 1];
        for (let k = 0; k < row.cells.length; k++) {
          const rects = row.cells[k].rects, oldRects = oldRow.cells[k].rects;
          if (rects.length !== oldRects.length) return false;
          if (rects === oldRects || rects.every((rect, n) =>
            ["x", "y", "width", "height", "fill"].every((key) => rect[key] === oldRects[n][key]))) continue;
          const offset = offsets[k], last = patches[patches.length - 1];
          const patch = last && last.offset + last.values.length / 9 === offset
            ? last : { offset, values: [] };
          if (patch !== last) patches.push(patch);
          for (const rect of rects) appendRectangle(patch.values, rect, panel.x, y, slot);
        }
      }
    }
    // Validate all ranges before writing: a changed rectangle count requires rebuilding offsets.
    for (const { offset, values } of patches) {
      device.queue.writeBuffer(annotationBuffer, offset * 9 * 4, new Float32Array(values));
    }
    return true;
  };
  const updateAnnotations = (nextPreview) => {
    if (!scene.annotationPanels?.length) {
      annotationBuffer?.destroy(); annotationKeyBuffer?.destroy();
      annotationBuffer = annotationKeyBuffer = null;
      annotationCount = annotationKeyCount = 0;
      annotationPanels = scene.annotationPanels; annotationKeyPreview = annotationGroupRows = null;
      annotationRows.clear(); annotationKeys.clear();
      return;
    }
    const changed = annotationPanels !== scene.annotationPanels;
    const cellsChanged = changed && (!annotationPanels || annotationPanels.length !== scene.annotationPanels.length ||
      scene.annotationPanels.some((panel, i) => {
        const before = annotationPanels[i];
        return panel.uid !== before.uid || panel.rows !== before.rows || panel.x !== before.x || panel.rowOffset !== before.rowOffset;
      }));
    const patched = cellsChanged && patchAnnotationCells(scene.annotationPanels);
    if (changed) annotationPanels = scene.annotationPanels;
    if (cellsChanged && !patched) {
      annotationRows.clear();
      const values = [];
      for (const panel of annotationPanels || []) {
        const rows = new Map(); annotationRows.set(panel.uid, rows);
        for (const row of panel.rows) {
          const offsets = [];
          const slot = geometry.clusterSlots.get(row.uid);
          // Retained gene geometry may still use an earlier row order. Remove
          // that baseline from new cell instances before the GPU adds it back.
          const y = (animationBaseScene || scene).clusters.get(row.uid).y + panel.rowOffset - clusterBaseOffsets[slot * 2 + 1];
          for (const cell of row.cells) {
            offsets.push(values.length / 9);
            for (const rect of cell.rects) appendRectangle(values, rect, panel.x, y, slot);
          }
          offsets.push(values.length / 9); rows.set(row.uid, offsets);
        }
      }
      annotationCount = values.length / 9;
      if (annotationCount) annotationBuffer = bufferFor(device, annotationBuffer, new Float32Array(values));
    }
    // Keys follow the current bottom row. Only this small buffer changes
    // during a row drag; cells remain retained and use cluster transforms.
    const keyPreview = nextPreview?.type === "cluster-drag" || nextPreview?.clusterOffsets?.size ? nextPreview : null;
    const groupRows = annotationPanels.some((panel) => panel.markerGroups || panel.definition.showYAxisLine || panel.definition.showXGridLines) ? scene.clusters : null;
    if (changed || annotationKeyPreview !== keyPreview || annotationGroupRows !== groupRows) {
      annotationGroupRows = groupRows;
      annotationKeyPreview = keyPreview;
      annotationKeys.clear();
      const values = [];
      for (const panel of annotationPanelsForFrame(scene, keyPreview)) {
        annotationKeys.set(panel.uid, values.length / 9);
        for (const rect of panel.rects) appendRectangle(values, rect, panel.x, 0);
      }
      annotationKeyCount = values.length / 9;
      if (annotationKeyCount) annotationKeyBuffer = bufferFor(device, annotationKeyBuffer, new Float32Array(values));
    }
  };

  const annotationDrawRanges = (nextPreview, viewport) => {
    const bounds = scene.figureBounds;
    if (!nextPreview && bounds && viewport.minX <= bounds.minX && viewport.maxX >= bounds.maxX &&
        viewport.minY <= bounds.minY && viewport.maxY >= bounds.maxY) {
      if (!scene.annotationPanels.some((panel) => panel.definition.showXGridLines)) {
        return { background: [], cells: annotationCount ? [[0, annotationCount]] : [], keys: annotationKeyCount ? [[0, annotationKeyCount]] : [] };
      }
      const background = [], keys = [];
      for (let i = 0; i < scene.annotationPanels.length; i++) {
        const panel = scene.annotationPanels[i], first = annotationKeys.get(panel.uid);
        const end = i + 1 < scene.annotationPanels.length ? annotationKeys.get(scene.annotationPanels[i + 1].uid) : annotationKeyCount;
        const middle = first + (panel.definition.showXGridLines ? panel.gridX?.length ?? 0 : 0);
        if (middle > first) background.push([first, middle]);
        if (end > middle) keys.push([middle, end]);
      }
      return { background, cells: annotationCount ? [[0, annotationCount]] : [], keys };
    }
    const cells = [], keys = [], background = [];
    for (const panel of annotationPanelsInViewport(scene, nextPreview, viewport, { labels: false })) {
      const rows = annotationRows.get(panel.uid);
      for (const row of panel.rows) {
        const offsets = rows.get(row.uid);
        cells.push([offsets[row.firstCell], offsets[row.lastCell]]);
      }
      const base = annotationKeys.get(panel.uid);
      for (const rect of panel.rects) (rect.background ? background : keys).push([base + rect.keyIndex, base + rect.keyIndex + 1]);
    }
    const merge = (ranges) => {
      ranges.sort((a, b) => a[0] - b[0]);
      const result = [];
      for (const range of ranges) {
        const last = result[result.length - 1];
        if (last && last[1] >= range[0]) last[1] = Math.max(last[1], range[1]);
        else if (range[1] > range[0]) result.push(range);
      }
      return result;
    };
    return { background: merge(background), cells: merge(cells), keys: merge(keys) };
  };

  const resizeStorageBuffer = (buffer, capacity, values) => {
    if (values.byteLength <= capacity * 4) return { buffer, capacity, resized: false };
    checkBufferSize(device, values.byteLength, "storage", true);
    buffer.destroy();
    return {
      buffer: device.createBuffer({
        size: Math.max(values.byteLength, 4),
        usage: GPUBufferUsage.STORAGE | GPUBufferUsage.COPY_DST,
      }),
      capacity: Math.ceil(values.byteLength / 4),
      resized: true,
    };
  };

  const uploadLinkRecords = (records) => {
    trimLinks = null;
    const resized = resizeStorageBuffer(linkRecordBuffer, linkRecordCapacity, records.values);
    linkRecordBuffer = resized.buffer;
    linkRecordCapacity = resized.capacity;
    if (records.values.byteLength) device.queue.writeBuffer(linkRecordBuffer, 0, records.values);
    linkRecordIndexByUid = records.indexByUid;
    linkRecordValues = records.values;
    clusterPreviewIndexCache = new Map();
    uploadedPreviewRecords = null;
    bindGroup = createBindGroup();
  };

  const clusterPreviewLinkRecords = (nextPreview, viewport, scales, config) => {
    const { pairs } = clusterPreviewInViewport(scene, nextPreview, viewport);
    const cacheKey = `${config.link.threshold}:${[...pairs].sort().join("|")}`;
    const cached = clusterPreviewIndexCache.get(cacheKey);
    if (cached) return cached;
    const links = [];
    for (const pair of pairs) for (const uid of scene.linksByClusterPair?.get(pair) || []) {
      const link = scene.links.get(uid);
      if (link && linkVisibleForPreview(scene, link, nextPreview, config)) links.push(link);
    }
    links.sort((a, b) => comparePainterOrder(a.order, b.order));
    const offset = (uid, axis) => {
      const slot = geometry.clusterSlots.get(uid);
      return slot === undefined ? 0 : clusterBaseOffsets[slot * 2 + axis];
    };
    const records = buildLinkRecords(scene, links, scales, config, geometry.locusSlots, device,
      (uid) => offset(uid, 0), (uid) => offset(uid, 1));
    const result = { records, indices: Uint32Array.from({ length: records.indexByUid.size }, (_, i) => i) };
    clusterPreviewIndexCache.clear();
    clusterPreviewIndexCache.set(cacheKey, result);
    return result;
  };

  const usePreviewLinkRecords = (enabled) => {
    if (usingPreviewLinkRecords !== enabled) { usingPreviewLinkRecords = enabled; bindGroup = createBindGroup(); }
  };

  const uploadClusterPreviewRecords = (records) => {
    if (uploadedPreviewRecords === records) { usePreviewLinkRecords(true); return; }
    const resized = resizeStorageBuffer(previewLinkRecordBuffer, previewLinkRecordCapacity, records.values);
    previewLinkRecordBuffer = resized.buffer;
    previewLinkRecordCapacity = resized.capacity;
    if (records.values.byteLength) device.queue.writeBuffer(previewLinkRecordBuffer, 0, records.values);
    // The buffer may have grown while it was already bound.
    usingPreviewLinkRecords = true;
    uploadedPreviewRecords = records;
    bindGroup = createBindGroup();
  };

  const uploadPreviewLinkIndices = (values, culled = false, ids = null) => {
    const resized = resizeStorageBuffer(linkIndexBuffer, linkIndexCapacity, values);
    linkIndexBuffer = resized.buffer;
    linkIndexCapacity = resized.capacity;
    if (values.byteLength) device.queue.writeBuffer(linkIndexBuffer, 0, values);
    previewLinkCount = values.length;
    linkIndicesCulled = culled;
    culledLinkIds = ids;
    // Recreating a bind group per pointer frame costs more than the tiny
    // index upload. It is needed only if the backing buffer grew.
    if (resized.resized) bindGroup = createBindGroup();
  };

  const updateClusterOffsets = (nextPreview) => {
    const size = geometry?.slotCount || 1;
    if (size > clusterOffsetCapacity) {
      checkBufferSize(device, size * 8, "cluster offsets", true);
      clusterOffsetBuffer.destroy();
      clusterOffsetBuffer = device.createBuffer({
        size: size * 8,
        usage: GPUBufferUsage.STORAGE | GPUBufferUsage.COPY_DST,
      });
      clusterOffsetCapacity = size;
      clusterBaseOffsets = new Float32Array(clusterOffsetCapacity * 2);
      bindGroup = createBindGroup();
    }
    const offsets = new Float32Array(clusterOffsetCapacity * 2);
    offsets.set(clusterBaseOffsets);
    if (nextPreview?.type === "cluster-drag" || (nextPreview?.type === "locus-flip" && nextPreview.clusterOffsets)) {
      for (const [uid, offset] of nextPreview.clusterOffsets) {
        const slot = geometry?.clusterSlots?.get(uid);
        if (slot !== undefined) offsets[slot * 2 + 1] += offset;
      }
    }
    if (nextPreview?.type === "cluster-translation") {
      for (const [uid, offset] of nextPreview.clusterOffsets) {
        const slot = geometry?.clusterSlots?.get(uid);
        if (slot !== undefined) { offsets[slot * 2] += offset.x; offsets[slot * 2 + 1] += offset.y; }
      }
    }
    // Locus slots inherit their cluster's retained and transient translation.
    for (const [uid, slot] of geometry?.locusSlots || []) {
      const locus = scene?.loci.get(uid);
      const clusterSlot = geometry.clusterSlots.get(locus?.cluster.uid);
      offsets[slot * 2] = offsets[clusterSlot * 2];
      offsets[slot * 2 + 1] = offsets[clusterSlot * 2 + 1];
    }
    device.queue.writeBuffer(clusterOffsetBuffer, 0, offsets);
  };

  const updateLocusTransforms = (nextPreview) => {
    const size = geometry?.slotCount || 1;
    if (size > locusTransformCapacity) {
      checkBufferSize(device, size * 16, "locus transforms", true);
      locusTransformBuffer.destroy();
      locusTransformBuffer = device.createBuffer({
        size: size * 16,
        usage: GPUBufferUsage.STORAGE | GPUBufferUsage.COPY_DST,
      });
      locusTransformCapacity = size;
      bindGroup = createBindGroup();
    }
    const transforms = new Float32Array(locusTransformCapacity * 4);
    for (let slot = 0; slot < locusTransformCapacity; slot++) transforms[slot * 4 + 2] = 1;
    if (isLocusTransformPreview(nextPreview)) {
      const ids = nextPreview.type === "locus-offsets" ? nextPreview.locusOffsets.keys()
        : new Set([...nextPreview.axes.keys(), ...(nextPreview.locusOffsets?.keys() || [])]);
      for (const uid of ids) {
        const slot = geometry.locusSlots.get(uid);
        if (slot === undefined) continue;
        const offset = locusOffsetForPreview(nextPreview, uid);
        transforms[slot * 4] = offset;
        const axis = nextPreview.axes?.get(uid);
        if (axis !== undefined) {
          const locus = scene.loci.get(uid);
          const clusterSlot = geometry.clusterSlots.get(locus.cluster.uid);
          transforms[slot * 4 + 2] = 1 - 2 * nextPreview.progress;
          transforms[slot * 4 + 3] = axis - clusterBaseOffsets[clusterSlot * 2];
        }
      }
    }
    device.queue.writeBuffer(locusTransformBuffer, 0, transforms);
  };

  const write = (name, range, values) => {
    if (!range || range.length !== values.length) return;
    for (const chunk of geometryBuffers[name]) {
      const start = Math.max(range.offset, chunk.offset), end = Math.min(range.offset + range.length, chunk.offset + chunk.length);
      if (start < end) device.queue.writeBuffer(chunk.buffer, (start - chunk.offset) * 4, values.subarray(start - range.offset, end - range.offset));
    }
  };
  const flushRanges = (ranges, upload) => {
    ranges.sort((a, b) => a.offset - b.offset);
    let start = -1, end = -1;
    for (const { offset, length } of ranges) {
      if (!length) continue;
      // Resend at most 1 KiB of unchanged data to avoid another GPU call.
      if (start < 0 || offset > end + 256) {
        if (start >= 0) upload(start, end);
        start = offset; end = offset + length;
      } else end = Math.max(end, offset + length);
    }
    if (start >= 0) upload(start, end);
  };
  const uploadGeometry = (nextGeometry) => {
    for (const [name, data] of Object.entries(nextGeometry.data)) {
      // Triangle buffers must split on a whole triangle; stroke buffers split
      // on a whole instance. Both remain in the original painter order.
      const alignment = name === "genes" ? 21 : 10;
      const limit = device.limits?.maxBufferSize ?? Infinity;
      const chunkLength = Number.isFinite(limit) ? Math.floor(limit / (alignment * 4)) * alignment : data.length;
      if (data.length && !chunkLength) throw new RangeError(`WebGPU ${name} geometry exceeds the device buffer limit.`);
      const previous = geometryBuffers[name], chunks = [];
      for (let offset = 0; offset < data.length; offset += chunkLength) {
        const values = data.subarray(offset, Math.min(offset + chunkLength, data.length));
        chunks.push({ offset, length: values.length, buffer: bufferFor(device, previous[chunks.length]?.buffer, values) });
      }
      for (let i = chunks.length; i < previous.length; i++) previous[i].buffer.destroy();
      geometryBuffers[name] = chunks;
    }
  };
  const drawGeometry = (pass, name, ranges, stride, strokes = false) => {
    for (const chunk of geometryBuffers[name]) {
      pass.setVertexBuffer(0, chunk.buffer);
      for (const [first, last] of ranges || [[chunk.offset, chunk.offset + chunk.length]]) {
        const start = Math.max(first, chunk.offset), end = Math.min(last, chunk.offset + chunk.length);
        if (start >= end) continue;
        if (strokes) pass.draw(6, (end - start) / stride, 0, (start - chunk.offset) / stride);
        else pass.draw((end - start) / stride, 1, (start - chunk.offset) / stride);
      }
    }
  };
  const visibleDrawRanges = (kind, fields, ids) => {
    const rangesByField = Object.fromEntries(fields.map((field) => [field, []]));
    for (const uid of ids) {
      const recordRanges = geometry.ranges[kind].get(uid);
      for (const field of fields) {
        const range = recordRanges?.[field];
        if (range?.length) rangesByField[field].push([range.offset, range.offset + range.length]);
      }
    }
    for (const [field, ranges] of Object.entries(rangesByField)) {
      ranges.sort((left, right) => left[0] - right[0]);
      const merged = [];
      for (const range of ranges) {
        const previous = merged[merged.length - 1];
        if (previous && previous[1] >= range[0]) previous[1] = Math.max(previous[1], range[1]);
        else merged.push(range);
      }
      rangesByField[field] = merged;
    }
    return rangesByField;
  };
  const visibleLinkIndices = (ids = scene.animationLinkIds ?? linkRecordIndexByUid.keys()) => {
    const indices = [];
    for (const uid of ids) {
      const link = scene.links.get(uid);
      if (!link?.visible) continue;
      const index = linkRecordIndexByUid.get(link.source.uid);
      if (index !== undefined) indices.push(index);
    }
    return new Uint32Array(indices);
  };
  const resetRetainedClusterGeometry = () => {
    retainedClusterGeometry = false;
    clusterBaseOffsets.fill(0);
    linkIndicesCulled = false;
    annotationPanels = null;
  };
  const restorePreview = (records) => {
    if (!records || !geometry) return;
    const kinds = ["genes", "loci"];
    for (const kind of kinds) for (const uid of records[kind]) {
      for (const [name, range] of Object.entries(geometry.ranges[kind].get(uid) || {})) {
        write(name, range, geometry.data[name].subarray(range.offset, range.offset + range.length));
      }
    }
  };
  const uploadTrimLinks = (indices) => {
    flushRanges(indices.map((index) => ({ offset: index * 16, length: 16 })), (start, end) =>
      device.queue.writeBuffer(linkRecordBuffer, start * 4, linkRecordValues.subarray(start, end)));
  };
  const finishTrimLinks = () => {
    if (!trimLinks) return;
    for (const [index, values] of trimLinks.backups) linkRecordValues.set(values, index * 16);
    uploadTrimLinks([...trimLinks.backups.keys()]);
    trimLinks = null;
  };
  const applyPreview = (nextPreview, scales, config, viewport) => {
    if (trimLinks && (nextPreview?.type !== "locus-trim" || nextPreview.locusUid !== trimLinks.locusUid)) finishTrimLinks();
    // Trimming still updates gene and track geometry in scene coordinates.
    if (retainedClusterGeometry && nextPreview?.type === "locus-trim") {
      geometry = buildGeometry(scene, scales, config);
      uploadGeometry(geometry);
      uploadLinkRecords(buildLinkRecords(scene, sceneLinkCandidates(scene), scales, config, geometry.locusSlots, device));
      resetRetainedClusterGeometry();
      updateClusterOffsets(null);
    }
    if (nextPreview?.type !== "cluster-drag") usePreviewLinkRecords(false);
    // Cluster-drag links are drawn from a temporary, viewport-limited buffer,
    // so the retained base link buffer never needs restoring or rewriting.
    if (!patchedRecords?.clusterOffsets) restorePreview(patchedRecords);
    updateClusterOffsets(nextPreview);
    updateLocusTransforms(nextPreview);
    if (isLocusTransformPreview(nextPreview)) {
      // Reuse retained polygons and shader-generated ribbons. No per-gene or
      // per-link vertices are generated/uploaded while dragging or flipping.
      if (preview?.type === "cluster-drag" || patchedRecords || linkIndicesCulled) {
        uploadPreviewLinkIndices(visibleLinkIndices());
      }
      patchedRecords = null;
      return;
    }
    patchedRecords = recordsForPreview(scene, nextPreview);
    if (!patchedRecords || !geometry) {
      uploadPreviewLinkIndices(visibleLinkIndices());
      return;
    }
    if (patchedRecords.clusterOffsets) {
      const selected = clusterPreviewLinkRecords(nextPreview, viewport, scales, config);
      uploadClusterPreviewRecords(selected.records);
      uploadPreviewLinkIndices(selected.indices);
      return;
    }
    if (nextPreview?.type === "locus-trim") {
      if (!trimLinks) {
        trimLinks = { locusUid: nextPreview.locusUid, backups: new Map() };
        const hidden = [];
        for (const [uid, index] of linkRecordIndexByUid) if (!scene.links.get(uid)?.visible) {
          const offset = index * 16;
          trimLinks.backups.set(index, linkRecordValues.slice(offset, offset + 16));
          linkRecordValues[offset + 11] = linkRecordValues[offset + 15] = 0;
          hidden.push(index);
        }
        uploadTrimLinks(hidden);
        uploadPreviewLinkIndices(Uint32Array.from({ length: linkRecordIndexByUid.size }, (_, index) => index));
      }
      const changed = [];
      for (const uid of patchedRecords.links) {
        const index = linkRecordIndexByUid.get(uid), link = scene.links.get(uid);
        if (index === undefined || !link) continue;
        const offset = index * 16;
        if (!trimLinks.backups.has(index)) trimLinks.backups.set(index, linkRecordValues.slice(offset, offset + 16));
        linkRecordValues.set(trimLinks.backups.get(index), offset);
        const { visible, anchors } = linkGeometryForPreview(scene, link, nextPreview, config);
        if (visible && anchors) {
          const query = endpointLocus(link.source.query, scene), target = endpointLocus(link.source.target, scene);
          const gap = Math.abs((query.y + query.track.y) - (target.y + target.track.y));
          const inset = Math.min(linkRowInset(config), gap / 2);
          linkRecordValues.set([anchors[0], anchors[1], anchors[2] - inset, 0, anchors[3], anchors[4], anchors[5] + inset, 0], offset);
        } else linkRecordValues[offset + 11] = linkRecordValues[offset + 15] = 0;
        changed.push(index);
      }
      uploadTrimLinks(changed);
    }
    for (const uid of patchedRecords.genes) {
      const ranges = geometry.ranges.genes.get(uid);
      const gene = scene.genes.get(uid);
      if (!ranges || !gene) continue;
      const vertices = geneVertices(
        gene,
        scales,
        nextPreview,
        geometry.locusSlots.get(gene.locus.source.uid),
        config.gene.shape.strokeWidth, config.gene.shape.stroke, config.gene.domains
      );
      write("genes", ranges.genes, vertices.genes);
      write("geneEdges", ranges.geneEdges, vertices.geneEdges);
    }
    for (const uid of patchedRecords.loci) {
      const ranges = geometry.ranges.loci.get(uid);
      const locus = scene.loci.get(uid);
      if (ranges && locus) {
        write(
          "tracks",
          ranges.tracks,
          trackVertices(locus, config, nextPreview, geometry.locusSlots.get(locus.source.uid))
        );
      }
    }
  };

  // Retain translated geometry; only re-upload loci whose local geometry changed.
  const adoptScene = (nextScene, sourceScene, { scales, config }) => {
    finishTrimLinks();
    // Animation frames retain the source vertices and apply temporary row
    // transforms. Adopt from that source when the transition completes.
    if (animationBaseScene && animationBaseScene === sourceScene && scene !== sourceScene) {
      scene = sourceScene;
      animationBaseScene = null;
      usePreviewLinkRecords(false);
      updateClusterOffsets(null);
      updateLocusTransforms(null);
    }
    if (!geometry || scene !== sourceScene || !nextScene.changes) return false;
    for (const uid of nextScene.changes.genes || []) {
      const gene=nextScene.genes.get(uid);
      if (gene && (gene.visible || locusCanChangeTrimVisibility(gene.locus)) && !geometry.ranges.genes.has(uid)) return false;
    }
    const loci = [], offsets = [], affectedGenes = new Set();
    for (const uid of nextScene.changes.clusters) {
      const before = sourceScene.clusters.get(uid), after = nextScene.clusters.get(uid);
      if (!before || !after || !geometry.clusterSlots.has(uid)) return false;
      const dx = after.x - before.x, dy = after.y - before.y;
      if (dx || dy) offsets.push([uid, dx, dy]);
    }
    for (const uid of nextScene.changes.loci) {
      const before = sourceScene.loci.get(uid), locus = nextScene.loci.get(uid);
      if (!before || !locus) return false;
      if (before.localX === locus.localX && before.state.start === locus.state.start &&
          before.state.end === locus.state.end && before.state.flipped === locus.state.flipped) continue;
      loci.push(uid);
      if (!geometry.locusSlots.has(uid)) return false;
      for (const gene of locus.genes) {
        affectedGenes.add(gene.source.uid);
        // Trims normally retain hidden ranges for subsequent expansion. If
        // geometry was omitted earlier, let the ordinary render rebuild it
        // rather than silently dropping a newly revealed gene.
        if (gene.visible && !geometry.ranges.genes.has(gene.source.uid)) return false;
      }
    }
    // Only adjacent scene links have retained GPU records. Nonadjacent
    // preview records are built from the current genes when needed.
    const incidentIds = nextScene.changes.links;
    const incidentLinks = [];
    const affectedLoci = new Set(loci);
    for (const uid of incidentIds) {
      const link = nextScene.links.get(uid);
      if (link && [link.source.query, link.source.target].some((endpoint) => endpoint.kind === "span"
        ? affectedLoci.has(endpoint.locusId) : affectedGenes.has(endpointGeneId(endpoint)))) incidentLinks.push(link);
    }
    for (const link of incidentLinks) {
      if (!link.visible) continue;
      if (!linkRecordIndexByUid.has(link.source.uid)) return false;
    }
    for (const [uid, dx, dy] of offsets) {
      const slot = geometry.clusterSlots.get(uid);
      clusterBaseOffsets[slot * 2] += dx;
      clusterBaseOffsets[slot * 2 + 1] += dy;
    }
    const baseFor = (uid, axis) => {
      const slot = geometry.clusterSlots.get(uid);
      return slot === undefined ? 0 : clusterBaseOffsets[slot * 2 + axis];
    };
    const dirty = { genes: [], geneEdges: [], tracks: [] };
    const dirtyLinkRecords = [];
    const commit = (name, range, values) => {
      if (!range) return;
      geometry.data[name].set(values, range.offset);
      if (range.length === values.length) dirty[name].push(range);
    };
    for (const uid of loci) {
      const locus = nextScene.loci.get(uid);
      if (!locus) continue;
      const slot = geometry.locusSlots.get(uid);
      const x = baseFor(locus.cluster.uid, 0), y = baseFor(locus.cluster.uid, 1);
      for (const gene of locus.genes) {
        const ranges = geometry.ranges.genes.get(gene.source.uid);
        const target = nextScene.genes.get(gene.source.uid);
        if (!ranges || !target) continue;
        const vertices = geneVertices(target, scales, null, slot, config.gene.shape.strokeWidth, config.gene.shape.stroke, config.gene.domains);
        commit("genes", ranges.genes, translateVertices(vertices.genes, x, y, 7));
        commit("geneEdges", ranges.geneEdges, translateVertices(vertices.geneEdges, x, y, 10));
      }
      const ranges = geometry.ranges.loci.get(uid);
      commit("tracks", ranges?.tracks, translateVertices(trackVertices(locus, config, null, geometry.locusSlots.get(uid)), x, y, 10));
    }
    // Only links incident to edited loci need new endpoint records.
    for (const link of incidentLinks) {
      const index = linkRecordIndexByUid.get(link.source.uid);
      if (index === undefined) continue;
      const record = linkRecordForGpu(nextScene, link, scales, config, geometry.locusSlots,
        (uid) => baseFor(uid, 0), (uid) => baseFor(uid, 1));
      if (record) {
        const offset = index * 16;
        linkRecordValues.set(record, offset);
        dirtyLinkRecords.push({ offset, length: record.length });
      }
    }
    for (const [name, ranges] of Object.entries(dirty)) flushRanges(ranges, (start, end) =>
      write(name, { offset: start, length: end - start }, geometry.data[name].subarray(start, end)));
    flushRanges(dirtyLinkRecords, (start, end) =>
      device.queue.writeBuffer(linkRecordBuffer, start * 4, linkRecordValues.subarray(start, end)));
    const orderChanged = nextScene.clusterOrder?.some((uid, i) => uid !== sourceScene.clusterOrder?.[i]) ||
      nextScene.clusterOrder?.length !== sourceScene.clusterOrder?.length;
    if (orderChanged) {
      usePreviewLinkRecords(false);
      uploadLinkRecords(buildLinkRecords(nextScene, sceneLinkCandidates(nextScene), scales, config, geometry.locusSlots, device,
        (uid) => baseFor(uid, 0), (uid) => baseFor(uid, 1)));
    }
    if (offsets.length) retainedClusterGeometry = true;
    usePreviewLinkRecords(false);
    scene = nextScene;
    preview = null;
    patchedRecords = null;
    clusterPreviewIndexCache = new Map();
    uploadedPreviewRecords = null;
    updateClusterOffsets(null);
    updateLocusTransforms(null);
    uploadPreviewLinkIndices(visibleLinkIndices());
    return true;
  };

  const adoptAnimationFrame = (frame, scales, config) => {
    if (!geometry || preview || geometryConfig !== config) return false;
    const base = animationBaseScene || scene;
    const offsets = animationRowOffsets(base, frame);
    if (!offsets) return false;
    const links = frame.animationLinkIds.map((uid) => frame.links.get(uid)).filter((link) => link?.visible && link.anchors);
    checkBufferSize(device, links.length * 64, "link records", true);
    const values = new Float32Array(links.length * 16), indices = new Uint32Array(links.length);
    let count = 0;
    for (const link of links) {
      const record = linkRecordForGpu(frame, link, scales, config, geometry.locusSlots);
      if (!record) continue;
      // Interpolated anchors already contain the exact fade-in/fade-out and
      // crossing behavior; slot zero prevents a second row translation.
      record.set(link.anchors.slice(0, 3), 0); record[3] = 0;
      record.set(link.anchors.slice(3, 6), 4); record[7] = 0;
      values.set(record, count * 16); indices[count] = count; count++;
    }
    uploadClusterPreviewRecords({ values: values.subarray(0, count * 16) });
    uploadPreviewLinkIndices(indices.subarray(0, count));
    updateClusterOffsets({ type: "cluster-translation", clusterOffsets: offsets });
    animationBaseScene = base;
    scene = frame;
    return true;
  };

  let destroyed = false;
  const deviceError = (event) => {
    event.preventDefault?.();
    if (!destroyed) onError(event.error);
  };
  device.addEventListener?.("uncapturederror", deviceError);
  device.lost?.then((info) => {
    if (!destroyed) onError(new Error(`WebGPU device lost: ${info.message || info.reason}`));
  });

  return {
    whenWorkDone: () => device.queue.onSubmittedWorkDone(),
    render({ nextScene, preview: nextPreview = null, camera, scales, config, width, height, pixelRatio }) {
      config = figureConfig(config);
      const pixelWidth = Math.max(1, Math.round(width * pixelRatio));
      const pixelHeight = Math.max(1, Math.round(height * pixelRatio));
      const resized = canvas.width !== pixelWidth || canvas.height !== pixelHeight;
      if (resized) {
        canvas.width = pixelWidth;
        canvas.height = pixelHeight;
      }
      if (resized || !configured) {
        antialiasTexture?.destroy();
        antialiasTexture = device.createTexture({ size: [pixelWidth, pixelHeight], sampleCount: multisample.count,
          format, usage: GPUTextureUsage.RENDER_ATTACHMENT });
        context.configure({ device, format, alphaMode: "premultiplied" });
        configured = true;
      }
      if (scene !== nextScene && nextScene.genes === scene?.genes && nextScene.links === scene?.links &&
          nextScene.loci === scene?.loci &&
          (nextScene.clusters === scene?.clusters || nextScene.changes?.clusterLabels)) {
        // Presentation edits retain biological geometry and GPU buffers.
        scene = nextScene;
      }
      // A new interaction takes precedence over a retained animation frame.
      if (animationBaseScene && nextPreview) { animationBaseScene = null; scene = null; }
      const animatedFrame = Boolean(!nextPreview && (animationBaseScene && scene === nextScene ||
        scene !== nextScene && nextScene.animationLinkIds && adoptAnimationFrame(nextScene, scales, config)));
      if (scene !== nextScene) {
        animationBaseScene = null;
        usePreviewLinkRecords(false);
        geometry = buildGeometry(nextScene, scales, config);
        geometryConfig = config;
        uploadGeometry(geometry);
        uploadLinkRecords(buildLinkRecords(nextScene, sceneLinkCandidates(nextScene), scales, config, geometry.locusSlots, device));
        resetRetainedClusterGeometry();
        scene = nextScene;
        updateClusterOffsets(null);
        updateLocusTransforms(null);
        preview = null;
        patchedRecords = null;
        uploadPreviewLinkIndices(visibleLinkIndices());
      }
      if (preview !== nextPreview) {
        applyPreview(nextPreview, scales, config, worldViewport(camera, { width, height }));
        preview = nextPreview;
      }
      updateAnnotations(nextPreview);
      device.queue.writeBuffer(
        uniform,
        0,
        new Float32Array([
          camera.x,
          camera.y,
          camera.k,
          annotationOffsetForPreview(scene, nextPreview),
          width,
          height,
          0,
          0,
          config.link.asLine ? 1 : 0,
          config.link.straight ? 1 : 0,
          config.link.strokeWidth,
          animatedFrame || nextScene.animationLinkIds ? 0 : linkRowInset(config),
        ])
      );
      const encoder = device.createCommandEncoder();
      // Preview transforms can move records away from their indexed bounds.
      // Committed moves update those indexes, even when GPU vertices retain
      // their original coordinates and inherit the move through offsets.
      let cullViewport = null;
      if (!nextPreview && !animatedFrame) {
        const viewport = worldViewport(camera, { width, height });
        const bounds = scene.bounds;
        const containsScene = bounds && viewport.minX <= bounds.minX && viewport.maxX >= bounds.maxX &&
          viewport.minY <= bounds.minY && viewport.maxY >= bounds.maxY;
        if (!containsScene) {
          const padding = Math.max(config.gene.shape.strokeWidth || 0,
            config.locus.trackBar.stroke || 0, config.link.strokeWidth || 0) / camera.k + 2;
          cullViewport = {
            minX: viewport.minX - padding, maxX: viewport.maxX + padding,
            minY: viewport.minY - padding, maxY: viewport.maxY + padding,
          };
        }
      }
      const visibleRecords = cullViewport ? sceneRecordsInViewport(scene, cullViewport) : null;
      const shouldCull = Boolean(cullViewport && visibleRecords);
      const trackDrawRanges = shouldCull
        ? visibleDrawRanges("loci", ["tracks"], visibleRecords.loci) : null;
      const geneDrawRanges = shouldCull
        ? visibleDrawRanges("genes", ["genes", "geneEdges"], visibleRecords.genes) : null;
      if (!nextPreview && !animatedFrame &&
          (shouldCull ? visibleRecords.links !== culledLinkIds : linkIndicesCulled)) {
        // Retained ribbons use an instance-index buffer instead of vertex
        // ranges. Restore the full list when the camera shows everything.
        uploadPreviewLinkIndices(visibleLinkIndices(visibleRecords?.links), shouldCull, visibleRecords?.links ?? null);
      }
      const pass = encoder.beginRenderPass({
        colorAttachments: [{
          view: antialiasTexture.createView(),
          resolveTarget: context.getCurrentTexture().createView(),
          clearValue: [0, 0, 0, 0],
          loadOp: "clear",
          storeOp: "discard",
        }],
      });
      pass.setPipeline(pipeline);
      pass.setBindGroup(0, bindGroup);
      if (config.link.show !== false) {
        if (previewLinkCount) {
          if (!config.link.asLine) {
            pass.setPipeline(linkPipeline);
            pass.setBindGroup(0, bindGroup);
            pass.draw(config.link.straight ? 6 : 60, previewLinkCount);
          }
          pass.setPipeline(linkLinePipeline);
          pass.setBindGroup(0, bindGroup);
          pass.draw(config.link.straight ? (config.link.asLine ? 6 : 24) : (config.link.asLine ? 60 : 132), previewLinkCount);
        }
      }
      pass.setPipeline(strokePipeline);
      pass.setBindGroup(0, bindGroup);
      drawGeometry(pass, "tracks", trackDrawRanges?.tracks, 10, true);
      pass.setPipeline(pipeline);
      pass.setBindGroup(0, bindGroup);
      drawGeometry(pass, "genes", geneDrawRanges?.genes, 7);
      pass.setPipeline(strokePipeline);
      pass.setBindGroup(0, bindGroup);
      drawGeometry(pass, "geneEdges", geneDrawRanges?.geneEdges, 10, true);
      if (annotationCount || annotationKeyCount) {
        const ranges = annotationDrawRanges(nextPreview, worldViewport(camera, { width, height }));
        if (ranges.background.length || ranges.cells.length || ranges.keys.length) {
          rectanglePipeline ||= device.createRenderPipeline(rectanglePipelineDescriptor);
          pass.setPipeline(rectanglePipeline);
          pass.setBindGroup(0, bindGroup);
          if (ranges.background.length) {
            pass.setVertexBuffer(0, annotationKeyBuffer);
            for (const [first, end] of ranges.background) pass.draw(6, end - first, 0, first);
          }
          if (ranges.cells.length) {
            pass.setVertexBuffer(0, annotationBuffer);
            for (const [first, end] of ranges.cells) pass.draw(6, end - first, 0, first);
          }
          if (ranges.keys.length) {
            pass.setVertexBuffer(0, annotationKeyBuffer);
            for (const [first, end] of ranges.keys) pass.draw(6, end - first, 0, first);
          }
        }
      }
      pass.end();
      device.queue.submit([encoder.finish()]);
    },
    adoptScene,
    destroy() {
      if (destroyed) return;
      destroyed = true;
      device.removeEventListener?.("uncapturederror", deviceError);
      context.unconfigure?.();
      antialiasTexture?.destroy();
      for (const chunks of Object.values(geometryBuffers)) for (const chunk of chunks) chunk.buffer.destroy();
      linkRecordBuffer.destroy();
      previewLinkRecordBuffer.destroy();
      linkIndexBuffer.destroy();
      annotationBuffer?.destroy();
      annotationKeyBuffer?.destroy();
      clusterOffsetBuffer.destroy();
      locusTransformBuffer.destroy();
      uniform.destroy();
      device.destroy();
    },
  };
}

const overlayLayers = ["tree", "features", "trimIndicators", "domains", "geneLabels", "linkLabels", "clusterLabels", "annotationLabels", "chrome"];

function createWebGpuBackend({ createRenderer = createWebGpuRenderer,
  paintOverlay = renderCanvas, paintFallback = renderCanvas, onStatus = () => {} } = {}) {
  let renderer = null;
  let canvas = null;
  let initialization = null;
  let unavailable = false;
  let pendingScene = null;
  let latestPaint = null;
  let generation = 0;
  let status = { state: "idle", reason: null };
  const setStatus = (state, reason = null) => {
    if (status.state === state && status.reason === reason) return;
    status = { state, reason };
    onStatus({ ...status });
  };

  const release = () => {
    generation += 1;
    renderer?.destroy();
    renderer = canvas = initialization = null;
    unavailable = false;
  };

  const fallback = () => {
    if (latestPaint) return paintFallback({ ...latestPaint,
      canvas: latestPaint.overlayCanvas, scene: pendingScene });
  };
  const fail = (error) => {
    if (unavailable) return;
    const failedCanvas = canvas;
    release();
    unavailable = true;
    if (failedCanvas) failedCanvas.dataset.webgpu = error ? "error" : "unavailable";
    if (error) console.warn("WebGPU renderer unavailable; falling back to Canvas 2D.", error);
    try {
      fallback();
      setStatus("fallback", error ? String(error.message || error) : "WebGPU is unavailable.");
    } catch (fallbackError) {
      setStatus("error", String(fallbackError.message || fallbackError));
    }
  };
  const draw = () => {
    if (!renderer || !latestPaint) return;
    const { width, height } = latestPaint.dimensions;
    try { renderer.render({ ...latestPaint, width, height, nextScene: pendingScene }); }
    catch (error) { fail(error); }
  };

  const initialize = (request) => {
    const targetCanvas = request.canvas;
    if (!targetCanvas || !request.scene || unavailable) return;
    pendingScene = request.scene;
    latestPaint = request;
    if (renderer && canvas === targetCanvas || initialization && canvas === targetCanvas) return;
    if (canvas && canvas !== targetCanvas) {
      // A redraw can replace the DOM canvas while adapter setup is in flight.
      // Invalidate that setup before the new canvas acquires a WebGPU context.
      release();
    }
    if (initialization) return;

    canvas = targetCanvas;
    setStatus("initializing");
    const currentGeneration = ++generation;
    initialization = createRenderer(targetCanvas, { onError: (error) => {
      if (currentGeneration === generation && canvas === targetCanvas) fail(error);
    } })
      .then((nextRenderer) => {
        if (currentGeneration !== generation || canvas !== targetCanvas) {
          nextRenderer?.destroy();
          return;
        }
        renderer = nextRenderer;
        initialization = null;
        if (renderer) {
          targetCanvas.dataset.webgpu = "active";
          draw();
          if (renderer) setStatus("active");
          return;
        }
        fail();
      })
      .catch((error) => {
        if (currentGeneration !== generation || canvas !== targetCanvas) return;
        fail(error);
      });
  };

  return {
    status: () => ({ ...status }),
    whenWorkDone: () => renderer?.whenWorkDone() ?? Promise.resolve(),
    setScene: (scene, { sourceScene, scales, config } = {}) => {
      pendingScene = scene;
      try {
        if (sourceScene && !scene.changes?.presentationOnly) renderer?.adoptScene(scene, sourceScene, { scales, config });
      } catch (error) { fail(error); }
    },
    paint: (request) => {
      const targetCanvas = request.canvas;
      if (!targetCanvas || !request.scene) return;
      pendingScene = request.scene;
      latestPaint = request;
      if (unavailable) {
        return fallback();
      }
      if (request.overlayCanvas) paintOverlay({ ...request, canvas: request.overlayCanvas, layers: overlayLayers });
      if (renderer && canvas === targetCanvas) {
        draw();
        return;
      }
      initialize(request);
    },
    destroy: () => {
      release();
      pendingScene = null;
      latestPaint = null;
      status = { state: "idle", reason: null };
    },
  };
}

/** Own completion promises and invalidate outstanding work when a figure changes. */
function createRenderCompletion({ isAttached, isBusy, rendererStatus, whenWorkDone,
  deferPaint = afterPaint, nextFrame = () => new Promise((resolve) => requestAnimationFrame(resolve)) }) {
  let current = null, revision = 0;
  const check = (state) => {
    if (state !== current || !isAttached()) throw new DOMException("Chart was replaced or destroyed.", "AbortError");
    state.controller.signal.throwIfAborted();
  };
  const wait = (state, work) => new Promise((resolve, reject) => {
    const signal = state.controller.signal;
    const abort = () => reject(signal.reason);
    if (signal.aborted) reject(signal.reason);
    else signal.addEventListener("abort", abort, { once: true });
    Promise.resolve(work).then(resolve, reject).finally(() => signal.removeEventListener("abort", abort));
  });
  const cancel = (message) => {
    if (!current) return;
    const state = current;
    current = null;
    state.cancelPaint?.();
    const error = new DOMException(message, "AbortError");
    state.controller.abort(error);
    if (!state.done) { state.done = true; state.reject(error); }
  };
  const fail = (error) => {
    if (!current) return;
    const state = current;
    state.cancelPaint?.();
    if (!state.done) { state.done = true; state.reject(error); }
    state.controller.abort(error);
  };
  const whenReady = () => current?.promise ?? Promise.reject(new Error("Chart is not mounted."));
  return {
    start() {
      cancel("Chart data was replaced.");
      const state = { done: false, revision: 0, controller: new AbortController() };
      state.promise = new Promise((resolve, reject) => { state.resolve = resolve; state.reject = reject; });
      // Hosts need not observe initial drawing before replacing a figure.
      state.promise.catch(() => {});
      current = state;
    },
    cancel,
    fail,
    invalidate() { revision++; },
    schedule() {
      const state = current;
      if (!state || state.done) return;
      const scheduled = ++state.revision;
      state.cancelPaint?.();
      const latest = () => current === state && !state.done && state.revision === scheduled;
      try {
        const status = rendererStatus();
        if (status.state === "error") { fail(new Error(status.reason)); return; }
        if (status.state !== "active" && status.state !== "fallback") return;
        const work = status.active === "webgpu" ? whenWorkDone() : null;
        Promise.resolve(work).then(() => {
          if (!latest()) return;
          state.cancelPaint = deferPaint(() => {
            if (latest()) { state.done = true; state.resolve(); }
          });
        }).catch((error) => { if (latest()) fail(error); });
      } catch (error) { if (latest()) fail(error); }
    },
    whenReady,
    async whenIdle() {
      const state = current;
      await whenReady();
      while (true) {
        check(state);
        const before = revision;
        await wait(state, nextFrame());
        check(state);
        if (isBusy() || before !== revision) continue;
        const status = rendererStatus();
        if (status?.state === "error") throw new Error(status.reason || "Renderer failed.");
        if (status?.state !== "active" && status?.state !== "fallback") continue;
        if (status.active === "webgpu") await wait(state, whenWorkDone());
        await wait(state, nextFrame());
        check(state);
        const latest = rendererStatus();
        if (latest?.state === "error") throw new Error(latest.reason || "Renderer failed.");
        if (before === revision && !isBusy() && (latest?.state === "active" || latest?.state === "fallback")) return;
      }
    },
  };
}

/** Select, paint, and release renderer resources, including shared fallbacks. */
function createRendererLifecycle(renderers) {
  let active = null;
  const release = () => {
    for (const renderer of Object.values(renderers)) renderer.destroy?.();
  };

  const select = (name) => {
    if (!Object.hasOwn(renderers, name)) throw new TypeError(`Unknown renderer: ${name}`);
    if (active === name) return;
    if (active !== null) release();
    active = name;
  };

  return {
    select,
    paint(name, request) {
      select(name);
      return renderers[name].paint(request);
    },
    destroy() {
      release();
      active = null;
    },
  };
}

// Owns the persistent DOM surrounding retained raster renderers. Painting,

function ensureRasterSurface({
  container,
  data,
  renderer,
  showRaster,
  showWebGpu,
  showMinimap,
  minimap,
  zoom,
  zoomExtent,
  onZoom,
  onZoomStart,
  onZoomEnd,
}) {
  let currentZoom = zoom;
  // A canvas cannot switch between 2D and WebGPU contexts in place.
  container
    .selectAll("canvas.clusterMapCanvas")
    .filter(function () {
      return this.dataset.renderer && this.dataset.renderer !== renderer;
    })
    .remove();

  const canvas = container
    .selectAll("canvas.clusterMapCanvas")
    .data(showRaster ? [data] : [])
    .join((enter) => {
      const surface = enter
        .append("canvas")
        .attr("class", "clusterMapCanvas")
        .attr("tabindex", 0)
        .attr("aria-label", "Cluster map");
      currentZoom = bindCameraZoom({
        surface,
        zoomExtent,
        onZoom,
        onStart: function () { onZoomStart(this); },
        onEnd: function () { onZoomEnd(this); },
      });
      return surface;
    })
    .attr("data-renderer", renderer);

  if (showWebGpu) {
    canvas.attr("data-webgpu", function () { return this.dataset.webgpu || "initializing"; });
  } else {
    canvas.attr("data-webgpu", null);
  }
  updateCameraZoom(currentZoom, zoomExtent);

  const webgpuOverlay = container
    .selectAll("canvas.clusterMapWebGpuOverlay")
    .data(showWebGpu ? [data] : [])
    .join((enter) =>
      enter
        .append("canvas")
        .attr("class", "clusterMapWebGpuOverlay")
    );
  const overview = container
    .selectAll("canvas.clusterMapMinimap")
    .data(showMinimap ? [data] : [])
    .join((enter) =>
      enter
        .append("canvas")
        .attr("class", "clusterMapMinimap")
        .attr("aria-label", "Cluster map overview")
    );
  overview
    .style("width", showMinimap ? `${minimap.width}px` : null)
    .style("height", showMinimap ? `${minimap.height}px` : null)
    .style("right", showMinimap ? `${minimap.margin}px` : null)
    // The editor is a bottom overlay. Keep navigation independently reachable
    // by anchoring the overview at the chart's top-right corner instead.
    .style("top", showMinimap ? `${minimap.margin}px` : null);

  return { canvas, webgpuOverlay, minimap: overview, zoom: currentZoom };
}

// Raster hit testing returns stable scene IDs, while SVG joins already carry
// source records. Adapt IDs at this boundary so controller actions themselves
// retain one record-based contract across renderers.
function createRasterInteractionBindings({
  interactions,
  getGene,
  getLocus,
}) {
  return {
    interactions: {
      beginClusterDrag: interactions.beginClusterDrag,
      moveClusterDrag: interactions.moveClusterDrag,
      endClusterDrag: interactions.endClusterDrag,
      cancelClusterDrag: interactions.cancelClusterDrag,
      beginLocusDrag: interactions.beginLocusDrag,
      moveLocusDrag: interactions.moveLocusDrag,
      endLocusDrag: interactions.endLocusDrag,
      cancelLocusDrag: interactions.cancelLocusDrag,
      beginLocusTrim: interactions.beginLocusTrim,
      moveLocusTrim: (locusUid, edge, x) =>
        interactions.moveLocusTrim(getLocus(locusUid), edge, x),
      endLocusTrim: (locusUid) => interactions.endLocusTrim(getLocus(locusUid)),
      cancelLocusTrim: interactions.cancelLocusTrim,
    },
    actions: {
      geneClick: (event, geneUid) => interactions.onGeneClick?.(event, getGene(geneUid)),
      activateTreeNode: (nodeUid) => interactions.activateTreeNode?.(nodeUid),
      showTreeActions: interactions.showTreeActions,
      hideTreeActions: interactions.hideTreeActions,
      treeMenu: interactions.showTreeMenu,
      clusterTreeMenu: interactions.showClusterTreeMenu,
      legendColour: interactions.legendColour,
      legendText: interactions.legendText,
      scaleBar: interactions.setScaleBarLength,
      flipLocus: (locusUid) => interactions.flipLocus(getLocus(locusUid)),
      toggleLocusSelection: (locusUid, options) =>
        interactions.toggleLocusSelection(getLocus(locusUid), options),
      toggleClusterSelection: interactions.toggleClusterSelection,
      geneMenu: (event, geneUid) => interactions.showGeneMenu(event, getGene(geneUid)),
      legendMenu: interactions.legendMenu,
      domainLegendMenu: interactions.domainLegendMenu,
    },
  };
}

const styleFields = new Set(["show", "title", "columns", "scale", "cellWidth", "cellHeight", "gap",
  "groups", "markerWidth", "laneGap", "titleFontSize", "columnFontSize", "labelFontSize", "missingColour", "headingRotation", "showColumnLabels", "showKey",
  "cellGap", "cellBorderWidth", "cellBorderColour", "width", "colour", "showYAxisLine", "showXGridLines", "tickStep"]);
const fields = new Set([...styleFields, "values"]);
const fail = (message) => { throw new TypeError(`Invalid annotation operation: ${message}`); };

const isAnnotationOperation = (operation) => typeof operation?.type === "string" && operation.type.startsWith("annotationPanels.");

function normalizeAnnotationOperation(data, operation) {
  const known = new Set((data.annotationPanels || []).map((panel) => panel.uid));
  if (operation.type === "annotationPanels.create") {
    if (!operation.panel || typeof operation.panel.uid !== "string" || !operation.panel.uid.trim() || known.has(operation.panel.uid)) fail("create requires a new, non-empty panel uid.");
    const index = operation.index ?? known.size;
    if (!Number.isInteger(index) || index < 0 || index > known.size) fail("index must be a valid panel insertion position.");
    return { type: operation.type, panel: structuredClone(operation.panel), index };
  }
  if (operation.type === "annotationPanels.reorder") {
    if (!Array.isArray(operation.ids) || operation.ids.length !== known.size || new Set(operation.ids).size !== known.size ||
        operation.ids.some((uid) => !known.has(uid))) fail("reorder must contain every panel uid exactly once.");
    return { type: operation.type, ids: [...operation.ids] };
  }
  if (operation.type === "annotationPanels.delete") {
    if (!Array.isArray(operation.ids) || !operation.ids.length || operation.ids.some((uid) => !known.has(uid))) fail("delete requires existing panel IDs.");
    return { type: operation.type, ids: [...new Set(operation.ids)] };
  }
  if (operation.type === "annotationPanels.updateRows") {
    const panel = data.annotationPanels?.find((panel) => panel.uid === operation.uid);
    if (!panel || panel.type === "groups" || !operation.values || typeof operation.values !== "object" ||
        Array.isArray(operation.values) || !Object.keys(operation.values).length ||
        Object.values(operation.values).some((row) => row !== null && !Array.isArray(row))) fail("updateRows requires a matrix panel and row arrays (or null to remove a row).");
    const clusterIds = new Set(data.clusters.map((cluster) => cluster.uid));
    if (Object.keys(operation.values).some((uid) => !clusterIds.has(uid))) fail("updateRows requires existing cluster IDs.");
    return { type: operation.type, uid: operation.uid, values: structuredClone(operation.values) };
  }
  if (operation.type === "annotationPanels.replaceStyle") {
    if (!known.has(operation.uid) || !operation.style || typeof operation.style !== "object" ||
        Array.isArray(operation.style) || Object.keys(operation.style).some((key) => !styleFields.has(key))) fail("replaceStyle requires an existing panel and supported style fields.");
    return { type: operation.type, uid: operation.uid, style: structuredClone(operation.style) };
  }
  if (operation.type !== "annotationPanels.update") fail(`unsupported type '${operation.type}'.`);
  if (!Array.isArray(operation.ids) || !operation.ids.length || operation.ids.some((uid) => !known.has(uid))) fail("ids must reference existing panels.");
  const changes = operation.changes;
  if (!changes || typeof changes !== "object" || Array.isArray(changes) || !Object.keys(changes).length ||
      Object.keys(changes).some((key) => !fields.has(key))) fail("changes contains unsupported fields.");
  return { type: operation.type, ids: [...new Set(operation.ids)], changes: structuredClone(changes) };
}

function applyAnnotationOperation(data, operation) {
  const panels = data.annotationPanels || [];
  if (operation.type === "annotationPanels.create") {
    data.annotationPanels = [...panels];
    data.annotationPanels.splice(operation.index, 0, structuredClone(operation.panel));
    return;
  }
  if (operation.type === "annotationPanels.delete") {
    data.annotationPanels = panels.filter((panel) => !operation.ids.includes(panel.uid));
    return;
  }
  if (operation.type === "annotationPanels.reorder") {
    const byId = new Map(panels.map((panel) => [panel.uid, panel]));
    data.annotationPanels = operation.ids.map((uid) => byId.get(uid));
    return;
  }
  if (operation.type === "annotationPanels.updateRows") {
    data.annotationPanels = panels.map((panel) => {
      if (panel.uid !== operation.uid) return panel;
      const values = { ...panel.values, ...structuredClone(operation.values) };
      for (const [uid, row] of Object.entries(operation.values)) if (row === null) delete values[uid];
      return { ...panel, values };
    });
    return;
  }
  data.annotationPanels = panels.map((panel) => operation.type === "annotationPanels.replaceStyle"
    ? panel.uid === operation.uid ? {
      ...Object.fromEntries(Object.entries(panel).filter(([key]) => !styleFields.has(key))),
      ...structuredClone(operation.style),
    } : panel
    : operation.ids.includes(panel.uid) ? { ...panel, ...structuredClone(operation.changes) } : panel);
}

function inverseAnnotationOperation(data, operation) {
  if (operation.type === "annotationPanels.create") return [{ type: "annotationPanels.delete", ids: [operation.panel.uid] }];
  if (operation.type === "annotationPanels.reorder") return [{ type: operation.type, ids: (data.annotationPanels || []).map((panel) => panel.uid) }];
  if (operation.type === "annotationPanels.delete") return data.annotationPanels.flatMap((panel, index) =>
    operation.ids.includes(panel.uid) ? [{ type: "annotationPanels.create", panel: structuredClone(panel), index }] : []);
  if (operation.type === "annotationPanels.updateRows") {
    const panel = data.annotationPanels.find((panel) => panel.uid === operation.uid);
    return [{ type: operation.type, uid: panel.uid, values: structuredClone(Object.fromEntries(
      Object.keys(operation.values).map((uid) => [uid, Object.hasOwn(panel.values, uid) ? panel.values[uid] : null]))) }];
  }
  const ids = operation.type === "annotationPanels.replaceStyle" ? [operation.uid] : operation.ids;
  return data.annotationPanels.filter((panel) => ids.includes(panel.uid))
    .flatMap((panel) => [
      { type: "annotationPanels.replaceStyle", uid: panel.uid,
        style: structuredClone(Object.fromEntries(Object.entries(panel).filter(([key]) => styleFields.has(key)))) },
      ...(operation.type === "annotationPanels.update" && Object.hasOwn(operation.changes, "values")
        ? [{ type: "annotationPanels.update", ids: [panel.uid], changes: { values: structuredClone(panel.values) } }] : []),
    ]);
}

// The operation normalizer has already built this private candidate array.
function validateAnnotationChanges(data, panels) {
  if (panels === data.annotationPanels) return;
  validateAnnotationPanels(panels, data.clusters, { previousPanels: data.annotationPanels, tree: data.tree });
}

// Public editing operations deliberately distinguish presentation updates from
// structural group edits. Group membership is exclusive: assigning a gene to
// one group removes it from every other group.
const fieldsForType = {
  "genes.update": new Set(["label", "colour", "name"]),
  "groups.update": new Set(["label", "subtitle", "colour", "hidden"]),
  "loci.update": new Set(["label", "name"]),
  "clusters.update": new Set(["label", "name"]),
  "links.update": editableLinkFields,
};
const structuralGroupTypes = new Set(["groups.create", "groups.delete", "groups.merge", "groups.restore"]);

// Group edits only replace the group lookup; gene/link structure edits also
// invalidate the biological indexes and automatic grouping.
function operationEffects(operations) {
  let reindex = false, rebuildState = false, captureState = false;
  const presentationOnly = Array.isArray(operations) && operations.every((operation) =>
    isAnnotationOperation(operation) || isTreePresentationOperation(operation));
  for (const operation of Array.isArray(operations) ? operations : []) {
    const type = operation?.type;
    if (isTreeTopologyOperation(operation)) rebuildState = true;
    if (type === "genes.delete" || type === "genes.restore") {
      reindex = "data"; rebuildState = true; captureState = true;
    } else if (type === "links.delete" || type === "links.restore") {
      reindex = "data";
    } else if (!reindex && structuralGroupTypes.has(type)) {
      reindex = "groups";
    }
  }
  const featuresOnly = Array.isArray(operations) && operations.every((operation) => ["features.set", "domains.recolour", "domains.update"].includes(operation?.type));
  return { presentationOnly, refilterLinks: !presentationOnly && !featuresOnly, reindex, rebuildState, captureState };
}

function operationError(message) {
  return new TypeError(`Invalid chart operation: ${message}`);
}

function uniqueIds(value, description) {
  if (!Array.isArray(value) || !value.length) {
    throw operationError(`${description} requires a non-empty array`);
  }
  return [...new Set(value)];
}

function validateGeneIds(index, geneIds, description) {
  const ids = uniqueIds(geneIds, description);
  for (const uid of ids) {
    if (!index.geneById.has(uid)) throw operationError(`${description} refers to unknown gene ${uid}`);
  }
  return ids;
}

function validateOptionalGeneIds(index, geneIds, description) {
  if (!Array.isArray(geneIds)) throw operationError(`${description} requires a geneIds array`);
  const ids = [...new Set(geneIds)];
  for (const uid of ids) {
    if (!index.geneById.has(uid)) throw operationError(`${description} refers to unknown gene ${uid}`);
  }
  return ids;
}

function recordsForOperation(index, type) {
  if (type === "genes.update") return index.geneById;
  if (type === "groups.update") return index.groupById;
  if (type === "loci.update") return index.locusById;
  if (type === "links.update") return index.linkById;
  return index.clusterById;
}

function validateUpdate(operation, index, groupIds) {
  const fields = fieldsForType[operation.type];
  if (!fields) return null;
  const ids = uniqueIds(operation.ids, operation.type);
  if (!isPlainObject(operation.changes)) {
    throw operationError(`${operation.type} requires a changes object`);
  }
  const changeKeys = Object.keys(operation.changes);
  if (!changeKeys.length || changeKeys.some((key) => !fields.has(key))) {
    throw operationError(`${operation.type} contains an unsupported field`);
  }
  validateRecordFields(operation.changes, (message) => { throw operationError(`${operation.type} ${message}`); });
  const records = recordsForOperation(index, operation.type);
  for (const uid of ids) {
    if (operation.type === "groups.update") requireKnownGroup(groupIds, uid, operation.type);
    else if (!records.has(uid)) throw operationError(`${operation.type} refers to unknown ID ${uid}`);
  }
  return { type: operation.type, ids, changes: { ...operation.changes } };
}

function requireKnownGroup(groupIds, uid, type) {
  if (!groupIds.has(uid)) throw operationError(`${type} refers to unknown group ${uid}`);
}

function validateStructuralGroupOperation(operation, index, groupIds) {
  switch (operation.type) {
    case "groups.assignGenes": {
      requireKnownGroup(groupIds, operation.groupId, operation.type);
      return { type: operation.type, groupId: operation.groupId, geneIds: validateGeneIds(index, operation.geneIds, operation.type) };
    }
    case "groups.unassignGenes":
      return { type: operation.type, geneIds: validateGeneIds(index, operation.geneIds, operation.type) };
    case "groups.delete": {
      const ids = uniqueIds(operation.ids, operation.type);
      ids.forEach((uid) => requireKnownGroup(groupIds, uid, operation.type));
      ids.forEach((uid) => groupIds.delete(uid));
      return { type: operation.type, ids };
    }
    case "groups.merge": {
      requireKnownGroup(groupIds, operation.targetId, operation.type);
      const sourceIds = uniqueIds(operation.sourceIds, operation.type).filter((uid) => uid !== operation.targetId);
      if (!sourceIds.length) throw operationError(`${operation.type} requires at least one source group other than the target`);
      sourceIds.forEach((uid) => requireKnownGroup(groupIds, uid, operation.type));
      sourceIds.forEach((uid) => groupIds.delete(uid));
      return { type: operation.type, targetId: operation.targetId, sourceIds };
    }
    case "groups.reorder": {
      const ids = uniqueIds(operation.ids, operation.type);
      if (ids.length !== groupIds.size || ids.some((uid) => !groupIds.has(uid))) {
        throw operationError(`${operation.type} must contain every group exactly once`);
      }
      return { type: operation.type, ids };
    }
    case "groups.create": {
      const group = operation.group;
      if (!isPlainObject(group)) throw operationError("groups.create requires a group object");
      if (!isRecordId(group.uid)) throw operationError("groups.create requires a non-empty string or finite numeric group.uid");
      validateRecordFields(group, (message) => { throw operationError(`groups.create ${message}`); });
      if (groupIds.has(group.uid)) throw operationError(`groups.create refers to existing group ${group.uid}`);
      const unsupported = Object.keys(group).filter((key) => !["uid", "label", "subtitle", "colour", "hidden"].includes(key));
      if (unsupported.length) throw operationError("groups.create contains an unsupported group field");
      groupIds.add(group.uid);
      return {
        type: operation.type,
        group: {
          uid: group.uid,
          ...(group.label !== undefined ? { label: group.label } : {}),
          ...(group.subtitle !== undefined ? { subtitle: group.subtitle } : {}),
          ...(group.colour !== undefined ? { colour: group.colour } : {}),
          ...(group.hidden !== undefined ? { hidden: group.hidden } : {}),
        },
        geneIds: operation.geneIds === undefined ? [] : validateOptionalGeneIds(index, operation.geneIds, operation.type),
      };
    }
    default:
      throw operationError(`unsupported type ${String(operation.type)}`);
  }
}

function validateOperation(operation, index, groupIds) {
  if (!operation || typeof operation !== "object") throw operationError("each operation must be an object");
  // History restores retained memberships, including IDs of deleted genes.
  if (operation.type === "groups.restore") {
    if (!Array.isArray(operation.records) || !Array.isArray(operation.removeIds) || operation.removeIds.some((uid) => !isRecordId(uid))) {
      throw operationError("groups.restore requires records and removeIds arrays");
    }
    const restored = new Set(), members = new Set();
    for (const record of operation.records) {
      const group = record?.group;
      if (!Number.isInteger(record?.index) || record.index < 0 || !isPlainObject(group) || !isRecordId(group.uid) ||
          !Array.isArray(group.genes) || group.genes.some((uid) => !isRecordId(uid))) throw operationError("groups.restore contains an invalid record");
      validateRecordFields(group, (message) => { throw operationError(`groups.restore ${message}`); });
      if (restored.has(group.uid)) throw operationError("groups.restore contains duplicate group IDs");
      restored.add(group.uid);
      for (const uid of group.genes) {
        if (members.has(uid)) throw operationError("groups.restore contains duplicate memberships");
        members.add(uid);
      }
    }
    operation.removeIds.forEach((uid) => { requireKnownGroup(groupIds, uid, operation.type); groupIds.delete(uid); });
    restored.forEach((uid) => groupIds.add(uid));
    return structuredClone(operation);
  }
  if (operation.type === "genes.delete") {
    return { type: operation.type, ids: validateGeneIds(index, operation.ids, operation.type) };
  }
  if (operation.type === "links.delete") {
    const ids = uniqueIds(operation.ids, operation.type);
    for (const uid of ids) {
      if (!index.linkById.has(uid)) throw operationError(`${operation.type} refers to unknown link ${uid}`);
    }
    return { type: operation.type, ids };
  }
  // Restore operations are generated by chart history. They deliberately are
  // not part of the documented editing API, but keeping them serializable
  // means undo never needs a full copy of a chart's links or genes.
  if (operation.type === "genes.restore") {
    if (!Array.isArray(operation.records) || !operation.records.length) {
      throw operationError("genes.restore requires records");
    }
    return {
      type: operation.type,
      records: operation.records.map(({ locusId, index: position, gene }) => {
        if (!index.locusById.has(locusId) || !gene || typeof gene !== "object") {
          throw operationError("genes.restore contains an invalid record");
        }
        return { locusId, index: Math.max(0, Math.trunc(position) || 0), gene: structuredClone(gene) };
      }),
    };
  }
  if (operation.type === "links.restore") {
    if (!Array.isArray(operation.records) || !operation.records.length) {
      throw operationError("links.restore requires records");
    }
    return {
      type: operation.type,
      records: operation.records.map(({ index: position, link }) => {
        if (!link || typeof link !== "object") throw operationError("links.restore contains an invalid record");
        return { index: Math.max(0, Math.trunc(position) || 0), link: structuredClone(link) };
      }),
    };
  }
  return validateUpdate(operation, index, groupIds) || validateStructuralGroupOperation(operation, index, groupIds);
}

function removeGenesFromGroups(groups, geneIds) {
  const genes = new Set(geneIds);
  groups.forEach((group) => {
    group.genes = (group.genes || []).filter((uid) => !genes.has(uid));
  });
}

function assignGenes(groups, groupId, geneIds) {
  removeGenesFromGroups(groups, geneIds);
  const group = groups.find((candidate) => candidate.uid === groupId);
  group.genes = [...new Set([...(group.genes || []), ...geneIds])];
}

function applyOperation(data, index, operation, preparedLinks = null) {
  if (operation.type === "domains.update") {
    const domain = index.geneById.get(operation.geneId).domains[operation.index];
    for (const [key, value] of Object.entries(operation.changes)) {
      if (value === null) delete domain[key]; else domain[key] = value;
    }
    return;
  }
  if (operation.type === "domains.recolour") {
    for (const { geneId, index: position } of operation.targets) {
      const domain = index.geneById.get(geneId).domains[position];
      if (operation.colour == null) delete domain.colour; else domain.colour = operation.colour;
    }
    return;
  }
  if (operation.type === "features.set") {
    index.locusById.get(operation.locusId).features = structuredClone(operation.features);
    return;
  }
  const updateRecords = fieldsForType[operation.type] && recordsForOperation(index, operation.type);
  if (updateRecords) {
    if (operation.type === "links.update") {
      data.links = preparedLinks;
      index.linkById = data.links;
      index.linksByGeneId = index.linksByGeneId.withStore(data.links);
      index.linksByLocusId = index.linksByLocusId.withStore(data.links);
      if (index.linksByClusterPair.withStore) index.linksByClusterPair = index.linksByClusterPair.withStore(data.links);
      return;
    }
    operation.ids.forEach((uid) => Object.assign(updateRecords.get(uid), operation.changes));
    return;
  }
  switch (operation.type) {
    case "genes.delete": {
      const ids = new Set(operation.ids);
      data.clusters.forEach((cluster) => cluster.loci.forEach((locus) => {
        locus.genes = locus.genes.filter((gene) => !ids.has(gene.uid));
      }));
      return;
    }
    case "genes.restore": {
      const loci = index.locusById;
      for (const { locusId, index: position, gene } of operation.records) {
        const locus = loci.get(locusId);
        locus.genes.splice(Math.min(position, locus.genes.length), 0, structuredClone(gene));
      }
      return;
    }
    case "links.delete": {
      data.links = preparedLinks;
      return;
    }
    case "links.restore":
      data.links = preparedLinks;
      return;
    case "groups.assignGenes":
      assignGenes(data.groups, operation.groupId, operation.geneIds);
      return;
    case "groups.unassignGenes":
      removeGenesFromGroups(data.groups, operation.geneIds);
      return;
    case "groups.create":
      removeGenesFromGroups(data.groups, operation.geneIds);
      data.groups.push({ ...operation.group, genes: [...operation.geneIds] });
      return;
    case "groups.delete": {
      const ids = new Set(operation.ids);
      data.groups = data.groups.filter((group) => !ids.has(group.uid));
      return;
    }
    case "groups.restore": {
      const ids = new Set([...operation.removeIds, ...operation.records.map(({ group }) => group.uid)]);
      data.groups = data.groups.filter((group) => !ids.has(group.uid));
      for (const { index: position, group } of [...operation.records].sort((a, b) => a.index - b.index)) {
        data.groups.splice(Math.min(position, data.groups.length), 0, structuredClone(group));
      }
      return;
    }
    case "groups.merge": {
      const target = data.groups.find((group) => group.uid === operation.targetId);
      const sourceIds = new Set(operation.sourceIds);
      const sourceGenes = data.groups.filter((group) => sourceIds.has(group.uid)).flatMap((group) => group.genes || []);
      target.genes = [...new Set([...(target.genes || []), ...sourceGenes])];
      data.groups = data.groups.filter((group) => !sourceIds.has(group.uid));
      return;
    }
    case "groups.reorder": {
      const groups = new Map(data.groups.map((group) => [group.uid, group]));
      data.groups = operation.ids.map((uid) => groups.get(uid));
      return;
    }
  }
}

function inverseOperation(data, index, operation) {
  if (operation.type === "domains.update") {
    const domain = index.geneById.get(operation.geneId).domains[operation.index];
    return [{ type: "domains.update", geneId: operation.geneId, index: operation.index,
      changes: Object.fromEntries(Object.keys(operation.changes).map((key) => [key, domain[key] ?? null])) }];
  }
  if (operation.type === "domains.recolour") return operation.targets.map(({ geneId, index: position }) => ({
    type: "domains.recolour", targets: [{ geneId, index: position }], colour: index.geneById.get(geneId).domains[position].colour ?? null,
  }));
  if (operation.type === "features.set") return [{ type: "features.set", locusId: operation.locusId,
    features: structuredClone(index.locusById.get(operation.locusId).features || []) }];
  if (operation.type.startsWith("groups.") && !["groups.reorder", "groups.update"].includes(operation.type)) {
    const affected = new Set(operation.ids || operation.removeIds || []);
    if (operation.type === "groups.create") affected.add(operation.group.uid);
    if (operation.type === "groups.assignGenes") affected.add(operation.groupId);
    if (operation.type === "groups.merge") {
      affected.add(operation.targetId);
      operation.sourceIds.forEach((uid) => affected.add(uid));
    }
    if (operation.type === "groups.restore") operation.records.forEach(({ group }) => affected.add(group.uid));
    const genes = new Set(operation.geneIds);
    for (const group of data.groups) if (group.genes.some((uid) => genes.has(uid))) affected.add(group.uid);
    const records = data.groups.flatMap((group, position) => affected.has(group.uid)
      ? [{ index: position, group: structuredClone(group) }] : []);
    const existing = new Set(records.map(({ group }) => group.uid));
    return [{ type: "groups.restore", records, removeIds: [...affected].filter((uid) => !existing.has(uid)) }];
  }
  const records = fieldsForType[operation.type] && recordsForOperation(index, operation.type);
  if (records) {
    const fields = Object.keys(operation.changes);
    return operation.ids.map((uid) => {
      const record = records.get(uid);
      return {
        type: operation.type,
        ids: [record.uid],
        changes: Object.fromEntries(fields.map((field) => [field, structuredClone(record[field])])),
      };
    });
  }
  if (operation.type === "genes.delete") {
    const removed = new Set(operation.ids);
    return [{
      type: "genes.restore",
      records: data.clusters.flatMap((cluster) => cluster.loci.flatMap((locus) => locus.genes
        .map((gene, position) => removed.has(gene.uid) && { locusId: locus.uid, index: position, gene: structuredClone(gene) })
        .filter(Boolean))),
    }];
  }
  if (operation.type === "genes.restore") {
    return [{ type: "genes.delete", ids: operation.records.map(({ gene }) => gene.uid) }];
  }
  if (operation.type === "links.delete") {
    const records = operation.ids.map((uid) => index.linkById.restoreRecord(uid)).sort((a, b) => a.index - b.index);
    return [{ type: "links.restore", records }];
  }
  if (operation.type === "links.restore") {
    return [{ type: "links.delete", ids: operation.records.map(({ link }) => link.uid) }];
  }
  if (operation.type === "groups.reorder") {
    return [{ type: "groups.reorder", ids: data.groups.map((group) => group.uid) }];
  }
  return [];
}

/**
 * Validate then apply a serializable batch of chart edits. Structural group
 * edits are validated against a virtual group ID set first, so a malformed
 * later operation cannot leave earlier records partially modified.
 */
function applyChartOperations(data, index, operations, treeConfig = {}) {
  if (!Array.isArray(operations) || !operations.length) {
    throw operationError("operations must be a non-empty array");
  }
  const originalIndex = index;
  const featureDraft = operations.some((operation) => operation?.type === "features.set")
    ? new Map([...index.locusById].map(([uid, locus]) => [uid, locus.features || []])) : null;
  const groupIds = new Set(index.groupById.keys());
  // Track only IDs changed in the batch, never copy the full link index.
  const presence = (records) => {
    const changed = new Map();
    return { has: (uid) => changed.has(uid) ? changed.get(uid) : records.has(uid),
      set: (uid, present) => changed.set(uid, present) };
  };
  const genePresence = presence(index.geneById), linkPresence = presence(index.linkById);
  const validationIndex = { ...index, geneById: genePresence, linkById: linkPresence };
  const annotationDraft = { annotationPanels: data.annotationPanels, clusters: data.clusters };
  const domainDraft = new Map();
  const applied = operations.map((operation) => {
    if (operation?.type === "domains.update") {
      const { geneId, index: position, changes } = operation, gene = index.geneById.get(geneId);
      if (!genePresence.has(geneId) || !gene || !Number.isSafeInteger(position) || position < 0 || !gene.domains?.[position]) throw operationError("domains.update requires a known domain");
      if (!isPlainObject(changes) || !Object.keys(changes).length || Object.keys(changes).some((key) => !["start", "end", "name", "accession", "source", "colour", "hidden"].includes(key))) throw operationError("domains.update contains an unsupported field");
      const key = JSON.stringify([geneId, position]);
      const next = { ...(domainDraft.get(key) || gene.domains[position]), ...changes };
      if (next.hidden === null) delete next.hidden;
      const bio = gene.bio || gene, length = bio.end - bio.start;
      if (!Number.isSafeInteger(next.start) || !Number.isSafeInteger(next.end) || next.start < 0 || next.start >= next.end || next.end > length) throw operationError("domains.update requires 0 <= start < end <= gene length");
      if (next.source != null && (typeof next.source !== "string" || !next.source.trim())) throw operationError("domains.update source must be nonempty text or null");
      if (next.accession != null && typeof next.accession !== "string") throw operationError("domains.update accession must be text or null");
      validateRecordFields(next, (message) => { throw operationError(`domains.update ${message}`); });
      domainDraft.set(key, next);
      return { type: operation.type, geneId, index: position, changes: { ...changes } };
    }
    if (operation?.type === "domains.recolour") {
      if (!Array.isArray(operation.targets) || !operation.targets.length) throw operationError("domains.recolour requires targets");
      if (operation.colour !== null && typeof operation.colour !== "string") throw operationError("domains.recolour requires a colour or null");
      validateRecordFields({ colour: operation.colour }, (message) => { throw operationError(`domains.recolour ${message}`); });
      const seen = new Set();
      const targets = operation.targets.map(({ geneId, index: position }) => {
        const gene = index.geneById.get(geneId), key = JSON.stringify([geneId, position]);
        if (!genePresence.has(geneId) || !gene || !Number.isSafeInteger(position) || position < 0 || !gene.domains?.[position] || seen.has(key)) throw operationError("domains.recolour contains an invalid or duplicate target");
        seen.add(key); return { geneId, index: position };
      });
      return { type: operation.type, targets, colour: operation.colour };
    }
    if (operation?.type === "features.set") {
      const locus = index.locusById.get(operation.locusId);
      if (!locus || !Array.isArray(operation.features)) throw operationError("features.set requires a known locus and features array");
      const features = structuredClone(operation.features), seen = new Set();
      for (const feature of features) {
        if (!isPlainObject(feature) || !isRecordId(feature.uid) || seen.has(feature.uid)) throw operationError("features.set requires unique feature IDs");
        seen.add(feature.uid);
        validateRecordFields(feature, (message) => { throw operationError(`features.set ${message}`); });
        validateMarkerFields(feature, (message) => { throw operationError(`features.set ${message}`); });
        const role = sbolRole(feature.role), bio = locus.bio || locus;
        if (!role || !Number.isFinite(feature.start) || !Number.isFinite(feature.end) || feature.start < bio.start || feature.end > bio.end || feature.end < feature.start ||
          ![-1, 0, 1].includes(feature.strand) || ((role === "promoter" || role === "transcription_start_site") && feature.strand === 0)) {
          throw operationError("features.set contains an invalid role, position or strand");
        }
      }
      featureDraft.set(operation.locusId, features);
      return { type: operation.type, locusId: operation.locusId, features };
    }
    if (isTreeOperation(operation)) return normalizeTreeOperation(data.tree, operation);
    if (isAnnotationOperation(operation)) {
      const normalized = normalizeAnnotationOperation(annotationDraft, operation);
      applyAnnotationOperation(annotationDraft, normalized);
      return normalized;
    }
    const normalized = validateOperation(operation, validationIndex, groupIds);
    const [kind, action] = normalized.type.split(".");
    const records = kind === "genes" ? genePresence : kind === "links" ? linkPresence : null;
    if (records && action === "delete") normalized.ids.forEach((uid) => records.set(uid, false));
    if (records && action === "restore") {
      const key = kind === "genes" ? "gene" : "link";
      for (const record of normalized.records) {
        const uid = record[key].uid;
        if (!isRecordId(uid) || records.has(uid)) {
          throw operationError(`${kind}.restore can only restore deleted ${kind}; invalid or existing ID ${uid}`);
        }
        records.set(uid, true);
      }
    }
    return normalized;
  });
  const featureIds = new Set();
  for (const features of featureDraft?.values() || []) for (const feature of features) {
    if (featureIds.has(feature.uid)) throw operationError(`duplicate feature ID ${feature.uid}`);
    featureIds.add(feature.uid);
  }
  validateTreeOperationBatch(data.tree, applied, treeConfig, data.clusters);
  validateAnnotationChanges(data, annotationDraft.annotationPanels);
  // Preflight the entire link batch before any chart data is mutated.
  let links = index.linkById;
  const preparedLinks = new Map();
  for (const operation of applied) {
    if (operation.type === "links.update") links = links.withUpdates(operation.ids.map((uid) => ({ uid, changes: operation.changes })));
    else if (operation.type === "links.delete") links = links.withDeleted(operation.ids);
    else if (operation.type === "links.restore") links = links.withRestored(operation.records);
    else continue;
    preparedLinks.set(operation, links);
  }
  // Internal callers may supply raw records; the index already normalized them.
  if (!(data.links instanceof CompactLinkStore) && applied.some(({ type }) => type.startsWith("links."))) data.links = index.linkById;
  const hasStructuralGroupEdit = applied.some((operation) => !["groups.update", "groups.restore"].includes(operation.type) && operation.type.startsWith("groups."));
  let compactLinksChanged = false;
  const inverse = [];
  for (const operation of applied) {
    if (isAnnotationOperation(operation)) {
      inverse.unshift(...inverseAnnotationOperation(data, operation));
      applyAnnotationOperation(data, operation);
      continue;
    }
    if (isTreeOperation(operation)) {
      inverse.unshift(inverseTreeOperation(data.tree, operation));
      applyTreeOperation(data.tree, operation);
      continue;
    }
    inverse.unshift(...inverseOperation(data, index, operation));
    applyOperation(data, index, operation, preparedLinks.get(operation));
    if (operation.type === "genes.delete" || operation.type === "genes.restore") {
      // Subsequent edits need the new records; the link indexes are unchanged.
      index = { ...index, geneById: new Map(data.clusters.flatMap((cluster) => cluster.loci
        .flatMap((locus) => locus.genes.map((gene) => [gene.uid, gene])))) };
    }
    if (operation.type === "links.delete" || operation.type === "links.restore") {
      // Later edits need current link order, but not the full adjacency index.
      index.linkById = data.links;
      compactLinksChanged = true;
    }
    if (structuralGroupTypes.has(operation.type)) index.groupById = new Map(data.groups.map((group) => [group.uid, group]));
  }
  // Link-derived grouping is useful for an untouched chart, but a deliberate
  // membership edit makes the user's group assignments authoritative.
  if (hasStructuralGroupEdit) data.config = { ...(data.config || {}), updateGroups: false };
  // Compact edits update the chart-owned index in place. Rebuild its full
  // adjacency once after the transaction; retained views keep their old store.
  if (compactLinksChanged) Object.assign(originalIndex, createChartIndex(data));
  return { data, operations: applied, inverse, effects: operationEffects(applied),
    indexPrepared: compactLinksChanged };
}

function automaticGroups(data) { return data?.config?.updateGroups !== false; }

// Group operations replace membership arrays, so history can share them while
// keeping the mutable group records independent of subsequent edits.
function copyGroups(groups) { return groups.map((group) => ({ ...group })); }

function refreshGroups(data, index, derive = automaticGroups(data)) {
  if (derive) {
    // Deleted genes retain their links, but dangling endpoints cannot group.
    data.groups = createLinkGroups(data.links, data.groups, index.geneById);
  } else data.groups ??= [];
  index.groupById = new Map(data.groups.map((group) => [group.uid, group]));
}

// Own chart records, indexes, edit history and reversible tree previews.
function createChartModel() {
  let data = null, index = null, interactionBefore = null, treePreview = null;
  const snapshots = createChartStateSerializer(), history = [], future = [];
  const stacks = (direction) => direction === "undo" ? [history, future] : [future, history];

  return {
    get data() { return data; },
    get index() { return index; },
    snapshots,
    get hasTreePreview() { return treePreview !== null; },
    previewTree(operations, config) {
      const undo = inverseTreeOperation(data.tree);
      applyChartOperations(data, index, operations, config);
      treePreview = { tree: data.tree, undo };
    },
    previewTreeCut(cut) {
      const tree = data.tree;
      treePreview ??= { tree, undo: inverseTreeOperation(tree) };
      tree.presentation = { ...tree.presentation, collapseCut: { ...tree.presentation?.collapseCut, ...cut } };
      invalidateTreePresentation(tree);
    },
    cancelTreePreview() {
      if (!treePreview) return false;
      if (data?.tree === treePreview.tree) applyTreeOperation(data.tree, treePreview.undo);
      treePreview = null;
      return true;
    },
    committedTree() {
      if (!treePreview || !data?.tree) return data?.tree;
      const tree = structuredClone(data.tree);
      applyTreeOperation(tree, treePreview.undo);
      return tree;
    },
    prepare(nextData, previousState, state = null, { preserveGroups = false } = {}) {
      const nextIndex = createChartIndex(nextData);
      // Supplied groups are already authoritative at the input boundary.
      // An empty input still requests automatic groups, except on restore.
      refreshGroups(nextData, nextIndex, !preserveGroups && !nextData.groups?.length && automaticGroups(nextData));
      return { data: nextData, index: nextIndex, state: state || createChartState(nextData, previousState) };
    },
    install(prepared) {
      data = prepared.data; index = prepared.index; interactionBefore = treePreview = null;
      snapshots.reset(data);
    },
    clear() { data = index = interactionBefore = treePreview = null; snapshots.reset(); },
    historyStatus() { return { canUndo: history.length > 0, canRedo: future.length > 0 }; },
    clearHistory() { history.length = future.length = 0; interactionBefore = null; },
    beginInteraction(state) {
      if (!interactionBefore && state && data) interactionBefore = snapshots.serialize(state, data);
    },
    cancelInteraction() { interactionBefore = null; },
    finishInteraction(state) {
      const before = interactionBefore;
      interactionBefore = null;
      if (!before || !state || !data) return null;
      const after = snapshots.serialize(state, data);
      return JSON.stringify(before) === JSON.stringify(after) ? null : { kind: "state", undo: before, redo: after };
    },
    commit(change) {
      if (!change) return;
      const previous = history.at(-1);
      if (change.mergeKey && previous?.mergeKey === change.mergeKey && change.kind === "patch" && previous.kind === "patch") {
        previous.redo = change.redo;
        if (change.redoGroups) previous.redoGroups = change.redoGroups;
        future.length = 0;
        return;
      }
      history.push(change);
      if (history.length > 100) history.shift();
      future.length = 0;
    },
    peek(direction) { return stacks(direction)[0].at(-1); },
    completeReplay(direction) { const [source, target] = stacks(direction); target.push(source.pop()); },
    applyPatch(operations, currentState, treeConfig, { record = true, automaticGroups: restoreAutomatic, state = null, groups = null } = {}) {
      const impact = operationEffects(operations);
      // In-place edits invalidate the cached biological defaults.
      if (!impact.presentationOnly) snapshots.reset();
      const groupsAutomaticBefore = automaticGroups(data);
      const groupsBefore = record && impact.reindex === "data" && groupsAutomaticBefore ? copyGroups(data.groups) : null;
      const undoState = record && impact.captureState ? snapshots.serialize(currentState, data) : null;
      const result = applyChartOperations(data, index, operations, treeConfig);
      const restoringAutomatic = restoreAutomatic !== undefined && restoreAutomatic !== automaticGroups(data);
      if (restoringAutomatic) data.config = { ...(data.config || {}), updateGroups: restoreAutomatic };
      const groupsAutomaticAfter = automaticGroups(data);
      const refreshAutomatic = groupsAutomaticAfter && (restoringAutomatic || !groupsAutomaticBefore);
      let stateChanged = false, nextState = currentState;
      if (!result.effects.presentationOnly || restoringAutomatic) {
        if (result.effects.reindex === "data" && !result.indexPrepared) index = createChartIndex(data);
        if (groups) {
          data.groups = copyGroups(groups);
          refreshGroups(data, index, false);
        } else if (result.effects.reindex || refreshAutomatic) {
          refreshGroups(data, index, groupsAutomaticAfter && (result.effects.reindex === "data" || refreshAutomatic));
        }
        if (result.effects.rebuildState) {
          nextState = createChartState(data, currentState);
          stateChanged = true;
        }
        snapshots.reset(data);
      }
      if (state) { nextState = chartStateFromSnapshot(data, state); stateChanged = true; }
      return { ...result, state: nextState, stateChanged, restoringAutomatic,
        effects: { ...result.effects,
          presentationOnly: result.effects.presentationOnly && !restoringAutomatic,
          refilterLinks: result.effects.refilterLinks || restoringAutomatic },
        history: record ? { kind: "patch", undo: result.inverse, redo: result.operations,
          groupsAutomaticBefore, groupsAutomaticAfter,
          ...(groupsBefore && groupsAutomaticAfter ? { undoGroups: groupsBefore, redoGroups: copyGroups(data.groups) } : {}),
          ...(undoState ? { undoState } : {}) } : null };
    },
  };
}

let nextChartInstance = 0;
const previousConfigPatch = (config, patch) => Object.fromEntries(
  Object.entries(patch || {})
    .filter(([key]) => Object.hasOwn(config || {}, key))
    .map(([key, value]) => [key,
      isPlainObject(value) && isPlainObject(config[key])
        ? previousConfigPatch(config[key], value)
        : clonePlainValue(config[key]),
    ])
);

function clusterMap() {
  /* A ClusterMap plot. */

  let container = null;
  const figureSurface = createFigureSurface();
  function updateFigureSurface() {
    if (container) figureSurface.update(container, runtime.getScene(), runtime.renderConfig,
      plotData?.tree, getCamera(chartState), playback.preview);
  }
  let themeMedia = null;
  let fontSet = null;
  function fontsChanged() {
    if (!container || !model.data) return;
    runtime.invalidateTextMetrics();
    sceneCommit = null;
    if (retainedOverlay?.isOpen) updateFromOverlayMenu(() => redraw({ animate: false }));
    else redraw({ animate: false });
  }
  let uiAppearance = "auto";
  function refreshUiAppearance() {
    applyTheme(container?.node(), uiAppearance);
    emitChange({ type: "theme.change", theme: resolveTheme(uiAppearance).mode });
  }
  function systemThemeChanged() {
    if (uiAppearance === "auto") refreshUiAppearance();
  }
  let zoom = null;
  let canvasZoom = null;
  let hasInitialView = false;
  let chartState = null;
  let canvasHoverLocusUid = null;
  let sceneCommit = null;
  let rasterCanvas = null, overlayCanvas = null, minimapCanvas = null;
  const collapseLineOverlay = createCollapseLineOverlay();
  function paintCollapseLine(refresh = false) {
    collapseLineOverlay.paint({ host: container?.node(),
      surface: isRasterRenderer(runtime.config.plot.renderer) ? rasterCanvas : null,
      tree: plotData?.tree, scene: runtime.getScene(), config: runtime.renderConfig,
      cut: (model.hasTreePreview ? model.data?.tree : plotData?.tree)?.presentation?.collapseCut,
      preview: model.hasTreePreview, camera: getCamera(chartState), refresh });
  }
  const model = createChartModel();
  let plotData = null, plotIndex = null;
  let plotDataDirty = true, organization = null;
  const displayClusterOrder = () => {
    const ids = new Set(plotData.clusters.map((cluster) => cluster.uid));
    const order = organization?.order || getClusterOrder(chartState), known = new Set(order);
    return [...order.filter((uid) => ids.has(uid)), ...plotData.clusters.map((cluster) => cluster.uid).filter((uid) => !known.has(uid))];
  };
  let figureMeasurementContext = null;
  const plotSelection = createPlotSelection({
    getIndex: () => plotIndex || model.index, getSourceIndex: () => model.index,
    getState: () => chartState, getOrder: displayClusterOrder,
  });
  let disposeRasterInteraction = () => {};
  let rasterHitSurface = null;
  let retainedOverlay = null;
  let treeNodeActions = null, organizationControls = null;
  function updateOrganizationControls() {
    if (!container || !organization) { organizationControls?.dispose(); organizationControls = null; return; }
    organizationControls ||= createOrganizationControls(container.node(), (id) =>
      my.expandOrganizationGroup(id, !organization.expanded.includes(id)));
    organizationControls.update({ view: organization, scene: runtime.getScene(), camera: getCamera(chartState),
      config: runtime.renderConfig, surface: chartSurface(), clusters: model.data.clusters, excluded: chartState.excludedClusters });
  }
  let updatingOverlayMenu = false;
  function updateFromOverlayMenu(action) {
    const previous = updatingOverlayMenu;
    updatingOverlayMenu = true;
    try { return action(); }
    finally { updatingOverlayMenu = previous; }
  }
  const changeListeners = new Set();
  const completion = createRenderCompletion({
    isAttached: () => Boolean(container?.node()?.isConnected),
    isBusy: () => {
      if (playback.busy) return true;
      const svg = container?.node()?.querySelector("svg.clusterMap");
      return Boolean(svg && [svg, ...svg.querySelectorAll("*")].some((node) =>
        node.__transition && Object.keys(node.__transition).length));
    },
    rendererStatus: () => my.rendererStatus(),
    whenWorkDone: () => webgpuBackend.whenWorkDone(),
  });
  const stateSnapshots = model.snapshots;
  const runtime = createChartRuntime({ idPrefix: `chart-${nextChartInstance++}-`,
    measureText: (text, { textBaseline = "alphabetic", ...style }) => {
      if (!container) return null;
      figureMeasurementContext ||= container.node().ownerDocument.createElement("canvas").getContext("2d");
      const context = figureMeasurementContext;
      context.save();
      context.font = textFont(style);
      context.textAlign = "left"; context.textBaseline = textBaseline;
      const metrics = context.measureText(text);
      context.restore();
      return metrics;
    },
  });
  const canvasBackend = createCanvasBackend();
  const webgpuBackend = createWebGpuBackend({ paintFallback: canvasBackend.paint,
    onStatus: () => { if (container && runtime.config.plot.renderer === "webgpu") {
      emitChange({ type: "renderer.change", renderer: my.rendererStatus() });
      completion.schedule();
    } } });
  const playback = createScenePlayback({
    canvasBackend, paint: paintScene,
    canPaint: () => Boolean(container && runtime.getScene()),
    options: () => ({ renderer: runtime.config.plot.renderer, duration: runtime.config.plot.transitionDuration,
      alignLabels: runtime.config.cluster.alignLabels, labelWidthFor: runtime.measureClusterLabel,
      labelTextFor: runtime.locusTextForCluster }),
    prepareFlip: (locus, sourceScene) => runtime.updateScene(plotData, { sourceScene, changes: { loci: [locus.uid] } }),
    commitFlip: commitInteractionState,
    setGpuScene: (scene, sourceScene) => webgpuBackend.setScene(scene, { sourceScene, scales: runtime.scales, config: runtime.renderConfig }),
    onFlipComplete: (scene) => rasterMinimap.schedule(scene),
  });
  const editingUi = createPlotEditingUi({
    chart: my, getData: () => model.data, getScene: () => runtime.getScene(), getPreview: () => playback.preview,
    getCamera: () => chartState && getCamera(chartState), getConfig: () => runtime.renderConfig,
    isBusy: () => isDragging(chartState) || Boolean(playback.animation),
    otherMenuOpen: () => Boolean(retainedOverlay?.isOpen), hideTreeActions: () => treeNodeActions?.hide(),
  });
  const rendererLifecycle = createRendererLifecycle({
    svg: { paint: renderSvg, destroy: () => container?.selectAll("svg.clusterMap *").interrupt() },
    canvas: canvasBackend,
    webgpu: webgpuBackend,
  });
  const rasterMotion = createRasterMotion({
    schedulePaint: () => playback.schedulePaint(),
    getCamera: () => getCamera(chartState),
    getRenderer: () => runtime.config.plot.renderer,
    getAdaptiveResolution: () => runtime.config.plot.adaptiveResolution,
  });
  const rasterMinimap = createRasterMinimap({
    getView: () => ({ minimap: minimapCanvas, surface: rasterCanvas, zoom: canvasZoom,
      camera: chartState && getCamera(chartState), tree: plotData?.tree,
      config: runtime.renderConfig, scales: runtime.scales }),
    measureBounds: (scene) => figureSurface.bounds(container.node(), scene, runtime.renderConfig, plotData.tree),
    beginMotion: rasterMotion.begin, endMotion: rasterMotion.end,
  });
  const anchorGene = (gene, { flipMismatchedLoci = false, position = "centre" } = {}) => {
    beginInteractionState();
    const sourceScene = runtime.getScene();
    const result = runtime.anchorGene(gene, { flipMismatchedLoci, position });
    const { changes, flippedLoci } = result;
    if (sourceScene && (changes.length || flippedLoci.size)) {
      sceneCommit = {
        sourceScene,
        changes: { loci: [...flippedLoci], clusters: changes.map(({ clusterUid }) => clusterUid) },
      };
    }
    redraw({ flippedLoci: [...flippedLoci] });
    commitInteractionState();
    return result;
  };
  const interactionController = createInteractionController({
    clusterRows: () => runtime.scales.y.range(),
    getClusterOrder: displayClusterOrder,
    getClusterPosition: (uid) => runtime.getScene().clusters.get(uid).y,
    getTree: () => plotData?.tree || null,
    getLocusOffset: (uid) => getLocusOffset(chartState, uid),
    selectedLocusIds: () => [...plotSelection.locusIds],
    selectedClusterIds: () => plotSelection.clusterIds,
    setDragging: (dragging) => {
      if (dragging) beginInteractionState();
      setDragging(chartState, dragging);
    },
    previewClusterDrag: (uid, position, order, positions = new Map([[uid, position]])) => {
      if (organization) return;
      playback.cancelCommit();
      for (const [clusterUid, clusterPosition] of positions) {
        setPreviewClusterPosition(chartState, clusterUid, clusterPosition);
      }
      if (order) setPreviewClusterOrder(chartState, order);
      if (runtime.getScene()) {
        playback.preview = createClusterDragPreview(runtime.getScene(), {
          clusterUid: uid,
          position,
          positions,
          order: displayClusterOrder(),
          rows: runtime.scales.y.range(),
        });
        playback.schedulePaint();
        return;
      }
      redraw({ animate: false });
    },
    commitClusterOrder: () => {
      const sourceScene = runtime.getScene();
      const preview = playback.preview?.type === "cluster-drag" ? playback.preview : null;
      // A plain label click starts a drag too. Repainting on release can replace
      // the text under the pointer before the browser dispatches its click.
      if (!preview) { commitInteractionState(); return; }
      const order = displayClusterOrder();
      const rows = runtime.scales.y.range();
      if (sourceScene) sceneCommit = { sourceScene, changes: {} };
      commitPreviewClusterOrder(chartState);
      const lockedSubtrees = new Set(Object.entries(model.data.tree?.presentation?.subtrees || {})
        .filter(([, entry]) => entry.rowsCollapsed).map(([uid]) => uid));
      const treeOrder = setTreeClusterOrder(model.data.tree, order, {
        partial: chartState.excludedClusters.size > 0 || lockedSubtrees.size > 0, lockedSubtrees,
      });
      if (treeOrder) chartState.clusterOrder = treeOrder;
      plotDataDirty = true;
      if (sourceScene && isRasterRenderer(runtime.config.plot.renderer)) {
        // Paint the destination row once before the committed projection runs.
        // This avoids a release-time blank/stale frame while a large chart is
        // rebuilding its authoritative scene and indexes.
        playback.preview = createClusterDragPreview(sourceScene, {
          clusterUid: preview.clusterUid,
          position: rows[order.indexOf(preview.clusterUid)],
          order,
          rows,
        });
        playback.schedulePaint();
        playback.deferCommit(() => {
          playback.cancel();
          redraw({ animate: false });
        });
        commitInteractionState();
        return;
      }
      playback.cancel();
      redraw({ animate: false });
      commitInteractionState();
    },
    previewLocusOffsets: (offsets) => {
      for (const [uid, offset] of offsets) setPreviewLocusOffset(chartState, uid, offset);
      if (runtime.getScene()) {
        playback.preview = createLocusOffsetsPreview(runtime.getScene(), offsets, {
          alignLabels: runtime.config.cluster.alignLabels,
        });
        playback.schedulePaint();
        return;
      }
      redraw({ animate: false });
    },
    commitLocusOffset: (ids) => {
      const loci = Array.isArray(ids) ? ids : [ids];
      commitLocusEdit(loci, () => {
        for (const uid of loci) commitPreviewLocusOffset(chartState, uid);
      });
    },
    previewLocusTrim: (locus, edge, position) => {
      const result = previewLocusTrim(chartState, locus, {
        edge,
        position,
        // Pointer positions are in chart-world space. Gene-state boundaries
        // are locus-local, so project them through the locus and cluster
        // translations as well; otherwise trimming drifts after anchoring or
        // dragging a locus horizontally.
        coordinateFor: (coordinate) =>
          runtime.scales.x(coordinate) +
          runtime.scales.locus(locus.uid) +
          runtime.scales.offset(locus.clusterUid),
        scaleGenes: runtime.config.plot.scaleGenes,
      });
      if (runtime.getScene()) {
        // Updating scales is inexpensive and gives the sparse projection the
        // packed x offsets for this temporary locus state. Deliberately avoid
        // rebuilding data, indexes, or the complete scene until release.
        runtime.updateScales(plotData, { geometryOnly: true });
        playback.preview = createLocusTrimPreview(runtime.getScene(), locus.uid, result.state, {
          localXFor: runtime.scales.locus,
          scaleX: runtime.scales.x,
          alignLabels: runtime.config.cluster.alignLabels,
          shape: runtime.config.gene.shape,
          trimIndicatorStyle: runtime.config.locus.trimIndicators,
          clusterLabelText: runtime.locusTextForCluster(locus.clusterUid),
          labelWidthFor: runtime.measureClusterLabel,
        });
        playback.schedulePaint();
        return result;
      }
      redraw({ animate: false, synchronize: false });
      return result;
    },
    commitLocusTrim: (locus) => {
      commitLocusEdit([locus.uid], () => {
        finalizeLocusTrim(chartState, locus);
        commitPreviewLocusState(chartState, locus);
      });
    },
    cancelInteraction: () => model.cancelInteraction(),
    flipLocus: (locus) => {
      // Do not mutate retained geometry while its flip is in flight.
      if (playback.flip && playback.flip.renderer !== "canvas") return;
      if (playback.flip) playback.finishFlip();
      beginInteractionState();
      flipLocus(chartState, locus);
      const flipSource = runtime.getScene();
      if (flipSource && !canPreviewLocusFlip(flipSource, locus.uid)) {
        sceneCommit = { sourceScene: flipSource, changes: { loci: [locus.uid] } };
        redraw({ flippedLoci: [locus.uid] });
        commitInteractionState();
        return;
      }
      if (runtime.getScene()) {
        playback.startFlip(locus, runtime.getScene());
        return;
      }
      redraw();
      commitInteractionState();
    },
  });

  function commitLocusEdit(loci, updateState) {
    const sourceScene = runtime.getScene();
    if (sourceScene) sceneCommit = { sourceScene, changes: { loci } };
    updateState();
    playback.cancel();
    redraw({ animate: false });
    commitInteractionState();
  }

  function zoomExtent() {
    return [runtime.config.plot.minZoom, runtime.config.plot.maxZoom];
  }

  function constrainZoom(scale) {
    const [minimum, maximum] = zoomExtent();
    return Math.max(minimum, Math.min(maximum, scale));
  }

  function mount(element, data, options) {
    if (!element || element.nodeType !== 1) throw new TypeError("Chart container must be an element.");
    if (container && container.node() !== element) throw new TypeError("A mounted chart cannot be moved to another container.");
    const replacing = Boolean(model.data);
    const prepared = prepareData(normalizeChartData(data, runtime.config.tree));
    container = select(element).attr("width", "100%").attr("height", "100%").datum(data);
    installData(prepared);
    redraw(options);
    if (replacing) {
      clearHistory(false);
      emitChange({ type: "data.replace" });
      emitHistoryChange();
    }
    return my;
  }

  function my(selection, options) {
    selection.each(function (data) { mount(this, data, options); });
  }
  my.mount = mount;

  function prepareData(data, state = null, options = {}) {
    return model.prepare(data, chartState, state, options);
  }

  function installData({ data, index, state }) {
    completion.start();
    playback.cancel();
    cancelTreePresentationPreview();
    sceneCommit = null;
    model.install({ data, index });
    organization = null; runtime.setDisplayOrder(null);
    plotDataDirty = true;
    chartState = state;
    runtime.setChartIndex(index);
    runtime.setChartState(chartState);
  }

  function emitChange(change) {
    for (const listener of [...changeListeners]) {
      try {
        listener({ ...change, data: dataReadView(model.data, model.index),
          ...(change.config ? { config: clonePlainValue(change.config) } : {}) });
      }
      catch (error) {
        if (globalThis.reportError) globalThis.reportError(error);
        else console.error("ClusterMap change listener failed", error);
      }
    }
  }

  function emitHistoryChange() {
    emitChange({ type: "history.change", ...model.historyStatus() });
  }

  function clearHistory(emit = true) {
    model.clearHistory();
    if (emit) emitHistoryChange();
  }

  function commitEdit(complete, { render = { animate: false }, notify = true, replay = null } = {}) {
    if (render && container && model.data) redraw(render);
    const { change = null, event } = complete();
    if (replay) {
      model.completeReplay(replay);
    } else if (change) {
      model.commit(change);
    }
    if (notify) {
      emitChange(event);
      if (change || replay) emitHistoryChange();
    }
    return event;
  }

  function beginInteractionState() {
    playback.finishFlip();
    model.beginInteraction(chartState);
  }

  function commitInteractionState() {
    const change = model.finishInteraction(chartState);
    if (change) commitEdit(() => ({ change, event: { type: "state.change", state: change.redo } }), { render: false });
  }

  function collapsedRowsKey(tree = model.data?.tree) {
    return JSON.stringify(Object.entries(tree?.presentation?.subtrees || {})
      .filter(([, entry]) => entry.rowsCollapsed)
      .map(([uid, entry]) => [uid, entry.rowRepresentative ?? null]).sort(([a], [b]) => a.localeCompare(b)));
  }

  function applyPatch(operations, { record = true, automaticGroups, notify = true, state = null, groups = null, mergeKey = null } = {}) {
    const sourceScene = runtime.getScene();
    const previousRows = collapsedRowsKey();
    const sceneRows = collapsedRowsKey(plotData?.tree);
    sceneCommit = null;
    const result = model.applyPatch(operations, chartState, runtime.config.tree, { record, automaticGroups, state, groups });
    plotDataDirty = true;
    if (result.stateChanged) {
      chartState = result.state;
      runtime.setChartState(chartState);
    }
    sceneCommit = runtime.applyEffects(result.effects, { sourceScene,
      reuseScene: !result.restoringAutomatic && previousRows === collapsedRowsKey() && sceneRows === collapsedRowsKey() });
    return commitEdit(() => ({ change: result.history ? { ...result.history, ...(mergeKey ? { mergeKey } : {}),
      ...(result.history.undoState ? { redoState: stateSnapshots.serialize(chartState, model.data) } : {}),
    } : null, event: { type: "data.apply", operations: result.operations } }), { notify });
  }

  let collapsePreviewTimer = null;
  function cancelTreePresentationPreview() {
    clearTimeout(collapsePreviewTimer); collapsePreviewTimer = null;
    if (!model.hasTreePreview) return false;
    const previousRows = collapsedRowsKey();
    model.cancelTreePreview();
    if (previousRows !== collapsedRowsKey()) sceneCommit = null;
    plotDataDirty = true;
    return true;
  }

  function setState(snapshot, { record = true, notify = true } = {}) {
    if (record) playback.finishFlip();
    const before = record && chartState ? stateSnapshots.serialize(chartState, model.data) : null;
    const replacement = chartStateFromSnapshot(model.data, snapshot);
    // A layout-only replacement leaves the unfiltered data and link index
    // unchanged. Excluded views still need rebuilding, including their tree.
    const reuseVisibleData = !plotDataDirty && chartState && !chartState.excludedClusters.size &&
      !chartState.excludedLoci.size && !replacement.excludedClusters.size && !replacement.excludedLoci.size &&
      !chartState.minimumGenes && !replacement.minimumGenes;
    sceneCommit = reuseVisibleData ? { changes: { reuseLinkFilter: true } } : null;
    model.cancelInteraction();
    playback.cancel();
    chartState = replacement;
    if (!reuseVisibleData) plotDataDirty = true;
    runtime.setChartState(chartState);
    hasInitialView = true;
    return commitEdit(() => {
      const after = stateSnapshots.serialize(chartState, model.data);
      return { change: record ? { kind: "state", undo: before, redo: after } : null,
        event: { type: "state.replace", state: after } };
    }, { notify });
  }

  function applyConfiguration(options, { record = true, notify = true } = {}) {
    // Validate only explicitly supplied targets: older snapshots may retain
    // targets for records deleted later and must remain undoable.
    const labelScope = options?.gene?.label?.scope;
    if (record && labelScope && model.index) {
      for (const [key, map] of [["clusters", model.index.clusterById], ["loci", model.index.locusById], ["genes", model.index.geneById]]) {
        if (Array.isArray(labelScope[key])) for (const id of labelScope[key]) if (!map.has(id)) throw new TypeError(`Unknown ${key} ID: ${id}`);
      }
    }
    if (playback.flip) {
      runtime.validateConfiguration(options, model.data?.tree);
      playback.finishFlip();
    }
    const sourceScene = runtime.getScene();
    const previousEffective = { ...runtime.config };
    const before = record && model.data ? previousConfigPatch(runtime.config, options) : null;
    runtime.configure(options, model.data?.tree);
    const effects = configurationEffects(previousEffective, runtime.config);
    const previousRows = collapsedRowsKey(), sceneRows = collapsedRowsKey(plotData?.tree);
    cancelTreePresentationPreview();
    sceneCommit = runtime.applyEffects(effects, { sourceScene,
      reuseScene: previousRows === collapsedRowsKey() && sceneRows === collapsedRowsKey() });
    return commitEdit(() => ({
      change: before ? { kind: "config", undo: before, redo: clonePlainValue(options) } : null,
      event: { type: "config.change", config: runtime.config },
    }), { notify });
  }

  function selectPlotRecord(kind, uid, options) {
    if (plotSelection.toggle(kind, uid, options)) selectionChanged();
  }

  function locusForId(uid) {
    return recordForId(model.index?.locusById, uid);
  }

  const chooseLegendColour = (group) => {
    const picker = container.select("input.colourPicker");
    picker.on("change", () => {
      my.patch([{
        type: "groups.update",
        ids: [group.uid],
        changes: { colour: picker.node().value },
      }]);
    });
    picker.node().click();
  };
  const setScaleBarLength = (providedValue) => {
    const value = Number(
      providedValue ?? prompt("Enter new length (bp):", runtime.config.scaleBar.basePair)
    );
    if (Number.isFinite(value) && value > 0) my.config({ scaleBar: { basePair: value } });
  };
  const renameRecord = (event, type, record) => {
    if (event.defaultPrevented) return;
    const field = type === "clusters" ? "name" : "label";
    const value = prompt("Enter new value:", record[field] || record.uid);
    if (value) my.patch([{ type: `${type}.update`, ids: [record.uid], changes: { [field]: value } }]);
  };
  // Both renderers delegate mutations to the same controller. Raster input
  // adapts stable IDs back to source records at its boundary; SVG already
  // receives those records through its D3 joins.
  const rendererInteractions = {
    ...interactionController,
    renameCluster: (event, cluster) => {
      if (!event.shiftKey && !event.ctrlKey && !event.metaKey) renameRecord(event, "clusters", cluster);
    },
    isDragging: () => isDragging(chartState),
    rotateTreeNode: (uid) => {
      if (!container) return;
      const node = model.data.tree?.nodes.find((entry) => entry.uid === uid);
      if (!node?.children) return;
      beginInteractionState();
      const treeMotion = {
        previousTree: {
          ...plotData.tree,
          nodes: plotData.tree.nodes.map((entry) => ({
            ...entry,
            children: entry.children ? [...entry.children] : undefined,
          })),
        },
        previousScene: runtime.getScene(),
      };
      sceneCommit = collapsedRowsKey() === "[]" ? { sourceScene: runtime.getScene(), changes: {} } : null;
      node.children.reverse();
      plotDataDirty = true;
      chartState = createChartState(model.data, chartState);
      runtime.setChartState(chartState);
      redraw({ treeMotion });
      commitInteractionState();
    },
    showTreeActions: (event, uid) => {
      if (!container || editingUi.isOpen || retainedOverlay?.isOpen) return;
      if (!treeNodeActions) treeNodeActions = createTreeNodeActions(container.node(), {
        rotate: (id) => rendererInteractions.rotateTreeNode(id),
        toggle: (id) => rendererInteractions.activateTreeNode(id),
        isCollapsed: (id) => Boolean(model.data.tree?.presentation?.subtrees?.[id]?.rowsCollapsed),
      });
      treeNodeActions.show(event, uid);
    },
    hideTreeActions: () => treeNodeActions?.scheduleHide(),
    focusTreeActions: () => treeNodeActions?.focus(),
    activateTreeNode: (uid) => {
      const collapsed = model.data.tree?.presentation?.subtrees?.[uid]?.rowsCollapsed;
      my.patch([{ type: "tree.presentation.update", scope: "subtree", ids: [uid],
        changes: { rowsCollapsed: collapsed ? null : true } }]);
    },
    toggleLocusSelection: (locus, options) => selectPlotRecord("loci", locus.uid, options),
    toggleClusterSelection: (uid, options) => selectPlotRecord("clusters", uid, options),
    onGeneClick: (event, gene) => {
      // Selection modifiers belong to the containing locus.
      if (event.shiftKey || event.ctrlKey || event.metaKey) return;
      (runtime.config.gene.shape.onClick || ((_, record) => anchorGene(record)))(event, gene);
    },
    showTreeMenu: (...args) => { treeNodeActions?.hide(); retainedOverlay?.showTreeMenu(...args); },
    showClusterTreeMenu: (event, cluster) => {
      const uid = cluster.uid ?? cluster;
      const group = organization?.groups.find((entry) => entry.members.includes(uid));
      if (group) {
        event.preventDefault(); event.stopPropagation();
        const expanded = organization.expanded.includes(group.id);
        const contents = container.node().ownerDocument.createElement("div");
        contents.className = "tooltip-contents";
        const button = contents.ownerDocument.createElement("button"); button.type = "button";
        button.textContent = expanded ? "Collapse group" : "Expand group";
        button.onclick = () => { retainedOverlay.hide(); my.expandOrganizationGroup(group.id, !expanded); };
        contents.append(button); retainedOverlay?.show(event, select(contents));
        return;
      }
      const leaf = plotData?.tree?.nodes.find((node) => node.cluster === uid);
      if (leaf) retainedOverlay?.showTreeMenu(event, leaf.uid);
    },
    showGeneMenu: (...args) => retainedOverlay?.showGeneMenu(...args),
    showGroupMenu: (...args) => retainedOverlay?.showGroupMenu(...args),
    setScaleBarLength,
    chooseLegendColour,
    legendColour: (event, group) => {
      if (runtime.config.legend.onClickSymbol) {
        runtime.config.legend.onClickSymbol(event, group);
      } else {
        chooseLegendColour(group);
      }
    },
    legendText: (event, group) =>
      runtime.config.legend.onClickText ? runtime.config.legend.onClickText(event, group) : renameRecord(event, "groups", group),
    legendMenu: (event, group) => retainedOverlay.showGroupMenu(event, group),
    domainLegendMenu: (event, domain) => retainedOverlay.showDomainMenu(event, domain),
  };

  const targetForEvent = (canvasNode, event) =>
    hitTestCanvas({
      // A canvas can only have one rendering context. WebGPU owns the
      // visible surface, so use its transparent 2D text/chrome overlay
      // for the metric-dependent portions of hit testing instead.
      canvas: rasterHitSurface,
      scene: runtime.getScene(),
      camera: getCamera(chartState),
      config: runtime.renderConfig,
      event,
      tree: plotData.tree,
      treeDragging: isDragging(chartState),
    });
  const locusForTarget = (target) =>
    target?.locusUid || runtime.lookup.geneData(target?.geneUid)?.locusUid || null;
  const rasterBindings = createRasterInteractionBindings({
    interactions: rendererInteractions,
    getGene: runtime.lookup.geneData,
    getLocus: runtime.lookup.locusData,
  });
  const rasterInteraction = createRasterInteraction({
    targetForEvent,
    worldPoint: (surface, event) =>
      worldPoint(surface, event, getCamera(chartState)),
    locusForTarget,
    setHoverLocus: (locusUid) => {
      if (canvasHoverLocusUid === locusUid) return false;
      canvasHoverLocusUid = locusUid;
      playback.schedulePaint();
      return true;
    },
    warmLocus: (uid) => { if (isCanvasRenderer(runtime.config.plot.renderer)) canvasBackend.warmLocus(uid); },
    beginMotion: rasterMotion.begin,
    endMotion: rasterMotion.end,
    setCursor: (surface, cursor) => select(surface).style("cursor", cursor),
    ...rasterBindings,
  });

  function sceneFrame(scene) {
    const treeMotion = playback.animation?.tree;
    return {
      scene, camera: getCamera(chartState), config: runtime.renderConfig,
      scales: runtime.scales, pixelRatio: rasterMotion.pixelRatio(), tree: plotData.tree,
      hideCollapseLine: isRasterRenderer(runtime.config.plot.renderer),
      preview: playback.preview, hoverLocusUid: canvasHoverLocusUid,
      suppressLocusHover: playback.preview?.type === "locus-flip",
      previousTree: treeMotion?.previousTree, previousTreeScene: treeMotion?.previousScene,
      treeTargetScene: treeMotion?.targetScene, treeProgress: treeMotion ? playback.animation.progress : 1,
      highlightGeneIds: plotSelection.geneHighlights(), highlightLinkIds: plotSelection.linkHighlights, highlightLocusIds: plotSelection.selectedLoci(),
      highlightClusterIds: plotSelection.clusterIds,
    };
  }

  function paintScene() {
    playback.cancelPaint();
    if (!container || !runtime.getScene()) return;
    if (isRasterRenderer(runtime.config.plot.renderer)) return paintRaster();
    return paintSvg();
  }

  function paintSvg({ presentationOnly = false, previousScene = null, animate = false, treeMotion = null } = {}) {
    paintCollapseLine();
    const svg = container?.select("svg.clusterMap");
    if (!svg || svg.empty()) return;
    updateFigureSurface();
    return rendererLifecycle.paint("svg", { ...sceneFrame(runtime.getScene()),
      plot: svg.select("g.clusterMapG"), data: plotData, presentationOnly, previousScene, animate,
      previousTree: treeMotion?.previousTree, previousTreeScene: treeMotion?.previousScene,
      annotationViewport: hasInitialView ? worldViewport(getCamera(chartState), svg.node().getBoundingClientRect()) : null,
      transition: animate ? transition().duration(runtime.config.plot.transitionDuration) : null,
      ids: runtime.ids, interactions: rendererInteractions });
  }

  function recordBounds({ genes = [], links = [], loci = [], clusters = [] } = {}, { visibleOnly = false } = {}) {
    const scene = runtime.getScene();
    if (!container || !scene) return null;
    let bounds = null;
    const include = (candidate) => { bounds = includeBounds(bounds, candidate); };
    for (const [kind, ids] of Object.entries({ genes, loci, clusters })) {
      for (const uid of ids) {
        const record = scene[kind].get(uid);
        if (!visibleOnly || kind !== "genes" || record?.visible) include(record?.bounds);
      }
    }
    for (const uid of links) {
      const rendered = scene.links.get(uid);
      if (visibleOnly && (!runtime.renderConfig.link.show || !rendered?.visible)) continue;
      if (rendered?.bounds) {
        include(rendered.bounds);
        continue;
      }
      // The data editor intentionally includes links that are hidden by a
      // threshold or best-match setting. They have no scene ribbon, but
      // their endpoints remain useful, focusable context.
      const link = model.index?.linkById.get(uid);
      include(scene.genes.get(link?.query.uid)?.bounds);
      include(scene.genes.get(link?.target.uid)?.bounds);
    }
    return bounds;
  }

  function chartSurface() {
    return isRasterRenderer(runtime.config.plot.renderer) ? rasterCanvas : container?.select("svg.clusterMap").node();
  }

  function focusCamera(ids = {}) {
    const bounds = recordBounds(ids);
    const node = chartSurface();
    if (!bounds || !node) return false;
    const viewport = node.getBoundingClientRect();
    const camera = fitCameraForBounds({
      bounds,
      viewport,
      padding: 56,
      constrainScale: constrainZoom,
    });
    if (!camera) return false;
    my.camera(camera);
    return true;
  }

  function paintRaster() {
    const renderer = runtime.config.plot.renderer;
    const animation = playback.animation?.renderer === "canvas" ? playback.animation : null;
    const scene = (playback.flip?.renderer === "canvas" ? playback.flip.sourceScene : null) || playback.scene || runtime.getScene();
    if (!rasterCanvas || !scene) return null;
    updateFigureSurface();
    const result = rendererLifecycle.paint(renderer, { ...sceneFrame(scene),
      canvas: rasterCanvas, overlayCanvas, dimensions: rasterCanvas.getBoundingClientRect(),
      previousScene: animation?.previousScene, progress: animation?.progress });
    paintCollapseLine(true);
    rasterMinimap.paint();
    return result;
  }

  function redraw(options) {
    completion.invalidate();
    try { redrawImpl(options); completion.schedule(); }
    catch (error) { completion.fail(error); throw error; }
  }
  function redrawImpl({ animate = true, synchronize = true, treeMotion = null, flippedLoci = null } = {}) {
    if (!model.data || !container) return;
    treeNodeActions?.hide();
    playback.finishFlip();
    const fonts = container.node().ownerDocument.fonts;
    if (fontSet !== fonts) {
      fontSet?.removeEventListener("loadingdone", fontsChanged);
      fontSet?.removeEventListener("loadingerror", fontsChanged);
      fontSet = fonts;
      fontSet?.addEventListener("loadingdone", fontsChanged);
      fontSet?.addEventListener("loadingerror", fontsChanged);
    }
    applyTheme(container.node(), uiAppearance);
    if (globalThis.getComputedStyle(container.node()).position === "static") container.style("position", "relative");
    container.style("isolation", "isolate");
    if (!themeMedia && globalThis.matchMedia) {
      themeMedia = globalThis.matchMedia("(prefers-color-scheme: dark)");
      themeMedia.addEventListener("change", systemThemeChanged);
    }
    const previousScene = runtime.getScene();
    const committedScene = sceneCommit;
    sceneCommit = null;
    if (!updatingOverlayMenu || !retainedOverlay?.isMenuOpenFor(model.data.tree)) {
      retainedOverlay?.hide(true);
    }
    if (plotDataDirty) {
      plotData = visibleChartData(model.data, chartState, organization);
      runtime.setDisplayOrder(organization?.order || null);
      plotIndex = plotData === model.data ? model.index : createChartIndex(plotData);
      runtime.setChartIndex(plotIndex);
      plotDataDirty = false;
    }
    plotSelection.reconcile();
    const data = plotData;

    const useCanvas = isCanvasRenderer(runtime.config.plot.renderer);
    const useWebGpu = isWebGpuRenderer(runtime.config.plot.renderer);
    const useRaster = isRasterRenderer(runtime.config.plot.renderer);
    rendererLifecycle.select(runtime.config.plot.renderer);
    if (playback.animation?.renderer !== runtime.config.plot.renderer) playback.stopAnimation();
    if (rasterCanvas?.dataset.renderer !== runtime.config.plot.renderer) playback.clearScene();
    if (!useRaster) { disposeRasterInteraction(); disposeRasterInteraction = () => {}; }
    const minimapOptions = runtime.config.plot.minimap || {};
    // The overview is a separate 2D canvas, so it works for both raster
    // backends. WebGPU owns only the main plot surface.
    const showMinimap = useRaster && minimapOptions.show;
    if (!useCanvas) playback.cancel();
    if (!showMinimap) rasterMinimap.clear();

    const svgSurface = ensureSvgSurface({
      container,
      data,
      ids: runtime.ids,
      zoom,
      zoomExtent,
      onZoom: (event, viewport) => {
        treeNodeActions?.hide();
        setCamera(chartState, event.transform);
        if (changeListeners.size && my.selection().ids.length) emitChange({ type: "camera.change" });
        editingUi.position();
        updateOrganizationControls();
        applyCamera(viewport);
        updateFigureSurface();
        const svgNode = viewport.node()?.ownerSVGElement;
        // Raster mode has no SVG plot group. Camera synchronization still
        // dispatches its zoom callback, including while restoring a project.
        if (!isRasterRenderer(runtime.config.plot.renderer) && svgNode) updateSvgAnnotationViewport(viewport.select("g.clusterMapG"), runtime.getScene(), playback.preview,
          worldViewport(getCamera(chartState), svgNode.getBoundingClientRect()));
        editingUi.refresh();
      },
      onZoomStart: (surface) => surface.attr("cursor", "grabbing"),
      onZoomEnd: (surface) => surface.attr("cursor", "grab"),
    });
    const { svg } = svgSurface;
    zoom = svgSurface.zoom;
    const rasterSurface = ensureRasterSurface({
      container,
      data,
      renderer: runtime.config.plot.renderer,
      showRaster: useRaster,
      showWebGpu: useWebGpu,
      showMinimap,
      minimap: minimapOptions,
      zoom: canvasZoom,
      zoomExtent,
      onZoom: (event) => {
        treeNodeActions?.hide();
        setCamera(chartState, event.transform);
        if (changeListeners.size && my.selection().ids.length) emitChange({ type: "camera.change" });
        editingUi.position();
        updateOrganizationControls();
        editingUi.refresh();
        playback.schedulePaint();
      },
      onZoomStart: (surface) => {
        rasterMotion.begin();
        select(surface).style("cursor", "grabbing");
      },
      onZoomEnd: (surface) => {
        select(surface).style("cursor", "grab");
        rasterMotion.end();
      },
    });
    const { canvas, webgpuOverlay, minimap } = rasterSurface;
    rasterCanvas = canvas.node(); overlayCanvas = webgpuOverlay.node(); minimapCanvas = minimap.node();
    canvasZoom = rasterSurface.zoom;
    svg.style("display", useRaster ? "none" : null);
    if (retainedOverlay?.node !== svgSurface.tooltip.node()) {
      retainedOverlay?.dispose();
      retainedOverlay = createHtmlOverlay({
        tooltip: svgSurface.tooltip,
        scales: runtime.scales,
        eventNamespace: `.${runtime.ids.root}-tooltip`,
        actions: {
          redraw,
          treeControls: () => ({ tree: model.data.tree, clusters: model.data.clusters, config: runtime.renderConfig.tree,
            patch: (ops) => ops.some(isTreeTopologyOperation) ? my.patch(ops) : updateFromOverlayMenu(() => my.patch(ops)),
            rotate: (uid) => updateFromOverlayMenu(() => rendererInteractions.rotateTreeNode(uid)) }),
          updateGene: (gene, changes) => updateFromOverlayMenu(() => my.patch([
            { type: "genes.update", ids: [gene.uid], changes },
          ])),
          domainColours: () => domainColourMap(model.data),
          domainColour,
          updateDomain: (gene, index, changes) => updateFromOverlayMenu(() => my.patch([
            { type: "domains.update", geneId: gene.uid, index, changes },
          ])),
          domainTargets: (domain) => model.data.clusters.flatMap((cluster) => cluster.loci.flatMap((locus) => locus.genes.flatMap((gene) =>
            (gene.domains || []).flatMap((item, index) => domainIdentity(item) === domainIdentity(domain) && (item.source || "") === (domain.source || "") ? [{ geneId: gene.uid, index }] : [])))),
          updateDomains: (targets, changes) => {
            const update = () => my.patch(targets.map(({ geneId, index }) => ({ type: "domains.update", geneId, index, changes })));
            return changes.hidden ? update() : updateFromOverlayMenu(update);
          },
          updateGroup: (group, changes) => {
            const update = () => my.patch([{ type: "groups.update", ids: [group.uid], changes }]);
            return changes.hidden === true ? update() : updateFromOverlayMenu(update);
          },
          mergeGroups: (target, sourceIds) => my.patch([{
            type: "groups.merge",
            targetId: target.uid,
            sourceIds,
          }]),
          anchorGene: (gene, position) => anchorGene(gene, { flipMismatchedLoci: true, position }),
          get revealGene() { return runtime.config.gene.shape.onReveal; },
          get revealGroup() { return runtime.config.legend.onReveal; },
          getGroups: () => model.data.groups,
        },
      });
      container
        .select("div.tooltip")
        .on("mouseenter", retainedOverlay.enter)
        .on("mouseleave", retainedOverlay.leave);
    }
    rasterHitSurface = useWebGpu ? webgpuOverlay.node() : canvas.node();
    if (useRaster) {
      canvasZoom.filter(function (event) { return rasterInteraction.zoomFilter(this, event); });
      disposeRasterInteraction = rasterInteraction.bind(canvas);

      if (showMinimap) rasterMinimap.bind(minimap);
    }
    // The currently displayed renderer can change without changing the chart
    // camera. Keep D3's per-surface gesture state aligned before a newly
    // created SVG or canvas receives its first interaction.
    const camera = getCamera(chartState);
    syncCameraZoom({ surface: svg, zoom, camera });
    syncCameraZoom({ surface: canvas, zoom: canvasZoom, camera });
    applyCamera(svg.select("g.clusterMapViewport"));

    const presentationOnly = Boolean(committedScene?.changes.presentationOnly);
    const scene = runtime.updateScene(data, { ...committedScene, synchronize, sourceData: model.data });

    if (useRaster) {
      if (!hasInitialView) fitInitialView(canvas, scene);
      rasterMinimap.schedule(scene);
      playback.transitionTo(scene, { animate: hasInitialView && animate, sourceScene: committedScene?.sourceScene, treeMotion, flippedLoci });
    } else {
      paintSvg({ presentationOnly, previousScene, animate: hasInitialView && animate, treeMotion });

      if (!hasInitialView) fitInitialView(svg, scene);
    }
    updateFigureSurface();
    updateOrganizationControls();
    editingUi.update({ container: container.node(), surface: useRaster ? canvas.node() : svg.node(),
      data: plotData, annotationsEnabled: runtime.config.annotations.enabled });
  }

  my.placeSequenceFeature = (button) => {
    if (!button?.getBoundingClientRect) throw new TypeError("A placement control is required.");
    editingUi.placeSequenceFeature(button);
    return my;
  };

  function fitInitialView(surface, scene) {
    const node = surface.node();
    if (!node) return;
    const raster = isRasterRenderer(runtime.config.plot.renderer);
    const cameraZoom = raster ? canvasZoom : zoom;
    if (!raster && !cameraZoom) return;
    const viewport = node.getBoundingClientRect();
    if (!viewport.width || !viewport.height) return;
    let bounds;
    if (raster) {
      bounds = figureSurface.bounds(node, scene, runtime.renderConfig, plotData.tree);
    } else {
      const box = surface.select("g.clusterMapG").node()?.getBBox();
      if (!box) return;
      bounds = { minX: box.x, maxX: box.x + box.width, minY: box.y, maxY: box.y + box.height };
    }
    const camera = fitCameraForBounds({
      bounds,
      viewport,
      // Oversized raster figures stay readable and crop from the top.
      minimumReadableScale: raster ? 1 : 0,
      constrainScale: constrainZoom,
    });
    if (!camera) return;
    if (cameraZoom) surface.call(cameraZoom.transform, identity.translate(camera.x, camera.y).scale(camera.k));
    else setCamera(chartState, camera);
    hasInitialView = true;
  }

  function applyCamera(selection) {
    const { x, y, k } = getCamera(chartState);
    selection.attr("transform", `translate(${x}, ${y}) scale(${k})`);
  }

  // Host preference: deliberately absent from figure configuration/history.
  my.uiAppearance = function (mode) {
    if (!arguments.length) return uiAppearance;
    validateUiAppearance(mode);
    if (uiAppearance !== mode) { uiAppearance = mode; refreshUiAppearance(); }
    return my;
  };
  my.config = function (_) {
    if (!arguments.length) return clonePlainValue(runtime.config);
    applyConfiguration(_);
    return my;
  };
  /** Set or inspect persistent gene-label targets without changing the transient selection. */
  my.geneLabelScope = function (scope) {
    if (!arguments.length) return clonePlainValue(runtime.config.gene.label.scope);
    if (!model.index) {
      runtime.validateConfiguration({ gene: { label: { scope } } }, model.data?.tree);
      throw new Error("Cannot set gene label targets before data is loaded.");
    }
    applyConfiguration({ gene: { label: { scope } } });
    return my;
  };
  /** Add targets to the labelled scope and enable labels in one undoable edit. */
  my.labelGenes = function (targets) {
    if (!targets || typeof targets !== "object" || Array.isArray(targets) || Object.keys(targets).some((key) => !["clusters", "loci", "genes"].includes(key))) throw new TypeError("Label targets must contain clusters, loci or genes.");
    if (!model.index) throw new Error("Cannot label genes before data is loaded.");
    const current = runtime.config.gene.label.scope;
    const scope = { mode: "selected" };
    for (const [key, map] of [["clusters", model.index.clusterById], ["loci", model.index.locusById], ["genes", model.index.geneById]]) {
      const ids = targets[key] ?? [];
      if (!Array.isArray(ids) || new Set(ids).size !== ids.length || ids.some((id) => !map.has(id))) throw new TypeError(`Invalid ${key} label targets.`);
      scope[key] = [...new Set([...(current.mode === "selected" ? current[key].filter((id) => map.has(id)) : []), ...ids])];
    }
    applyConfiguration({ gene: { label: { show: true, scope } } });
    return my;
  };
  const dataViews = new WeakMap(), visibleDataViews = new WeakMap();
  const dataReadView = (data, index, visible = false) => {
    if (!data) return data;
    const views = visible ? visibleDataViews : dataViews;
    let cached = views.get(data);
    if (!cached || cached.links !== data.links || cached.genes !== index.linksByGeneId || cached.pairs !== index.linksByClusterPair ||
        cached.geneById !== index.geneById || cached.locusById !== index.locusById) {
      const links = data.links, query = linkQuery(links, index, { visible });
      cached = { links, genes: index.linksByGeneId, pairs: index.linksByClusterPair, geneById: index.geneById, locusById: index.locusById,
        view: new Proxy(data, { get: (target, key, receiver) =>
          key === "links" ? query : Reflect.get(target, key, receiver) }) };
      views.set(data, cached);
    }
    return cached.view;
  };
  my.data = function (data) {
    if (!arguments.length) return dataReadView(model.data, model.index);
    if (!container) throw new Error("Cannot replace chart data before the chart is mounted.");
    const prepared = prepareData(normalizeChartData(data, runtime.config.tree));
    installData(prepared);
    container.datum(data);
    redraw();
    clearHistory(false);
    emitChange({ type: "data.replace" });
    emitHistoryChange();
    return my;
  };
  /** Supplied presentation-only organization; null returns to the committed tree order. */
  my.organizationView = function (view) {
    if (!arguments.length) return organization ? clonePlainValue(organization) : null;
    if (!container || !model.data) throw new Error("A mounted chart is required.");
    const next = view === null ? null : normalizeOrganizationView(view, model.data.clusters);
    cancelTreePresentationPreview(); playback.cancel();
    organization = next; plotDataDirty = true; sceneCommit = null;
    redraw({ animate: false });
    emitChange({ type: "organization.change", organization: my.organizationView() });
    return my;
  };
  /** Expand or collapse one supplied display group without changing the source data. */
  my.expandOrganizationGroup = function (id, expanded = true) {
    if (!organization || !organization.groups.some((group) => group.id === id)) throw new TypeError("Unknown organization group.");
    if (typeof expanded !== "boolean") throw new TypeError("Expanded must be a boolean.");
    const next = new Set(organization.expanded);
    if (expanded) next.add(id); else next.delete(id);
    if (next.size === organization.expanded.length && organization.expanded.every((value) => next.has(value))) return my;
    organization = { ...organization, expanded: [...next] };
    plotDataDirty = true; sceneCommit = null; playback.cancel(); redraw({ animate: false });
    emitChange({ type: "organization.change", organization: my.organizationView() });
    return my;
  };
  /** Wait for the initial interactive drawing and a browser paint opportunity. */
  my.whenReady = completion.whenReady;
  /** Wait for the current committed rendering and animations to settle. */
  my.whenIdle = completion.whenIdle;
  my.visibleData = () => dataReadView(plotData, plotIndex, true);
  my.minimumGenes = function (value) {
    if (!arguments.length) return chartState?.minimumGenes ?? 0;
    if (!Number.isSafeInteger(value) || value < 0) throw new TypeError("Minimum genes must be a non-negative integer.");
    if (!chartState || !model.data) throw new Error("Cannot filter rows before the chart has rendered.");
    if (chartState.minimumGenes !== value) {
      const snapshot = stateSnapshots.serialize(chartState, model.data);
      snapshot.minimumGenes = value;
      setState(snapshot);
    }
    return my;
  };
  my.rowVisibilityCounts = function () {
    if (!model.data || !chartState) return { source: 0, eligible: 0, visible: 0 };
    const eligible = model.data.clusters.filter((cluster) => !chartState.excludedClusters.has(cluster.uid) &&
      cluster.loci.reduce((count, locus) => count + (chartState.excludedLoci.has(locus.uid) ? 0 : locus.genes.length), 0) >= chartState.minimumGenes).length;
    return { source: model.data.clusters.length, eligible, visible: plotData?.clusters.length ?? 0 };
  };
  /** Requested renderer and the actual WebGPU fallback state. */
  my.rendererStatus = () => {
    if (!container) return null;
    const requested = runtime.config.plot.renderer;
    if (requested !== "webgpu") return { requested, active: requested, state: "active", reason: null };
    const { state, reason } = webgpuBackend.status();
    return { requested, active: state === "active" ? "webgpu" : state === "fallback" ? "canvas" : null,
      state, reason };
  };
  /** Replace only the tree; biological data and chart indexes remain owned by the chart. */
  my.tree = function (tree) {
    if (!arguments.length) return model.data?.tree ? clonePlainValue(model.data.tree) : null;
    if (!container || !model.data) throw new Error("Cannot replace the tree before the chart has rendered.");
    const next = tree == null ? null : clonePlainValue(tree);
    if (next) {
      validateTree(next, model.data.clusters);
      validateTreePresentation(next, runtime.config.tree);
    }
    validateAnnotationPanels(model.data.annotationPanels, model.data.clusters, { tree: next });
    playback.finishFlip();
    cancelTreePresentationPreview();
    playback.cancel();
    const sourceScene = runtime.getScene();
    const hadCollapsedRows = Object.values(model.data.tree?.presentation?.subtrees || {}).some((entry) => entry.rowsCollapsed);
    const hasCollapsedRows = Object.values(next?.presentation?.subtrees || {}).some((entry) => entry.rowsCollapsed);
    if (next) model.data.tree = next;
    else delete model.data.tree;
    if (next) chartState.clusterOrder = treeClusterOrder(next);
    // With exclusions, regenerate the pruned tree and annotation aliases.
    // Otherwise plotData is model.data and the biological indexes remain valid.
    plotDataDirty = plotData !== model.data || hadCollapsedRows || hasCollapsedRows;
    sceneCommit = !plotDataDirty && sourceScene ? { sourceScene, changes: {} } : null;
    redraw({ animate: false });
    clearHistory(false);
    emitChange({ type: "tree.replace" });
    emitHistoryChange();
    return my;
  };
  my.remove = function ({ clusters = [], loci = [] } = {}) {
    if (!container || !chartState || !model.index) throw new Error("Cannot remove records before the chart has rendered.");
    const validate = (ids, records, kind) => {
      if (!Array.isArray(ids) || ids.some((uid) => !records.has(uid))) throw new TypeError(`Unknown ${kind} IDs.`);
    };
    validate(clusters, model.index.clusterById, "cluster");
    validate(loci, model.index.locusById, "locus");
    playback.finishFlip();
    cancelTreePresentationPreview();
    const snapshot = stateSnapshots.serialize(chartState, model.data);
    snapshot.excludedClusters = [...new Set([...(snapshot.excludedClusters || []), ...clusters])];
    snapshot.excludedLoci = [...new Set([...(snapshot.excludedLoci || []), ...loci])];
    if (snapshot.excludedClusters.length !== chartState.excludedClusters.size ||
        snapshot.excludedLoci.length !== chartState.excludedLoci.size) setState(snapshot);
    return my;
  };
  /** Keep selected visible clusters and loci, excluding the rest from the plot. */
  my.keep = function (targets = { [plotSelection.kind]: plotSelection.selection().ids }) {
    if (!container || !chartState || !model.index) throw new Error("Cannot keep records before the chart has rendered.");
    const { clusters = [], loci = [] } = targets || {};
    if (!Array.isArray(clusters) || !Array.isArray(loci)) throw new TypeError("Cluster and locus IDs must be arrays.");
    const clusterIds = new Set(clusters), locusIds = new Set(loci);
    if (!clusterIds.size && !locusIds.size) return my;
    const visibleClusters = new Set(plotData.clusters.map((cluster) => cluster.uid));
    const visibleLoci = new Set(plotData.clusters.flatMap((cluster) => cluster.loci.map((locus) => locus.uid)));
    if ([...clusterIds].some((uid) => !visibleClusters.has(uid)) || [...locusIds].some((uid) => !visibleLoci.has(uid))) {
      throw new TypeError("Keep requires visible cluster and locus IDs.");
    }
    const excludedClusters = [], excludedLoci = [];
    for (const cluster of plotData.clusters) {
      if (clusterIds.has(cluster.uid)) continue;
      if (!cluster.loci.some((locus) => locusIds.has(locus.uid))) excludedClusters.push(cluster.uid);
      else for (const locus of cluster.loci) if (!locusIds.has(locus.uid)) excludedLoci.push(locus.uid);
    }
    return my.remove({ clusters: excludedClusters, loci: excludedLoci });
  };
  /** A serializable layout and camera snapshot for project persistence. */
  my.state = function (snapshot) {
    if (!arguments.length) return chartState ? stateSnapshots.serialize(chartState, model.data) : null;
    if (!container || !model.data) {
      throw new Error("Cannot replace chart state before the chart has rendered.");
    }
    setState(snapshot);
    return my;
  };
  /** Move the camera without replacing layout state or changing history. */
  my.camera = function (camera) {
    if (!arguments.length) return chartState ? { ...getCamera(chartState) } : null;
    if (!container || !chartState) throw new Error("Cannot set the camera before the chart has rendered.");
    if (!camera || typeof camera !== "object" ||
        ![camera.x, camera.y, camera.k].every(Number.isFinite) || camera.k <= 0) {
      throw new TypeError("Camera requires finite x/y and a positive scale.");
    }
    completion.invalidate();
    const next = { x: camera.x, y: camera.y, k: camera.k };
    const svg = container.select("svg.clusterMap");
    const canvas = container.select("canvas.clusterMapCanvas");
    // Each surface maintains its own D3 gesture transform. Synchronize both so
    // switching renderer or starting the next gesture cannot restore an old view.
    setCamera(chartState, next);
    syncCameraZoom({ surface: svg, zoom, camera: next });
    syncCameraZoom({ surface: canvas, zoom: canvasZoom, camera: next });
    if (!isRasterRenderer(runtime.config.plot.renderer) && !svg.empty()) {
      const viewport = svg.select("g.clusterMapViewport");
      applyCamera(viewport);
      updateFigureSurface();
      updateSvgAnnotationViewport(viewport.select("g.clusterMapG"), runtime.getScene(), playback.preview,
        worldViewport(getCamera(chartState), svg.node().getBoundingClientRect()));
      editingUi.position(); updateOrganizationControls(); editingUi.refresh();
    }
    hasInitialView = true;
    return my;
  };
  /** Frame the figure without changing layout or history. Padding is in world units. */
  my.fitFigure = function ({ padding = 20, minimumReadableScale = null } = {}) {
    if (!container || !chartState) throw new Error("Cannot fit the figure before the chart has rendered.");
    if (!Number.isFinite(padding) || padding < 0 ||
        (minimumReadableScale !== null && (!Number.isFinite(minimumReadableScale) || minimumReadableScale < 0))) {
      throw new TypeError("Figure padding and minimum readable scale must be finite and nonnegative.");
    }
    const node = chartSurface();
    const bounds = figureSurface.bounds(container.node(), runtime.getScene(), runtime.renderConfig, plotData?.tree);
    if (!node || !bounds) return my;
    const camera = fitCameraForBounds({
      bounds: { minX: bounds.minX - padding, maxX: bounds.maxX + padding,
        minY: bounds.minY - padding, maxY: bounds.maxY + padding },
      viewport: node.getBoundingClientRect(),
      padding: 0,
      maximumFitScale: Infinity,
      minimumReadableScale: minimumReadableScale ?? (isRasterRenderer(runtime.config.plot.renderer) ? 1 : 0),
      constrainScale: constrainZoom,
    });
    if (camera) my.camera(camera);
    return my;
  };
  // Capture committed presentation before the synchronous serializer owns it.
  const projectForExport = (options) => prepareProjectExport({ data: model.data, config: runtime.config,
    state: chartState ? stateSnapshots.serialize(chartState, model.data) : null,
    tree: model.hasTreePreview ? model.committedTree() : undefined }, options);
  my.exportProject = (options) => projectObject(projectForExport(options));
  my.exportProjectBlob = (options) => projectBlob(projectForExport(options));

  /** Restore a project into the mounted chart or mount it directly. */
  my.loadProject = function (snapshot, { base, container: target } = {}) {
    if (target !== undefined && (!target || target.nodeType !== 1)) throw new TypeError("Project container must be an element.");
    if (!container && !target) throw new Error("A container is required to load a project before mounting.");
    if (container && target && target !== container.node()) throw new TypeError("A mounted chart cannot be moved to another container.");
    const project = prepareProjectImport(snapshot, runtime.config, { base });
    // Supplied groups, including an empty list, are authoritative on restore.
    const replacement = prepareData(project.data, project.state, { preserveGroups: project.preserveGroups });
    runtime.installConfiguration(project.config);
    if (target) container = select(target).attr("width", "100%").attr("height", "100%");
    installData(replacement);
    // Saved offsets are already expressed at the project's scale. Do not
    // reproject them from the scale of the previously mounted chart.
    runtime.adoptConfiguredScale();
    container.datum(project.data);
    hasInitialView = project.hasState;
    clearHistory(false);
    redraw({ animate: false });
    emitChange({ type: "data.replace" });
    emitChange({ type: "config.change", config: runtime.config });
    if (project.hasState && changeListeners.size) emitChange({ type: "state.replace", state: stateSnapshots.serialize(chartState, model.data) });
    emitHistoryChange();
    return my;
  };
  // Do not name this `apply`: D3 invokes callable charts through
  // Function.prototype.apply when mounting them.
  my.patch = (operations, { mergeKey = null } = {}) => {
    if (!container || !model.data || !model.index) {
      throw new Error("Cannot patch chart data before the chart has rendered.");
    }
    playback.finishFlip();
    my.previewSequenceFeature(null);
    cancelTreePresentationPreview();
    applyPatch(operations, { mergeKey });
    return my;
  };
  /** Preview an existing symbol without changing project data or history. */
  my.previewSequenceFeature = (value) => {
    if (!value) {
      if (playback.preview?.type === "feature-position") { playback.preview = null; playback.schedulePaint(); }
      return my;
    }
    const locus = model.index?.locusById.get(value.locusId);
    const feature = locus?.features?.find((entry) => entry.uid === value.featureId), bio = locus?.bio || locus;
    if (!feature || !Number.isFinite(value.start) || !Number.isFinite(value.end) || value.start < bio.start || value.end > bio.end || value.end < value.start) return my;
    const role = value.role ?? feature.role, strand = value.strand ?? feature.strand;
    if (!sbolRole(role) || ![-1, 0, 1].includes(strand) ||
        (["promoter", "transcription_start_site"].includes(sbolRole(role)) && strand === 0) ||
        (value.colour != null && !color(value.colour))) return my;
    if (playback.preview && playback.preview.type !== "feature-position") return my;
    playback.preview = { type: "feature-position", locusUid: value.locusId,
      feature: { uid: value.featureId, start: value.start, end: value.end, role, strand,
        name: value.name ?? feature.name, colour: value.colour === undefined ? feature.colour : value.colour } };
    playback.schedulePaint(); return my;
  };
  my.rotateTreeNode = (uid) => { cancelTreePresentationPreview(); rendererInteractions.rotateTreeNode(uid); return my; };
  /** Recursively order a clade by descendant leaf count. */
  my.ladderizeTree = ({ nodeId, direction = "ascending" } = {}) => my.patch([
    { type: "tree.ladderize", ...(nodeId === undefined ? {} : { nodeId }), direction },
  ]);
  /** Transient tree styles; patch commits once, null cancels the preview. */
  my.previewTreePresentation = (operations, { lineOnly = false } = {}) => {
    const tree = model.data?.tree;
    if (!operations && !model.hasTreePreview) return my;
    if (!tree) throw new Error("Tree presentation preview requires a loaded tree.");
    if (operations && (!Array.isArray(operations) || operations.some((op) => !isTreePresentationOperation(op)))) {
      throw new TypeError("Only tree presentation operations can be previewed.");
    }
    if (lineOnly) {
      const op = operations?.[0], cut = op?.changes?.collapseCut;
      if (operations?.length !== 1 || op.type !== "tree.presentation.update" || op.scope !== "tree" ||
          Object.keys(op.changes || {}).length !== 1 || !cut ||
          Object.keys(cut).some((key) => !["height", "showLine"].includes(key)) ||
          (cut.height !== undefined && (!Number.isFinite(cut.height) || cut.height < 0)) ||
          (cut.showLine !== undefined && typeof cut.showLine !== "boolean")) {
        throw new TypeError("Line-only preview requires a valid collapse cut update.");
      }
      model.previewTreeCut(cut);
      plotDataDirty = true;
      if (isRasterRenderer(runtime.config.plot.renderer)) paintCollapseLine();
      else {
        const svg = container?.select("svg.clusterMap");
        if (svg && svg.style("display") !== "none") previewSvgCollapseLine(svg.select("g.clusterMapG"),
          tree.presentation?.collapseCut?.showLine === false ? null : tree.presentation?.collapseCut?.height ?? null);
      }
      return my;
    }
    playback.finishFlip();
    cancelTreePresentationPreview();
    const sourceScene = runtime.getScene();
    const sceneRows = collapsedRowsKey(plotData?.tree);
    if (sourceScene) sceneCommit = { sourceScene, changes: { presentationOnly: true } };
    if (operations) {
      try { model.previewTree(operations, runtime.config.tree); }
      catch (error) { redraw({ animate: false }); throw error; }
      plotDataDirty = true;
    }
    if (sceneRows !== collapsedRowsKey()) sceneCommit = null;
    redraw({ animate: false });
    return my;
  };
  my.canUndo = () => model.historyStatus().canUndo;
  my.canRedo = () => model.historyStatus().canRedo;
  my.clearHistory = () => {
    clearHistory();
    return my;
  };
  function replayHistory(direction) {
    playback.finishFlip();
    const cancelled = cancelTreePresentationPreview();
    const change = model.peek(direction);
    if (!change) { if (cancelled) redraw({ animate: false }); return my; }
    const value = change[direction];
    let event;
    if (change.kind === "patch") {
      event = applyPatch(value, { record: false, notify: false,
        automaticGroups: direction === "undo" ? change.groupsAutomaticBefore : change.groupsAutomaticAfter,
        groups: direction === "undo" ? change.undoGroups : change.redoGroups,
        state: direction === "undo" ? change.undoState : change.redoState });
    } else if (change.kind === "config") {
      event = applyConfiguration(value, { record: false, notify: false });
    } else if (change.kind === "state" && value) {
      event = setState(value, { record: false, notify: false });
    }
    commitEdit(() => ({ event }), { render: false, replay: direction });
    return my;
  }
  my.undo = () => replayHistory("undo");
  my.redo = () => replayHistory("redo");
  my.highlight = function (ids, options = {}) {
    if (!arguments.length) return plotSelection.highlights();
    if (!plotSelection.highlight(ids, options) || !container || !model.data) return my;
    if (isRasterRenderer(runtime.config.plot.renderer)) playback.schedulePaint();
    else redraw({ animate: false });
    return my;
  };
  /** Transient plot selection: one record kind at a time. */
  my.selection = function (selection) {
    if (!arguments.length) return plotSelection.selection();
    if (plotSelection.select(selection)) selectionChanged();
    return my;
  };
  function selectionChanged() {
    canvasBackend.clearFlip();
    if (container && model.data) {
      if (isRasterRenderer(runtime.config.plot.renderer)) playback.schedulePaint();
      else redraw({ animate: false });
    }
    emitChange({ type: "selection.change", selection: my.selection() });
    emitChange({ type: "loci.select", locusIds: [...plotSelection.locusIds] });
    editingUi.position();
  }
  my.locusSelection = function (ids) {
    return arguments.length ? my.selection({ kind: "loci", ids }) : [...plotSelection.locusIds];
  };
  my.clusterSelection = function (ids) {
    return arguments.length ? my.selection({ kind: "clusters", ids }) : [...plotSelection.clusterIds];
  };
  function editLoci(action, update, ids = plotSelection.selectedLoci(), animate = false) {
    if (!container || !model.data || !model.index || !chartState) {
      throw new Error(`Cannot ${action} loci before the chart has rendered.`);
    }
    if (!ids || typeof ids === "string" || typeof ids[Symbol.iterator] !== "function") throw new TypeError("Locus IDs must be iterable.");
    const locusIds = [...new Set(ids)];
    const loci = locusIds.map(locusForId);
    if (loci.some((locus) => !locus)) throw new TypeError("Unknown locus IDs.");
    if (!loci.length) return my;
    playback.finishFlip();
    const sourceScene = runtime.getScene();
    const before = stateSnapshots.serialize(chartState, model.data);
    let changed = false;
    for (const locus of loci) changed = update(chartState, locus) || changed;
    if (!changed) return my;
    playback.cancel();
    if (sourceScene) sceneCommit = { sourceScene, changes: { loci: loci.map((locus) => locus.uid) } };
    commitEdit(() => ({ change: { kind: "state", undo: before, redo: stateSnapshots.serialize(chartState, model.data) },
      event: { type: `loci.${action}`, locusIds: loci.map((locus) => locus.uid) } }),
    { render: { animate, flippedLoci: action === "flip" ? loci.map((locus) => locus.uid) : null } });
    return my;
  }
  /** Set explicit horizontal offsets in figure units as one undoable edit. */
  my.setOffsets = ({ clusters = [], loci = [] } = {}) => {
    if (!container || !model.index || !chartState) throw new Error("Cannot position records before the chart has rendered.");
    const validate = (entries, index, kind) => {
      if (!Array.isArray(entries)) throw new TypeError(`${kind} offsets must be an array.`);
      const seen = new Set();
      for (const entry of entries) {
        if (!Array.isArray(entry) || entry.length !== 2 || !index.has(entry[0]) || !Number.isFinite(entry[1]) || seen.has(entry[0])) throw new TypeError(`Invalid ${kind} offset.`);
        seen.add(entry[0]);
      }
    };
    validate(clusters, model.index.clusterById, "cluster"); validate(loci, model.index.locusById, "locus");
    const snapshot = stateSnapshots.serialize(chartState, model.data);
    for (const [key, entries] of [["clusterOffsets", clusters], ["locusOffsets", loci]]) {
      const offsets = new Map(snapshot[key]); for (const [id, value] of entries) offsets.set(id, value);
      snapshot[key] = [...offsets];
    }
    if (clusters.length || loci.length) setState(snapshot);
    return my;
  };
  /** Reorder all clusters using their stable IDs. */
  my.reorderClusters = (ids) => {
    if (!container || !model.index || !chartState) throw new Error("Cannot reorder clusters before the chart has rendered.");
    if (!Array.isArray(ids) || ids.length !== model.index.clusterById.size || new Set(ids).size !== ids.length || ids.some((id) => !model.index.clusterById.has(id))) throw new TypeError("Cluster order must contain every cluster ID exactly once.");
    if (model.data.tree) {
      const tree = clonePlainValue(model.data.tree); setTreeClusterOrder(tree, ids);
      const actual = treeClusterOrder(tree);
      if (actual.length !== ids.length || actual.some((id, index) => id !== ids[index])) throw new TypeError("Cluster order is incompatible with the tree topology.");
    }
    const snapshot = stateSnapshots.serialize(chartState, model.data); snapshot.clusterOrder = [...ids]; setState(snapshot); return my;
  };
  /** Align matching genes to a reference gene; report affected records. */
  my.anchorGene = (geneId, { position = "centre", flipMismatchedLoci = false } = {}) => {
    if (!container || !model.data || !model.index || !chartState) throw new Error("Cannot anchor before the chart has rendered.");
    const gene = recordForId(model.index.geneById, geneId);
    if (!gene) throw new TypeError("Unknown gene ID.");
    if (!plotIndex?.geneById?.has(gene.uid)) throw new TypeError("Anchor gene is not in the visible plot.");
    if (!["left", "centre", "right"].includes(position)) throw new TypeError("Anchor position must be left, centre or right.");
    if (typeof flipMismatchedLoci !== "boolean") throw new TypeError("flipMismatchedLoci must be a boolean.");
    const result = anchorGene(gene, { position, flipMismatchedLoci });
    return { changes: result.changes.map(({ clusterUid, offset, gene: match }) => ({ clusterId: clusterUid, geneId: match.uid, offset })), flippedLoci: [...result.flippedLoci] };
  };
  /** Flip supplied loci, or the current selection, as one operation. */
  my.flipLoci = (ids) => editLoci("flip", flipLocus, ids, true);
  /** Trim selected loci to their displayed outermost genes as one edit. */
  my.trimLoci = (ids) => editLoci("trim", trimLocusToGeneBounds, ids);
  /** Trim a locus to explicit displayed gene boundaries. */
  my.trimLocusToGenes = (locusId, { left, right } = {}) => {
    if (!container || !model.index || !chartState) throw new Error("Cannot trim before the chart has rendered.");
    const locus = model.index.locusById.get(locusId);
    const leftGene = model.index.geneById.get(left), rightGene = model.index.geneById.get(right);
    if (!locus || !leftGene || !rightGene || leftGene.locusUid !== locusId || rightGene.locusUid !== locusId) throw new TypeError("Trim boundaries must be genes in the specified locus.");
    const leftState = chartState.genes.get(left), rightState = chartState.genes.get(right);
    if (!leftState || !rightState || leftState.start > rightState.start || leftState.start > rightState.end) throw new TypeError("Trim genes must be in displayed left-to-right order.");
    const current = chartState.loci.get(locusId), snapshot = stateSnapshots.serialize(chartState, model.data);
    const entries = new Map(snapshot.loci);
    entries.set(locusId, { start: leftState.start, end: rightState.end, flipped: Boolean(current.flipped), trimLeft: left, trimRight: right });
    snapshot.loci = [...entries]; setState(snapshot); return my;
  };
  /** Restore selected loci to their full bounds as one edit. */
  my.restoreLoci = (ids) => editLoci("restore", restoreLocusBounds, ids);
  function collapseTreeOperations(height) {
    const tree = model.data?.tree;
    if (!tree) throw new Error("Cannot collapse rows without a tree.");
    const wanted = new Set(height === null ? [] : treeCladesBelowHeight(tree, height));
    const current = new Set(Object.entries(tree.presentation?.subtrees || {})
      .filter(([, entry]) => entry.rowsCollapsed).map(([uid]) => uid));
    const clear = [...current].filter((uid) => !wanted.has(uid));
    const add = [...wanted].filter((uid) => !current.has(uid));
    const operations = [];
    if (clear.length) operations.push({ type: "tree.presentation.update", scope: "subtree", ids: clear, changes: { rowsCollapsed: null } });
    if (add.length) operations.push({ type: "tree.presentation.update", scope: "subtree", ids: add, changes: { rowsCollapsed: true } });
    const oldHeight = tree.presentation?.collapseCut?.height;
    if (oldHeight !== (height === null ? undefined : height)) operations.push({ type: "tree.presentation.update", scope: "tree", changes: { collapseCut: { height } } });
    return operations;
  }
  /** Replace row collapses with the maximal clades below a merge-height cut. */
  my.collapseTree = function (height = null) {
    const cancelled = cancelTreePresentationPreview();
    const operations = collapseTreeOperations(height);
    if (operations.length) my.patch(operations);
    else if (cancelled) redraw({ animate: false });
    return my;
  };
  /** Preview a cut without adding history; null cancels it. */
  my.previewCollapseTree = function (height, { lineOnly = false, showLine = false, debounce = 0 } = {}) {
    if (!Number.isFinite(debounce) || debounce < 0) throw new TypeError("Collapse preview debounce must be a non-negative number.");
    clearTimeout(collapsePreviewTimer); collapsePreviewTimer = null;
    if (height !== null && debounce > 0) {
      my.previewCollapseTree(height, { lineOnly: true, showLine });
      collapsePreviewTimer = setTimeout(() => {
        collapsePreviewTimer = null;
        my.previewCollapseTree(height, { showLine });
      }, debounce);
      return my;
    }
    if (height !== null && lineOnly) {
      my.previewTreePresentation([{ type: "tree.presentation.update", scope: "tree",
        changes: { collapseCut: { height, ...(showLine ? { showLine: true } : {}) } } }], { lineOnly: true });
      return my;
    }
    cancelTreePresentationPreview();
    if (height === null) redraw({ animate: false });
    else {
      const operations = collapseTreeOperations(height);
      if (showLine) operations.push({ type: "tree.presentation.update", scope: "tree", changes: { collapseCut: { height, showLine: true } } });
      my.previewTreePresentation(operations);
    }
    emitChange({ type: "tree.preview" });
    return my;
  };
  /** Compatibility alias for a temporary line-only collapse preview. */
  my.previewCollapseTreeLine = function (height = null) {
    return my.previewCollapseTree(height, { lineOnly: true, showLine: true });
  };
  /** Frame supplied record IDs without changing their selection. */
  my.focus = function (ids) {
    const isScoped = ids && typeof ids === "object" && !Array.isArray(ids) && typeof ids[Symbol.iterator] !== "function";
    focusCamera(isScoped ? ids : { genes: ids || [] });
    return my;
  };
  /** Current committed record bounds in viewport CSS pixels, without clipping. */
  my.screenBounds = function (ids = {}) {
    let bounds = recordBounds(ids, { visibleOnly: true });
    const node = chartSurface(), scene = runtime.getScene();
    if (!node?.isConnected) return null;
    if (ids.figure) bounds = includeBounds(bounds, figureSurface.bounds(container.node(), scene, runtime.renderConfig, plotData?.tree));
    bounds = includeBounds(bounds, figureSurface.targetBounds(container.node(), scene, runtime.renderConfig, plotData?.tree, ids));
    if (!bounds) return null;
    const surface = node.getBoundingClientRect(), camera = getCamera(chartState);
    if (!surface.width || !surface.height || !camera) return null;
    const left = surface.left + camera.x + bounds.minX * camera.k;
    const top = surface.top + camera.y + bounds.minY * camera.k;
    const right = surface.left + camera.x + bounds.maxX * camera.k;
    const bottom = surface.top + camera.y + bounds.maxY * camera.k;
    return { left, top, right, bottom, width: right - left, height: bottom - top };
  };
  my.on = (type, listener) => {
    if (type !== "change") throw new TypeError(`Unsupported chart event: ${type}`);
    if (typeof listener !== "function") throw new TypeError("Chart event listeners must be functions.");
    changeListeners.add(listener);
    return () => changeListeners.delete(listener);
  };
  /** Latest computed layout, excluding transient animation and drag geometry. */
  my.figureBounds = () => figureSurface.bounds(container?.node(), runtime.getScene(), runtime.renderConfig, plotData?.tree);
  my.exportSvg = ({ padding = 20 } = {}) => {
    playback.finishFlip();
    return exportChartSvg({
      data: plotData,
      scene: runtime.getScene(),
      config: runtime.renderConfig,
      scales: runtime.scales,
      ids: runtime.ids,
      padding,
    });
  };
  /** Export the complete committed figure as a tiled PNG Blob. */
  my.exportPng = async ({ padding = 20, scale = 1, maxWidth = 1600, maxHeight = 1600, tileSize = 1024 } = {}) => {
    validatePngOptions({ scale, maxWidth, maxHeight, padding, tileSize });
    const node = container?.node();
    if (!node || !runtime.getScene()) throw new Error("Cannot export a PNG before the chart has rendered.");
    playback.finishFlip();
    const scene = runtime.getScene(), config = runtime.renderConfig, tree = plotData?.tree;
    const bounds = figureSurface.bounds(node, scene, config, tree);
    return renderTiledChartPng({ documentRef: node.ownerDocument, scene, tree, config, scales: runtime.scales, bounds,
      padding, scale, maxWidth, maxHeight, tileSize });
  };
  /** Capture the current camera viewport from the active rendering surface. */
  my.exportViewportPng = async ({ scale = 1, maxWidth = 1600, maxHeight = 1600 } = {}) => {
    validatePngOptions({ scale, maxWidth, maxHeight });
    await my.whenIdle();
    const surface = chartSurface();
    if (!surface) throw new Error("Cannot capture a viewport before the chart has rendered.");
    const webgpu = runtime.config.plot.renderer === "webgpu";
    return captureChartViewportPng({ surface, overlay: webgpu ? overlayCanvas : null,
      collapseLine: isRasterRenderer(runtime.config.plot.renderer) ? collapseLineOverlay.canvas : null,
      background: runtime.renderConfig.figureStyle.background, scale, maxWidth, maxHeight });
  };
  my.destroy = () => {
    completion.cancel("Chart was destroyed.");
    figureSurface.clear();
    fontSet?.removeEventListener("loadingdone", fontsChanged);
    fontSet?.removeEventListener("loadingerror", fontsChanged);
    fontSet = null;
    themeMedia?.removeEventListener("change", systemThemeChanged); themeMedia = null;
    editingUi.dispose();
    stateSnapshots.reset();
    cancelTreePresentationPreview();
    disposeRasterInteraction();
    rasterHitSurface = null;
    disposeRasterInteraction = () => {};
    retainedOverlay?.dispose();
    retainedOverlay = null;
    treeNodeActions?.dispose(); treeNodeActions = null;
    organizationControls?.dispose(); organizationControls = null;
    playback.cancel();
    rasterMotion.dispose();
    collapseLineOverlay.clear();
    rasterMinimap.clear();
    rendererLifecycle.destroy();
    container
      ?.selectAll([
        "svg.clusterMap",
        "div.clusterMapFigureSurface",
        "div.clusterMapFigureDimensions",
        "input.colourPicker",
        "div.tooltip",
        "canvas.clusterMapCanvas",
        "canvas.clusterMapWebGpuOverlay",
        "canvas.clusterMapMinimap",
      ].join(", "))
      .interrupt()
      .remove();
    container = null;
    plotData = plotIndex = null;
    organization = null;
    plotDataDirty = true;
    figureMeasurementContext = null;
    zoom = null;
    canvasZoom = null;
    hasInitialView = false;
    canvasHoverLocusUid = null;
    playback.clearScene();
    rasterCanvas = overlayCanvas = minimapCanvas = null;
    sceneCommit = null;
    model.clear();
    chartState = null;
    clearHistory(false);
    runtime.reset();
    plotSelection.reset();
    changeListeners.clear();
    return my;
  };

  return my;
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

export { COLLAPSE_SLIDER_STEPS, clusterMap as ClusterMap, CompactLinkStore, FactorisedMatches, MixedLinkStore, collapseHeightAtPosition, collapseSliderPosition, collapseSliderScale };
