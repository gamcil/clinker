import { MATCH_COLUMN_NAMES, MATCH_COLUMN_TYPES } from './match-columns.mjs?v=97adc00efc41869f';

// Consumes the typed-array buffers when clustermap takes ownership.
export function takeFactorisedMatches(session, FactorisedMatches) {
  const links = session?.analysis?.links;
  const clusters = session?.analysis?.clusters;
  if (!FactorisedMatches || !links || !Array.isArray(clusters)) return null;
  const genes = [];
  clusters.forEach((cluster, c) => cluster.loci.forEach((locus, l) =>
    locus.genes.forEach((_, g) => genes.push(`gene-${c}-${l}-${g}`))));
  const names = MATCH_COLUMN_NAMES;
  if (!names.every(name => Array.isArray(links[name]) || ArrayBuffer.isView(links[name]))) return null;
  for (const name of names) {
    if (!Array.isArray(links[name])) continue;
    const score = name === 'identity' || name === 'similarity';
    if (links[name].some(value => !Number.isFinite(value) || value < 0 ||
        (score ? value > 1 : !Number.isInteger(value) || value > 0xffffffff))) return null;
  }
  const columns = Object.fromEntries(names.map(name => {
    const Type = MATCH_COLUMN_TYPES[name];
    return [name, links[name] instanceof Type ? links[name] : Type.from(links[name])];
  }));
  return FactorisedMatches.fromTransferred({ genes, ...columns });
}
