// The factorised sequence-match columns shared with clustermap and project archives.
export const MATCH_COLUMN_TYPES = Object.freeze({
  geneClusterRanks: Uint32Array,
  setOffsets: Uint32Array,
  setGenes: Uint32Array,
  querySet: Uint32Array,
  targetSet: Uint32Array,
  identity: Float32Array,
  similarity: Float32Array,
});
export const MATCH_COLUMN_NAMES = Object.freeze(Object.keys(MATCH_COLUMN_TYPES));
