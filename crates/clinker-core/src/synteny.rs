//! Cluster-pair similarity scores and their distance-matrix representation.

#[cfg(test)]
use std::collections::BTreeMap;
use std::collections::HashMap;

use serde::Serialize;

#[cfg(test)]
use crate::Link;
use crate::hierarchy::{ClusterOrdering, ward_ordering};
use crate::{Analysis, Cluster, GeneRef, SequenceMatches, ValidationError};

/// Directional best-hit coverages and their containment-aware similarity.
#[derive(Debug, Clone, Copy, Default, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct ClusterPairSimilarity {
    pub query_coverage: f32,
    pub target_coverage: f32,
    pub similarity: f32,
}

// Tree comparisons give equal weight to both regions; the stored directional
// coverages and containment score remain available to the rest of the app.
fn tree_similarity(pair: ClusterPairSimilarity) -> f64 {
    (f64::from(pair.query_coverage) + f64::from(pair.target_coverage)) / 2.0
}

/// Directional coverages stored once per unordered pair of clusters.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct SimilarityMatrix {
    pub count: usize,
    pub query_coverage: Vec<f32>,
    pub target_coverage: Vec<f32>,
}

impl SimilarityMatrix {
    fn new(count: usize) -> Self {
        let pairs = count.saturating_mul(count.saturating_sub(1)) / 2;
        Self {
            count,
            query_coverage: vec![0.0; pairs],
            target_coverage: vec![0.0; pairs],
        }
    }

    fn index(&self, query: usize, target: usize) -> usize {
        query * (2 * self.count - query - 1) / 2 + target - query - 1
    }

    fn set(&mut self, query: usize, target: usize, pair: ClusterPairSimilarity) {
        let i = self.index(query, target);
        self.query_coverage[i] = pair.query_coverage;
        self.target_coverage[i] = pair.target_coverage;
    }

    pub fn get(&self, query: usize, target: usize) -> ClusterPairSimilarity {
        assert!(query < self.count && target < self.count);
        if query == target {
            return ClusterPairSimilarity::default();
        }
        let (a, b, reverse) = if query < target {
            (query, target, false)
        } else {
            (target, query, true)
        };
        let i = self.index(a, b);
        let (q, t) = (self.query_coverage[i], self.target_coverage[i]);
        ClusterPairSimilarity {
            query_coverage: if reverse { t } else { q },
            target_coverage: if reverse { q } else { t },
            similarity: q.max(t),
        }
    }
}

impl SequenceMatches {
    /// Compute the same directional best-hit scores without storing gene-pair links.
    pub fn cluster_similarity_matrix(
        &self,
        clusters: &[Cluster],
        mut progress: impl FnMut(usize),
    ) -> Result<SimilarityMatrix, ValidationError> {
        self.validate().map_err(ValidationError::SequenceMatches)?;
        let count = clusters.len();
        let mut genes = Vec::<(GeneRef, usize)>::new();
        let mut by_cluster = vec![Vec::new(); count];
        let mut positions = HashMap::new();
        let mut lengths = vec![0usize; count];
        for (cluster, data) in clusters.iter().enumerate() {
            for (locus, data) in data.loci.iter().enumerate() {
                for (gene, data) in data.genes.iter().enumerate() {
                    let reference = GeneRef {
                        cluster,
                        locus,
                        gene,
                    };
                    let index = genes.len();
                    genes.push((reference, data.translation.len()));
                    by_cluster[cluster].push(index);
                    positions.insert(reference, index);
                    lengths[cluster] += data.translation.len();
                }
            }
        }
        let mut gene_set = vec![None; genes.len()];
        let mut set_members = Vec::with_capacity(self.members.offsets().len() - 1);
        for (set, members) in self.members.iter().enumerate() {
            let mut indexed_members = Vec::with_capacity(members.len());
            for gene in members {
                let index = *positions
                    .get(gene)
                    .ok_or(ValidationError::SequenceMatches("invalid gene reference"))?;
                if gene_set[index].replace(set).is_some() {
                    return Err(ValidationError::SequenceMatches(
                        "gene appears in multiple memberships",
                    ));
                }
                indexed_members.push((gene.cluster, index));
            }
            set_members.push(indexed_members);
        }
        let mut outgoing = vec![Vec::<(usize, f32)>::new(); self.members.offsets().len() - 1];
        for i in 0..self.query.len() {
            outgoing[self.query[i] as usize].push((self.target[i] as usize, self.identity[i]));
        }
        let mut matrix = SimilarityMatrix::new(count);
        let mut query_sums = vec![0.0f64; count];
        let mut target_sums = vec![0.0f64; count];
        let mut query_best = vec![0.0f32; count];
        let mut target_best = vec![0.0f32; genes.len()];
        let mut touched_clusters = Vec::new();
        let mut touched_genes = vec![0u64; genes.len().div_ceil(64)];
        let mut completed = 0usize;
        for query_cluster in 0..count {
            query_sums.fill(0.0);
            target_sums.fill(0.0);
            for &query_index in &by_cluster[query_cluster] {
                let Some(set) = gene_set[query_index] else {
                    continue;
                };
                for &(target_set, score) in &outgoing[set] {
                    if score == 0.0 {
                        continue;
                    }
                    let members = &set_members[target_set];
                    let start = members.partition_point(|&(cluster, _)| cluster <= query_cluster);
                    for &(target_cluster, target_index) in &members[start..] {
                        if score > query_best[target_cluster] {
                            if query_best[target_cluster] == 0.0 {
                                touched_clusters.push(target_cluster);
                            }
                            query_best[target_cluster] = score;
                        }
                        if score > target_best[target_index] {
                            if target_best[target_index] == 0.0 {
                                touched_genes[target_index / 64] |= 1u64 << (target_index % 64);
                            }
                            target_best[target_index] = score;
                        }
                    }
                }
                for target in touched_clusters.drain(..) {
                    query_sums[target] +=
                        f64::from(query_best[target]) * genes[query_index].1 as f64;
                    query_best[target] = 0.0;
                }
            }
            for (word_index, word) in touched_genes.iter_mut().enumerate() {
                let mut bits = std::mem::take(word);
                while bits != 0 {
                    let target_index = word_index * 64 + bits.trailing_zeros() as usize;
                    let (gene, length) = genes[target_index];
                    target_sums[gene.cluster] +=
                        f64::from(target_best[target_index]) * length as f64;
                    target_best[target_index] = 0.0;
                    bits &= bits - 1;
                }
            }
            for target in query_cluster + 1..count {
                let query_coverage = if lengths[query_cluster] == 0 {
                    0.0
                } else {
                    query_sums[target] / lengths[query_cluster] as f64
                };
                let target_coverage = if lengths[target] == 0 {
                    0.0
                } else {
                    target_sums[target] / lengths[target] as f64
                };
                matrix.set(
                    query_cluster,
                    target,
                    ClusterPairSimilarity {
                        query_coverage: query_coverage as f32,
                        target_coverage: target_coverage as f32,
                        similarity: query_coverage.max(target_coverage) as f32,
                    },
                );
                completed += 1;
            }
            progress(completed);
        }
        if count == 0 {
            progress(0);
        }
        Ok(matrix)
    }
}

impl Analysis {
    /// Calculate containment-aware, per-gene best-hit similarity.
    ///
    /// Each gene contributes at most its strongest retained identity, weighted
    /// by its translated protein length. The larger directional coverage is
    /// used so a well-matched smaller cluster remains similar to a larger
    /// cluster that contains it.
    pub fn synteny_matrix(&self) -> Result<Vec<Vec<f64>>, ValidationError> {
        let matrix = self.cluster_similarity_matrix()?;
        Ok((0..matrix.count)
            .map(|i| {
                (0..matrix.count)
                    .map(|j| f64::from(matrix.get(i, j).similarity))
                    .collect()
            })
            .collect())
    }

    /// Calculate directional best-hit coverages for every cluster pair.
    ///
    /// At `[query][target]`, `query_coverage` is query → target and
    /// `target_coverage` is target → query. The mirrored entry swaps them.
    pub fn cluster_similarity_matrix(&self) -> Result<SimilarityMatrix, ValidationError> {
        self.cluster_similarity_matrix_with_progress(|_| {})
    }

    /// As [`Analysis::cluster_similarity_matrix`], reporting completed
    /// unordered cluster pairs.
    pub fn cluster_similarity_matrix_with_progress(
        &self,
        mut progress: impl FnMut(usize),
    ) -> Result<SimilarityMatrix, ValidationError> {
        self.validate()?;
        self.links
            .cluster_similarity_matrix(&self.clusters, &mut progress)
    }

    /// Create a pairwise distance matrix for row ordering.
    pub fn synteny_distance_matrix(&self) -> Result<Vec<Vec<f64>>, ValidationError> {
        let mut matrix = self.synteny_matrix()?;
        for (row_index, row) in matrix.iter_mut().enumerate() {
            for (column_index, value) in row.iter_mut().enumerate() {
                *value = if row_index == column_index {
                    0.0
                } else {
                    1.0 - *value
                };
            }
        }
        Ok(matrix)
    }

    /// Order clusters by Ward linkage with bounded leaf ordering.
    ///
    /// A complete reversal has the same neighbour-distance score, so orient
    /// the final sequence with its strongest linked component first. Component
    /// strength is the total pairwise similarity within it, then its number of
    /// clusters as a tie-breaker.
    pub fn cluster_order(&self) -> Result<Vec<usize>, ValidationError> {
        let similarities = self.cluster_similarity_matrix()?;
        Ok(self
            .cluster_ordering_from_similarity_matrix(&similarities)
            .order)
    }

    /// Retain the hierarchical topology, oriented to the bounded display order.
    pub(crate) fn cluster_ordering_from_similarity_matrix(
        &self,
        matrix: &SimilarityMatrix,
    ) -> ClusterOrdering {
        self.cluster_ordering_with_link_presence(matrix, !self.links.is_empty())
    }

    pub(crate) fn cluster_ordering_with_link_presence(
        &self,
        matrix: &SimilarityMatrix,
        has_links: bool,
    ) -> ClusterOrdering {
        let count = self.clusters.len();
        if count < 2 || !has_links {
            return ClusterOrdering {
                order: (0..count).collect(),
                merges: Vec::new(),
                heights: Vec::new(),
            };
        }
        assert_eq!(matrix.count, count);
        let ClusterOrdering {
            mut order,
            mut merges,
            heights,
        } = ward_ordering(count, |query, target| {
            1.0 - tree_similarity(matrix.get(query, target))
        });
        orient_strongest_component_first_by(&mut order, count, |i, j| {
            tree_similarity(matrix.get(i, j))
        });
        let mut positions = vec![0; count + merges.len()];
        for (position, &leaf) in order.iter().enumerate() {
            positions[leaf] = position;
        }
        for (index, pair) in merges.iter_mut().enumerate() {
            if positions[pair[0]] > positions[pair[1]] {
                pair.swap(0, 1);
            }
            positions[count + index] = positions[pair[0]];
        }
        ClusterOrdering {
            order,
            merges,
            heights,
        }
    }
}

#[cfg(test)]
fn orient_strongest_component_first(order: &mut [usize], similarities: &[Vec<f64>]) {
    orient_strongest_component_first_by(order, similarities.len(), |i, j| similarities[i][j]);
}

fn orient_strongest_component_first_by(
    order: &mut [usize],
    count: usize,
    similarity: impl Fn(usize, usize) -> f64,
) {
    let mut components = (0..count).collect::<Vec<_>>();
    for query in 0..count {
        for target in query + 1..count {
            if similarity(query, target) > 0.0 {
                union_components(&mut components, query, target);
            }
        }
    }
    for cluster in 0..count {
        components[cluster] = find_component(&mut components, cluster);
    }
    let mut strengths = vec![(0.0, 0); count];
    for (cluster, &component) in components.iter().enumerate() {
        strengths[component].1 += 1;
        for (other, &other_component) in components.iter().enumerate().skip(cluster + 1) {
            if other_component == component {
                strengths[component].0 += similarity(cluster, other);
            }
        }
    }
    let first = components[order[0]];
    let last = components[*order.last().expect("an order contains a cluster")];
    if compare_component_strengths(strengths[last], strengths[first]).is_gt() {
        order.reverse();
    }
}

fn find_component(parent: &mut [usize], cluster: usize) -> usize {
    if parent[cluster] != cluster {
        parent[cluster] = find_component(parent, parent[cluster]);
    }
    parent[cluster]
}

fn union_components(parent: &mut [usize], one: usize, two: usize) {
    let one_root = find_component(parent, one);
    let two_root = find_component(parent, two);
    if one_root != two_root {
        // Retaining the lower root makes the component IDs reproducible.
        parent[one_root.max(two_root)] = one_root.min(two_root);
    }
}

fn compare_component_strengths(left: (f64, usize), right: (f64, usize)) -> std::cmp::Ordering {
    left.0
        .total_cmp(&right.0)
        .then_with(|| left.1.cmp(&right.1))
}

#[cfg(test)]
fn containment_similarity<'a>(
    query: &Cluster,
    target: &Cluster,
    links: impl IntoIterator<Item = &'a Link>,
) -> ClusterPairSimilarity {
    let mut query_hits = BTreeMap::<GeneRef, f64>::new();
    let mut target_hits = BTreeMap::<GeneRef, f64>::new();
    for link in links {
        query_hits
            .entry(link.query)
            .and_modify(|identity| *identity = identity.max(f64::from(link.identity)))
            .or_insert(f64::from(link.identity));
        target_hits
            .entry(link.target)
            .and_modify(|identity| *identity = identity.max(f64::from(link.identity)))
            .or_insert(f64::from(link.identity));
    }
    let protein_length = |cluster: &Cluster, gene: GeneRef| {
        cluster.loci[gene.locus].genes[gene.gene].translation.len()
    };
    let coverage = |hits: &BTreeMap<GeneRef, f64>, cluster: &Cluster| {
        let total_length = cluster
            .loci
            .iter()
            .flat_map(|locus| locus.genes.iter())
            .map(|gene| gene.translation.len())
            .sum::<usize>();
        if total_length == 0 {
            0.0
        } else {
            hits.iter()
                .map(|(gene, identity)| *identity * protein_length(cluster, *gene) as f64)
                .sum::<f64>()
                / total_length as f64
        }
    };
    let query_coverage = coverage(&query_hits, query);
    let target_coverage = coverage(&target_hits, target);
    ClusterPairSimilarity {
        query_coverage: query_coverage as f32,
        target_coverage: target_coverage as f32,
        similarity: query_coverage.max(target_coverage) as f32,
    }
}

#[cfg(test)]
mod tests {
    use super::orient_strongest_component_first;
    use crate::{Analysis, Cluster, Gene, GeneRef, Link, Locus};

    fn cluster(name: &str, genes: usize) -> Cluster {
        cluster_with_lengths(name, &vec![1; genes])
    }

    fn cluster_with_lengths(name: &str, lengths: &[usize]) -> Cluster {
        Cluster {
            name: name.into(),
            source_file: None,
            organism: None,
            loci: vec![Locus {
                name: name.into(),
                features: Vec::new(),

                start: 0,
                end: lengths.iter().map(|length| *length as u64).sum(),
                genes: lengths
                    .iter()
                    .enumerate()
                    .map(|(index, length)| Gene {
                        label: format!("{name}-{index}"),
                        names: Vec::new(),
                        start: index as u64,
                        end: index as u64 + 1,
                        strand: 1,
                        translation: "M".repeat(*length),
                        domains: Vec::new(),
                    })
                    .collect(),
            }],
        }
    }

    fn link(query_gene: usize, target_gene: usize, identity: f32) -> Link {
        link_between(0, query_gene, 1, target_gene, identity)
    }

    fn link_between(
        query_cluster: usize,
        query_gene: usize,
        target_cluster: usize,
        target_gene: usize,
        identity: f32,
    ) -> Link {
        Link {
            query: GeneRef {
                cluster: query_cluster,
                locus: 0,
                gene: query_gene,
            },
            target: GeneRef {
                cluster: target_cluster,
                locus: 0,
                gene: target_gene,
            },
            identity,
            similarity: identity,
        }
    }

    #[test]
    fn tree_score_averages_directional_coverages() {
        let pair = super::ClusterPairSimilarity {
            query_coverage: 1.0,
            target_coverage: 0.5,
            similarity: 1.0,
        };
        assert_eq!(super::tree_similarity(pair), 0.75);
    }

    #[test]
    fn uses_the_best_hit_once_per_gene_and_normalizes_by_cluster_size() {
        let analysis = Analysis {
            clusters: vec![cluster("one", 2), cluster("two", 2)],
            links: crate::alignment::test_matches(vec![
                link(0, 0, 0.8),
                link(0, 1, 0.9),
                link(1, 1, 0.7),
            ]),
        };
        assert!((analysis.synteny_matrix().unwrap()[0][1] - 0.85).abs() < 1e-6);
        assert!((analysis.synteny_distance_matrix().unwrap()[0][1] - 0.15).abs() < 1e-6);
    }

    #[test]
    fn scores_cluster_pairs_after_the_first_input_pair() {
        let analysis = Analysis {
            clusters: vec![cluster("zero", 2), cluster("one", 2), cluster("two", 2)],
            links: crate::alignment::test_matches(vec![
                link_between(1, 0, 2, 0, 0.8),
                link_between(1, 1, 2, 1, 0.9),
            ]),
        };

        assert!((analysis.synteny_matrix().unwrap()[1][2] - 0.85).abs() < 1e-6);
    }

    #[test]
    fn packed_matrix_preserves_direction_and_pair_order() {
        let analysis = Analysis {
            clusters: vec![cluster("one", 1), cluster("two", 2), cluster("three", 1)],
            links: crate::alignment::test_matches(vec![
                link_between(0, 0, 1, 0, 0.8),
                link_between(1, 1, 2, 0, 0.6),
            ]),
        };
        let matrix = analysis.cluster_similarity_matrix().unwrap();
        assert_eq!(matrix.query_coverage.len(), 3);
        let forward = matrix.get(0, 1);
        let reverse = matrix.get(1, 0);
        assert_eq!(forward.query_coverage, reverse.target_coverage);
        assert_eq!(forward.target_coverage, reverse.query_coverage);
        assert_eq!(forward.similarity, reverse.similarity);
        assert!(forward.query_coverage > forward.target_coverage);
        assert_eq!(matrix.get(0, 2).similarity, 0.0);
        assert_eq!(matrix.get(1, 1).similarity, 0.0);
        assert!(matrix.get(1, 2).similarity > 0.0);
    }

    #[test]
    fn factorised_fingerprint_matches_clustermap() {
        use crate::{SequenceMatches, SequenceMemberships};
        let gene = |cluster| GeneRef {
            cluster,
            locus: 0,
            gene: 0,
        };
        let matches = SequenceMatches {
            members: SequenceMemberships::from_groups(vec![vec![gene(0), gene(1)]]),
            query: vec![0],
            target: vec![0],
            identity: vec![1.0],
            similarity: vec![1.0],
        };
        let clusters = vec![
            cluster_with_lengths("a", &[10]),
            cluster_with_lengths("b", &[10]),
        ];
        assert_eq!(
            matches.fingerprint(&clusters).unwrap(),
            "fm1-662dacc3075c27d7"
        );
    }

    #[test]
    fn factorised_scores_match_expanded_links_for_directed_and_self_matches() {
        use crate::{SequenceMatches, SequenceMemberships};
        let gene = |cluster, gene| GeneRef {
            cluster,
            locus: 0,
            gene,
        };
        let matches = SequenceMatches {
            members: SequenceMemberships::from_groups(vec![
                vec![gene(0, 0), gene(1, 0), gene(1, 1), gene(3, 0)],
                vec![gene(0, 1), gene(2, 0)],
                vec![gene(2, 1), gene(3, 1)],
            ]),
            query: vec![0, 1, 0, 2, 1],
            target: vec![1, 0, 0, 0, 2],
            identity: vec![0.5, 0.7, 1.0, 0.6, 0.4],
            similarity: vec![0.6, 0.8, 1.0, 0.7, 0.5],
        };
        let clusters = vec![
            cluster_with_lengths("a", &[10, 11]),
            cluster_with_lengths("b", &[12, 13]),
            cluster_with_lengths("c", &[14, 15]),
            cluster_with_lengths("d", &[16, 17]),
        ];
        let analysis = Analysis {
            clusters,
            links: matches.clone(),
        };
        let (ranks, offsets, genes) = matches.members.to_columns(&analysis.clusters).unwrap();
        let decoded = SequenceMemberships::from_index_columns(
            &analysis.clusters,
            &ranks,
            offsets.clone(),
            genes.clone(),
        )
        .unwrap();
        assert_eq!(decoded.offsets(), matches.members.offsets());
        assert_eq!(decoded.genes(), matches.members.genes());
        let mut bad_ranks = ranks.clone();
        bad_ranks[0] = 1;
        assert!(
            SequenceMemberships::from_index_columns(&analysis.clusters, &bad_ranks, offsets, genes)
                .is_err()
        );
        let expanded = analysis.cluster_similarity_matrix().unwrap();
        let links: Vec<_> = matches.links(0).collect();
        for q in 0..analysis.clusters.len() {
            for t in q + 1..analysis.clusters.len() {
                let reference = super::containment_similarity(
                    &analysis.clusters[q],
                    &analysis.clusters[t],
                    links
                        .iter()
                        .filter(|link| link.query.cluster == q && link.target.cluster == t),
                );
                assert_eq!(expanded.get(q, t), reference);
            }
        }
        let compact = matches
            .cluster_similarity_matrix(&analysis.clusters, |_| {})
            .unwrap();
        assert_eq!(compact, expanded);
        let compact_order = analysis.cluster_ordering_from_similarity_matrix(&compact);
        let expanded_order = analysis.cluster_ordering_from_similarity_matrix(&expanded);
        assert_eq!(compact_order.order, expanded_order.order);
        assert_eq!(compact_order.merges, expanded_order.merges);
        assert_eq!(compact_order.heights, expanded_order.heights);
        let expanded_figure = analysis
            .prepare_figure(crate::RowOrder::Similarity, &[], |_| {})
            .unwrap();
        let compact_figure = analysis
            .prepare_figure(crate::RowOrder::Similarity, &[], |_| {})
            .unwrap();
        assert_eq!(compact_figure.plot_data, expanded_figure.plot_data);
        assert_eq!(
            compact_figure.similarity_matrix,
            expanded_figure.similarity_matrix
        );
    }

    #[test]
    fn sorted_and_unsorted_links_produce_the_same_similarity() {
        let mut analysis = Analysis {
            clusters: vec![cluster("zero", 2), cluster("one", 2), cluster("two", 2)],
            links: crate::alignment::test_matches(vec![
                link_between(0, 0, 1, 1, 0.8),
                link_between(0, 1, 2, 0, 0.7),
                link_between(1, 1, 2, 1, 0.9),
            ]),
        };
        let sorted = analysis.cluster_similarity_matrix().unwrap();
        analysis.links.query.reverse();
        analysis.links.target.reverse();
        analysis.links.identity.reverse();
        analysis.links.similarity.reverse();
        assert_eq!(analysis.cluster_similarity_matrix().unwrap(), sorted);
        analysis.links.query.push(analysis.links.query[0]);
        analysis.links.target.push(analysis.links.target[0]);
        analysis.links.identity.push(analysis.links.identity[0]);
        analysis.links.similarity.push(analysis.links.similarity[0]);
        assert!(analysis.validate().is_err());
    }

    #[test]
    fn weights_best_hits_by_protein_length() {
        let analysis = Analysis {
            clusters: vec![
                cluster_with_lengths("one", &[100, 10]),
                cluster_with_lengths("two", &[100, 10]),
            ],
            links: crate::alignment::test_matches(vec![link(0, 0, 0.9)]),
        };

        assert!((analysis.synteny_matrix().unwrap()[0][1] - 90.0 / 110.0).abs() < 1e-6);
    }

    #[test]
    fn retained_dendrogram_reproduces_the_computed_order() {
        let analysis = Analysis {
            clusters: (0..5).map(|index| cluster(&index.to_string(), 1)).collect(),
            links: crate::alignment::test_matches(vec![
                link_between(0, 0, 1, 0, 0.95),
                link_between(1, 0, 2, 0, 0.8),
                link_between(3, 0, 4, 0, 0.7),
            ]),
        };
        let matrix = analysis.cluster_similarity_matrix().unwrap();
        let ordering = analysis.cluster_ordering_from_similarity_matrix(&matrix);
        assert_eq!(ordering.order, analysis.cluster_order().unwrap());
        assert_eq!(ordering.merges.len(), 4);
        let figure = analysis
            .prepare_figure(crate::RowOrder::Similarity, &[], |_| {})
            .unwrap();
        let tree = serde_json::to_value(figure.clustering_dendrogram.unwrap()).unwrap();
        let nodes = tree["nodes"].as_array().unwrap();
        let root_height = ordering.heights.last().unwrap();
        let mut leaves = Vec::new();
        let mut stack = vec![(tree["root"].as_str().unwrap(), 0.0)];
        while let Some((uid, distance)) = stack.pop() {
            let node = nodes.iter().find(|node| node["uid"] == uid).unwrap();
            if let Some(children) = node["children"].as_array() {
                for child in children.iter().rev() {
                    let child = nodes.iter().find(|node| node["uid"] == *child).unwrap();
                    let length = child["branchLength"].as_f64().unwrap();
                    assert!(length.is_finite() && length >= 0.0);
                    stack.push((child["uid"].as_str().unwrap(), distance + length));
                }
            } else {
                leaves.push(node["cluster"].as_str().unwrap().to_owned());
                assert!((distance - root_height).abs() < 1e-12);
            }
        }
        assert_eq!(
            leaves,
            ordering
                .order
                .iter()
                .map(|index| format!("cluster-{index}"))
                .collect::<Vec<_>>()
        );
        let empty = Analysis {
            clusters: analysis.clusters,
            links: Default::default(),
        };
        assert!(
            empty
                .cluster_ordering_from_similarity_matrix(&matrix)
                .merges
                .is_empty()
        );
    }

    #[test]
    fn puts_the_most_connected_component_at_the_top() {
        // Clusters 0–2 are the dense main block; 3–4 are a smaller pair.
        let similarities = vec![
            vec![0.0, 0.9, 0.8, 0.0, 0.0],
            vec![0.9, 0.0, 0.9, 0.0, 0.0],
            vec![0.8, 0.9, 0.0, 0.0, 0.0],
            vec![0.0, 0.0, 0.0, 0.0, 0.7],
            vec![0.0, 0.0, 0.0, 0.7, 0.0],
        ];
        let mut order = vec![3, 4, 2, 1, 0];

        orient_strongest_component_first(&mut order, &similarities);

        assert_eq!(order, vec![0, 1, 2, 4, 3]);
    }
}
