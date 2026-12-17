//! Automatic locus ordering and orientation for plot output.

#[cfg(test)]
use std::collections::BTreeMap;

pub(crate) mod graph;

#[cfg(test)]
use crate::Link;
use crate::{Analysis, Cluster, GeneRef, SequenceMatches};

#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct LocusPlacement {
    pub locus: usize,
    pub reversed: bool,
    /// Absolute display offset in locus coordinates. `None` is used only while
    /// an unanchored locus is waiting for deterministic fallback placement.
    pub offset: Option<f64>,
    anchor: Option<f64>,
}

#[derive(Debug, Clone, Copy)]
struct PositionedGene {
    reference: GeneRef,
    position: f64,
}

/// Arrange each cluster's loci against the already placed clusters.
#[cfg(test)]
pub(crate) fn auto_locus_layouts(
    analysis: &Analysis,
    cluster_order: &[usize],
) -> Vec<Vec<LocusPlacement>> {
    let neighbours = FactorisedNeighbourIndex::new(&analysis.links, &analysis.clusters);
    let mut parents = (0..analysis.clusters.len()).collect::<Vec<_>>();
    connect_match_components(&analysis.links, &mut parents);
    auto_locus_layouts_inner(
        &analysis.clusters,
        cluster_order,
        &neighbours,
        parents,
        usize::MAX,
        usize::MAX,
        &mut |_| {},
    )
}

#[cfg(test)]
pub(crate) fn auto_locus_layouts_with_progress(
    analysis: &Analysis,
    cluster_order: &[usize],
    mut progress: impl FnMut(usize),
) -> Vec<Vec<LocusPlacement>> {
    let neighbours = FactorisedNeighbourIndex::new(&analysis.links, &analysis.clusters);
    let mut parents = (0..analysis.clusters.len()).collect::<Vec<_>>();
    connect_match_components(&analysis.links, &mut parents);
    auto_locus_layouts_inner(
        &analysis.clusters,
        cluster_order,
        &neighbours,
        parents,
        usize::MAX,
        usize::MAX,
        &mut progress,
    )
}

#[cfg(test)]
fn auto_locus_layouts_inner(
    clusters: &[Cluster],
    cluster_order: &[usize],
    neighbours: &impl NeighbourSource,
    parents: Vec<usize>,
    placement_limit: usize,
    orientation_limit: usize,
    progress: &mut impl FnMut(usize),
) -> Vec<Vec<LocusPlacement>> {
    progress(0);
    let mut placed = Vec::<Vec<PositionedGene>>::new();
    let mut placed_reversed = Vec::<bool>::new();
    let mut roots = parents.clone();
    let components: Vec<_> = (0..clusters.len())
        .map(|index| component_root(&mut roots, index))
        .collect();
    let mut previous = vec![Vec::<usize>::new(); clusters.len()];
    let mut placed_loci: Vec<Vec<Option<usize>>> = clusters
        .iter()
        .map(|cluster| vec![None; cluster.loci.len()])
        .collect();
    let mut alignment_row = Vec::new();
    let mut match_scores = Vec::new();
    let mut layouts = Vec::with_capacity(cluster_order.len());
    for &cluster_index in cluster_order {
        let cluster = &clusters[cluster_index];
        let mut layout = cluster
            .loci
            .iter()
            .enumerate()
            .map(|(locus, locus_data)| {
                let forward = positioned_genes(cluster_index, locus, locus_data, false);
                let reverse = positioned_genes(cluster_index, locus, locus_data, true);
                let mut references = BTreeMap::<usize, Vec<(usize, GeneRef, f32)>>::new();
                let mut anchors = vec![Vec::new(); forward.len()];
                neighbours.visit_placed(
                    &forward,
                    &placed,
                    &placed_loci,
                    &previous[components[cluster_index]],
                    placement_limit,
                    &mut |index, gene_index, other, score| {
                        let reference = &placed[index];
                        references
                            .entry(index)
                            .or_default()
                            .push((gene_index, other, score));
                        let position = if reference[0].reference.gene == 0 {
                            other.gene
                        } else {
                            reference.len() - 1 - other.gene
                        };
                        anchors[gene_index].push((reference[position].position, score));
                    },
                );
                let mut single_gene_direction = None::<(f32, bool, bool)>;
                if forward.len() == 1 && locus_data.genes[0].strand != 0 {
                    let strand = locus_data.genes[0].strand;
                    for (&index, links) in &references {
                        for &(_, other, score) in links {
                            let other_strand =
                                clusters[other.cluster].loci[other.locus].genes[other.gene].strand;
                            if other_strand == 0 {
                                continue;
                            }
                            let flip = (strand != other_strand) ^ placed_reversed[index];
                            match &mut single_gene_direction {
                                Some((best, direction, ambiguous)) if score == *best => {
                                    *ambiguous |= *direction != flip;
                                }
                                Some((best, _, _)) if score < *best => {}
                                _ => single_gene_direction = Some((score, flip, false)),
                            }
                        }
                    }
                }
                let mut forward_score = 0.0_f64;
                let mut reverse_score = 0.0_f64;
                for (index, links) in
                    orientation_references_with_limit(references, orientation_limit)
                        .into_iter()
                        .filter(|_| forward.len() > 1)
                {
                    let reference = &placed[index];
                    fill_collected_scores(forward.len(), reference, &links, &mut match_scores);
                    let f = alignment_score(
                        &match_scores,
                        forward.len(),
                        reference.len(),
                        false,
                        &mut alignment_row,
                    );
                    let r = alignment_score(
                        &match_scores,
                        forward.len(),
                        reference.len(),
                        true,
                        &mut alignment_row,
                    );
                    forward_score = forward_score.max(f);
                    reverse_score = reverse_score.max(r);
                }
                let reversed = if reverse_score == forward_score && forward.len() == 1 {
                    single_gene_direction.is_some_and(|(_, flip, ambiguous)| flip && !ambiguous)
                } else {
                    reverse_score > forward_score
                };
                let positioned = if reversed { &reverse } else { &forward };
                let placement = consensus_placement(positioned, &anchors, reversed);
                LocusPlacement {
                    locus,
                    reversed,
                    offset: placement.map(|(_, offset)| offset),
                    anchor: placement.map(|(anchor, _)| anchor),
                }
            })
            .collect::<Vec<_>>();
        layout.sort_by(|left, right| match (left.anchor, right.anchor) {
            (Some(left_anchor), Some(right_anchor)) => left_anchor
                .total_cmp(&right_anchor)
                .then(left.locus.cmp(&right.locus)),
            (Some(_), None) => std::cmp::Ordering::Less,
            (None, Some(_)) => std::cmp::Ordering::Greater,
            (None, None) => left.locus.cmp(&right.locus),
        });
        place_unanchored_loci(cluster, &mut layout);
        for placement in &layout {
            let locus = &cluster.loci[placement.locus];
            let offset = placement.offset.unwrap_or(0.0);
            let positioned =
                positioned_genes(cluster_index, placement.locus, locus, placement.reversed)
                    .into_iter()
                    .map(|mut gene| {
                        gene.position += offset;
                        gene
                    })
                    .collect::<Vec<_>>();
            placed_loci[cluster_index][placement.locus] = Some(placed.len());
            placed.push(positioned);
            placed_reversed.push(placement.reversed);
        }
        layouts.push(layout);
        previous[components[cluster_index]].push(cluster_index);
        progress(layouts.len());
    }
    center_disconnected_components(clusters, parents, cluster_order, &mut layouts);
    if cluster_order.is_empty() {
        progress(0);
    }
    layouts
}

#[cfg(test)]
const MAX_PLACEMENT_CLUSTERS: usize = 10;
#[cfg(test)]
const MAX_ORIENTATION_REFERENCES: usize = 5;
#[cfg(test)]
type ReferenceLinks = Vec<(usize, GeneRef, f32)>;

#[cfg(test)]
fn orientation_references(
    references: BTreeMap<usize, ReferenceLinks>,
) -> Vec<(usize, ReferenceLinks)> {
    orientation_references_with_limit(references, MAX_ORIENTATION_REFERENCES)
}

#[cfg(test)]
fn orientation_references_with_limit(
    references: BTreeMap<usize, ReferenceLinks>,
    limit: usize,
) -> Vec<(usize, ReferenceLinks)> {
    if references.len() <= limit {
        return references.into_iter().collect();
    }
    let mut ranked = references
        .into_iter()
        .map(|(index, links)| {
            let evidence = links
                .iter()
                .map(|(_, _, score)| f64::from(*score))
                .sum::<f64>();
            (index, evidence, links)
        })
        .collect::<Vec<_>>();
    ranked.sort_unstable_by(|left, right| right.1.total_cmp(&left.1).then(left.0.cmp(&right.0)));
    ranked
        .into_iter()
        .take(limit)
        .map(|(index, _, links)| (index, links))
        .collect()
}

/// Link-disconnected components have no evidence-defined relative x-position.
/// Preserve the first (normally most connected) component and centre every
/// other component on it so arbitrary locus lengths cannot create large
/// horizontal jumps between otherwise coherent blocks.
#[cfg(test)]
fn center_disconnected_components(
    clusters: &[Cluster],
    mut parents: Vec<usize>,
    cluster_order: &[usize],
    layouts: &mut [Vec<LocusPlacement>],
) {
    let Some(&reference_cluster) = cluster_order.first() else {
        return;
    };
    let mut extents = BTreeMap::<usize, (f64, f64)>::new();
    for (&cluster_index, layout) in cluster_order.iter().zip(layouts.iter()) {
        let root = component_root(&mut parents, cluster_index);
        for placement in layout {
            let Some(offset) = placement.offset else {
                continue;
            };
            let locus = &clusters[cluster_index].loci[placement.locus];
            let end = offset + (locus.end - locus.start) as f64;
            extents
                .entry(root)
                .and_modify(|extent| {
                    extent.0 = extent.0.min(offset);
                    extent.1 = extent.1.max(end);
                })
                .or_insert((offset, end));
        }
    }

    let reference_root = component_root(&mut parents, reference_cluster);
    let Some(&(reference_start, reference_end)) = extents.get(&reference_root) else {
        return;
    };
    let reference_centre = (reference_start + reference_end) / 2.0;
    let shifts = extents
        .iter()
        .map(|(&root, &(start, end))| (root, reference_centre - (start + end) / 2.0))
        .collect::<BTreeMap<_, _>>();

    for (&cluster_index, layout) in cluster_order.iter().zip(layouts.iter_mut()) {
        let shift = shifts[&component_root(&mut parents, cluster_index)];
        for placement in layout {
            if let Some(offset) = &mut placement.offset {
                *offset += shift;
            }
        }
    }
}

fn component_root(parents: &mut [usize], mut cluster: usize) -> usize {
    while parents[cluster] != cluster {
        parents[cluster] = parents[parents[cluster]];
        cluster = parents[cluster];
    }
    cluster
}

fn union_components(parents: &mut [usize], left: usize, right: usize) {
    let left_root = component_root(parents, left);
    let right_root = component_root(parents, right);
    if left_root != right_root {
        parents[right_root] = left_root;
    }
}

#[cfg(test)]
fn connect_match_components(matches: &SequenceMatches, parents: &mut [usize]) {
    for (&query, &target) in matches.query.iter().zip(&matches.target) {
        let left = &matches.members[query as usize];
        let right = &matches.members[target as usize];
        let (Some(first), Some(last)) = (left.first(), right.last()) else {
            continue;
        };
        if first.cluster >= last.cluster {
            continue;
        }
        let mut previous = None;
        for gene in left.iter().take_while(|gene| gene.cluster < last.cluster) {
            if previous != Some(gene.cluster) {
                union_components(parents, gene.cluster, last.cluster);
                previous = Some(gene.cluster);
            }
        }
        previous = None;
        for gene in right.iter().filter(|gene| gene.cluster > first.cluster) {
            if previous != Some(gene.cluster) {
                union_components(parents, first.cluster, gene.cluster);
                previous = Some(gene.cluster);
            }
        }
    }
}

/// Give loci without a homology anchor a real position before they can become
/// references for later clusters. Leaving these positions to the renderer
/// would make the displayed packing differ from the zero offset assumed by
/// the following dynamic-programming pass.
fn place_unanchored_loci(cluster: &crate::Cluster, layout: &mut [LocusPlacement]) {
    let gap = typical_gene_span(cluster);
    let rightmost_anchor = layout
        .iter()
        .filter_map(|placement| {
            placement.offset.map(|offset| {
                offset
                    + (cluster.loci[placement.locus].end - cluster.loci[placement.locus].start)
                        as f64
            })
        })
        .max_by(f64::total_cmp);
    let mut cursor = rightmost_anchor.map_or(0.0, |right| right + gap);

    for placement in layout
        .iter_mut()
        .filter(|placement| placement.offset.is_none())
    {
        placement.offset = Some(cursor);
        cursor +=
            (cluster.loci[placement.locus].end - cluster.loci[placement.locus].start) as f64 + gap;
    }
}

/// Use roughly one gene of separation so fallback packing scales naturally
/// across compact and large-coordinate records without depending on a
/// renderer-specific pixel spacing.
fn typical_gene_span(cluster: &crate::Cluster) -> f64 {
    let mut spans = cluster
        .loci
        .iter()
        .flat_map(|locus| &locus.genes)
        .filter_map(|gene| gene.end.checked_sub(gene.start).filter(|span| *span > 0))
        .collect::<Vec<_>>();
    spans.sort_unstable();
    spans.get(spans.len() / 2).copied().unwrap_or(1) as f64
}

fn positioned_genes(
    cluster: usize,
    locus: usize,
    locus_data: &crate::Locus,
    reversed: bool,
) -> Vec<PositionedGene> {
    // The renderer normalizes every locus to a zero origin, so offsets must
    // use the same locus-local coordinate system rather than GenBank's raw
    // record coordinates.
    let centre = |gene: &crate::Gene| {
        (gene.start - locus_data.start) as f64 + (gene.end - gene.start) as f64 / 2.0
    };
    let display_position = |gene: &crate::Gene| {
        if reversed {
            (locus_data.end - locus_data.start) as f64 - centre(gene)
        } else {
            centre(gene)
        }
    };
    (0..locus_data.genes.len())
        .map(|index| {
            if reversed {
                locus_data.genes.len() - 1 - index
            } else {
                index
            }
        })
        .map(|gene| PositionedGene {
            reference: GeneRef {
                cluster,
                locus,
                gene,
            },
            position: display_position(&locus_data.genes[gene]),
        })
        .collect()
}

trait NeighbourSource {
    #[cfg(test)]
    fn visit_placed(
        &self,
        forward: &[PositionedGene],
        placed: &[Vec<PositionedGene>],
        placed_loci: &[Vec<Option<usize>>],
        previous: &[usize],
        limit: usize,
        visit: &mut dyn FnMut(usize, usize, GeneRef, f32),
    ) {
        visit_placed_limited(self, forward, placed, placed_loci, previous, limit, visit);
    }
    fn visit_locus(
        &self,
        gene: GeneRef,
        locus: (usize, usize),
        reference: &[PositionedGene],
        visit: &mut dyn FnMut(GeneRef, f32),
    );
}

#[cfg(test)]
fn visit_placed_limited(
    source: &(impl NeighbourSource + ?Sized),
    forward: &[PositionedGene],
    placed: &[Vec<PositionedGene>],
    placed_loci: &[Vec<Option<usize>>],
    previous: &[usize],
    limit: usize,
    visit: &mut dyn FnMut(usize, usize, GeneRef, f32),
) {
    let mut linked = 0;
    let mut seed = previous.first().copied();
    let mut nearby = previous
        .iter()
        .rev()
        .copied()
        .filter(|c| Some(*c) != previous.first().copied());
    while let Some(cluster) = if linked < limit {
        nearby.next().or_else(|| seed.take())
    } else {
        seed.take()
    } {
        let mut has_links = false;
        for (locus, index) in placed_loci[cluster].iter().enumerate() {
            let Some(index) = *index else { continue };
            for (gene_index, gene) in forward.iter().enumerate() {
                source.visit_locus(
                    gene.reference,
                    (cluster, locus),
                    &placed[index],
                    &mut |other, score| {
                        has_links = true;
                        visit(index, gene_index, other, score);
                    },
                );
            }
        }
        if has_links {
            linked += 1;
        }
    }
}

struct FactorisedNeighbourIndex<'a> {
    matches: &'a SequenceMatches,
    gene_sets: Vec<Vec<Vec<Option<usize>>>>,
    outgoing: Vec<Vec<usize>>,
    #[cfg(test)]
    incoming: Vec<Vec<usize>>,
    #[cfg(test)]
    edge_order: Vec<usize>,
}

impl<'a> FactorisedNeighbourIndex<'a> {
    fn new(matches: &'a SequenceMatches, clusters: &[Cluster]) -> Self {
        let sets = matches.members.offsets().len() - 1;
        let mut gene_sets: Vec<Vec<Vec<Option<usize>>>> = clusters
            .iter()
            .map(|cluster| {
                cluster
                    .loci
                    .iter()
                    .map(|locus| vec![None; locus.genes.len()])
                    .collect()
            })
            .collect();
        for (set, members) in matches.members.iter().enumerate() {
            for &gene in members {
                gene_sets[gene.cluster][gene.locus][gene.gene] = Some(set);
            }
        }
        let mut outgoing = vec![Vec::new(); sets];
        for i in 0..matches.query.len() {
            outgoing[matches.query[i] as usize].push(i);
        }
        for entries in &mut outgoing {
            entries.sort_unstable_by_key(|&i| matches.target[i]);
        }
        #[cfg(test)]
        let (incoming, edge_order) = {
            let mut incoming = vec![Vec::new(); sets];
            let mut edge_order = vec![0; matches.query.len()];
            for entries in &outgoing {
                for (rank, &i) in entries.iter().enumerate() {
                    edge_order[i] = rank;
                }
            }
            for (i, &target) in matches.target.iter().enumerate() {
                incoming[target as usize].push(i);
            }
            (incoming, edge_order)
        };
        Self {
            matches,
            gene_sets,
            outgoing,
            #[cfg(test)]
            incoming,
            #[cfg(test)]
            edge_order,
        }
    }
}

impl NeighbourSource for FactorisedNeighbourIndex<'_> {
    #[cfg(test)]
    fn visit_placed(
        &self,
        forward: &[PositionedGene],
        _placed: &[Vec<PositionedGene>],
        placed_loci: &[Vec<Option<usize>>],
        previous: &[usize],
        limit: usize,
        visit: &mut dyn FnMut(usize, usize, GeneRef, f32),
    ) {
        if limit != usize::MAX {
            return visit_placed_limited(
                self,
                forward,
                _placed,
                placed_loci,
                previous,
                limit,
                visit,
            );
        }
        let Some(first) = forward.first() else { return };
        let cluster = first.reference.cluster;
        let mut found = Vec::new();
        for (gene_index, gene) in forward.iter().enumerate() {
            let r = gene.reference;
            let Some(set) = self.gene_sets[r.cluster][r.locus][r.gene] else {
                continue;
            };
            for (outgoing, edges) in [(true, &self.outgoing[set]), (false, &self.incoming[set])] {
                for &edge in edges {
                    let other_set = if outgoing {
                        self.matches.target[edge]
                    } else {
                        self.matches.query[edge]
                    } as usize;
                    for &other in &self.matches.members[other_set] {
                        if if outgoing {
                            cluster >= other.cluster
                        } else {
                            other.cluster >= cluster
                        } {
                            continue;
                        }
                        if let Some(index) = placed_loci[other.cluster][other.locus] {
                            found.push((index, gene_index, other, edge));
                        }
                    }
                }
            }
        }
        let mut rank = vec![usize::MAX; placed_loci.len()];
        for (i, &cluster) in previous.iter().rev().enumerate() {
            rank[cluster] = i;
        }
        if let Some(&seed) = previous.first() {
            rank[seed] = previous.len();
        }
        found.sort_unstable_by_key(|&(index, gene, other, edge)| {
            (
                rank[other.cluster],
                other.locus,
                gene,
                other.gene,
                self.edge_order[edge],
                index,
            )
        });
        for (index, gene, other, edge) in found {
            visit(index, gene, other, self.matches.identity[edge]);
        }
    }
    fn visit_locus(
        &self,
        gene: GeneRef,
        _locus: (usize, usize),
        reference: &[PositionedGene],
        visit: &mut dyn FnMut(GeneRef, f32),
    ) {
        let Some(set) = self.gene_sets[gene.cluster][gene.locus][gene.gene] else {
            return;
        };
        let reversed = reference
            .first()
            .zip(reference.last())
            .is_some_and(|(first, last)| first.reference.gene > last.reference.gene);
        for index in 0..reference.len() {
            let other = &reference[if reversed {
                reference.len() - 1 - index
            } else {
                index
            }];
            let r = other.reference;
            let Some(other_set) = self.gene_sets[r.cluster][r.locus][r.gene] else {
                continue;
            };
            let (query, target) = if gene.cluster < other.reference.cluster {
                (set, other_set)
            } else if gene.cluster > other.reference.cluster {
                (other_set, set)
            } else {
                continue;
            };
            let entries = &self.outgoing[query];
            let start =
                entries.partition_point(|&index| (self.matches.target[index] as usize) < target);
            for &index in &entries[start..] {
                if self.matches.target[index] as usize != target {
                    break;
                }
                visit(other.reference, self.matches.identity[index]);
            }
        }
    }
}

#[cfg(test)]
struct NeighbourIndex {
    genes: Vec<GeneRef>,
    indices: BTreeMap<GeneRef, usize>,
    links: Vec<Vec<(u32, f32)>>,
}

#[cfg(test)]
impl NeighbourIndex {
    fn get(&self, gene: &GeneRef) -> Option<&[(u32, f32)]> {
        self.indices.get(gene).map(|&i| self.links[i].as_slice())
    }
}

#[cfg(test)]
impl NeighbourSource for NeighbourIndex {
    fn visit_locus(
        &self,
        gene: GeneRef,
        locus: (usize, usize),
        _reference: &[PositionedGene],
        visit: &mut dyn FnMut(GeneRef, f32),
    ) {
        let Some(links) = self.get(&gene) else {
            return;
        };
        let start = links.partition_point(|(other, _)| {
            let other = self.genes[*other as usize];
            (other.cluster, other.locus) < locus
        });
        for &(other, score) in &links[start..] {
            let other = self.genes[other as usize];
            if (other.cluster, other.locus) != locus {
                break;
            }
            visit(other, score);
        }
    }
}

#[cfg(test)]
fn link_neighbours(links: &[Link]) -> NeighbourIndex {
    let mut counts = BTreeMap::<GeneRef, usize>::new();
    for link in links {
        *counts.entry(link.query).or_default() += 1;
        *counts.entry(link.target).or_default() += 1;
    }
    let mut genes = Vec::with_capacity(counts.len());
    let mut indices = BTreeMap::new();
    let mut neighbours = Vec::with_capacity(counts.len());
    for (gene, count) in counts {
        indices.insert(gene, genes.len());
        genes.push(gene);
        neighbours.push(Vec::with_capacity(count));
    }
    assert!(
        u32::try_from(genes.len()).is_ok(),
        "too many genes for the neighbour index"
    );
    for link in links {
        let query = indices[&link.query];
        let target = indices[&link.target];
        neighbours[query].push((target as u32, link.identity));
        neighbours[target].push((query as u32, link.identity));
    }
    for links in &mut neighbours {
        links.sort_unstable_by_key(|(gene, _)| *gene);
        links.dedup_by(|later, earlier| {
            if later.0 != earlier.0 {
                return false;
            }
            earlier.1 = earlier.1.max(later.1);
            true
        });
    }
    NeighbourIndex {
        genes,
        indices,
        links: neighbours,
    }
}

const MISMATCH_PENALTY: f64 = -1.0;
const GAP_PENALTY: f64 = -0.25;

#[cfg(test)]
fn fill_match_scores(
    target: &[PositionedGene],
    reference: &[PositionedGene],
    neighbours: &impl NeighbourSource,
    scores: &mut Vec<f64>,
) {
    scores.clear();
    scores.resize(target.len() * reference.len(), MISMATCH_PENALTY);
    let Some(first) = reference.first() else {
        return;
    };
    let locus = (first.reference.cluster, first.reference.locus);
    let reversed = first.reference.gene != 0;
    for (i, gene) in target.iter().enumerate() {
        neighbours.visit_locus(gene.reference, locus, reference, &mut |other, score| {
            let j = if reversed {
                reference.len() - 1 - other.gene
            } else {
                other.gene
            };
            scores[i * reference.len() + j] = f64::from(score);
        });
    }
}

fn fill_collected_scores(
    target_len: usize,
    reference: &[PositionedGene],
    links: &[(usize, GeneRef, f32)],
    scores: &mut Vec<f64>,
) {
    scores.clear();
    scores.resize(target_len * reference.len(), MISMATCH_PENALTY);
    let Some(first) = reference.first() else {
        return;
    };
    let reversed = first.reference.gene != 0;
    for &(i, gene, score) in links {
        let j = if reversed {
            reference.len() - 1 - gene.gene
        } else {
            gene.gene
        };
        scores[i * reference.len() + j] = f64::from(score);
    }
}

fn consensus_placement(
    target: &[PositionedGene],
    neighbours: &[Vec<(f64, f32)>],
    reversed: bool,
) -> Option<(f64, f64)> {
    let mut anchors = Vec::new();
    let mut offsets = Vec::new();
    for (i, target_gene) in target.iter().enumerate() {
        let index = if reversed { target.len() - 1 - i } else { i };
        for &(reference_position, weight) in &neighbours[index] {
            anchors.push((reference_position, f64::from(weight)));
            offsets.push((reference_position - target_gene.position, f64::from(weight)));
        }
    }
    Some((weighted_median(anchors)?, weighted_median(offsets)?))
}

fn weighted_median(mut values: Vec<(f64, f64)>) -> Option<f64> {
    values.sort_by(|left, right| left.0.total_cmp(&right.0));
    let midpoint = values.iter().map(|(_, weight)| weight).sum::<f64>() / 2.0;
    let mut cumulative = 0.0;
    for (value, weight) in &values {
        cumulative += weight;
        if cumulative >= midpoint {
            return Some(*value);
        }
    }
    values.last().map(|(value, _)| *value)
}

// Orientation needs only the best collinear-link score. Placement uses the
// consensus anchors, so no traceback or full score matrix is needed here.
fn alignment_score(
    scores: &[f64],
    target_len: usize,
    reference_len: usize,
    reversed: bool,
    row: &mut Vec<f64>,
) -> f64 {
    row.resize(reference_len + 1, 0.0);
    row.fill(0.0);
    let mut best = 0.0_f64;
    for i in 0..target_len {
        let target_index = if reversed { target_len - 1 - i } else { i };
        let scores_row = &scores[target_index * reference_len..(target_index + 1) * reference_len];
        let mut diagonal = 0.0;
        for (j, &match_score) in scores_row.iter().enumerate() {
            let above = row[j + 1];
            let value = (diagonal + match_score)
                .max(above + GAP_PENALTY)
                .max(row[j] + GAP_PENALTY)
                .max(0.0);
            row[j + 1] = value;
            diagonal = above;
            best = best.max(value);
        }
    }
    best
}

#[cfg(test)]
mod tests {
    use super::{
        GAP_PENALTY, MISMATCH_PENALTY, alignment_score, auto_locus_layouts, component_root,
        connect_match_components, fill_collected_scores, fill_match_scores, link_neighbours,
        orientation_references, positioned_genes, union_components, weighted_median,
    };
    use crate::{Analysis, Cluster, Gene, GeneRef, Link, Locus};

    #[test]
    fn orientation_uses_five_strongest_references_with_stable_ties() {
        let gene = GeneRef {
            cluster: 0,
            locus: 0,
            gene: 0,
        };
        let references = [0.2, 0.9, 0.7, 0.9, 0.3, 0.8, 0.6]
            .into_iter()
            .enumerate()
            .map(|(index, score)| (index, vec![(0, gene, score)]))
            .collect();
        let selected: Vec<_> = orientation_references(references)
            .into_iter()
            .map(|(index, _)| index)
            .collect();
        assert_eq!(selected, vec![1, 3, 5, 2, 6]);
    }

    #[test]
    fn factorised_components_match_expanded_links() {
        use crate::{SequenceMatches, SequenceMemberships};
        let groups: Vec<Vec<GeneRef>> = (0..16)
            .map(|mask| {
                (0..4)
                    .filter(|i| mask & (1 << i) != 0)
                    .map(|cluster| GeneRef {
                        cluster,
                        locus: 0,
                        gene: 0,
                    })
                    .collect()
            })
            .collect();
        for query in 0..16 {
            for target in 0..16 {
                let matches = SequenceMatches {
                    members: SequenceMemberships::from_groups(groups.clone()),
                    query: vec![query],
                    target: vec![target],
                    identity: vec![1.0],
                    similarity: vec![1.0],
                };
                let mut expected = (0..4).collect::<Vec<_>>();
                for link in matches.links(0) {
                    union_components(&mut expected, link.query.cluster, link.target.cluster);
                }
                let mut actual = (0..4).collect::<Vec<_>>();
                connect_match_components(&matches, &mut actual);
                for left in 0..4 {
                    for right in 0..4 {
                        assert_eq!(
                            component_root(&mut actual, left) == component_root(&mut actual, right),
                            component_root(&mut expected, left)
                                == component_root(&mut expected, right),
                            "query {query}, target {target}, clusters {left} and {right}"
                        );
                    }
                }
            }
        }
    }

    struct OriginalLookup<'a>(&'a super::FactorisedNeighbourIndex<'a>);
    impl super::NeighbourSource for OriginalLookup<'_> {
        fn visit_locus(
            &self,
            gene: GeneRef,
            locus: (usize, usize),
            reference: &[super::PositionedGene],
            visit: &mut dyn FnMut(GeneRef, f32),
        ) {
            super::NeighbourSource::visit_locus(self.0, gene, locus, reference, visit);
        }
    }

    #[test]
    fn factorised_layout_matches_expanded_links() {
        use crate::{SequenceMatches, SequenceMemberships};
        let gene = |cluster, locus, gene| GeneRef {
            cluster,
            locus,
            gene,
        };
        let matches = SequenceMatches {
            members: SequenceMemberships::from_groups(vec![
                vec![gene(0, 0, 0), gene(1, 0, 1), gene(2, 1, 2)],
                vec![gene(0, 0, 1), gene(1, 1, 0), gene(2, 0, 2)],
                vec![gene(0, 1, 0), gene(1, 0, 2), gene(2, 1, 0)],
            ]),
            query: vec![0, 1, 2, 0, 1, 2],
            target: vec![0, 1, 2, 1, 2, 0],
            identity: vec![1.0, 1.0, 1.0, 0.6, 0.7, 0.8],
            similarity: vec![1.0, 1.0, 1.0, 0.7, 0.8, 0.9],
        };
        let clusters = vec![cluster(2, 3), cluster(2, 3), cluster(2, 3)];
        let analysis = Analysis {
            clusters,
            links: matches.clone(),
        };
        let links = matches.links(0).collect::<Vec<_>>();
        let compact_neighbours = super::FactorisedNeighbourIndex::new(&matches, &analysis.clusters);
        let expanded_neighbours = link_neighbours(&links);
        for &(query_cluster, target_cluster) in &[(0, 1), (1, 0)] {
            for reversed in [false, true] {
                let reference = positioned_genes(
                    target_cluster,
                    0,
                    &analysis.clusters[target_cluster].loci[0],
                    reversed,
                );
                for query_gene in 0..3 {
                    let query = gene(query_cluster, 0, query_gene);
                    let mut compact = Vec::new();
                    let mut expanded = Vec::new();
                    super::NeighbourSource::visit_locus(
                        &compact_neighbours,
                        query,
                        (target_cluster, 0),
                        &reference,
                        &mut |gene, score| compact.push((gene, score)),
                    );
                    super::NeighbourSource::visit_locus(
                        &expanded_neighbours,
                        query,
                        (target_cluster, 0),
                        &reference,
                        &mut |gene, score| expanded.push((gene, score)),
                    );
                    assert_eq!(compact, expanded);
                }
            }
        }
        for order in [[0, 1, 2], [2, 0, 1], [1, 2, 0]] {
            let baseline = Analysis {
                clusters: analysis.clusters.clone(),
                links: crate::alignment::test_matches(matches.links(0).collect()),
            };
            let expanded = auto_locus_layouts(&baseline, &order);
            let compact = auto_locus_layouts(&analysis, &order);
            assert_eq!(compact, expanded);
            for duplicates in [false, true] {
                let mut matches = analysis.links.clone();
                if duplicates {
                    matches.query.extend([0, 0, 0]);
                    matches.target.extend([1, 1, 1]);
                    matches.identity.extend([0.4, 0.8, 0.55]);
                    matches.similarity.extend([0.4, 0.8, 0.55]);
                }
                let source = super::FactorisedNeighbourIndex::new(&matches, &analysis.clusters);
                let mut parents = (0..analysis.clusters.len()).collect::<Vec<_>>();
                super::connect_match_components(&matches, &mut parents);
                let original = super::auto_locus_layouts_inner(
                    &analysis.clusters,
                    &order,
                    &OriginalLookup(&source),
                    parents.clone(),
                    usize::MAX,
                    usize::MAX,
                    &mut |_| {},
                );
                let optimized = super::auto_locus_layouts_inner(
                    &analysis.clusters,
                    &order,
                    &source,
                    parents,
                    usize::MAX,
                    usize::MAX,
                    &mut |_| {},
                );
                assert_eq!(
                    original, optimized,
                    "order={order:?}, duplicates={duplicates}"
                );
            }

            let links = matches.links(0).collect::<Vec<_>>();
            let mut parents = (0..analysis.clusters.len()).collect::<Vec<_>>();
            for link in &links {
                union_components(&mut parents, link.query.cluster, link.target.cluster);
            }
            let neighbours = link_neighbours(&links);
            let reference = super::auto_locus_layouts_inner(
                &analysis.clusters,
                &order,
                &neighbours,
                parents,
                super::MAX_PLACEMENT_CLUSTERS,
                super::MAX_ORIENTATION_REFERENCES,
                &mut |_| {},
            );
            assert_eq!(compact, reference);
        }
    }

    #[test]
    fn layout_places_matched_loci_in_row_order() {
        let gene = |cluster, gene| GeneRef {
            cluster,
            locus: 0,
            gene,
        };
        let analysis = Analysis {
            clusters: vec![cluster(1, 1), cluster(1, 3), cluster(1, 1)],
            links: crate::alignment::test_matches(vec![
                link(gene(0, 0), gene(1, 2)),
                link(gene(1, 2), gene(2, 0)),
            ]),
        };
        let layouts = super::auto_locus_layouts_with_progress(&analysis, &[0, 1, 2], |_| {});
        let position = |cluster: usize, gene: usize| {
            let p = &layouts[cluster][0];
            positioned_genes(cluster, 0, &analysis.clusters[cluster].loci[0], p.reversed)
                .iter()
                .find(|item| item.reference.gene == gene)
                .unwrap()
                .position
                + p.offset.unwrap()
        };
        assert_eq!(position(0, 0), position(1, 2));
        assert_eq!(position(2, 0), position(1, 2));
        assert_eq!(layouts[0][0].offset, Some(0.0));
    }

    #[test]
    fn neighbour_score_table_matches_hash_lookup_for_both_reference_orientations() {
        let target_cluster = cluster(1, 5);
        let reference_cluster = cluster(2, 6);
        let target = positioned_genes(0, 0, &target_cluster.loci[0], false);
        let refs = |cluster, locus, gene| GeneRef {
            cluster,
            locus,
            gene,
        };
        let mut links = vec![
            link(refs(0, 0, 0), refs(1, 1, 5)),
            link(refs(0, 0, 2), refs(1, 1, 0)),
            link(refs(0, 0, 2), refs(1, 0, 3)),
            link(refs(0, 0, 4), refs(1, 1, 3)),
        ];
        let mut weaker = links[0].clone();
        weaker.identity = 0.4;
        links.push(weaker);
        let neighbours = link_neighbours(&links);
        for reversed in [false, true] {
            let reference = positioned_genes(1, 1, &reference_cluster.loci[1], reversed);
            let mut actual = Vec::new();
            fill_match_scores(&target, &reference, &neighbours, &mut actual);
            let collected: Vec<_> = target
                .iter()
                .enumerate()
                .flat_map(|(i, gene)| {
                    let mut result = Vec::new();
                    super::NeighbourSource::visit_locus(
                        &neighbours,
                        gene.reference,
                        (1, 1),
                        &reference,
                        &mut |other, score| result.push((i, other, score)),
                    );
                    result
                })
                .collect();
            let mut reused = Vec::new();
            fill_collected_scores(target.len(), &reference, &collected, &mut reused);
            assert_eq!(reused, actual);
            let expected: Vec<_> = target
                .iter()
                .flat_map(|a| {
                    reference.iter().map(|b| {
                        links
                            .iter()
                            .filter(|link| {
                                (link.query == a.reference && link.target == b.reference)
                                    || (link.target == a.reference && link.query == b.reference)
                            })
                            .map(|link| f64::from(link.identity))
                            .reduce(f64::max)
                            .unwrap_or(MISMATCH_PENALTY)
                    })
                })
                .collect();
            assert_eq!(actual, expected);
        }
        let mut empty = vec![42.0];
        fill_match_scores(&target, &[], &neighbours, &mut empty);
        assert!(empty.is_empty());
    }

    #[test]
    fn indexed_orientation_scores_match_reference_algorithm() {
        for target_len in 0..12 {
            for reference_len in 0..12 {
                let scores: Vec<_> = (0..target_len * reference_len)
                    .map(|i| {
                        if (i * 17 + target_len) % 5 == 0 {
                            0.3 + (i % 7) as f64 / 10.0
                        } else {
                            MISMATCH_PENALTY
                        }
                    })
                    .collect();
                for reversed in [false, true] {
                    let mut full = vec![vec![0.0_f64; reference_len + 1]; target_len + 1];
                    let mut expected = 0.0_f64;
                    for i in 0..target_len {
                        let source = if reversed { target_len - 1 - i } else { i };
                        for j in 0..reference_len {
                            let score = scores[source * reference_len + j];
                            let value = (full[i][j] + score)
                                .max(full[i][j + 1] + GAP_PENALTY)
                                .max(full[i + 1][j] + GAP_PENALTY)
                                .max(0.0);
                            full[i + 1][j + 1] = value;
                            expected = expected.max(value);
                        }
                    }
                    assert_eq!(
                        alignment_score(
                            &scores,
                            target_len,
                            reference_len,
                            reversed,
                            &mut Vec::new()
                        ),
                        expected
                    );
                }
            }
        }
    }

    fn cluster(loci: usize, genes: usize) -> Cluster {
        Cluster {
            name: "test".into(),
            source_file: None,
            organism: None,
            loci: (0..loci)
                .map(|locus| {
                    let start = locus as u64 * 100;
                    Locus {
                        name: "locus".into(),
                        features: Vec::new(),

                        start,
                        end: start + genes as u64,
                        genes: (0..genes)
                            .map(|gene| Gene {
                                label: gene.to_string(),
                                names: Vec::new(),
                                start: start + gene as u64,
                                end: start + gene as u64 + 1,
                                strand: 1,
                                translation: "M".into(),
                                domains: Vec::new(),
                            })
                            .collect(),
                    }
                })
                .collect(),
        }
    }

    fn link(query: GeneRef, target: GeneRef) -> Link {
        Link {
            query,
            target,
            identity: 1.0,
            similarity: 1.0,
        }
    }

    #[test]
    fn single_gene_orientation_follows_unambiguous_best_match() {
        let a = GeneRef {
            cluster: 0,
            locus: 0,
            gene: 0,
        };
        let b = GeneRef {
            cluster: 1,
            locus: 0,
            gene: 0,
        };
        let mut second = cluster(1, 1);
        second.loci[0].genes[0].strand = -1;
        let analysis = Analysis {
            clusters: vec![cluster(1, 1), second],
            links: crate::alignment::test_matches(vec![link(a, b)]),
        };
        let layouts = auto_locus_layouts(&analysis, &[0, 1]);
        assert!(layouts[1][0].reversed);
    }

    #[test]
    fn single_gene_orientation_does_not_guess_when_best_matches_disagree() {
        let a = GeneRef {
            cluster: 0,
            locus: 0,
            gene: 0,
        };
        let b = GeneRef {
            cluster: 0,
            locus: 0,
            gene: 1,
        };
        let c = GeneRef {
            cluster: 1,
            locus: 0,
            gene: 0,
        };
        let mut first = cluster(1, 2);
        first.loci[0].genes[1].strand = -1;
        let analysis = Analysis {
            clusters: vec![first, cluster(1, 1)],
            links: crate::alignment::test_matches(vec![link(a, c), link(b, c)]),
        };
        let layouts = auto_locus_layouts(&analysis, &[0, 1]);
        assert!(!layouts[1][0].reversed);
    }

    #[test]
    fn orders_loci_by_anchor_and_flips_reversed_gene_order() {
        let analysis = Analysis {
            clusters: vec![cluster(1, 4), cluster(2, 2)],
            links: crate::alignment::test_matches(vec![
                link(
                    GeneRef {
                        cluster: 0,
                        locus: 0,
                        gene: 0,
                    },
                    GeneRef {
                        cluster: 1,
                        locus: 1,
                        gene: 1,
                    },
                ),
                link(
                    GeneRef {
                        cluster: 0,
                        locus: 0,
                        gene: 1,
                    },
                    GeneRef {
                        cluster: 1,
                        locus: 1,
                        gene: 0,
                    },
                ),
                link(
                    GeneRef {
                        cluster: 0,
                        locus: 0,
                        gene: 2,
                    },
                    GeneRef {
                        cluster: 1,
                        locus: 0,
                        gene: 0,
                    },
                ),
                link(
                    GeneRef {
                        cluster: 0,
                        locus: 0,
                        gene: 3,
                    },
                    GeneRef {
                        cluster: 1,
                        locus: 0,
                        gene: 1,
                    },
                ),
            ]),
        };
        let layouts = auto_locus_layouts(&analysis, &[0, 1]);
        assert_eq!(layouts[1][0].locus, 1);
        assert!(layouts[1][0].reversed);
        assert_eq!(layouts[1][0].offset, Some(0.0));
        assert_eq!(layouts[1][1].locus, 0);
        assert_eq!(layouts[1][1].offset, Some(2.0));
    }

    #[test]
    fn disconnected_root_uses_the_same_position_for_later_alignments() {
        let analysis = Analysis {
            clusters: vec![cluster(2, 2), cluster(1, 2)],
            links: crate::alignment::test_matches(vec![link(
                GeneRef {
                    cluster: 0,
                    locus: 1,
                    gene: 0,
                },
                GeneRef {
                    cluster: 1,
                    locus: 0,
                    gene: 0,
                },
            )]),
        };

        let layouts = auto_locus_layouts(&analysis, &[0, 1]);
        let root_offset = layouts[0]
            .iter()
            .find(|placement| placement.locus == 1)
            .and_then(|placement| placement.offset)
            .expect("a disconnected root locus should receive an explicit offset");
        let aligned_offset = layouts[1][0]
            .offset
            .expect("a linked locus should receive an explicit offset");

        assert_eq!(aligned_offset, root_offset);
    }

    #[test]
    fn placement_searches_past_unrelated_clusters_in_the_same_component() {
        let gene = |cluster, gene| GeneRef {
            cluster,
            locus: 0,
            gene,
        };
        let mut links = (1..12)
            .map(|cluster| link(gene(0, 0), gene(cluster, 0)))
            .collect::<Vec<_>>();
        links.push(link(gene(0, 1), gene(12, 1)));
        let analysis = Analysis {
            clusters: (0..13).map(|_| cluster(1, 2)).collect(),
            links: crate::alignment::test_matches(links),
        };
        let order = (0..13).collect::<Vec<_>>();
        let layouts = auto_locus_layouts(&analysis, &order);
        assert!(layouts[12][0].anchor.is_some());
        assert_eq!(layouts[12][0].offset, layouts[0][0].offset);
    }

    #[test]
    fn centres_disconnected_components_on_the_reference_component() {
        let analysis = Analysis {
            clusters: vec![cluster(1, 2), cluster(1, 6)],
            links: Default::default(),
        };

        let layouts = auto_locus_layouts(&analysis, &[0, 1]);
        let first_centre = layouts[0][0].offset.unwrap() + 1.0;
        let second_centre = layouts[1][0].offset.unwrap() + 3.0;

        assert_eq!(second_centre, first_centre);
    }

    #[test]
    fn does_not_chain_an_alignment_across_separate_reference_loci() {
        let analysis = Analysis {
            clusters: vec![cluster(2, 2), cluster(1, 2)],
            links: crate::alignment::test_matches(vec![
                link(
                    GeneRef {
                        cluster: 0,
                        locus: 0,
                        gene: 0,
                    },
                    GeneRef {
                        cluster: 1,
                        locus: 0,
                        gene: 0,
                    },
                ),
                link(
                    GeneRef {
                        cluster: 0,
                        locus: 1,
                        gene: 1,
                    },
                    GeneRef {
                        cluster: 1,
                        locus: 0,
                        gene: 1,
                    },
                ),
            ]),
        };

        let layouts = auto_locus_layouts(&analysis, &[0, 1]);
        let reference_offsets = layouts[0]
            .iter()
            .map(|placement| placement.offset.unwrap())
            .collect::<Vec<_>>();
        let target_offset = layouts[1][0].offset.unwrap();

        assert!(reference_offsets.contains(&target_offset));
    }

    #[test]
    fn consensus_offset_resists_a_distant_low_support_anchor() {
        assert_eq!(
            weighted_median(vec![(10.0, 0.9), (11.0, 0.8), (250.0, 0.3)]),
            Some(11.0),
        );
    }

    #[test]
    fn tied_paralogue_anchors_keep_forward_orientation_independent_of_link_order() {
        let gene = |cluster, gene| GeneRef {
            cluster,
            locus: 0,
            gene,
        };
        let mut analysis = Analysis {
            clusters: vec![cluster(1, 1), cluster(1, 2)],
            links: crate::alignment::test_matches(vec![
                link(gene(0, 0), gene(1, 0)),
                link(gene(0, 0), gene(1, 1)),
            ]),
        };
        let layout = auto_locus_layouts(&analysis, &[0, 1]);
        assert!(!layout[1][0].reversed);
        assert_eq!(layout[1][0].offset, Some(-1.0));
        analysis.links.query.reverse();
        analysis.links.target.reverse();
        analysis.links.identity.reverse();
        analysis.links.similarity.reverse();
        let reordered = auto_locus_layouts(&analysis, &[0, 1]);
        assert_eq!(reordered[1][0].reversed, layout[1][0].reversed);
        assert_eq!(reordered[1][0].offset, layout[1][0].offset);
    }
}
