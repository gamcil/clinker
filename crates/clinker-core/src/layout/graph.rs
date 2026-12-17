use super::*;

const MAX_BRANCH_REFERENCES: usize = 5;
const MAX_ORIENTATION_PASSES: usize = 30;
const POSITION_PASSES: usize = 100;
const OFFSET_ROBUSTNESS_SCALE: f64 = 1000.0;

struct Hierarchy {
    parent: Vec<Option<(usize, usize)>>,
    ranges: Vec<(usize, usize)>,
}
impl Hierarchy {
    fn new(order: &[usize], merges: &[[usize; 2]]) -> Self {
        let n = order.len();
        let mut parent = vec![None; n + merges.len()];
        let mut ranges = vec![(0, 0); n + merges.len()];
        for (rank, &leaf) in order.iter().enumerate() {
            ranges[leaf] = (rank, rank + 1);
        }
        for (i, &[a, b]) in merges.iter().enumerate() {
            let p = n + i;
            ranges[p] = (ranges[a].0.min(ranges[b].0), ranges[a].1.max(ranges[b].1));
            parent[a] = Some((p, b));
            parent[b] = Some((p, a));
        }
        Self { parent, ranges }
    }
}
#[derive(Clone, Copy)]
struct Edge {
    a: usize,
    b: usize,
    flipped: bool,
    delta: f64,
    weight: f64,
}

fn solve_graph(count: usize, lengths: &[f64], edges: &[Edge]) -> (Vec<bool>, Vec<f64>) {
    let mut orientation = vec![None; count];
    let mut position = vec![0.0; count];
    let mut adjacency = vec![Vec::new(); count];
    for (i, edge) in edges.iter().enumerate() {
        adjacency[edge.a].push(i);
        adjacency[edge.b].push(i);
    }
    let mut frontier = std::collections::BinaryHeap::<(u64, usize)>::new();
    for root in 0..count {
        if orientation[root].is_some() {
            continue;
        }
        orientation[root] = Some(false);
        for &i in &adjacency[root] {
            frontier.push((edges[i].weight.to_bits(), i));
        }
        while let Some((_, i)) = frontier.pop() {
            let e = edges[i];
            if orientation[e.a].is_some() == orientation[e.b].is_some() {
                continue;
            }
            let new_node;
            if let Some(b_flip) = orientation[e.b] {
                orientation[e.a] = Some(b_flip ^ e.flipped);
                let delta = if b_flip {
                    lengths[e.b] - lengths[e.a] - e.delta
                } else {
                    e.delta
                };
                position[e.a] = position[e.b] + delta;
                new_node = e.a;
            } else {
                let b_flip = orientation[e.a].unwrap() ^ e.flipped;
                orientation[e.b] = Some(b_flip);
                let delta = if b_flip {
                    lengths[e.b] - lengths[e.a] - e.delta
                } else {
                    e.delta
                };
                position[e.b] = position[e.a] - delta;
                new_node = e.b;
            }
            for &j in &adjacency[new_node] {
                let candidate = edges[j];
                if orientation[candidate.a].is_some() != orientation[candidate.b].is_some() {
                    frontier.push((candidate.weight.to_bits(), j));
                }
            }
        }
    }
    let mut orientation: Vec<bool> = orientation.into_iter().map(Option::unwrap).collect();
    {
        for _ in 0..MAX_ORIENTATION_PASSES {
            let mut changes = 0;
            for node in 0..count {
                let mut gain = 0.0;
                for &i in &adjacency[node] {
                    let edge = edges[i];
                    gain += if orientation[edge.a] ^ orientation[edge.b] == edge.flipped {
                        -edge.weight
                    } else {
                        edge.weight
                    };
                }
                if gain > 1e-9 {
                    orientation[node] = !orientation[node];
                    changes += 1;
                }
            }
            if changes == 0 {
                break;
            }
        }
    }
    let mut incident = vec![Vec::new(); count];
    for (i, e) in edges.iter().enumerate() {
        if orientation[e.a] ^ orientation[e.b] == e.flipped {
            incident[e.a].push(i);
            incident[e.b].push(i);
        }
    }
    // Downweight inconsistent pairwise offsets during iterative refinement.
    for _ in 0..POSITION_PASSES {
        for node in 1..count {
            let mut numerator = 0.0;
            let mut denominator = 0.0;
            for &i in &incident[node] {
                let e = edges[i];
                let delta = if orientation[e.b] {
                    lengths[e.b] - lengths[e.a] - e.delta
                } else {
                    e.delta
                };
                let value = if node == e.a {
                    position[e.b] + delta
                } else {
                    position[e.a] - delta
                };
                let residual = (value - position[node]).abs();
                let effective_weight =
                    e.weight * (OFFSET_ROBUSTNESS_SCALE / residual.max(OFFSET_ROBUSTNESS_SCALE));
                numerator += value * effective_weight;
                denominator += effective_weight;
            }
            if denominator > 0.0 {
                position[node] = numerator / denominator;
            }
        }
    }
    (orientation, position)
}
pub(crate) fn graph_layout(
    analysis: &Analysis,
    order: &[usize],
    similarity: &crate::SimilarityMatrix,
    merges: &[[usize; 2]],
    progress: &mut impl FnMut(usize),
) -> Vec<Vec<LocusPlacement>> {
    progress(0);
    let hierarchy = Hierarchy::new(order, merges);
    let mut node_start = Vec::with_capacity(analysis.clusters.len() + 1);
    node_start.push(0);
    for cluster in &analysis.clusters {
        node_start.push(node_start.last().unwrap() + cluster.loci.len());
    }
    let count = *node_start.last().unwrap();
    let neighbours = FactorisedNeighbourIndex::new(&analysis.links, &analysis.clusters);
    let lengths: Vec<_> = analysis
        .clusters
        .iter()
        .flat_map(|c| c.loci.iter().map(|l| (l.end - l.start) as f64))
        .collect();
    let mut edges = Vec::new();
    let mut scores = Vec::new();
    let mut row = Vec::new();
    for (rank, &a) in order.iter().enumerate() {
        let mut candidates = Vec::new();
        if merges.is_empty() {
            for &b in order[..rank].iter().rev() {
                let score = similarity.get(a, b).similarity;
                if score > 0.0 {
                    candidates.push((b, score));
                }
                if candidates.len() == MAX_BRANCH_REFERENCES {
                    break;
                }
            }
        } else {
            let mut node = a;
            while let Some((parent, sibling)) = hierarchy.parent[node] {
                let (lo, hi) = hierarchy.ranges[sibling];
                let end = hi.min(rank);
                if end > lo {
                    let b = order[end - 1];
                    let score = similarity.get(a, b).similarity;
                    if score > 0.0 {
                        candidates.push((b, score));
                    }
                }
                if candidates.len() == MAX_BRANCH_REFERENCES {
                    break;
                }
                node = parent;
            }
        }
        if rank > 0
            && !candidates.iter().any(|(b, _)| *b == order[rank - 1])
            && similarity.get(a, order[rank - 1]).similarity > 0.0
        {
            candidates.push((
                order[rank - 1],
                similarity.get(a, order[rank - 1]).similarity,
            ));
        }
        for (locus_a, data_a) in analysis.clusters[a].loci.iter().enumerate() {
            let forward = positioned_genes(a, locus_a, data_a, false);
            let reverse = positioned_genes(a, locus_a, data_a, true);
            for &(b, _) in &candidates {
                for (locus_b, data_b) in analysis.clusters[b].loci.iter().enumerate() {
                    let reference = positioned_genes(b, locus_b, data_b, false);
                    let mut links = Vec::new();
                    let mut anchors = vec![Vec::new(); forward.len()];
                    for (i, gene) in forward.iter().enumerate() {
                        neighbours.visit_locus(
                            gene.reference,
                            (b, locus_b),
                            &reference,
                            &mut |other, score| {
                                links.push((i, other, score));
                                anchors[i].push((reference[other.gene].position, score));
                            },
                        );
                    }
                    if links.is_empty() {
                        continue;
                    }
                    fill_collected_scores(forward.len(), &reference, &links, &mut scores);
                    let f =
                        alignment_score(&scores, forward.len(), reference.len(), false, &mut row);
                    let r =
                        alignment_score(&scores, forward.len(), reference.len(), true, &mut row);
                    let mut flipped = r > f;
                    if (forward.len() == 1 || reference.len() == 1)
                        && let Some((i, other, _)) = links.iter().max_by(|a, b| a.2.total_cmp(&b.2))
                    {
                        let x = data_a.genes[*i].strand;
                        let y = data_b.genes[other.gene].strand;
                        if x != 0 && y != 0 {
                            flipped = x != y;
                        }
                    }
                    if let Some((_, delta)) = consensus_placement(
                        if flipped { &reverse } else { &forward },
                        &anchors,
                        flipped,
                    ) {
                        let distinct_a = links
                            .iter()
                            .map(|(i, _, _)| *i)
                            .collect::<std::collections::HashSet<_>>()
                            .len();
                        let distinct_b = links
                            .iter()
                            .map(|(_, gene, _)| gene.gene)
                            .collect::<std::collections::HashSet<_>>()
                            .len();
                        let support = distinct_a.min(distinct_b) as f64;
                        let margin = ((f - r).abs() / f.abs().max(r.abs()).max(1.0)).min(1.0);
                        let weight = support.max(1.0) * (0.1 + margin);
                        edges.push(Edge {
                            a: node_start[a] + locus_a,
                            b: node_start[b] + locus_b,
                            flipped,
                            delta,
                            weight,
                        });
                    }
                }
            }
        }
        if rank + 1 < order.len() {
            progress(rank + 1);
        }
    }
    let (flips, offsets) = solve_graph(count, &lengths, &edges);
    let mut linked = vec![false; count];
    for edge in &edges {
        linked[edge.a] = true;
        linked[edge.b] = true;
    }
    // Keep offsets of matched loci in one graph component together, and give
    // separately connected components a shared frame when they first occur in
    // the same multi-locus cluster.
    let mut parents: Vec<_> = (0..count).collect();
    for edge in &edges {
        union_components(&mut parents, edge.a, edge.b);
    }
    let mut shifts = vec![None; count];
    for &cluster in order {
        let nodes = node_start[cluster]..node_start[cluster + 1];
        let gap = typical_gene_span(&analysis.clusters[cluster]);
        let mut cursor = nodes
            .clone()
            .filter(|&node| linked[node])
            .filter_map(|node| {
                let root = component_root(&mut parents, node);
                shifts[root].map(|shift| offsets[node] + shift + lengths[node])
            })
            .fold(None::<f64>, |right, x| Some(right.map_or(x, |r| r.max(x))));
        for node in nodes {
            if !linked[node] {
                continue;
            }
            let root = component_root(&mut parents, node);
            if shifts[root].is_none() {
                let shift = cursor.map_or(0.0, |right| right + gap - offsets[node]);
                shifts[root] = Some(shift);
                cursor = Some(offsets[node] + shift + lengths[node]);
            }
        }
    }
    let layouts = order
        .iter()
        .map(|&cluster| {
            let mut layout: Vec<_> = analysis.clusters[cluster]
                .loci
                .iter()
                .enumerate()
                .map(|(locus, _)| {
                    let node = node_start[cluster] + locus;
                    LocusPlacement {
                        locus,
                        reversed: flips[node],
                        offset: if linked[node] {
                            let root = component_root(&mut parents, node);
                            Some(offsets[node] + shifts[root].unwrap_or(0.0))
                        } else {
                            None
                        },
                        anchor: None,
                    }
                })
                .collect();
            place_unanchored_loci(&analysis.clusters[cluster], &mut layout);
            layout
        })
        .collect();
    progress(order.len());
    layouts
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn graph_solver_handles_reversed_relative_offsets() {
        let edges = [
            Edge {
                a: 1,
                b: 0,
                flipped: true,
                delta: 20.0,
                weight: 1.0,
            },
            Edge {
                a: 2,
                b: 1,
                flipped: false,
                delta: 10.0,
                weight: 1.0,
            },
        ];
        let (flips, positions) = solve_graph(3, &[100.0, 80.0, 60.0], &edges);
        assert_eq!(flips, [false, true, true]);
        assert_eq!(positions, [0.0, 20.0, 30.0]);
    }

    #[test]
    fn graph_places_each_locus_independently() {
        use crate::{Gene, Link, Locus};
        let locus = |name: &str, strands: &[i8]| Locus {
            name: name.into(),
            features: Vec::new(),

            start: 0,
            end: 100,
            genes: strands
                .iter()
                .enumerate()
                .map(|(i, &strand)| Gene {
                    label: i.to_string(),
                    names: vec![],
                    start: i as u64 * 10,
                    end: i as u64 * 10 + 5,
                    strand,
                    translation: "M".into(),
                    domains: Vec::new(),
                })
                .collect(),
        };
        let cluster = |name: &str, loci| Cluster {
            name: name.into(),
            source_file: None,
            organism: None,
            loci,
        };
        let reference = |cluster, locus, gene| GeneRef {
            cluster,
            locus,
            gene,
        };
        let link = |a, b| Link {
            query: a,
            target: b,
            identity: 1.0,
            similarity: 1.0,
        };
        let analysis = Analysis {
            clusters: vec![
                cluster("a", vec![locus("ref", &[1, 1, 1, 1])]),
                cluster(
                    "b",
                    vec![
                        locus("forward", &[1, 1]),
                        locus("reverse", &[-1, -1]),
                        locus("unmatched", &[1]),
                    ],
                ),
            ],
            links: crate::alignment::test_matches(vec![
                link(reference(0, 0, 0), reference(1, 0, 0)),
                link(reference(0, 0, 1), reference(1, 0, 1)),
                link(reference(0, 0, 2), reference(1, 1, 1)),
                link(reference(0, 0, 3), reference(1, 1, 0)),
            ]),
        };
        let sim = analysis.cluster_similarity_matrix().unwrap();
        let order = vec![0, 1];
        let layout = graph_layout(&analysis, &order, &sim, &[[0, 1]], &mut |_| {});
        assert_eq!(layout[1].len(), 3);
        assert_ne!(layout[1][0].reversed, layout[1][1].reversed);
        let mut progress = Vec::new();
        let input_order = graph_layout(&analysis, &order, &sim, &[], &mut |step| {
            progress.push(step)
        });
        assert_eq!(layout, input_order);
        assert_eq!(progress, [0, 1, 2]);
        assert!(layout[1].iter().all(|p| p.offset.is_some()));
        let end = layout[1][..2]
            .iter()
            .map(|p| p.offset.unwrap() + 100.0)
            .fold(f64::NEG_INFINITY, f64::max);
        assert!(layout[1][2].offset.unwrap() >= end);

        let separate = Analysis {
            clusters: vec![
                cluster("a", vec![locus("first", &[1, 1]), locus("second", &[1, 1])]),
                cluster(
                    "b",
                    vec![
                        locus("first", &[1, 1]),
                        locus("second", &[1, 1]),
                        locus("unmatched", &[1]),
                    ],
                ),
            ],
            links: crate::alignment::test_matches(vec![
                link(reference(0, 0, 0), reference(1, 0, 0)),
                link(reference(0, 0, 1), reference(1, 0, 1)),
                link(reference(0, 1, 0), reference(1, 1, 0)),
                link(reference(0, 1, 1), reference(1, 1, 1)),
            ]),
        };
        let similarity = separate.cluster_similarity_matrix().unwrap();
        let layout = graph_layout(&separate, &order, &similarity, &[[0, 1]], &mut |_| {});
        for row in &layout {
            assert!(row[1].offset.unwrap() >= row[0].offset.unwrap() + 100.0);
        }
        assert!((layout[0][0].offset.unwrap() - layout[1][0].offset.unwrap()).abs() < 1e-6);
        assert!((layout[0][1].offset.unwrap() - layout[1][1].offset.unwrap()).abs() < 1e-6);
        assert!(layout[1][2].offset.unwrap() >= layout[1][1].offset.unwrap() + 100.0);
    }
}
