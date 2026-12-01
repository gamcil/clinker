//! Homology groups built from retained gene-to-gene links.

use std::collections::BTreeMap;

use crate::{GeneRef, Link, SequenceMatches};

/// One connected component of genes joined by retained homology links.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct GeneGroup {
    pub genes: Vec<GeneRef>,
}

/// Build homology groups from gene-gene links.
/// A group contains every gene reachable through one or more links.
/// Genes that have no retained link are deliberately omitted.
pub fn build_gene_groups(links: &[Link]) -> Vec<GeneGroup> {
    build_gene_groups_with_progress(links, |_| {})
}

/// As [`build_gene_groups`], reporting progress on the existing two-operation scale.
/// The final reported value is `links.len() * 2`.
pub fn build_gene_groups_with_progress(
    links: &[Link],
    mut progress: impl FnMut(usize),
) -> Vec<GeneGroup> {
    group_links(links.iter().cloned(), |completed| {
        progress(completed.saturating_mul(2))
    })
}

/// Build connected components while consuming links without storing them.
pub fn group_links(
    links: impl IntoIterator<Item = Link>,
    mut progress: impl FnMut(usize),
) -> Vec<GeneGroup> {
    let mut groups = GroupBuilder::new();
    let mut completed = 0usize;
    for link in links {
        groups.join(link.query, link.target);
        completed += 1;
        progress(completed);
    }
    if completed == 0 {
        progress(0);
    }
    groups.finish()
}

pub(crate) fn group_matches(
    matches: &SequenceMatches,
    mut progress: impl FnMut(usize),
) -> Vec<GeneGroup> {
    let mut groups = GroupBuilder::new();
    for (i, (&query, &target)) in matches.query.iter().zip(&matches.target).enumerate() {
        let left = &matches.members[query as usize];
        let right = &matches.members[target as usize];
        if let (Some(first), Some(last)) = (left.first(), right.last())
            && first.cluster < last.cluster
        {
            // Every eligible edge is connected through these two extremes.
            for &gene in right.iter().filter(|gene| gene.cluster > first.cluster) {
                groups.join(*first, gene);
            }
            for &gene in left.iter().take_while(|gene| gene.cluster < last.cluster) {
                groups.join(gene, *last);
            }
        }
        progress(i + 1);
    }
    let mut result = groups.finish();
    for group in &mut result {
        group.genes.sort_unstable();
    }
    result.sort_unstable_by_key(|group| group.genes[0]);
    result
}

struct GroupBuilder {
    indices: BTreeMap<GeneRef, usize>,
    genes: Vec<GeneRef>,
    sets: DisjointSet,
}

impl GroupBuilder {
    fn new() -> Self {
        Self {
            indices: BTreeMap::new(),
            genes: Vec::new(),
            sets: DisjointSet::new(0),
        }
    }

    fn join(&mut self, query: GeneRef, target: GeneRef) {
        let mut index = |gene| {
            *self.indices.entry(gene).or_insert_with(|| {
                let index = self.genes.len();
                self.genes.push(gene);
                self.sets.push();
                index
            })
        };
        let query = index(query);
        let target = index(target);
        self.sets.union(query, target);
    }

    fn finish(mut self) -> Vec<GeneGroup> {
        let mut components = BTreeMap::<usize, Vec<GeneRef>>::new();
        for (index, gene) in self.genes.into_iter().enumerate() {
            components
                .entry(self.sets.find(index))
                .or_default()
                .push(gene);
        }
        components
            .into_values()
            .map(|genes| GeneGroup { genes })
            .collect()
    }
}

#[derive(Debug)]
struct DisjointSet {
    parent: Vec<usize>,
    rank: Vec<u8>,
}

impl DisjointSet {
    fn new(len: usize) -> Self {
        Self {
            parent: (0..len).collect(),
            rank: vec![0; len],
        }
    }

    fn push(&mut self) {
        self.parent.push(self.parent.len());
        self.rank.push(0);
    }

    fn find(&mut self, index: usize) -> usize {
        if self.parent[index] != index {
            self.parent[index] = self.find(self.parent[index]);
        }
        self.parent[index]
    }

    fn union(&mut self, one: usize, two: usize) {
        let (one_root, two_root) = (self.find(one), self.find(two));
        if one_root == two_root {
            return;
        }
        if self.rank[one_root] < self.rank[two_root] {
            self.parent[one_root] = two_root;
        } else {
            self.parent[two_root] = one_root;
            if self.rank[one_root] == self.rank[two_root] {
                self.rank[one_root] += 1;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::build_gene_groups;
    use crate::{GeneRef, Link, SequenceMatches, SequenceMemberships};

    fn gene(cluster: usize, gene: usize) -> GeneRef {
        GeneRef {
            cluster,
            locus: 0,
            gene,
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
    fn factorised_grouping_matches_link_iteration_for_sequence_memberships() {
        for assignment in 0..243 {
            let mut value = assignment;
            let mut groups = vec![Vec::new(); 3];
            for index in 0..5 {
                groups[value % 3].push(gene(index / 2, index % 2));
                value /= 3;
            }
            let members = SequenceMemberships::from_groups(groups);
            for mask in 0..512 {
                let pairs = (0..9).filter(|i| mask & (1 << i) != 0).collect::<Vec<_>>();
                let matches = SequenceMatches {
                    members: members.clone(),
                    query: pairs.iter().map(|i| (i % 3) as u32).collect(),
                    target: pairs.iter().map(|i| (i / 3) as u32).collect(),
                    identity: vec![1.0; pairs.len()],
                    similarity: vec![1.0; pairs.len()],
                };
                let mut links = matches.links(0).collect::<Vec<_>>();
                links.sort_unstable_by_key(|link| {
                    (
                        link.query.cluster,
                        link.target.cluster,
                        link.query.locus,
                        link.query.gene,
                        link.target.locus,
                        link.target.gene,
                    )
                });
                let mut expected = build_gene_groups(&links);
                for group in &mut expected {
                    group.genes.sort_unstable();
                }
                expected.sort_unstable_by_key(|group| group.genes[0]);
                assert_eq!(
                    matches.gene_groups(),
                    expected,
                    "factorised assignment {assignment}, mask {mask}"
                );
            }
        }
    }

    #[test]
    fn groups_many_genes_from_one_representative_without_expanding_links() {
        let members = (0..6_000).map(|cluster| gene(cluster, 0)).collect();
        let matches = SequenceMatches {
            members: SequenceMemberships::from_groups(vec![members]),
            query: vec![0],
            target: vec![0],
            identity: vec![1.0],
            similarity: vec![1.0],
        };
        let mut progress = Vec::new();
        let groups = super::group_matches(&matches, |done| progress.push(done));
        assert_eq!(progress, [1]);
        assert_eq!(groups.len(), 1);
        assert_eq!(groups[0].genes.len(), 6_000);
    }

    #[test]
    fn joins_transitive_links_and_keeps_disconnected_components_separate() {
        let groups = build_gene_groups(&[
            link(gene(0, 0), gene(1, 0)),
            link(gene(1, 0), gene(2, 0)),
            link(gene(0, 1), gene(1, 1)),
            link(gene(0, 2), gene(1, 0)),
            link(gene(2, 0), gene(0, 0)),
        ]);

        assert_eq!(groups.len(), 2);
        assert_eq!(
            groups[0].genes,
            vec![gene(0, 0), gene(1, 0), gene(2, 0), gene(0, 2)]
        );
        assert_eq!(groups[1].genes, vec![gene(0, 1), gene(1, 1)]);
    }
}
