use std::{
    cmp::Reverse,
    collections::{BTreeMap, BinaryHeap, HashMap},
    ops::Range,
};

use serde::{Deserialize, Serialize};
use thiserror::Error;

use crate::{
    Cluster, GeneRef, KmerPrefilter, Link, align::ProteinAligner,
    cluster_kmer_candidate_pairs_with_progress, prefilter::distinct_kmers,
    protein::normalise_protein,
};

#[derive(Debug, Clone, Copy)]
pub struct AnalysisOptions {
    pub identity_cutoff: f32,
    /// Optional approximate candidate selection before alignment.
    pub prefilter: Option<KmerPrefilter>,
    /// Approximate comparisons using protein representatives.
    pub cluster_similar: bool,
    /// Minimum identity percentage for clustering similar proteins.
    pub cluster_identity: u8,
}

#[derive(Debug, Error)]
pub enum AnalysisOptionsError {
    #[error("identity cutoff must be between 0 and 1, got {0}")]
    IdentityCutoff(f32),
    #[error("protein clustering identity must be between 1 and 100 percent, got {0}")]
    ClusterIdentity(u8),
    #[error("prefilter requires k-mer size 1..=8 and a positive shared-word count")]
    Prefilter,
    #[error("too many distinct protein sequences")]
    TooManySequences,
    #[error("could not merge sequence matches: {0}")]
    Matches(&'static str),
}

impl AnalysisOptions {
    pub fn validate(self) -> Result<(), AnalysisOptionsError> {
        if !self.identity_cutoff.is_finite() || !(0.0..=1.0).contains(&self.identity_cutoff) {
            return Err(AnalysisOptionsError::IdentityCutoff(self.identity_cutoff));
        }
        if !(1..=100).contains(&self.cluster_identity) {
            return Err(AnalysisOptionsError::ClusterIdentity(self.cluster_identity));
        }
        if let Some(filter) = self.prefilter
            && (!(1..=8).contains(&filter.kmer_size) || filter.min_shared_kmers == 0)
        {
            return Err(AnalysisOptionsError::Prefilter);
        }
        Ok(())
    }
}

/// Work performed by the alignment workflow, after length and optional k-mer filtering.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct AlignmentStats {
    pub aligned_pairs: usize,
    pub counts: AlignmentCounts,
}

impl Default for AnalysisOptions {
    fn default() -> Self {
        Self {
            identity_cutoff: 0.30,
            prefilter: None,
            cluster_similar: false,
            cluster_identity: 95,
        }
    }
}

/// A retained match between two positions in a protein-comparison tile.
///
/// The indices refer to the caller-provided query and target slices rather
/// than loci or clusters. Browser workers use this compact result while the
/// coordinator retains the corresponding gene references.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ProteinTileMatch {
    pub query_index: usize,
    pub target_index: usize,
    pub identity: f32,
    pub similarity: f32,
}

/// A pair of positions in caller-provided protein slices.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct ProteinPair {
    pub query_index: usize,
    pub target_index: usize,
}

/// The largest possible global-alignment identity is the shorter sequence
/// divided by the longer one. Rejecting pairs below this bound is exact.
pub(crate) fn can_reach_identity(
    query_length: usize,
    target_length: usize,
    identity_cutoff: f32,
) -> bool {
    if identity_cutoff <= 0.0 {
        return true;
    }
    let longer = query_length.max(target_length);
    longer != 0 && query_length.min(target_length) as f32 / longer as f32 >= identity_cutoff
}

const TILE_SIDE: usize = 40;
const PAIRS_PER_BATCH: usize = TILE_SIDE * TILE_SIDE;

/// A bounded unit of alignment work. Indices refer to the caller's protein or
/// candidate-pair collection; batches never copy sequences or expand all pairs.
#[derive(Debug, Clone, PartialEq, Eq, Deserialize, Serialize)]
#[serde(
    tag = "kind",
    rename_all = "camelCase",
    rename_all_fields = "camelCase"
)]
pub enum ProteinBatch {
    Cartesian {
        query: Range<usize>,
        target: Range<usize>,
    },
    Selected {
        pairs: Range<usize>,
    },
}

impl ProteinBatch {
    pub fn pair_count(&self) -> usize {
        match self {
            Self::Cartesian { query, target } => query.len() * target.len(),
            Self::Selected { pairs } => pairs.len(),
        }
    }

    pub fn is_valid(&self, protein_count: usize, candidate_count: usize) -> bool {
        let valid = |range: &Range<usize>, end| range.start <= range.end && range.end <= end;
        match self {
            Self::Cartesian { query, target } => {
                valid(query, protein_count) && valid(target, protein_count)
            }
            Self::Selected { pairs } => valid(pairs, candidate_count),
        }
    }

    pub fn pairs<'a>(
        &self,
        candidates: &'a [ProteinPair],
    ) -> impl Iterator<Item = ProteinPair> + 'a {
        let (query, target, selected) = match self {
            Self::Cartesian { query, target } => (query.clone(), target.clone(), &[][..]),
            Self::Selected { pairs } => (0..0, 0..0, &candidates[pairs.clone()]),
        };
        query
            .flat_map(move |query_index| {
                target.clone().map(move |target_index| ProteinPair {
                    query_index,
                    target_index,
                })
            })
            .chain(selected.iter().copied())
    }
}

fn protein_batches(candidate_count: usize) -> Vec<ProteinBatch> {
    (0..candidate_count)
        .step_by(PAIRS_PER_BATCH)
        .map(|start| ProteinBatch::Selected {
            pairs: start..(start + PAIRS_PER_BATCH).min(candidate_count),
        })
        .collect()
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct AlignmentCounts {
    pub possible_pairs: u64,
    pub planned_pairs: u64,
    pub batch_count: usize,
    pub distinct_proteins: usize,
    pub representatives: usize,
    pub clustering_alignments: usize,
    pub filter_possible_pairs: u64,
    pub filter_candidate_pairs: usize,
}

#[derive(Debug, Default)]
pub struct ProteinBatchResult {
    pub matches: Vec<ProteinTileMatch>,
    pub aligned_pairs: usize,
}

/// Reusable alignment buffers for a native thread or browser worker.
#[derive(Default)]
pub struct ProteinBatchAligner {
    aligner: Option<ProteinAligner>,
    query_capacity: usize,
    target_capacity: usize,
}

impl ProteinBatchAligner {
    /// Compare an explicit or lazily generated sequence of pair indices. Invalid
    /// indices and pairs below the exact length bound are skipped. Progress counts
    /// examined pairs, including skipped pairs, every 100 pairs and at completion.
    pub fn analyse_pairs(
        &mut self,
        query: &[&[u8]],
        target: &[&[u8]],
        pairs: impl IntoIterator<Item = ProteinPair>,
        identity_cutoff: f32,
        mut progress: impl FnMut(usize),
    ) -> Result<ProteinBatchResult, AnalysisOptionsError> {
        AnalysisOptions {
            identity_cutoff,
            prefilter: None,
            cluster_similar: false,
            cluster_identity: 95,
        }
        .validate()?;
        let mut result = ProteinBatchResult::default();
        let mut processed = 0;
        for pair in pairs {
            processed += 1;
            if processed % 100 == 0 {
                progress(processed);
            }
            let (Some(query), Some(target)) =
                (query.get(pair.query_index), target.get(pair.target_index))
            else {
                continue;
            };
            if !can_reach_identity(query.len(), target.len(), identity_cutoff) {
                continue;
            }
            if !query.is_empty() && query == target {
                result.matches.push(ProteinTileMatch {
                    query_index: pair.query_index,
                    target_index: pair.target_index,
                    identity: 1.0,
                    similarity: 1.0,
                });
                continue;
            }
            if self.aligner.is_none()
                || query.len() > self.query_capacity
                || target.len() > self.target_capacity
            {
                self.query_capacity = self.query_capacity.max(query.len());
                self.target_capacity = self.target_capacity.max(target.len());
                self.aligner = Some(ProteinAligner::with_capacity(
                    self.query_capacity,
                    self.target_capacity,
                ));
            }
            result.aligned_pairs += 1;
            let matched = self.aligner.as_mut().unwrap().compare(query, target);
            if matched.identity >= identity_cutoff {
                result.matches.push(ProteinTileMatch {
                    query_index: pair.query_index,
                    target_index: pair.target_index,
                    identity: matched.identity,
                    similarity: matched.similarity,
                });
            }
        }
        if processed % 100 != 0 {
            progress(processed);
        }
        Ok(result)
    }
}

/// Gene memberships grouped by deduplicated protein sequence.
#[derive(Debug, Clone, PartialEq)]
pub struct SequenceMemberships {
    offsets: Vec<usize>,
    genes: Vec<GeneRef>,
}

type MembershipColumns = (Vec<u32>, Vec<u32>, Vec<u32>);
type OrderedLinkEntry = Reverse<(usize, GeneRef, GeneRef, usize, usize)>;

impl SequenceMemberships {
    /// Encode gene references in original cluster/locus/gene order.
    pub fn to_columns(&self, clusters: &[Cluster]) -> Result<MembershipColumns, &'static str> {
        let mut positions = HashMap::new();
        let mut ranks = Vec::new();
        for (cluster, c) in clusters.iter().enumerate() {
            let rank = u32::try_from(cluster).map_err(|_| "too many clusters")?;
            for (locus, l) in c.loci.iter().enumerate() {
                for gene in 0..l.genes.len() {
                    let index = u32::try_from(ranks.len()).map_err(|_| "too many genes")?;
                    positions.insert(
                        GeneRef {
                            cluster,
                            locus,
                            gene,
                        },
                        index,
                    );
                    ranks.push(rank);
                }
            }
        }
        let offsets = self
            .offsets
            .iter()
            .map(|&offset| u32::try_from(offset).map_err(|_| "too many memberships"))
            .collect::<Result<_, _>>()?;
        let genes = self
            .genes
            .iter()
            .map(|gene| positions.get(gene).copied().ok_or("invalid member gene"))
            .collect::<Result<_, _>>()?;
        Ok((ranks, offsets, genes))
    }

    /// Decode columns after checking that their ranks match the analysis hierarchy.
    pub fn from_index_columns(
        clusters: &[Cluster],
        ranks: &[u32],
        offsets: Vec<u32>,
        indices: Vec<u32>,
    ) -> Result<Self, &'static str> {
        let mut genes = Vec::new();
        for (cluster, c) in clusters.iter().enumerate() {
            for (locus, l) in c.loci.iter().enumerate() {
                for gene in 0..l.genes.len() {
                    genes.push(GeneRef {
                        cluster,
                        locus,
                        gene,
                    });
                }
            }
        }
        if ranks.len() != genes.len()
            || genes
                .iter()
                .zip(ranks)
                .any(|(gene, &rank)| gene.cluster != rank as usize)
        {
            return Err("invalid gene cluster ranks");
        }
        let members = indices
            .into_iter()
            .map(|index| {
                genes
                    .get(index as usize)
                    .copied()
                    .ok_or("invalid sequence member gene")
            })
            .collect::<Result<_, _>>()?;
        Self::from_columns(
            offsets.into_iter().map(|offset| offset as usize).collect(),
            members,
        )
    }

    pub fn from_columns(offsets: Vec<usize>, genes: Vec<GeneRef>) -> Result<Self, &'static str> {
        if offsets.first() != Some(&0)
            || offsets.last() != Some(&genes.len())
            || offsets.windows(2).any(|pair| pair[0] > pair[1])
        {
            return Err("invalid sequence membership offsets");
        }
        Ok(Self { offsets, genes })
    }

    pub fn from_groups(groups: Vec<Vec<GeneRef>>) -> Self {
        let mut offsets = Vec::with_capacity(groups.len() + 1);
        let mut genes = Vec::with_capacity(groups.iter().map(Vec::len).sum());
        offsets.push(0);
        for group in groups {
            genes.extend(group);
            offsets.push(genes.len());
        }
        Self { offsets, genes }
    }

    pub fn offsets(&self) -> &[usize] {
        &self.offsets
    }

    pub fn genes(&self) -> &[GeneRef] {
        &self.genes
    }

    pub fn iter(&self) -> impl Iterator<Item = &[GeneRef]> {
        self.offsets
            .windows(2)
            .map(|range| &self.genes[range[0]..range[1]])
    }
}

impl std::ops::Index<usize> for SequenceMemberships {
    type Output = [GeneRef];

    fn index(&self, index: usize) -> &Self::Output {
        &self.genes[self.offsets[index]..self.offsets[index + 1]]
    }
}

/// Directed sequence matches and the genes represented by each sequence.
#[derive(Debug, Clone, PartialEq)]
pub struct SequenceMatches {
    pub members: SequenceMemberships,
    pub query: Vec<u32>,
    pub target: Vec<u32>,
    pub identity: Vec<f32>,
    pub similarity: Vec<f32>,
}

#[cfg(test)]
pub(crate) fn test_matches(links: Vec<Link>) -> SequenceMatches {
    let genes: BTreeMap<_, _> = links
        .iter()
        .flat_map(|link| [link.query, link.target])
        .collect::<std::collections::BTreeSet<_>>()
        .into_iter()
        .enumerate()
        .map(|(index, gene)| (gene, index as u32))
        .collect();
    let members = SequenceMemberships::from_groups(genes.keys().map(|&gene| vec![gene]).collect());
    SequenceMatches {
        members,
        query: links.iter().map(|link| genes[&link.query]).collect(),
        target: links.iter().map(|link| genes[&link.target]).collect(),
        identity: links.iter().map(|link| link.identity).collect(),
        similarity: links.iter().map(|link| link.similarity).collect(),
    }
}

impl Default for SequenceMatches {
    fn default() -> Self {
        Self {
            members: SequenceMemberships::from_groups(Vec::new()),
            query: Vec::new(),
            target: Vec::new(),
            identity: Vec::new(),
            similarity: Vec::new(),
        }
    }
}

impl SequenceMatches {
    pub fn is_empty(&self) -> bool {
        self.query.is_empty()
    }

    pub fn clear(&mut self) {
        self.query.clear();
        self.target.clear();
        self.identity.clear();
        self.similarity.clear();
    }

    /// Rebase existing matches onto the memberships prepared for appended clusters.
    pub fn merge(&mut self, mut next: Self) -> Result<(), &'static str> {
        self.validate()?;
        next.validate()?;
        let mut new_sets = HashMap::new();
        for (set, members) in next.members.iter().enumerate() {
            for &gene in members {
                if new_sets.insert(gene, set as u32).is_some() {
                    return Err("gene appears in multiple memberships");
                }
            }
        }
        let mut remap = Vec::with_capacity(self.members.offsets().len() - 1);
        for group in self.members.iter() {
            let Some(&first) = group.first() else {
                return Err("empty sequence membership");
            };
            let target = *new_sets
                .get(&first)
                .ok_or("missing existing sequence member")?;
            if group.iter().any(|gene| new_sets.get(gene) != Some(&target)) {
                return Err("existing sequence membership changed");
            }
            remap.push(target);
        }
        let mut existing = HashMap::with_capacity(self.query.len());
        for i in 0..self.query.len() {
            let key = (
                remap[self.query[i] as usize],
                remap[self.target[i] as usize],
            );
            if existing.insert(key, i).is_some() {
                return Err("duplicate sequence match");
            }
        }
        for i in 0..next.query.len() {
            let key = (next.query[i], next.target[i]);
            if let Some(&old) = existing.get(&key) {
                if old >= self.query.len() {
                    return Err("duplicate sequence match");
                }
                if self.identity[old] != next.identity[i]
                    || self.similarity[old] != next.similarity[i]
                {
                    return Err("sequence match changed during append");
                }
            } else {
                existing.insert(key, self.query.len() + i);
            }
        }
        let mut query = Vec::with_capacity(existing.len());
        let mut target = Vec::with_capacity(existing.len());
        let mut identity = Vec::with_capacity(existing.len());
        let mut similarity = Vec::with_capacity(existing.len());
        for i in 0..self.query.len() {
            query.push(remap[self.query[i] as usize]);
            target.push(remap[self.target[i] as usize]);
            identity.push(self.identity[i]);
            similarity.push(self.similarity[i]);
        }
        for i in 0..next.query.len() {
            if existing[&(next.query[i], next.target[i])] != self.query.len() + i {
                continue;
            }
            query.push(next.query[i]);
            target.push(next.target[i]);
            identity.push(next.identity[i]);
            similarity.push(next.similarity[i]);
        }
        next.query = query;
        next.target = target;
        next.identity = identity;
        next.similarity = similarity;
        *self = next;
        Ok(())
    }
    /// Fingerprint the immutable match table in clustermap's column order.
    pub fn fingerprint(&self, clusters: &[Cluster]) -> Result<String, &'static str> {
        self.validate()?;
        let columns = crate::MatchColumns::new(self, clusters)?;
        let ids: Vec<_> = clusters
            .iter()
            .enumerate()
            .flat_map(|(cluster, c)| {
                c.loci.iter().enumerate().flat_map(move |(locus, l)| {
                    (0..l.genes.len()).map(move |gene| format!("gene-{cluster}-{locus}-{gene}"))
                })
            })
            .collect();
        let mut first = 0x811c9dc5_u32;
        let mut second = 0x9e3779b9_u32;
        let mut add = |bytes: &[u8]| {
            for &byte in bytes {
                first = (first ^ u32::from(byte)).wrapping_mul(0x01000193);
                second = (second ^ u32::from(byte)).wrapping_mul(0x85ebca6b);
            }
        };
        add(serde_json::to_string(&ids)
            .map_err(|_| "invalid gene IDs")?
            .as_bytes());
        for (name, column) in columns.integer_columns() {
            add(format!("{name}:{};", column.len()).as_bytes());
            for value in column {
                add(&value.to_le_bytes());
            }
        }
        for (name, column) in columns.score_columns() {
            add(format!("{name}:{};", column.len()).as_bytes());
            for value in column {
                add(&value.to_le_bytes());
            }
        }
        Ok(format!("fm1-{first:08x}{second:08x}"))
    }

    pub fn validate(&self) -> Result<(), &'static str> {
        let count = self.query.len();
        if self.target.len() != count
            || self.identity.len() != count
            || self.similarity.len() != count
        {
            return Err("sequence match columns have different lengths");
        }
        let sets = self.members.offsets.len() - 1;
        if self
            .query
            .iter()
            .chain(&self.target)
            .any(|&i| i as usize >= sets)
        {
            return Err("invalid sequence match index");
        }
        if self
            .members
            .iter()
            .any(|group| group.windows(2).any(|pair| pair[0] >= pair[1]))
        {
            return Err("sequence members must be sorted and unique");
        }
        if self
            .identity
            .iter()
            .zip(&self.similarity)
            .any(|(&identity, &similarity)| {
                !(0.0..=1.0).contains(&identity) || !(identity..=1.0).contains(&similarity)
            })
        {
            return Err("invalid sequence match scores");
        }
        Ok(())
    }

    pub fn link_count(&self, first_new_cluster: usize) -> Option<u64> {
        self.query
            .iter()
            .zip(&self.target)
            .try_fold(0u64, |count, (&query, &target)| {
                count.checked_add(eligible_gene_pairs(
                    &self.members[query as usize],
                    &self.members[target as usize],
                    first_new_cluster,
                ))
            })
    }

    /// Connected gene groups, ordered by their smallest gene reference.
    pub fn gene_groups(&self) -> Vec<crate::GeneGroup> {
        crate::groups::group_matches(self, |_| {})
    }

    /// Iterate links in cluster-pair order without storing the expanded links.
    pub fn links_in_analysis_order(&self, first_new_cluster: usize) -> OrderedSequenceLinks<'_> {
        OrderedSequenceLinks::new(self, first_new_cluster)
    }

    pub fn links(&self, first_new_cluster: usize) -> impl Iterator<Item = Link> + '_ {
        (0..self.query.len()).flat_map(move |i| {
            let query = &self.members[self.query[i] as usize];
            let target = &self.members[self.target[i] as usize];
            query.iter().copied().flat_map(move |query| {
                target.iter().copied().filter_map(move |target| {
                    (query.cluster < target.cluster && target.cluster >= first_new_cluster)
                        .then_some(Link {
                            query,
                            target,
                            identity: self.identity[i],
                            similarity: self.similarity[i],
                        })
                })
            })
        })
    }
}

/// Merges sorted target memberships for one query cluster at a time.
pub struct OrderedSequenceLinks<'a> {
    matches: &'a SequenceMatches,
    adjacency: Vec<Vec<usize>>,
    clusters: std::vec::IntoIter<Vec<(GeneRef, usize)>>,
    heap: BinaryHeap<OrderedLinkEntry>,
    first_new_cluster: usize,
}

impl<'a> OrderedSequenceLinks<'a> {
    fn new(matches: &'a SequenceMatches, first_new_cluster: usize) -> Self {
        let mut adjacency = vec![Vec::new(); matches.members.offsets().len() - 1];
        for (i, &query) in matches.query.iter().enumerate() {
            adjacency[query as usize].push(i);
        }
        let mut clusters = BTreeMap::<usize, Vec<(GeneRef, usize)>>::new();
        for (set, members) in matches.members.iter().enumerate() {
            for &gene in members {
                clusters.entry(gene.cluster).or_default().push((gene, set));
            }
        }
        for genes in clusters.values_mut() {
            genes.sort_unstable_by_key(|(gene, _)| *gene);
        }
        Self {
            matches,
            adjacency,
            clusters: clusters.into_values().collect::<Vec<_>>().into_iter(),
            heap: BinaryHeap::new(),
            first_new_cluster,
        }
    }

    fn add_cluster(&mut self, genes: Vec<(GeneRef, usize)>) {
        for (query, set) in genes {
            for &match_index in &self.adjacency[set] {
                let targets = &self.matches.members[self.matches.target[match_index] as usize];
                let position = targets.partition_point(|target| {
                    target.cluster <= query.cluster || target.cluster < self.first_new_cluster
                });
                if let Some(&target) = targets.get(position) {
                    self.heap.push(Reverse((
                        target.cluster,
                        query,
                        target,
                        match_index,
                        position,
                    )));
                }
            }
        }
    }
}

impl Iterator for OrderedSequenceLinks<'_> {
    type Item = Link;

    fn next(&mut self) -> Option<Link> {
        loop {
            if let Some(Reverse((_, query, target, match_index, position))) = self.heap.pop() {
                let targets = &self.matches.members[self.matches.target[match_index] as usize];
                if let Some(&next) = targets.get(position + 1) {
                    self.heap.push(Reverse((
                        next.cluster,
                        query,
                        next,
                        match_index,
                        position + 1,
                    )));
                }
                return Some(Link {
                    query,
                    target,
                    identity: self.matches.identity[match_index],
                    similarity: self.matches.similarity[match_index],
                });
            }
            let genes = self.clusters.next()?;
            self.add_cluster(genes);
        }
    }
}

pub struct Alignment {
    pub proteins: Vec<Vec<u8>>,
    pub members: SequenceMemberships,
    pub candidates: Vec<ProteinPair>,
    pub batches: Vec<ProteinBatch>,
    pub counts: AlignmentCounts,
    first_new_cluster: usize,
}

impl Alignment {
    pub fn new(
        clusters: &[Cluster],
        first_new_cluster: usize,
        options: AnalysisOptions,
        progress: impl FnMut(usize, usize),
    ) -> Result<Self, AnalysisOptionsError> {
        Self::new_with_clustering_progress(
            clusters,
            first_new_cluster,
            options,
            progress,
            |_, _, _, _| {},
        )
    }

    pub fn new_with_clustering_progress(
        clusters: &[Cluster],
        first_new_cluster: usize,
        options: AnalysisOptions,
        progress: impl FnMut(usize, usize),
        clustering_progress: impl FnMut(usize, usize, usize, usize),
    ) -> Result<Self, AnalysisOptionsError> {
        options.validate()?;
        let mut ids = HashMap::<Vec<u8>, usize>::new();
        let mut proteins = Vec::<Vec<u8>>::new();
        let mut members = Vec::<Vec<GeneRef>>::new();
        let mut normalised = Vec::new();
        let mut preceding = 0u64;
        let mut possible_pairs = 0u64;
        for (c, cluster) in clusters.iter().enumerate() {
            let mut size = 0u64;
            for (l, locus) in cluster.loci.iter().enumerate() {
                for (g, gene) in locus.genes.iter().enumerate() {
                    size += 1;
                    normalise_protein(gene.translation.as_bytes(), &mut normalised);
                    let id = if let Some(&id) = ids.get(&normalised) {
                        id
                    } else {
                        let id = proteins.len();
                        ids.insert(normalised.clone(), id);
                        proteins.push(normalised.clone());
                        members.push(Vec::new());
                        id
                    };
                    members[id].push(GeneRef {
                        cluster: c,
                        locus: l,
                        gene: g,
                    });
                }
            }
            if c >= first_new_cluster {
                possible_pairs += preceding * size;
            }
            preceding += size;
        }
        let distinct_proteins = proteins.len();
        let (proteins, members, clustering_alignments) = if options.cluster_similar {
            crate::protein_clusters::cluster(
                proteins,
                members,
                options.cluster_identity as f32 / 100.0,
                clustering_progress,
            )
        } else {
            (proteins, members, 0)
        };
        let members = SequenceMemberships::from_groups(members);
        let sequences: Vec<_> = proteins.iter().map(Vec::as_slice).collect();
        let groups: Vec<_> = (0..proteins.len()).collect();
        let mut filter_candidate_pairs = 0;
        let filter_possible_pairs =
            (proteins.len() as u64).saturating_mul(proteins.len().saturating_sub(1) as u64) / 2;
        let (candidates, batches, planned_pairs) = if let Some(filter) = options.prefilter {
            let unordered = cluster_kmer_candidate_pairs_with_progress(
                &sequences,
                &groups,
                options.identity_cutoff,
                filter,
                progress,
            );
            filter_candidate_pairs = unordered.len();
            let mut candidates = Vec::new();
            let mut planned_pairs = 0u64;
            for pair in unordered {
                for pair in [
                    pair,
                    ProteinPair {
                        query_index: pair.target_index,
                        target_index: pair.query_index,
                    },
                ] {
                    let count = eligible_gene_pairs(
                        &members[pair.query_index],
                        &members[pair.target_index],
                        first_new_cluster,
                    );
                    if count > 0 {
                        candidates.push(pair);
                        planned_pairs += count;
                    }
                }
            }
            for (index, sequence) in proteins.iter().enumerate() {
                if distinct_kmers::<u64>(sequence, filter.kmer_size).len() < filter.min_shared_kmers
                {
                    continue;
                }
                let count =
                    eligible_gene_pairs(&members[index], &members[index], first_new_cluster);
                if count > 0 {
                    candidates.push(ProteinPair {
                        query_index: index,
                        target_index: index,
                    });
                    planned_pairs += count;
                }
            }
            let batches = protein_batches(candidates.len());
            (candidates, batches, planned_pairs)
        } else {
            let mut batches = Vec::new();
            for query in (0..proteins.len()).step_by(TILE_SIDE) {
                for target in (0..proteins.len()).step_by(TILE_SIDE) {
                    batches.push(ProteinBatch::Cartesian {
                        query: query..(query + TILE_SIDE).min(proteins.len()),
                        target: target..(target + TILE_SIDE).min(proteins.len()),
                    });
                }
            }
            (Vec::new(), batches, possible_pairs)
        };
        let counts = AlignmentCounts {
            possible_pairs,
            planned_pairs,
            batch_count: batches.len(),
            distinct_proteins,
            representatives: proteins.len(),
            clustering_alignments,
            filter_possible_pairs,
            filter_candidate_pairs,
        };
        Ok(Self {
            proteins,
            members,
            candidates,
            batches,
            counts,
            first_new_cluster,
        })
    }

    pub fn run(
        &self,
        batch: &ProteinBatch,
        sequences: &[&[u8]],
        aligner: &mut ProteinBatchAligner,
        cutoff: f32,
    ) -> Result<ProteinBatchResult, AnalysisOptionsError> {
        aligner.analyse_pairs(
            sequences,
            sequences,
            batch.pairs(&self.candidates).filter(|pair| {
                eligible_gene_pairs(
                    &self.members[pair.query_index],
                    &self.members[pair.target_index],
                    self.first_new_cluster,
                ) > 0
            }),
            cutoff,
            |_| {},
        )
    }
}

/// Count directed cross-cluster pairs without expanding them. Both slices must be sorted by cluster.
pub fn eligible_gene_pairs(query: &[GeneRef], target: &[GeneRef], first_new_cluster: usize) -> u64 {
    let mut before = 0usize;
    let mut total = 0u64;
    for target in target {
        if target.cluster < first_new_cluster {
            continue;
        }
        while before < query.len() && query[before].cluster < target.cluster {
            before += 1;
        }
        total += before as u64;
    }
    total
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn append_reuses_directed_matches_and_rejects_changed_scores() {
        let gene = |cluster| GeneRef {
            cluster,
            locus: 0,
            gene: 0,
        };
        let mut original = SequenceMatches {
            members: SequenceMemberships::from_groups(vec![vec![gene(0), gene(1)]]),
            query: vec![0],
            target: vec![0],
            identity: vec![1.0],
            similarity: vec![1.0],
        };
        let extended = SequenceMatches {
            members: SequenceMemberships::from_groups(vec![vec![gene(0), gene(1), gene(2)]]),
            query: vec![0],
            target: vec![0],
            identity: vec![1.0],
            similarity: vec![1.0],
        };
        let mut invalid = extended.clone();
        invalid.identity[0] = 0.8;
        let before = original.clone();
        assert!(original.merge(invalid).is_err());
        assert_eq!(original, before);
        original.merge(extended).unwrap();
        assert_eq!(original.query.len(), 1);
        assert_eq!(original.link_count(0), Some(3));
    }

    #[test]
    fn membership_columns_validate_offsets_and_preserve_groups() {
        let gene = GeneRef {
            cluster: 0,
            locus: 0,
            gene: 0,
        };
        let members = SequenceMemberships::from_columns(vec![0, 1, 1], vec![gene]).unwrap();
        assert_eq!(
            members.iter().collect::<Vec<_>>(),
            vec![&[gene][..], &[][..]]
        );
        for offsets in [vec![], vec![1], vec![0, 2], vec![0, 1, 0, 1]] {
            assert!(SequenceMemberships::from_columns(offsets, vec![gene]).is_err());
        }
    }

    #[test]
    fn sequence_matches_expand_only_eligible_directed_gene_pairs() {
        let gene = |cluster, gene| GeneRef {
            cluster,
            locus: 0,
            gene,
        };
        let matches = SequenceMatches {
            members: SequenceMemberships::from_groups(vec![
                vec![gene(0, 0), gene(1, 0), gene(1, 1)],
                vec![gene(0, 1), gene(2, 0)],
            ]),
            query: vec![0, 1, 0],
            target: vec![1, 0, 0],
            identity: vec![0.5, 0.7, 1.0],
            similarity: vec![0.6, 0.8, 1.0],
        };
        matches.validate().unwrap();
        let links = matches.links(0).collect::<Vec<_>>();
        assert_eq!(matches.link_count(0), Some(links.len() as u64));
        assert_eq!(links.len(), 7);
        let mut ordered = links.clone();
        ordered.sort_unstable_by_key(|link| {
            (
                link.query.cluster,
                link.target.cluster,
                link.query.locus,
                link.query.gene,
                link.target.locus,
                link.target.gene,
            )
        });
        assert_eq!(
            matches.links_in_analysis_order(0).collect::<Vec<_>>(),
            ordered
        );
        let mut expected_groups = crate::build_gene_groups(&ordered);
        for group in &mut expected_groups {
            group.genes.sort_unstable();
        }
        expected_groups.sort_unstable_by_key(|group| group.genes[0]);
        assert_eq!(matches.gene_groups(), expected_groups);
        assert!(
            links
                .iter()
                .all(|link| link.query.cluster < link.target.cluster)
        );
        assert!(links.iter().any(|link| link.query == gene(0, 1)
            && link.target == gene(1, 0)
            && link.identity == 0.7));
        assert!(links.iter().any(|link| link.query == gene(0, 0)
            && link.target == gene(1, 1)
            && link.identity == 1.0));
        let appended = matches.links(2).collect::<Vec<_>>();
        assert_eq!(matches.link_count(2), Some(appended.len() as u64));
        assert!(appended.iter().all(|link| link.target.cluster >= 2));
    }

    #[test]
    fn eligible_pair_count_preserves_direction_and_append_boundary() {
        let gene = |cluster, gene| GeneRef {
            cluster,
            locus: 0,
            gene,
        };
        let query = [gene(0, 0), gene(1, 0), gene(1, 1), gene(3, 0)];
        let target = [gene(0, 0), gene(1, 0), gene(2, 0), gene(3, 0)];
        assert_eq!(eligible_gene_pairs(&query, &target, 0), 7);
        assert_eq!(eligible_gene_pairs(&query, &target, 3), 3);
        assert_eq!(eligible_gene_pairs(&target, &query, 0), 5);
        assert_eq!(eligible_gene_pairs(&query, &query, 0), 5);
    }

    #[test]
    fn pair_counts_do_not_overflow_32_bits() {
        let gene = crate::Gene {
            label: String::new(),
            names: Vec::new(),
            start: 0,
            end: 3,
            strand: 1,
            translation: "M".into(),
            domains: Vec::new(),
        };
        let locus = crate::Locus {
            name: String::new(),
            start: 0,
            end: 3,
            genes: vec![gene; 50_000],
            features: Vec::new(),

        };
        let cluster = crate::Cluster {
            name: String::new(),
            source_file: None,
            organism: None,
            loci: vec![locus],
        };
        let clusters = vec![cluster; 3];
        let alignment =
            Alignment::new(&clusters, 0, AnalysisOptions::default(), |_, _| {}).unwrap();
        assert_eq!(alignment.counts.possible_pairs, 7_500_000_000);
        assert_eq!(alignment.counts.planned_pairs, 7_500_000_000);
        let first = &alignment.members[0];
        assert_eq!(eligible_gene_pairs(first, first, 0), 7_500_000_000);
    }

    #[test]
    fn selected_batches_cover_all_candidates() {
        let pairs = vec![
            ProteinPair {
                query_index: 0,
                target_index: 1
            };
            3201
        ];
        let batches = protein_batches(pairs.len());
        assert_eq!(
            batches
                .iter()
                .map(ProteinBatch::pair_count)
                .collect::<Vec<_>>(),
            [1600, 1600, 1]
        );
        assert_eq!(
            batches
                .iter()
                .flat_map(|b| b.pairs(&pairs))
                .collect::<Vec<_>>(),
            pairs
        );
    }

    #[test]
    fn reusable_buffers_grow_across_batches_and_count_skipped_pairs() {
        let mut aligner = ProteinBatchAligner::default();
        assert!(
            aligner
                .analyse_pairs(&[b"MST"], &[b"MST"], [], f32::NAN, |_| panic!(
                    "invalid cutoff must not start alignment"
                ))
                .is_err()
        );
        for protein in [b"MST".as_slice(), b"MSTAVKLMDEFGH", b"MS"] {
            let result = aligner
                .analyse_pairs(
                    &[protein],
                    &[protein],
                    [ProteinPair {
                        query_index: 0,
                        target_index: 0,
                    }],
                    0.3,
                    |_| {},
                )
                .unwrap();
            assert_eq!(result.aligned_pairs, 0);
            assert_eq!(result.matches[0].identity, 1.0);
        }
        let result = aligner
            .analyse_pairs(
                &[b"MST"],
                &[b"MSA"],
                [ProteinPair {
                    query_index: 0,
                    target_index: 0,
                }],
                0.3,
                |_| {},
            )
            .unwrap();
        assert_eq!(result.aligned_pairs, 1);
        let mut progress = Vec::new();
        let result = aligner
            .analyse_pairs(
                &[b"MST"],
                &[b"MSTAVKLMDEFGH"],
                [
                    ProteinPair {
                        query_index: 0,
                        target_index: 0,
                    },
                    ProteinPair {
                        query_index: 9,
                        target_index: 0,
                    },
                ],
                0.9,
                |count| progress.push(count),
            )
            .unwrap();
        assert_eq!(result.aligned_pairs, 0);
        assert!(result.matches.is_empty());
        assert_eq!(progress, [2]);
    }
}
