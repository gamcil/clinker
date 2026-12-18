use std::collections::HashSet;

use thiserror::Error;

use crate::{Analysis, Cluster, GeneRef, MAX_SEQUENCE_COORDINATE};

#[derive(Debug, Error)]
pub enum ValidationError {
    #[error("cluster {0} contains no loci")]
    EmptyCluster(usize),
    #[error("locus ({cluster}, {locus}) must have start < end <= {MAX_SEQUENCE_COORDINATE}")]
    LocusCoordinates { cluster: usize, locus: usize },
    #[error("gene {0:?} must have start < end and be contained within its locus")]
    GeneCoordinates(GeneRef),
    #[error("gene {0:?} must have strand -1 or 1")]
    GeneStrand(GeneRef),
    #[error("gene {0:?} contains invalid domain offsets")]
    GeneDomains(GeneRef),
    #[error("feature ({cluster}, {locus}, {feature}) has invalid coordinates, role or strand")]
    SequenceFeature {
        cluster: usize,
        locus: usize,
        feature: usize,
    },
    #[error("link {link} has an invalid {endpoint} reference {reference:?}")]
    GeneReference {
        link: usize,
        endpoint: &'static str,
        reference: GeneRef,
    },
    #[error("link {link}: {reason}")]
    Link { link: usize, reason: &'static str },
    #[error("cluster order must include every cluster exactly once")]
    ClusterOrder,
    #[error("invalid sequence matches: {0}")]
    SequenceMatches(&'static str),
}

impl Analysis {
    pub fn validate(&self) -> Result<(), ValidationError> {
        validate_clusters(&self.clusters, 0)?;
        self.links
            .validate()
            .map_err(ValidationError::SequenceMatches)?;
        let mut genes = HashSet::new();
        for members in self.links.members.iter() {
            for &reference in members {
                if self
                    .clusters
                    .get(reference.cluster)
                    .and_then(|c| c.loci.get(reference.locus))
                    .and_then(|l| l.genes.get(reference.gene))
                    .is_none()
                {
                    return Err(ValidationError::SequenceMatches("invalid gene reference"));
                }
                if !genes.insert(reference) {
                    return Err(ValidationError::SequenceMatches(
                        "gene appears in multiple memberships",
                    ));
                }
            }
        }
        let mut targets = vec![Vec::new(); self.links.members.offsets().len() - 1];
        for (&query, &target) in self.links.query.iter().zip(&self.links.target) {
            targets[query as usize].push(target);
        }
        for targets in &mut targets {
            targets.sort_unstable();
            if targets.windows(2).any(|pair| pair[0] == pair[1]) {
                return Err(ValidationError::SequenceMatches("duplicate sequence match"));
            }
        }
        Ok(())
    }

    pub fn validate_order(&self, order: &[usize]) -> Result<(), ValidationError> {
        if order.len() != self.clusters.len() {
            return Err(ValidationError::ClusterOrder);
        }
        let mut seen = vec![false; self.clusters.len()];
        for &cluster in order {
            if cluster >= seen.len() || std::mem::replace(&mut seen[cluster], true) {
                return Err(ValidationError::ClusterOrder);
            }
        }
        Ok(())
    }
}

pub(crate) fn validate_clusters(
    clusters: &[Cluster],
    first_cluster: usize,
) -> Result<(), ValidationError> {
    for (index, cluster) in clusters.iter().enumerate() {
        let cluster_index = first_cluster + index;
        if cluster.loci.is_empty() {
            return Err(ValidationError::EmptyCluster(cluster_index));
        }
        for (locus_index, locus) in cluster.loci.iter().enumerate() {
            if locus.start >= locus.end || locus.end > MAX_SEQUENCE_COORDINATE {
                return Err(ValidationError::LocusCoordinates {
                    cluster: cluster_index,
                    locus: locus_index,
                });
            }
            for (feature_index, feature) in locus.features.iter().enumerate() {
                let directional = matches!(feature.role.as_str(), "SO:0000167" | "SO:0000315");
                let supported = directional
                    || matches!(
                        feature.role.as_str(),
                        "SO:0000141"
                            | "SO:0000139"
                            | "SO:0000057"
                            | "SO:0000409"
                            | "position_marker"
                    );
                if !supported
                    || feature.start > feature.end
                    || feature.start < locus.start
                    || feature.end > locus.end
                    || !matches!(feature.strand, -1..=1)
                    || (directional && feature.strand == 0)
                {
                    return Err(ValidationError::SequenceFeature {
                        cluster: cluster_index,
                        locus: locus_index,
                        feature: feature_index,
                    });
                }
            }
            for (gene_index, gene) in locus.genes.iter().enumerate() {
                let reference = GeneRef {
                    cluster: cluster_index,
                    locus: locus_index,
                    gene: gene_index,
                };
                if gene.start >= gene.end || gene.start < locus.start || gene.end > locus.end {
                    return Err(ValidationError::GeneCoordinates(reference));
                }
                if !matches!(gene.strand, -1 | 1) {
                    return Err(ValidationError::GeneStrand(reference));
                }
                if gene
                    .domains
                    .iter()
                    .any(|domain| domain.start >= domain.end || domain.end > gene.end - gene.start)
                {
                    return Err(ValidationError::GeneDomains(reference));
                }
            }
        }
    }
    Ok(())
}
