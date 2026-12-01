use std::collections::HashMap;

use crate::{
    GeneRef, align::ProteinAligner, alignment::can_reach_identity, prefilter::distinct_kmers,
};

const IDENTITY: f32 = 0.95;
const KMER_SIZE: usize = 5;

// Stable input order preserves existing representatives when clusters are appended.
pub(crate) fn cluster(
    proteins: Vec<Vec<u8>>,
    members: Vec<Vec<GeneRef>>,
    mut progress: impl FnMut(usize, usize, usize, usize),
) -> (Vec<Vec<u8>>, Vec<Vec<GeneRef>>, usize) {
    let total = proteins.len();
    let mut verification_alignments = 0;
    let mut representatives: Vec<Vec<u8>> = Vec::new();
    let mut groups: Vec<Vec<GeneRef>> = Vec::new();
    let mut index: HashMap<u32, Vec<usize>> = HashMap::new();
    let mut counts: Vec<u32> = Vec::new();
    let mut touched = Vec::new();
    let mut aligner: Option<ProteinAligner> = None;
    let mut query_capacity = 0;
    let mut target_capacity = 0;
    progress(0, total, 0, 0);
    for (processed, (protein, genes)) in proteins.into_iter().zip(members).enumerate() {
        let words = distinct_kmers::<u32>(&protein, KMER_SIZE);
        for word in &words {
            if let Some(candidates) = index.get(word) {
                for &candidate in candidates {
                    if counts[candidate] == 0 {
                        touched.push(candidate);
                    }
                    counts[candidate] += 1;
                }
            }
        }
        touched
            .sort_unstable_by_key(|&candidate| (std::cmp::Reverse(counts[candidate]), candidate));
        let mut matched = None;
        for &candidate in &touched {
            let representative = &representatives[candidate];
            if !can_reach_identity(protein.len(), representative.len(), IDENTITY) {
                continue;
            }
            if aligner.is_none()
                || protein.len() > query_capacity
                || representative.len() > target_capacity
            {
                query_capacity = query_capacity.max(protein.len());
                target_capacity = target_capacity.max(representative.len());
                aligner = Some(ProteinAligner::with_capacity(
                    query_capacity,
                    target_capacity,
                ));
            }
            verification_alignments += 1;
            if aligner
                .as_mut()
                .unwrap()
                .compare(&protein, representative)
                .identity
                >= IDENTITY
            {
                matched = Some(candidate);
                break;
            }
        }
        for candidate in touched.drain(..) {
            counts[candidate] = 0;
        }
        if let Some(candidate) = matched {
            groups[candidate].extend(genes);
        } else {
            let candidate = representatives.len();
            for word in words {
                index.entry(word).or_default().push(candidate);
            }
            representatives.push(protein);
            groups.push(genes);
            counts.push(0);
        }
        progress(
            processed + 1,
            total,
            representatives.len(),
            verification_alignments,
        );
    }
    for group in &mut groups {
        group.sort_unstable();
    }
    (representatives, groups, verification_alignments)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn representative_clustering_is_stable_when_appending() {
        let a = b"MSTAVKDLGYRQPEFNVWCMSTAVKDLGYRQPEFNVWC".to_vec();
        let mut b = a.clone();
        b[20] = b'A';
        let c = b"YYYYYYYYYYYYYYYYYYYYYYYYYYYYYYYYYYYYYY".to_vec();
        let gene = |cluster| GeneRef {
            cluster,
            locus: 0,
            gene: 0,
        };
        let (representatives, members, comparisons) = cluster(
            vec![a.clone(), b.clone(), c.clone()],
            vec![vec![gene(0)], vec![gene(1)], vec![gene(2)]],
            |_, _, _, _| {},
        );
        assert_eq!(representatives, vec![a.clone(), c.clone()]);
        assert_eq!(members, vec![vec![gene(0), gene(1)], vec![gene(2)]]);
        assert!(comparisons > 0);
        let (extended, groups, _) = cluster(
            vec![a, b.clone(), c, b],
            vec![vec![gene(0)], vec![gene(1)], vec![gene(2)], vec![gene(3)]],
            |_, _, _, _| {},
        );
        assert_eq!(extended, representatives);
        assert_eq!(groups[0], vec![gene(0), gene(1), gene(3)]);
    }
}
