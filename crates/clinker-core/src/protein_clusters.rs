use std::collections::HashMap;

use crate::{
    GeneRef, align::ProteinAligner, alignment::can_reach_identity, prefilter::distinct_kmers,
    protein::normalise_protein,
};

const KMER_SIZE: usize = 5;

fn residue_counts(protein: &[u8], normalized: &mut Vec<u8>) -> [u32; 26] {
    normalise_protein(protein, normalized);
    let mut counts = [0; 26];
    for &residue in normalized.iter() {
        counts[(residue - b'A') as usize] += 1;
    }
    counts
}

fn composition_can_reach_identity(
    query: &[u32; 26],
    target: &[u32; 26],
    max_length: usize,
    identity: f32,
) -> bool {
    // Shared residues bound identical columns; an alignment has at least max_length columns.
    let max_matches: u32 = query.iter().zip(target).map(|(a, b)| (*a).min(*b)).sum();
    max_matches as f32 / max_length as f32 >= identity
}

// Stable input order preserves existing representatives when clusters are appended.
pub(crate) fn cluster(
    proteins: Vec<Vec<u8>>,
    members: Vec<Vec<GeneRef>>,
    identity: f32,
    mut progress: impl FnMut(usize, usize, usize, usize),
) -> (Vec<Vec<u8>>, Vec<Vec<GeneRef>>, usize) {
    let total = proteins.len();
    let mut verification_alignments = 0;
    let mut representatives: Vec<Vec<u8>> = Vec::new();
    let mut groups: Vec<Vec<GeneRef>> = Vec::new();
    let mut index: HashMap<u32, Vec<usize>> = HashMap::new();
    let mut counts: Vec<u32> = Vec::new();
    let mut compositions = Vec::new();
    let mut normalized = Vec::new();
    let mut touched = Vec::new();
    let mut aligner: Option<ProteinAligner> = None;
    let mut query_capacity = 0;
    let mut target_capacity = 0;
    progress(0, total, 0, 0);
    for (processed, (protein, genes)) in proteins.into_iter().zip(members).enumerate() {
        let words = distinct_kmers::<u32>(&protein, KMER_SIZE);
        let composition = residue_counts(&protein, &mut normalized);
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
            if !can_reach_identity(protein.len(), representative.len(), identity) {
                continue;
            }
            if !composition_can_reach_identity(
                &composition,
                &compositions[candidate],
                protein.len().max(representative.len()),
                identity,
            ) {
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
                >= identity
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
            compositions.push(composition);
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
    fn composition_bound_never_rejects_a_matching_alignment() {
        let sequences: &[&[u8]] = &[
            b"MSTAVKDLGYRQPEFNVWC",
            b"MSTAVKDLGYRQPEFNVWA",
            b"MSTAVKDLGYRQPEFNVWCAA",
            b"ARNDCQEGHILKMFPSTWYV",
            b"MOUxxxx",
            b"MXXYYYY",
        ];
        let mut aligner = ProteinAligner::with_capacity(32, 32);
        let mut normalized = Vec::new();
        for &query in sequences {
            for &target in sequences {
                let q = residue_counts(query, &mut normalized);
                let t = residue_counts(target, &mut normalized);
                let actual = aligner.compare(query, target).identity;
                assert!(composition_can_reach_identity(
                    &q,
                    &t,
                    query.len().max(target.len()),
                    actual,
                ));
            }
        }
    }

    #[test]
    fn composition_bound_handles_repeated_and_ambiguous_residues() {
        let mut normalized = Vec::new();
        let query = residue_counts(b"AAAMOU", &mut normalized);
        let equivalent = residue_counts(b"aaamxx", &mut normalized);
        let different = residue_counts(b"AAAMYY", &mut normalized);
        assert!(composition_can_reach_identity(&query, &equivalent, 6, 1.0));
        assert!(!composition_can_reach_identity(&query, &different, 6, 0.95));
        assert!(composition_can_reach_identity(&query, &different, 6, 0.5));
    }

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
            0.95,
            |_, _, _, _| {},
        );
        assert_eq!(representatives, vec![a.clone(), c.clone()]);
        assert_eq!(members, vec![vec![gene(0), gene(1)], vec![gene(2)]]);
        assert!(comparisons > 0);
        let (extended, groups, _) = cluster(
            vec![a, b.clone(), c, b],
            vec![vec![gene(0)], vec![gene(1)], vec![gene(2)], vec![gene(3)]],
            0.95,
            |_, _, _, _| {},
        );
        assert_eq!(extended, representatives);
        assert_eq!(groups[0], vec![gene(0), gene(1), gene(3)]);
    }

    #[test]
    fn clustering_identity_controls_representative_selection() {
        let a = b"MSTAVKDLGYRQPEFNVWCMSTAVKDLGYRQPEFNVWC".to_vec();
        let mut b = a.clone();
        b[20] = b'A';
        let members = vec![
            vec![GeneRef {
                cluster: 0,
                locus: 0,
                gene: 0,
            }],
            vec![GeneRef {
                cluster: 1,
                locus: 0,
                gene: 0,
            }],
        ];
        let (at_95, _, _) = cluster(
            vec![a.clone(), b.clone()],
            members.clone(),
            0.95,
            |_, _, _, _| {},
        );
        let (at_99, _, _) = cluster(vec![a, b], members, 0.99, |_, _, _, _| {});
        assert_eq!(at_95.len(), 1);
        assert_eq!(at_99.len(), 2);
    }
}
