use thiserror::Error;

#[cfg(not(target_arch = "wasm32"))]
use rayon::prelude::*;

use crate::{
    Alignment, AlignmentStats, Analysis, AnalysisOptions, AnalysisOptionsError, Cluster, InputFile,
    ParseOptions, ProteinBatchAligner, ProteinBatchResult, SequenceMatches, ValidationError,
    input::parse_input_files_with_options, validation::validate_clusters,
};

#[derive(Debug, Error)]
pub enum AnalysisError {
    #[error(transparent)]
    Validation(#[from] ValidationError),
    #[error(transparent)]
    Options(#[from] AnalysisOptionsError),
    #[error("failed to parse {file_name}: {source}")]
    Parse {
        file_name: String,
        #[source]
        source: crate::ParseError,
    },
    #[error("failed to parse {file_name}: {source}")]
    ParseGff {
        file_name: String,
        #[source]
        source: crate::GffError,
    },
    #[error("unsupported input file {0}; expected GenBank, GFF3/GFF, or a companion FASTA")]
    UnsupportedInput(String),
    #[cfg(not(target_arch = "wasm32"))]
    #[error("failed to create the alignment thread pool: {0}")]
    ThreadPool(#[from] rayon::ThreadPoolBuildError),
}

impl Analysis {
    /// Append clusters and compare only pairs involving at least one newly
    /// appended cluster. Existing links and cluster indices remain stable.
    pub fn append_clusters(
        &mut self,
        clusters: Vec<Cluster>,
        options: AnalysisOptions,
    ) -> Result<AlignmentStats, AnalysisError> {
        options.validate()?;
        self.validate()?;
        validate_clusters(&clusters, self.clusters.len())?;
        let first_new_cluster = self.clusters.len();
        self.clusters.extend(clusters);
        let result = cross_cluster_links_from(&self.clusters, first_new_cluster, options).and_then(
            |(links, stats)| {
                self.links
                    .merge(links)
                    .map(|()| stats)
                    .map_err(AnalysisOptionsError::Matches)
            },
        );
        if result.is_err() {
            self.clusters.truncate(first_new_cluster);
        }
        Ok(result?)
    }

    /// Append clusters using the same native scheduler with or without prefiltering.
    #[cfg(not(target_arch = "wasm32"))]
    pub fn append_clusters_with_jobs(
        &mut self,
        clusters: Vec<Cluster>,
        options: AnalysisOptions,
        jobs: usize,
    ) -> Result<AlignmentStats, AnalysisError> {
        options.validate()?;
        self.validate()?;
        validate_clusters(&clusters, self.clusters.len())?;
        let pool = alignment_pool(jobs)?;
        let first_new_cluster = self.clusters.len();
        self.clusters.extend(clusters);
        let result =
            cross_cluster_links_parallel_from(&self.clusters, first_new_cluster, options, &pool)
                .and_then(|(links, stats)| {
                    self.links
                        .merge(links)
                        .map(|()| stats)
                        .map_err(AnalysisOptionsError::Matches)
                });
        if result.is_err() {
            self.clusters.truncate(first_new_cluster);
        }
        Ok(result?)
    }

    /// Append parsed clusters without producing protein links.
    pub fn append_clusters_without_alignment(
        &mut self,
        clusters: Vec<Cluster>,
    ) -> Result<(), ValidationError> {
        self.validate()?;
        validate_clusters(&clusters, self.clusters.len())?;
        self.clusters.extend(clusters);
        Ok(())
    }

    #[cfg(not(target_arch = "wasm32"))]
    pub fn reanalyse(
        &mut self,
        options: AnalysisOptions,
        jobs: usize,
    ) -> Result<AlignmentStats, AnalysisError> {
        options.validate()?;
        self.validate()?;
        let pool = alignment_pool(jobs)?;
        let (links, stats) = cross_cluster_links_parallel_from(&self.clusters, 0, options, &pool)?;
        self.links = links;
        Ok(stats)
    }
}

/// Parse supported annotation inputs and retain cross-cluster gene links at the identity
/// cutoff.
pub fn analyse(
    files: &[InputFile<'_>],
    options: AnalysisOptions,
) -> Result<Analysis, AnalysisError> {
    analyse_with_parse_options(files, options, &ParseOptions::default())
}

/// Analyse annotation inputs with explicit parsing behavior.
pub fn analyse_with_parse_options(
    files: &[InputFile<'_>],
    options: AnalysisOptions,
    parse_options: &ParseOptions,
) -> Result<Analysis, AnalysisError> {
    options.validate()?;
    let clusters = parse_input_files_with_options(files, parse_options)?;

    Ok(Analysis {
        links: cross_cluster_links_from(&clusters, 0, options)?.0,
        clusters,
    })
}

/// Analyse annotation inputs using a local native alignment thread pool.
///
/// `jobs == 0` uses the number of available CPU threads. Results retain the
/// same deterministic cluster-pair ordering as the serial implementation.
#[cfg(not(target_arch = "wasm32"))]
pub fn analyse_with_jobs(
    files: &[InputFile<'_>],
    options: AnalysisOptions,
    parse_options: &ParseOptions,
    jobs: usize,
) -> Result<Analysis, AnalysisError> {
    options.validate()?;
    let clusters = parse_input_files_with_options(files, parse_options)?;
    let pool = alignment_pool(jobs)?;

    Ok(Analysis {
        links: cross_cluster_links_parallel_from(&clusters, 0, options, &pool)?.0,
        clusters,
    })
}

fn collect_batch_links(
    results: impl IntoIterator<Item = Result<ProteinBatchResult, AnalysisOptionsError>>,
    alignment: &Alignment,
) -> Result<(SequenceMatches, AlignmentStats), AnalysisOptionsError> {
    let mut links = SequenceMatches {
        members: alignment.members.clone(),
        ..Default::default()
    };
    let mut stats = AlignmentStats {
        aligned_pairs: 0,
        counts: alignment.counts,
    };
    for result in results {
        let result = result?;
        stats.aligned_pairs += result.aligned_pairs;
        for matched in result.matches {
            links.query.push(
                u32::try_from(matched.query_index)
                    .map_err(|_| AnalysisOptionsError::TooManySequences)?,
            );
            links.target.push(
                u32::try_from(matched.target_index)
                    .map_err(|_| AnalysisOptionsError::TooManySequences)?,
            );
            links.identity.push(matched.identity);
            links.similarity.push(matched.similarity);
        }
    }
    Ok((links, stats))
}

fn cross_cluster_links_from(
    clusters: &[Cluster],
    first_new_cluster: usize,
    options: AnalysisOptions,
) -> Result<(SequenceMatches, AlignmentStats), AnalysisOptionsError> {
    let inputs = Alignment::new(clusters, first_new_cluster, options, |_, _| {})?;
    let sequences: Vec<_> = inputs.proteins.iter().map(Vec::as_slice).collect();
    let mut aligner = ProteinBatchAligner::default();
    collect_batch_links(
        inputs
            .batches
            .iter()
            .map(|batch| inputs.run(batch, &sequences, &mut aligner, options.identity_cutoff)),
        &inputs,
    )
}

#[cfg(not(target_arch = "wasm32"))]
fn cross_cluster_links_parallel_from(
    clusters: &[Cluster],
    first_new_cluster: usize,
    options: AnalysisOptions,
    pool: &rayon::ThreadPool,
) -> Result<(SequenceMatches, AlignmentStats), AnalysisOptionsError> {
    let inputs = Alignment::new(clusters, first_new_cluster, options, |_, _| {})?;
    let sequences: Vec<_> = inputs.proteins.iter().map(Vec::as_slice).collect();
    let results = inputs
        .batches
        .chunks(pool.current_num_threads().max(1))
        .flat_map(|chunk| {
            pool.install(|| {
                chunk
                    .par_iter()
                    .map_init(ProteinBatchAligner::default, |aligner, batch| {
                        inputs.run(batch, &sequences, aligner, options.identity_cutoff)
                    })
                    .collect::<Vec<_>>()
            })
        });
    collect_batch_links(results, &inputs)
}

#[cfg(not(target_arch = "wasm32"))]
fn alignment_pool(jobs: usize) -> Result<rayon::ThreadPool, rayon::ThreadPoolBuildError> {
    let threads = if jobs == 0 {
        std::thread::available_parallelism()
            .map(usize::from)
            .unwrap_or(1)
    } else {
        jobs
    };
    rayon::ThreadPoolBuilder::new().num_threads(threads).build()
}

#[cfg(test)]
mod tests {
    #[cfg(not(target_arch = "wasm32"))]
    use super::analyse_with_jobs;
    use super::{AnalysisOptions, InputFile, analyse};
    use crate::ParseOptions;
    use crate::input::{parse_input_files, parse_input_files_with_progress};
    use crate::{
        KmerPrefilter, ProteinBatch, ProteinPair, can_reach_identity, kmer_candidate_pairs,
        kmer_candidate_pairs_with_progress,
    };

    const FORWARD_CDS: &[u8] =
        br#"LOCUS       FIRST                      9 bp    DNA     linear   UNA 01-JAN-2000
FEATURES             Location/Qualifiers
     CDS             1..9
                     /locus_tag="first"
ORIGIN
        1 atggcttaa
//
"#;
    const REVERSE_CDS: &[u8] =
        br#"LOCUS       SECOND                     9 bp    DNA     linear   UNA 01-JAN-2000
FEATURES             Location/Qualifiers
     CDS             complement(1..9)
                     /locus_tag="second"
ORIGIN
        1 ttaagccat
//
"#;

    #[test]
    fn links_similar_genes_from_different_clusters_once() {
        let files = [
            InputFile {
                name: "first.gbk",
                bytes: FORWARD_CDS,
            },
            InputFile {
                name: "second.gbk",
                bytes: REVERSE_CDS,
            },
        ];

        let analysis = analyse(&files, AnalysisOptions::default()).unwrap();

        assert_eq!(analysis.clusters.len(), 2);
        let links: Vec<_> = analysis.links.links(0).collect();
        assert_eq!(links.len(), 1);
        assert_eq!(links[0].identity, 1.0);
        assert_eq!(links[0].query.cluster, 0);
        assert_eq!(links[0].target.cluster, 1);
    }

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn native_job_counts_preserve_serial_result_order() {
        let files = [
            InputFile {
                name: "first.gbk",
                bytes: FORWARD_CDS,
            },
            InputFile {
                name: "second.gbk",
                bytes: REVERSE_CDS,
            },
            InputFile {
                name: "third.gbk",
                bytes: FORWARD_CDS,
            },
        ];
        let options = AnalysisOptions::default();
        let serial = analyse(&files, options).unwrap();

        let one_job = analyse_with_jobs(&files, options, &ParseOptions::default(), 1).unwrap();
        let two_jobs = analyse_with_jobs(&files, options, &ParseOptions::default(), 2).unwrap();

        assert_eq!(one_job, serial);
        assert_eq!(two_jobs, serial);
    }

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn prefiltered_workflow_preserves_references_order_and_incremental_links() {
        let template = parse_input_files(&[InputFile {
            name: "first.gbk",
            bytes: FORWARD_CDS,
        }])
        .unwrap()
        .remove(0);
        let mut clusters = vec![template; 3];
        for cluster in &mut clusters {
            cluster.loci.push(cluster.loci[0].clone());
            cluster.loci[0].genes[0].translation = "MSTAVKLMDEFGH".into();
            cluster.loci[1].genes[0].translation = "MSTAVRLMDEFGH".into();
            let mut short = cluster.loci[1].genes[0].clone();
            short.translation = "MS".into();
            cluster.loci[1].genes.push(short);
        }
        for (first_new, expected) in [(0, 27), (2, 18), (3, 0)] {
            let prepared =
                super::Alignment::new(&clusters, first_new, AnalysisOptions::default(), |_, _| {})
                    .unwrap();
            assert_eq!(prepared.counts.possible_pairs, expected);
            assert_eq!(prepared.counts.planned_pairs, expected);
            assert_eq!(prepared.counts.batch_count, prepared.batches.len());
        }
        let unfiltered = super::cross_cluster_links_from(&clusters, 0, AnalysisOptions::default())
            .unwrap()
            .0;
        for prefilter in [
            KmerPrefilter::default(),
            KmerPrefilter {
                kmer_size: 5,
                min_shared_kmers: 8,
            },
            KmerPrefilter {
                kmer_size: 8,
                min_shared_kmers: 100,
            },
        ] {
            let options = AnalysisOptions {
                prefilter: Some(prefilter),
                ..AnalysisOptions::default()
            };
            let expected = unfiltered
                .links_in_analysis_order(0)
                .filter(|link| {
                    let protein = |r: crate::GeneRef| {
                        clusters[r.cluster].loci[r.locus].genes[r.gene]
                            .translation
                            .as_bytes()
                    };
                    !kmer_candidate_pairs(
                        &[protein(link.query)],
                        &[protein(link.target)],
                        options.identity_cutoff,
                        prefilter,
                    )
                    .is_empty()
                })
                .collect::<Vec<_>>();
            assert_eq!(
                super::cross_cluster_links_from(&clusters, 0, options)
                    .unwrap()
                    .0
                    .links_in_analysis_order(0)
                    .collect::<Vec<_>>(),
                expected
            );
            for jobs in [1, 2] {
                let mut analysis = super::Analysis {
                    clusters: Vec::new(),
                    links: Default::default(),
                };
                let stats = analysis
                    .append_clusters_with_jobs(clusters.clone(), options, jobs)
                    .unwrap();
                assert_eq!(
                    analysis
                        .links
                        .links_in_analysis_order(0)
                        .collect::<Vec<_>>(),
                    expected
                );
                assert!(stats.aligned_pairs as u64 <= stats.counts.planned_pairs);
                if prefilter.min_shared_kmers == 100 {
                    assert_eq!(stats.aligned_pairs, 0);
                }
                let mut incremental = super::Analysis {
                    clusters: Vec::new(),
                    links: Default::default(),
                };
                incremental
                    .append_clusters_with_jobs(clusters[..2].to_vec(), options, jobs)
                    .unwrap();
                let existing = incremental.links.clone();
                incremental
                    .append_clusters_with_jobs(clusters[2..].to_vec(), options, jobs)
                    .unwrap();
                assert_eq!(
                    incremental
                        .links
                        .links_in_analysis_order(0)
                        .collect::<Vec<_>>(),
                    expected
                );
                assert!(
                    existing
                        .links(0)
                        .all(|link| incremental.links.links(0).any(|new| new == link))
                );
            }
        }
    }

    #[test]
    fn deduplicated_pairs_match_original_planner_in_both_directions() {
        let template = parse_input_files(&[InputFile {
            name: "first.gbk",
            bytes: FORWARD_CDS,
        }])
        .unwrap()
        .remove(0);
        let mut clusters = vec![template; 4];
        for (cluster, sequence) in
            clusters
                .iter_mut()
                .zip(["MNTNAIQPIAWN", "MGARFTQWIAY", "MNTNAIQPIAWN", "MGARFTQWIAY"])
        {
            cluster.loci[0].genes[0].translation = sequence.into();
            let duplicate = cluster.loci[0].genes[0].clone();
            cluster.loci[0].genes.push(duplicate);
        }
        let options = AnalysisOptions {
            identity_cutoff: 0.2,
            prefilter: Some(KmerPrefilter {
                kmer_size: 2,
                min_shared_kmers: 1,
            }),
            ..AnalysisOptions::default()
        };
        for first_new in [0, 2, 4] {
            let mut expected = Vec::new();
            let mut aligner = super::ProteinBatchAligner::default();
            for query in 0..clusters.len() {
                for target in (query + 1).max(first_new)..clusters.len() {
                    for (q, gene_q) in clusters[query].loci[0].genes.iter().enumerate() {
                        for (t, gene_t) in clusters[target].loci[0].genes.iter().enumerate() {
                            if kmer_candidate_pairs(
                                &[gene_q.translation.as_bytes()],
                                &[gene_t.translation.as_bytes()],
                                options.identity_cutoff,
                                options.prefilter.unwrap(),
                            )
                            .is_empty()
                            {
                                continue;
                            }
                            let result = aligner
                                .analyse_pairs(
                                    &[gene_q.translation.as_bytes()],
                                    &[gene_t.translation.as_bytes()],
                                    [crate::ProteinPair {
                                        query_index: 0,
                                        target_index: 0,
                                    }],
                                    options.identity_cutoff,
                                    |_| {},
                                )
                                .unwrap();
                            for m in result.matches {
                                expected.push(crate::Link {
                                    query: crate::GeneRef {
                                        cluster: query,
                                        locus: 0,
                                        gene: q,
                                    },
                                    target: crate::GeneRef {
                                        cluster: target,
                                        locus: 0,
                                        gene: t,
                                    },
                                    identity: m.identity,
                                    similarity: m.similarity,
                                });
                            }
                        }
                    }
                }
            }
            let actual = super::cross_cluster_links_from(&clusters, first_new, options).unwrap();
            assert_eq!(
                actual
                    .0
                    .links_in_analysis_order(first_new)
                    .collect::<Vec<_>>(),
                expected
            );
        }
    }

    #[test]
    fn parsing_reports_each_completed_file() {
        let files = [
            InputFile {
                name: "first.gbk",
                bytes: FORWARD_CDS,
            },
            InputFile {
                name: "second.gbk",
                bytes: REVERSE_CDS,
            },
        ];
        let mut reports = Vec::new();

        let clusters =
            parse_input_files_with_progress(&files, &ParseOptions::default(), |processed| {
                reports.push(processed)
            })
            .unwrap();

        assert_eq!(clusters.len(), 2);
        assert_eq!(reports, vec![1, 2]);
    }

    #[test]
    fn invalid_options_are_rejected_before_work_or_mutation() {
        let files = [
            InputFile {
                name: "first.gbk",
                bytes: FORWARD_CDS,
            },
            InputFile {
                name: "second.gbk",
                bytes: REVERSE_CDS,
            },
        ];
        let original = analyse(&files, AnalysisOptions::default()).unwrap();
        let cutoffs = [f32::NAN, f32::INFINITY, -0.1, 1.1].map(|identity_cutoff| AnalysisOptions {
            identity_cutoff,
            ..AnalysisOptions::default()
        });
        let filters = [
            KmerPrefilter {
                kmer_size: 0,
                min_shared_kmers: 3,
            },
            KmerPrefilter {
                kmer_size: 9,
                min_shared_kmers: 3,
            },
            KmerPrefilter {
                kmer_size: 3,
                min_shared_kmers: 0,
            },
        ]
        .map(|prefilter| AnalysisOptions {
            prefilter: Some(prefilter),
            ..AnalysisOptions::default()
        });
        for options in cutoffs.into_iter().chain(filters) {
            assert!(analyse(&files, options).is_err());
            let mut reported = false;
            assert!(
                super::Alignment::new(&original.clusters, 0, options, |_, _| { reported = true })
                    .is_err()
            );
            assert!(!reported);
            let mut analysis = original.clone();
            assert!(
                analysis
                    .append_clusters(original.clusters.clone(), options)
                    .is_err()
            );
            assert_eq!(analysis, original);
            #[cfg(not(target_arch = "wasm32"))]
            {
                assert!(
                    analysis
                        .append_clusters_with_jobs(original.clusters.clone(), options, 1)
                        .is_err()
                );
                assert!(analysis.reanalyse(options, 1).is_err());
                assert_eq!(analysis, original);
            }
        }
    }

    #[test]
    fn compares_a_bounded_cartesian_product_of_proteins() {
        let query: [&[u8]; 2] = [b"MST", b"AAA"];
        let target: [&[u8]; 2] = [b"GGG", b"MST"];

        let batch = ProteinBatch::Cartesian {
            query: 0..query.len(),
            target: 0..target.len(),
        };
        let matches = super::ProteinBatchAligner::default()
            .analyse_pairs(&query, &target, batch.pairs(&[]), 0.99, |_| {})
            .unwrap()
            .matches;

        assert_eq!(matches.len(), 1);
        assert_eq!(matches[0].query_index, 0);
        assert_eq!(matches[0].target_index, 1);
        assert_eq!(matches[0].identity, 1.0);
    }

    #[test]
    fn length_bound_rejects_pairs_that_cannot_meet_global_identity_cutoff() {
        assert!(can_reach_identity(30, 100, 0.30));
        assert!(!can_reach_identity(29, 100, 0.30));
    }

    #[test]
    fn kmer_prefilter_keeps_only_pairs_with_enough_distinct_shared_words() {
        let query: [&[u8]; 2] = [b"MSTAVK", b"QQQQQQ"];
        let target: [&[u8]; 2] = [b"MSTAVR", b"GGGGGG"];
        let pairs = kmer_candidate_pairs(
            &query,
            &target,
            0.0,
            KmerPrefilter {
                kmer_size: 3,
                min_shared_kmers: 3,
            },
        );

        assert_eq!(pairs.len(), 1);
        assert_eq!(pairs[0].query_index, 0);
        assert_eq!(pairs[0].target_index, 0);
    }

    #[test]
    fn kmer_prefilter_reports_searched_possible_pairs() {
        let query: [&[u8]; 2] = [b"MSTAVK", b"QQQQQQ"];
        let target: [&[u8]; 3] = [b"MSTAVR", b"GGGGGG", b"AAAAAA"];
        let mut reports = Vec::new();

        let _ = kmer_candidate_pairs_with_progress(
            &query,
            &target,
            0.0,
            KmerPrefilter::default(),
            |processed| reports.push(processed),
        );

        assert_eq!(reports, vec![3, 6]);
    }

    #[test]
    fn selected_pair_alignment_does_not_expand_to_a_cartesian_product() {
        let proteins: [&[u8]; 3] = [b"MST", b"AAA", b"GGG"];
        let matches = super::ProteinBatchAligner::default()
            .analyse_pairs(
                &proteins,
                &proteins,
                [ProteinPair {
                    query_index: 0,
                    target_index: 2,
                }],
                0.99,
                |_| {},
            )
            .unwrap()
            .matches;
        assert!(matches.is_empty());
    }

    #[test]
    fn tile_progress_reports_the_final_processed_pair_count() {
        let proteins: [&[u8]; 2] = [b"MST", b"AAA"];
        let mut reports = Vec::new();
        let batch = ProteinBatch::Cartesian {
            query: 0..proteins.len(),
            target: 0..proteins.len(),
        };
        let _ = super::ProteinBatchAligner::default()
            .analyse_pairs(&proteins, &proteins, batch.pairs(&[]), 0.99, |processed| {
                reports.push(processed)
            })
            .unwrap();
        assert_eq!(reports, vec![4]);
    }
}
