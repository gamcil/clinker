//! Browser-facing adapter for `clinker-core`.
//!
//! This crate owns JavaScript value conversion only. Parsing and analysis stay
//! in the platform-independent core crate so the CLI and browser agree.

use std::collections::BTreeMap;

use clinker_core::{
    Alignment, AlignmentCounts, AlignmentSettings, Analysis, AnalysisOptions, AnalysisSession,
    Cluster, ClusteringDendrogram, FigureStage, Gene, GeneGroupDefinition, GeneRef, InputFile,
    KmerPrefilter, Locus, ParseOptions, PlotData, ProteinBatch, ProteinBatchAligner,
    ProteinBatchResult, ProteinPair, RowOrder, SequenceFeature, SequenceMatches,
    SequenceMemberships, SequenceRange, SimilarityMatrix, parse_input_files_with_options,
};
use js_sys::Function;
use serde::{Deserialize, Serialize};
use wasm_bindgen::prelude::*;

#[derive(Debug, Deserialize)]
struct BrowserFile {
    name: String,
    bytes: Vec<u8>,
}

/// The compact alignment input for one parsed CDS gene.
#[derive(Debug, Clone, Deserialize, Serialize)]
struct BrowserProtein {
    cluster: usize,
    locus: usize,
    gene: usize,
    translation: String,
}

/// Metadata and alignment inputs produced by the one-time parsing stage.
#[derive(Debug, Serialize)]
#[serde(rename_all = "camelCase")]
struct ParsedBrowserFiles {
    layout: BrowserLayout,
    proteins: Vec<BrowserProtein>,
    alignment_batches: Vec<ProteinBatch>,
    alignment_counts: AlignmentCounts,
    #[serde(skip_serializing_if = "Option::is_none")]
    unique_proteins: Option<Vec<BrowserProtein>>,
    #[serde(skip)]
    members: Option<BrowserMemberships>,
    #[serde(skip)]
    compact_candidates: Option<Vec<ProteinPair>>,
}

#[derive(Debug, Deserialize)]
struct BrowserMemberships {
    offsets: Vec<u32>,
    genes: Vec<u32>,
}

impl BrowserMemberships {
    fn group(&self, index: usize) -> Option<&[u32]> {
        let start = *self.offsets.get(index)? as usize;
        let end = *self.offsets.get(index.checked_add(1)?)? as usize;
        self.genes.get(start..end)
    }
}

/// Analysis and parsing settings supplied by the browser host.
#[derive(Debug, Deserialize)]
#[serde(rename_all = "camelCase")]
struct BrowserAnalysisSettings {
    enabled: bool,
    #[serde(default)]
    no_align: bool,
    #[serde(default)]
    cluster_similar: bool,
    #[serde(default = "default_cluster_identity")]
    cluster_identity: u8,
    kmer_size: usize,
    min_shared_kmers: usize,
    identity_cutoff: f32,
    #[serde(default)]
    genbank: BrowserGenBankOptions,
}

fn default_cluster_identity() -> u8 {
    95
}

impl BrowserAnalysisSettings {
    fn alignment(&self) -> AlignmentSettings {
        if self.no_align {
            AlignmentSettings::Skipped
        } else {
            AlignmentSettings::Aligned {
                cluster_similar: self.cluster_similar,
                cluster_identity: self.cluster_identity,
                prefilter: self.enabled.then_some(KmerPrefilter {
                    kmer_size: self.kmer_size,
                    min_shared_kmers: self.min_shared_kmers,
                }),
            }
        }
    }

    fn validate(&self) -> Result<(), JsValue> {
        self.alignment()
            .validate(self.identity_cutoff)
            .map_err(|error| JsValue::from_str(&error.to_string()))
    }
}

#[derive(Debug, Deserialize)]
#[serde(default, rename_all = "camelCase")]
struct BrowserGenBankOptions {
    ranges: Vec<BrowserSequenceRange>,
    as_separate_clusters: bool,
    set_origin: bool,
}

#[derive(Debug, Deserialize)]
struct BrowserSequenceRange {
    record: String,
    start: u64,
    end: u64,
}

impl Default for BrowserGenBankOptions {
    fn default() -> Self {
        let defaults = ParseOptions::default();
        Self {
            ranges: Vec::new(),
            as_separate_clusters: defaults.as_separate_clusters,
            set_origin: defaults.set_origin,
        }
    }
}

impl From<&BrowserGenBankOptions> for ParseOptions {
    fn from(options: &BrowserGenBankOptions) -> Self {
        Self {
            ranges: options
                .ranges
                .iter()
                .map(|range| {
                    (
                        range.record.clone(),
                        SequenceRange {
                            start: range.start,
                            end: range.end,
                        },
                    )
                })
                .collect::<BTreeMap<_, _>>(),
            as_separate_clusters: options.as_separate_clusters,
            set_origin: options.set_origin,
        }
    }
}

/// Incremental parser used by the browser worker so JavaScript regains control
/// between files and can deliver and paint progress updates.
#[wasm_bindgen]
pub struct BrowserFileParser {
    clusters: Vec<Cluster>,
    file_positions: BTreeMap<String, usize>,
    pending_files: Vec<BrowserFile>,
    prefilter: BrowserAnalysisSettings,
    parse_options: ParseOptions,
}

impl BrowserFileParser {
    fn drain_clusters(&mut self) -> Result<Vec<Cluster>, JsValue> {
        if !self.pending_files.is_empty() {
            let pending = std::mem::take(&mut self.pending_files);
            let mut clusters =
                parse_input_files_with_options(&input_files(&pending), &self.parse_options)
                    .map_err(|error| JsValue::from_str(&error.to_string()))?;
            self.clusters.append(&mut clusters);
            self.clusters.sort_by_key(|cluster| {
                cluster
                    .source_file
                    .as_ref()
                    .and_then(|name| self.file_positions.get(name))
                    .copied()
            });
        }
        Ok(std::mem::take(&mut self.clusters))
    }
}

#[wasm_bindgen]
impl BrowserFileParser {
    #[wasm_bindgen(constructor)]
    pub fn new(prefilter: JsValue) -> Result<BrowserFileParser, JsValue> {
        let prefilter = serde_wasm_bindgen::from_value::<BrowserAnalysisSettings>(prefilter)
            .map_err(|error| JsValue::from_str(&format!("invalid prefilter settings: {error}")))?;
        prefilter.validate()?;
        let parse_options = ParseOptions::from(&prefilter.genbank);
        Ok(Self {
            clusters: Vec::new(),
            file_positions: BTreeMap::new(),
            pending_files: Vec::new(),
            prefilter,
            parse_options,
        })
    }

    pub fn parse_file(&mut self, file: JsValue) -> Result<(), JsValue> {
        let file = serde_wasm_bindgen::from_value::<BrowserFile>(file)
            .map_err(|error| JsValue::from_str(&format!("invalid browser input: {error}")))?;
        let position = self.file_positions.len();
        self.file_positions
            .entry(file.name.clone())
            .or_insert(position);
        if !is_genbank_name(&file.name) {
            self.pending_files.push(file);
            return Ok(());
        }
        let input = InputFile {
            name: &file.name,
            bytes: &file.bytes,
        };
        let mut clusters = parse_input_files_with_options(&[input], &self.parse_options)
            .map_err(|error| JsValue::from_str(&error.to_string()))?;
        self.clusters.append(&mut clusters);
        Ok(())
    }

    pub fn take_clusters(&mut self) -> Result<Vec<u8>, JsValue> {
        serde_json::to_vec(&self.drain_clusters()?).map_err(|error| {
            JsValue::from_str(&format!("could not encode parsed clusters: {error}"))
        })
    }

    pub fn append_clusters(&mut self, bytes: &[u8]) -> Result<(), JsValue> {
        let mut clusters = serde_json::from_slice::<Vec<Cluster>>(bytes).map_err(|error| {
            JsValue::from_str(&format!("could not decode parsed clusters: {error}"))
        })?;
        self.clusters.append(&mut clusters);
        Ok(())
    }

    pub fn finish(&mut self, progress: &Function) -> Result<JsValue, JsValue> {
        let clusters = self.drain_clusters()?;
        let mut last_report = 0;
        let mut last_cluster_report = 0;
        let mut parsed = prepare_browser_files_with_filter_progress(
            clusters,
            &self.prefilter,
            |completed, total| {
                report_progress_event_if_due(progress, "filter", completed, total, &mut last_report)
            },
            |completed, total, representatives, alignments| {
                let interval = (total / 100).max(1);
                if completed == 0
                    || completed == total
                    || completed.saturating_sub(last_cluster_report) >= interval
                {
                    let update = BrowserClusteringProgress {
                        stage: "clustering",
                        completed,
                        total,
                        representatives,
                        alignments,
                    };
                    if let Ok(value) = serde_wasm_bindgen::to_value(&update) {
                        let _ = progress.call1(&JsValue::NULL, &value);
                    }
                    last_cluster_report = completed;
                }
            },
        )?;
        let value = serde_wasm_bindgen::to_value(&parsed).map_err(|error| {
            JsValue::from_str(&format!("could not encode parsed files: {error}"))
        })?;
        if let Some(members) = parsed.members.take() {
            let columns = js_sys::Object::new();
            js_sys::Reflect::set(
                &columns,
                &"offsets".into(),
                &js_sys::Uint32Array::from(members.offsets.as_slice()),
            )?;
            js_sys::Reflect::set(
                &columns,
                &"genes".into(),
                &js_sys::Uint32Array::from(members.genes.as_slice()),
            )?;
            js_sys::Reflect::set(&value, &"members".into(), &columns)?;
        }
        if let Some(pairs) = parsed.compact_candidates.take() {
            let query: Vec<u32> = pairs.iter().map(|pair| pair.query_index as u32).collect();
            let target: Vec<u32> = pairs.iter().map(|pair| pair.target_index as u32).collect();
            let columns = js_sys::Object::new();
            js_sys::Reflect::set(
                &columns,
                &"query".into(),
                &js_sys::Uint32Array::from(query.as_slice()),
            )?;
            js_sys::Reflect::set(
                &columns,
                &"target".into(),
                &js_sys::Uint32Array::from(target.as_slice()),
            )?;
            js_sys::Reflect::set(&value, &"candidatePairs".into(), &columns)?;
        }
        Ok(value)
    }
}

fn is_genbank_name(name: &str) -> bool {
    matches!(
        name.rsplit_once('.')
            .map(|(_, extension)| extension.to_ascii_lowercase())
            .as_deref(),
        Some("gb" | "gbk" | "genbank" | "gbf" | "gbff")
    )
}

/// Coordinate and annotation metadata retained between parsing and the final
/// layout pass. Protein sequences stay only in `BrowserProtein` tile inputs.
#[derive(Debug, Deserialize, Serialize)]
struct BrowserLayout {
    clusters: Vec<BrowserLayoutCluster>,
}

#[derive(Debug, Deserialize, Serialize)]
struct BrowserLayoutCluster {
    name: String,
    source_file: Option<String>,
    organism: Option<String>,
    loci: Vec<BrowserLayoutLocus>,
}

#[derive(Debug, Deserialize, Serialize)]
struct BrowserLayoutLocus {
    name: String,
    start: u64,
    end: u64,
    genes: Vec<BrowserLayoutGene>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    features: Vec<SequenceFeature>,
}

#[derive(Debug, Deserialize, Serialize)]
struct BrowserLayoutGene {
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    domains: Vec<clinker_core::GeneDomain>,
    label: String,
    names: Vec<(String, String)>,
    start: u64,
    end: u64,
    strand: i8,
}

#[derive(Debug, Serialize)]
#[serde(rename_all = "camelCase")]
struct BrowserTileResult {
    links: BrowserLinks,
    alignment_count: usize,
    pair_count: usize,
}

#[derive(Debug, Default, Deserialize, Serialize)]
struct BrowserLinks {
    query: Vec<u32>,
    target: Vec<u32>,
    identity: Vec<f32>,
    similarity: Vec<f32>,
}

#[derive(Debug, Serialize)]
#[serde(rename_all = "camelCase")]
struct BrowserProgress<'a> {
    stage: &'a str,
    completed: usize,
    total: usize,
}

#[derive(Debug, Serialize)]
#[serde(rename_all = "camelCase")]
struct BrowserClusteringProgress {
    stage: &'static str,
    completed: usize,
    total: usize,
    representatives: usize,
    alignments: usize,
}

#[derive(Debug, Serialize)]
#[serde(rename_all = "camelCase")]
struct BrowserPostProcess {
    plot_data: PlotData,
    cluster_names: Vec<String>,
    cluster_order: Vec<usize>,
    clustering_dendrogram: Option<ClusteringDendrogram>,
    #[serde(skip)]
    similarity_matrix: SimilarityMatrix,
    #[serde(skip)]
    analysis_session: AnalysisSession,
    retained_link_count: f64,
}

#[derive(Serialize)]
#[serde(rename_all = "camelCase")]
struct BrowserSavedAnalysis {
    #[serde(skip)]
    similarity_matrix: SimilarityMatrix,
}

impl From<&BrowserProtein> for GeneRef {
    fn from(protein: &BrowserProtein) -> Self {
        Self {
            cluster: protein.cluster,
            locus: protein.locus,
            gene: protein.gene,
        }
    }
}

/// Alignment buffers retained between batches in one browser worker.
#[wasm_bindgen]
#[derive(Default)]
pub struct AlignmentWorker {
    aligner: ProteinBatchAligner,
}

#[wasm_bindgen]
impl AlignmentWorker {
    #[wasm_bindgen(constructor)]
    pub fn new() -> Self {
        Self::default()
    }

    pub fn analyse_batch(
        &mut self,
        proteins: JsValue,
        batch: JsValue,
        pairs: JsValue,
        identity_cutoff: f32,
        progress: &Function,
    ) -> Result<JsValue, JsValue> {
        let proteins = serde_wasm_bindgen::from_value::<Vec<BrowserProtein>>(proteins)
            .map_err(|error| JsValue::from_str(&format!("invalid batch proteins: {error}")))?;
        let batch = serde_wasm_bindgen::from_value::<ProteinBatch>(batch)
            .map_err(|error| JsValue::from_str(&format!("invalid batch: {error}")))?;
        let pairs = serde_wasm_bindgen::from_value::<Vec<ProteinPair>>(pairs)
            .map_err(|error| JsValue::from_str(&format!("invalid batch pairs: {error}")))?;
        if !batch.is_valid(proteins.len(), pairs.len()) {
            return Err(JsValue::from_str(
                "alignment batch indices are out of bounds",
            ));
        }
        let sequences = proteins
            .iter()
            .map(|p| p.translation.as_bytes())
            .collect::<Vec<_>>();
        let result = self
            .aligner
            .analyse_pairs(
                &sequences,
                &sequences,
                batch.pairs(&pairs),
                identity_cutoff,
                |processed| report_progress(progress, processed),
            )
            .map_err(|error| JsValue::from_str(&error.to_string()))?;
        encode_batch(result, batch.pair_count())
    }
}

fn encode_batch(result: ProteinBatchResult, pair_count: usize) -> Result<JsValue, JsValue> {
    let mut links = BrowserLinks::default();
    for matched in result.matches {
        links.query.push(
            u32::try_from(matched.query_index)
                .map_err(|_| JsValue::from_str("too many batch proteins"))?,
        );
        links.target.push(
            u32::try_from(matched.target_index)
                .map_err(|_| JsValue::from_str("too many batch proteins"))?,
        );
        links.identity.push(matched.identity);
        links.similarity.push(matched.similarity);
    }
    serde_wasm_bindgen::to_value(&BrowserTileResult {
        links,
        alignment_count: result.aligned_pairs,
        pair_count,
    })
    .map_err(|error| JsValue::from_str(&format!("could not encode batch links: {error}")))
}

fn report_progress(progress: &Function, processed: usize) {
    // `postMessage` only enqueues a parent-worker event; it does not yield or
    // interrupt the synchronous Wasm alignment loop.
    let _ = progress.call1(&JsValue::NULL, &JsValue::from_f64(processed as f64));
}

fn report_progress_event(progress: &Function, stage: &str, completed: usize, total: usize) {
    if let Ok(value) = serde_wasm_bindgen::to_value(&BrowserProgress {
        stage,
        completed,
        total,
    }) {
        let _ = progress.call1(&JsValue::NULL, &value);
    }
}

fn report_progress_event_if_due(
    progress: &Function,
    stage: &str,
    completed: usize,
    total: usize,
    last_report: &mut usize,
) {
    let interval = (total / 100).max(1);
    if completed == 0 || completed == total || completed.saturating_sub(*last_report) >= interval {
        report_progress_event(progress, stage, completed, total);
        *last_report = completed;
    }
}

/// Build groups and the default synteny ordering after browser tile work.
#[allow(clippy::too_many_arguments)]
#[wasm_bindgen]
pub fn post_process(
    layout: JsValue,
    proteins: JsValue,
    links: JsValue,
    members: JsValue,
    group_definitions: JsValue,
    settings: JsValue,
    use_file_order: bool,
    progress: &Function,
) -> Result<JsValue, JsValue> {
    let settings = serde_wasm_bindgen::from_value::<BrowserAnalysisSettings>(settings)
        .map_err(|error| JsValue::from_str(&format!("invalid analysis settings: {error}")))?;
    settings.validate()?;
    let layout = serde_wasm_bindgen::from_value::<BrowserLayout>(layout)
        .map_err(|error| JsValue::from_str(&format!("invalid layout data: {error}")))?;
    let proteins = serde_wasm_bindgen::from_value::<Vec<BrowserProtein>>(proteins)
        .map_err(|error| JsValue::from_str(&format!("invalid browser proteins: {error}")))?;
    let columns = serde_wasm_bindgen::from_value::<BrowserLinks>(links)
        .map_err(|error| JsValue::from_str(&format!("invalid browser links: {error}")))?;
    let count = columns.query.len();
    if columns.target.len() != count
        || columns.identity.len() != count
        || columns.similarity.len() != count
    {
        return Err(JsValue::from_str(
            "browser link columns have different lengths",
        ));
    }
    let groups = if members.is_null() || members.is_undefined() {
        None
    } else {
        Some(
            serde_wasm_bindgen::from_value::<BrowserMemberships>(members).map_err(|error| {
                JsValue::from_str(&format!("invalid sequence memberships: {error}"))
            })?,
        )
    };
    let sequence_members = if let Some(groups) = groups {
        if groups.offsets.first() != Some(&0)
            || groups.offsets.last().copied().map(|n| n as usize) != Some(groups.genes.len())
            || groups.offsets.windows(2).any(|pair| pair[0] > pair[1])
        {
            return Err(JsValue::from_str("invalid sequence membership offsets"));
        }
        let mut members = Vec::with_capacity(groups.genes.len());
        for index in 0..groups.offsets.len() - 1 {
            let mut group = groups
                .group(index)
                .unwrap()
                .iter()
                .map(|&member| {
                    proteins
                        .get(member as usize)
                        .map(GeneRef::from)
                        .ok_or_else(|| JsValue::from_str("invalid sequence member protein index"))
                })
                .collect::<Result<Vec<_>, _>>()?;
            group.sort_unstable();
            members.extend(group);
        }
        SequenceMemberships::from_columns(
            groups
                .offsets
                .into_iter()
                .map(|offset| offset as usize)
                .collect(),
            members,
        )
        .map_err(JsValue::from_str)?
    } else {
        SequenceMemberships::from_groups(proteins.iter().map(|p| vec![GeneRef::from(p)]).collect())
    };
    let matches = SequenceMatches {
        members: sequence_members,
        query: columns.query,
        target: columns.target,
        identity: columns.identity,
        similarity: columns.similarity,
    };
    matches.validate().map_err(JsValue::from_str)?;
    let group_definitions =
        serde_wasm_bindgen::from_value::<Vec<GeneGroupDefinition>>(group_definitions)
            .map_err(|error| JsValue::from_str(&format!("invalid gene groups: {error}")))?;
    let analysis = Analysis {
        clusters: clusters_from_layout(layout, proteins)?,
        links: matches,
    };
    post_process_analysis(
        analysis,
        group_definitions,
        settings,
        use_file_order,
        progress,
    )
}

/// Validate saved analysis and recover export scores without rebuilding its figure.
#[wasm_bindgen]
pub fn open_session(session: JsValue) -> Result<JsValue, JsValue> {
    let session = serde_wasm_bindgen::from_value::<AnalysisSession>(session)
        .map_err(|error| JsValue::from_str(&format!("invalid analysis session: {error}")))?;
    session
        .validate()
        .map_err(|error| JsValue::from_str(&error.to_string()))?;
    let result = BrowserSavedAnalysis {
        similarity_matrix: session
            .analysis
            .cluster_similarity_matrix()
            .map_err(|error| JsValue::from_str(&error.to_string()))?,
    };
    encode_with_similarity(&result, &result.similarity_matrix)
}

#[wasm_bindgen]
pub fn validate_session(session: JsValue) -> Result<(), JsValue> {
    let session = serde_wasm_bindgen::from_value::<AnalysisSession>(session)
        .map_err(|error| JsValue::from_str(&format!("invalid analysis session: {error}")))?;
    session
        .validate()
        .map_err(|error| JsValue::from_str(&error.to_string()))
}

fn post_process_analysis(
    analysis: Analysis,
    group_definitions: Vec<GeneGroupDefinition>,
    settings: BrowserAnalysisSettings,
    use_file_order: bool,
    progress: &Function,
) -> Result<JsValue, JsValue> {
    let analysis_session = AnalysisSession::new(
        analysis,
        settings.identity_cutoff,
        settings.alignment(),
        group_definitions,
    )
    .map_err(|error| JsValue::from_str(&error.to_string()))?;
    let analysis = &analysis_session.analysis;
    let group_definitions = &analysis_session.group_definitions;
    let row_order = if use_file_order {
        RowOrder::Input
    } else {
        RowOrder::Similarity
    };
    let mut last_stage = None;
    let mut last_report = 0;
    let mut report = |update: clinker_core::FigureProgress| {
        if last_stage != Some(update.stage) {
            last_report = 0;
            last_stage = Some(update.stage);
        }
        let stage = match update.stage {
            FigureStage::Similarity => "similarity",
            FigureStage::Ordering => "ordering",
            FigureStage::Groups => "groups",
            FigureStage::Layout => "layout",
        };
        report_progress_event_if_due(
            progress,
            stage,
            update.completed,
            update.total,
            &mut last_report,
        );
    };
    let figure = analysis
        .prepare_figure(row_order, group_definitions, &mut report)
        .map_err(|error| JsValue::from_str(&error.to_string()))?;
    let cluster_names = analysis
        .clusters
        .iter()
        .map(|cluster| cluster.name.clone())
        .collect();
    let result = BrowserPostProcess {
        plot_data: figure.plot_data,
        cluster_names,
        cluster_order: figure.ordering.order,
        clustering_dendrogram: figure.clustering_dendrogram,
        similarity_matrix: figure.similarity_matrix,
        retained_link_count: analysis_session
            .analysis
            .links
            .link_count(0)
            .ok_or_else(|| JsValue::from_str("too many retained links"))?
            as f64,
        analysis_session,
    };
    let encoded = encode_with_similarity(&result, &result.similarity_matrix)?;
    let session = encode_session(&result.analysis_session)?;
    js_sys::Reflect::set(&encoded, &"analysisSession".into(), &session)?;
    Ok(encoded)
}

fn encode_session(session: &AnalysisSession) -> Result<JsValue, JsValue> {
    #[derive(Serialize)]
    #[serde(rename_all = "camelCase")]
    struct Session<'a> {
        format: &'a str,
        version: u32,
        identity_cutoff: f32,
        alignment: Option<AlignmentSettings>,
        analysis: SessionAnalysis<'a>,
        group_definitions: &'a [GeneGroupDefinition],
    }
    #[derive(Serialize)]
    struct SessionAnalysis<'a> {
        clusters: &'a [Cluster],
    }
    let metadata = Session {
        format: session.format(),
        version: session.version(),
        identity_cutoff: session.identity_cutoff(),
        alignment: session.alignment(),
        analysis: SessionAnalysis {
            clusters: &session.analysis.clusters,
        },
        group_definitions: &session.group_definitions,
    };
    let value = serde_wasm_bindgen::to_value(&metadata)
        .map_err(|error| JsValue::from_str(&format!("could not encode session: {error}")))?;
    let analysis = js_sys::Reflect::get(&value, &"analysis".into())?;
    let matches = &session.analysis.links;
    let columns = clinker_core::MatchColumns::new(matches, &session.analysis.clusters)
        .map_err(JsValue::from_str)?;
    let links = js_sys::Object::new();
    for (name, column) in columns.integer_columns() {
        js_sys::Reflect::set(&links, &name.into(), &js_sys::Uint32Array::from(column))?;
    }
    for (name, column) in columns.score_columns() {
        js_sys::Reflect::set(&links, &name.into(), &js_sys::Float32Array::from(column))?;
    }
    js_sys::Reflect::set(&analysis, &"links".into(), &links)?;
    Ok(value)
}

fn encode_with_similarity<T: Serialize>(
    result: &T,
    matrix: &SimilarityMatrix,
) -> Result<JsValue, JsValue> {
    let result = serde_wasm_bindgen::to_value(result)
        .map_err(|error| JsValue::from_str(&format!("could not encode analysis: {error}")))?;
    let packed = js_sys::Object::new();
    js_sys::Reflect::set(&packed, &"count".into(), &(matrix.count as f64).into())?;
    js_sys::Reflect::set(
        &packed,
        &"queryCoverage".into(),
        &js_sys::Float32Array::from(matrix.query_coverage.as_slice()),
    )?;
    js_sys::Reflect::set(
        &packed,
        &"targetCoverage".into(),
        &js_sys::Float32Array::from(matrix.target_coverage.as_slice()),
    )?;
    js_sys::Reflect::set(&result, &"similarityMatrix".into(), &packed)?;
    Ok(result)
}

fn clusters_from_layout(
    layout: BrowserLayout,
    proteins: Vec<BrowserProtein>,
) -> Result<Vec<Cluster>, JsValue> {
    let mut clusters = layout
        .clusters
        .into_iter()
        .map(|cluster| Cluster {
            name: cluster.name,
            source_file: cluster.source_file,
            organism: cluster.organism,
            loci: cluster
                .loci
                .into_iter()
                .map(|locus| Locus {
                    name: locus.name,
                    start: locus.start,
                    end: locus.end,
                    features: locus.features,

                    genes: locus
                        .genes
                        .into_iter()
                        .map(|gene| Gene {
                            label: gene.label,
                            domains: gene.domains,
                            names: gene.names,
                            start: gene.start,
                            end: gene.end,
                            strand: gene.strand,
                            translation: String::new(),
                        })
                        .collect(),
                })
                .collect(),
        })
        .collect::<Vec<_>>();
    let expected = clusters
        .iter()
        .flat_map(|cluster| &cluster.loci)
        .map(|locus| locus.genes.len())
        .sum::<usize>();
    let mut assigned = std::collections::BTreeSet::new();
    for protein in proteins {
        let reference = GeneRef::from(&protein);
        if !assigned.insert(reference) {
            return Err(JsValue::from_str(&format!(
                "duplicate browser protein reference {reference:?}"
            )));
        }
        let gene = clusters
            .get_mut(reference.cluster)
            .and_then(|cluster| cluster.loci.get_mut(reference.locus))
            .and_then(|locus| locus.genes.get_mut(reference.gene))
            .ok_or_else(|| {
                JsValue::from_str(&format!("invalid browser protein reference {reference:?}"))
            })?;
        gene.translation = protein.translation;
    }
    if assigned.len() != expected {
        return Err(JsValue::from_str(
            "browser analysis is missing one or more protein sequences",
        ));
    }
    Ok(clusters)
}

fn input_files(files: &[BrowserFile]) -> Vec<InputFile<'_>> {
    files
        .iter()
        .map(|file| InputFile {
            name: &file.name,
            bytes: &file.bytes,
        })
        .collect()
}

fn prepare_browser_files_with_filter_progress<F, C>(
    clusters: Vec<Cluster>,
    prefilter: &BrowserAnalysisSettings,
    mut progress: F,
    clustering_progress: C,
) -> Result<ParsedBrowserFiles, JsValue>
where
    F: FnMut(usize, usize),
    C: FnMut(usize, usize, usize, usize),
{
    let layout = layout_from_clusters(&clusters);
    let plan = Alignment::new_with_clustering_progress(
        &clusters,
        0,
        AnalysisOptions {
            identity_cutoff: prefilter.identity_cutoff,
            cluster_similar: prefilter.cluster_similar && !prefilter.no_align,
            cluster_identity: prefilter.cluster_identity,
            prefilter: (prefilter.enabled && !prefilter.no_align).then_some(KmerPrefilter {
                kmer_size: prefilter.kmer_size,
                min_shared_kmers: prefilter.min_shared_kmers,
            }),
        },
        &mut progress,
        clustering_progress,
    )
    .map_err(|error| JsValue::from_str(&error.to_string()))?;
    let mut proteins = Vec::new();
    let mut positions = std::collections::HashMap::new();
    for (c, cluster) in clusters.iter().enumerate() {
        for (l, locus) in cluster.loci.iter().enumerate() {
            for (g, gene) in locus.genes.iter().enumerate() {
                positions.insert(
                    GeneRef {
                        cluster: c,
                        locus: l,
                        gene: g,
                    },
                    proteins.len() as u32,
                );
                proteins.push(BrowserProtein {
                    cluster: c,
                    locus: l,
                    gene: g,
                    translation: gene.translation.clone(),
                });
            }
        }
    }
    let membership_offsets = plan
        .members
        .offsets()
        .iter()
        .map(|&offset| {
            u32::try_from(offset).map_err(|_| JsValue::from_str("too many sequence members"))
        })
        .collect::<Result<Vec<_>, _>>()?;
    let membership_genes = plan
        .members
        .genes()
        .iter()
        .map(|reference| positions[reference])
        .collect();
    let members = BrowserMemberships {
        offsets: membership_offsets,
        genes: membership_genes,
    };
    let unique_proteins = plan
        .members
        .iter()
        .enumerate()
        .map(|(index, group)| {
            let reference = group[0];
            BrowserProtein {
                cluster: reference.cluster,
                locus: reference.locus,
                gene: reference.gene,
                translation: String::from_utf8(plan.proteins[index].clone())
                    .expect("normalized protein is ASCII"),
            }
        })
        .collect();
    Ok(ParsedBrowserFiles {
        layout,
        proteins,
        alignment_batches: plan.batches,
        alignment_counts: plan.counts,
        unique_proteins: Some(unique_proteins),
        members: Some(members),
        compact_candidates: (prefilter.enabled && !prefilter.no_align).then_some(plan.candidates),
    })
}

fn layout_from_clusters(clusters: &[Cluster]) -> BrowserLayout {
    BrowserLayout {
        clusters: clusters
            .iter()
            .map(|cluster| BrowserLayoutCluster {
                name: cluster.name.clone(),
                source_file: cluster.source_file.clone(),
                organism: cluster.organism.clone(),
                loci: cluster
                    .loci
                    .iter()
                    .map(|locus| BrowserLayoutLocus {
                        name: locus.name.clone(),
                        start: locus.start,
                        end: locus.end,
                        features: locus.features.clone(),

                        genes: locus
                            .genes
                            .iter()
                            .map(|gene| BrowserLayoutGene {
                                label: gene.label.clone(),
                                domains: gene.domains.clone(),
                                names: gene.names.clone(),
                                start: gene.start,
                                end: gene.end,
                                strand: gene.strand,
                            })
                            .collect(),
                    })
                    .collect(),
            })
            .collect(),
    }
}
