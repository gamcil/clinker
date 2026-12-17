//! Shared analysis code for clinker.
//! Accepts annotation bytes rather than filesystem paths, so
//! native CLI and the browser/WASM frontend can use it.

mod align;
mod alignment;
mod analyse;
#[cfg(not(target_arch = "wasm32"))]
mod archive;
mod figure;
mod groups;
mod hierarchy;
mod input;
mod layout;
mod model;
mod parse_genbank;
mod parse_gff;
mod plot_data;
mod prefilter;
mod project;
mod protein;
mod protein_clusters;
mod session;
mod synteny;
mod validation;

pub use align::ProteinMatch;
pub use alignment::{
    Alignment, AlignmentCounts, AlignmentStats, AnalysisOptions, AnalysisOptionsError,
    ProteinBatch, ProteinBatchAligner, ProteinBatchResult, ProteinPair, ProteinTileMatch,
    SequenceMatches, SequenceMemberships, eligible_gene_pairs,
};
#[cfg(not(target_arch = "wasm32"))]
pub use analyse::analyse_with_jobs;
pub use analyse::{AnalysisError, analyse, analyse_with_parse_options};
pub use figure::{ClusteringDendrogram, FigureProgress, FigureStage, PreparedFigure, RowOrder};
pub use groups::{GeneGroup, build_gene_groups, build_gene_groups_with_progress, group_links};
pub use hierarchy::ClusterOrdering;
pub use input::{
    parse_input_files, parse_input_files_with_options, parse_input_files_with_progress,
};
pub use model::{
    Analysis, Cluster, Gene, GeneDomain, GeneRef, InputFile, Link, Locus, MATCH_COLUMN_NAMES,
    MAX_SEQUENCE_COORDINATE, MatchColumns, SequenceFeature,
};
pub use parse_genbank::{
    ParseError, ParseOptions, SequenceRange, parse_genbank, parse_genbank_with_options,
};
pub use parse_gff::{GffError, parse_gff3};
pub use plot_data::{
    GeneGroupDefinition, PlotCluster, PlotData, PlotFeature, PlotGene, PlotGroup, PlotLocus,
};
pub use project::{ClinkerProject, PROJECT_FORMAT, PROJECT_VERSION, ProjectError};
pub use session::{
    ANALYSIS_SESSION_FORMAT, ANALYSIS_SESSION_VERSION, AlignmentSettings, AnalysisSession,
    SessionError,
};
pub use synteny::{ClusterPairSimilarity, SimilarityMatrix};
pub use validation::ValidationError;

pub(crate) use alignment::can_reach_identity;
pub use prefilter::KmerPrefilter;
pub(crate) use prefilter::cluster_kmer_candidate_pairs_with_progress;
#[cfg(test)]
use prefilter::{kmer_candidate_pairs, kmer_candidate_pairs_with_progress};
