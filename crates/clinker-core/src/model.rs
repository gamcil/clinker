use crate::{SequenceMatches, SequenceMemberships};
use serde::{Deserialize, Deserializer, Serialize, Serializer};

/// Largest sequence coordinate represented exactly by the JavaScript renderer.
pub const MAX_SEQUENCE_COORDINATE: u64 = (1 << 53) - 1;

#[derive(Debug, Clone, Copy)]
pub struct InputFile<'a> {
    pub name: &'a str,
    pub bytes: &'a [u8],
}

#[derive(Debug, Clone, PartialEq)]
pub struct Analysis {
    pub clusters: Vec<Cluster>,
    pub links: SequenceMatches,
}

#[derive(Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
struct OwnedMatchColumns {
    gene_cluster_ranks: Vec<u32>,
    set_offsets: Vec<u32>,
    set_genes: Vec<u32>,
    query_set: Vec<u32>,
    target_set: Vec<u32>,
    identity: Vec<f32>,
    similarity: Vec<f32>,
}

pub const MATCH_COLUMN_NAMES: [&str; 7] = [
    "geneClusterRanks",
    "setOffsets",
    "setGenes",
    "querySet",
    "targetSet",
    "identity",
    "similarity",
];

/// Borrowed sequence-match columns used at serialization and renderer boundaries.
#[derive(Serialize)]
#[serde(rename_all = "camelCase")]
pub struct MatchColumns<'a> {
    pub gene_cluster_ranks: Vec<u32>,
    pub set_offsets: Vec<u32>,
    pub set_genes: Vec<u32>,
    pub query_set: &'a [u32],
    pub target_set: &'a [u32],
    pub identity: &'a [f32],
    pub similarity: &'a [f32],
}

impl<'a> MatchColumns<'a> {
    pub fn new(matches: &'a SequenceMatches, clusters: &[Cluster]) -> Result<Self, &'static str> {
        let (gene_cluster_ranks, set_offsets, set_genes) = matches.members.to_columns(clusters)?;
        Ok(Self {
            gene_cluster_ranks,
            set_offsets,
            set_genes,
            query_set: &matches.query,
            target_set: &matches.target,
            identity: &matches.identity,
            similarity: &matches.similarity,
        })
    }

    pub fn integer_columns(&self) -> [(&'static str, &[u32]); 5] {
        [
            (MATCH_COLUMN_NAMES[0], &self.gene_cluster_ranks),
            (MATCH_COLUMN_NAMES[1], &self.set_offsets),
            (MATCH_COLUMN_NAMES[2], &self.set_genes),
            (MATCH_COLUMN_NAMES[3], self.query_set),
            (MATCH_COLUMN_NAMES[4], self.target_set),
        ]
    }

    pub fn score_columns(&self) -> [(&'static str, &[f32]); 2] {
        [
            (MATCH_COLUMN_NAMES[5], self.identity),
            (MATCH_COLUMN_NAMES[6], self.similarity),
        ]
    }
}

impl Serialize for Analysis {
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        #[derive(Serialize)]
        struct Data<'a> {
            clusters: &'a [Cluster],
            links: MatchColumns<'a>,
        }
        Data {
            clusters: &self.clusters,
            links: MatchColumns::new(&self.links, &self.clusters)
                .map_err(serde::ser::Error::custom)?,
        }
        .serialize(serializer)
    }
}

impl<'de> Deserialize<'de> for Analysis {
    fn deserialize<D: Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        #[derive(Deserialize)]
        struct Data {
            clusters: Vec<Cluster>,
            links: OwnedMatchColumns,
        }
        let Data { clusters, links } = Data::deserialize(deserializer)?;
        let members = SequenceMemberships::from_index_columns(
            &clusters,
            &links.gene_cluster_ranks,
            links.set_offsets,
            links.set_genes,
        )
        .map_err(serde::de::Error::custom)?;
        let matches = SequenceMatches {
            members,
            query: links.query_set,
            target: links.target_set,
            identity: links.identity,
            similarity: links.similarity,
        };
        matches.validate().map_err(serde::de::Error::custom)?;
        Ok(Self {
            clusters,
            links: matches,
        })
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Deserialize, Serialize)]
pub struct Cluster {
    pub name: String,
    /// Original uploaded/input file name, retained in plot data for provenance.
    pub source_file: Option<String>,
    /// Organism parsed from the GenBank SOURCE/ORGANISM header when unambiguous.
    pub organism: Option<String>,
    pub loci: Vec<Locus>,
}

#[derive(Debug, Clone, PartialEq, Eq, Deserialize, Serialize)]
pub struct Locus {
    pub name: String,
    pub start: u64,
    pub end: u64,
    pub genes: Vec<Gene>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub features: Vec<SequenceFeature>,
}

/// Annotated non-CDS sequence feature, using zero-based half-open coordinates.
#[derive(Debug, Clone, PartialEq, Eq, Deserialize, Serialize)]
pub struct SequenceFeature {
    pub role: String,
    pub start: u64,
    pub end: u64,
    pub strand: i8,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub name: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Eq, Deserialize, Serialize)]
pub struct GeneDomain {
    pub start: u64,
    pub end: u64,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub name: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub accession: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub source: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Eq, Deserialize, Serialize)]
pub struct Gene {
    pub label: String,
    pub names: Vec<(String, String)>,
    pub start: u64,
    pub end: u64,
    pub strand: i8,
    pub translation: String,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub domains: Vec<GeneDomain>,
}

/// A stable position within this analysis result.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Deserialize, Serialize)]
pub struct GeneRef {
    pub cluster: usize,
    pub locus: usize,
    pub gene: usize,
}

#[derive(Debug, Clone, PartialEq, Deserialize, Serialize)]
pub struct Link {
    pub query: GeneRef,
    pub target: GeneRef,
    pub identity: f32,
    pub similarity: f32,
}
