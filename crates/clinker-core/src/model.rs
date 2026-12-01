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
struct MatchColumns {
    gene_cluster_ranks: Vec<u32>,
    set_offsets: Vec<u32>,
    set_genes: Vec<u32>,
    query_set: Vec<u32>,
    target_set: Vec<u32>,
    identity: Vec<f32>,
    similarity: Vec<f32>,
}

impl Serialize for Analysis {
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        #[derive(Serialize)]
        #[serde(rename_all = "camelCase")]
        struct Columns<'a> {
            gene_cluster_ranks: &'a [u32],
            set_offsets: &'a [u32],
            set_genes: &'a [u32],
            query_set: &'a [u32],
            target_set: &'a [u32],
            identity: &'a [f32],
            similarity: &'a [f32],
        }
        #[derive(Serialize)]
        struct Data<'a> {
            clusters: &'a [Cluster],
            links: Columns<'a>,
        }
        let (gene_cluster_ranks, set_offsets, set_genes) = self
            .links
            .members
            .to_columns(&self.clusters)
            .map_err(serde::ser::Error::custom)?;
        Data {
            clusters: &self.clusters,
            links: Columns {
                gene_cluster_ranks: &gene_cluster_ranks,
                set_offsets: &set_offsets,
                set_genes: &set_genes,
                query_set: &self.links.query,
                target_set: &self.links.target,
                identity: &self.links.identity,
                similarity: &self.links.similarity,
            },
        }
        .serialize(serializer)
    }
}

impl<'de> Deserialize<'de> for Analysis {
    fn deserialize<D: Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        #[derive(Deserialize)]
        struct Data {
            clusters: Vec<Cluster>,
            links: MatchColumns,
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
}

#[derive(Debug, Clone, PartialEq, Eq, Deserialize, Serialize)]
pub struct Gene {
    pub label: String,
    pub names: Vec<(String, String)>,
    pub start: u64,
    pub end: u64,
    pub strand: i8,
    pub translation: String,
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
