use std::{collections::BTreeMap, io::Cursor};

use gb_io::{
    reader::SeqReader,
    seq::{Feature, Location, LocationError, Seq},
};
use thiserror::Error;

use crate::protein::{normalise_translation, translate_cds};
use crate::{Cluster, Gene, Locus, MAX_SEQUENCE_COORDINATE};

#[derive(Debug, Error)]
pub enum ParseError {
    #[error("failed to parse GenBank input: {0}")]
    GenBank(#[from] gb_io::reader::GbParserError),
    #[error("GenBank record has no LOCUS name")]
    MissingRecordName,
    #[error("GenBank input contains no records")]
    MissingRecords,
    #[error("record {record} has invalid sequence length {length}")]
    InvalidRecordLength { record: String, length: i64 },
    #[error("cannot rotate circular record {record} without nucleotide sequence")]
    MissingRotationSequence { record: String },
    #[error("cannot rotate circular record {record}: {source}")]
    RotationLocation {
        record: String,
        #[source]
        source: LocationError,
    },
    #[error("could not determine coordinates for feature {label}: {source}")]
    FeatureLocation {
        label: String,
        #[source]
        source: LocationError,
    },
    #[error("could not translate CDS {label}: {message}")]
    Translation { label: String, message: String },
    #[error("range {start}..{end} for record {record} is outside its sequence length {length}")]
    InvalidRange {
        record: String,
        start: u64,
        end: u64,
        length: u64,
    },
}

/// A zero-based, end-exclusive interval within a GenBank record.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SequenceRange {
    pub start: u64,
    pub end: u64,
}

/// Input parsing behavior shared by native and browser frontends.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ParseOptions {
    /// Record name to zero-based, end-exclusive extraction interval.
    pub ranges: BTreeMap<String, SequenceRange>,
    /// Emit each record as its own cluster instead of one cluster per file.
    pub as_separate_clusters: bool,
    /// Rotate circular records when a CDS or gene crosses the origin.
    pub set_origin: bool,
}

impl Default for ParseOptions {
    fn default() -> Self {
        Self {
            ranges: BTreeMap::new(),
            as_separate_clusters: false,
            set_origin: true,
        }
    }
}

pub fn parse_genbank(file_name: &str, bytes: &[u8]) -> Result<Cluster, ParseError> {
    let mut clusters = parse_genbank_with_options(file_name, bytes, &ParseOptions::default())?;
    clusters.pop().ok_or(ParseError::MissingRecords)
}

/// Parse a GenBank file with explicit range, record grouping, and circular
/// origin behavior. A file normally produces one cluster, while
/// `as_separate_clusters` produces one cluster per record.
pub fn parse_genbank_with_options(
    file_name: &str,
    bytes: &[u8],
    options: &ParseOptions,
) -> Result<Vec<Cluster>, ParseError> {
    let mut loci = Vec::new();
    for record in SeqReader::new(Cursor::new(bytes)) {
        let mut record = record?;
        let name = record.name.clone().ok_or(ParseError::MissingRecordName)?;
        let length = u64::try_from(record.len())
            .ok()
            .filter(|length| *length > 0 && *length <= MAX_SEQUENCE_COORDINATE)
            .ok_or_else(|| ParseError::InvalidRecordLength {
                record: name.clone(),
                length: record.len(),
            })?;
        for feature in &mut record.features {
            normalise_fuzzy_positions(&mut feature.location);
        }

        let organism = record
            .source
            .as_ref()
            .and_then(|source| {
                source
                    .organism
                    .as_deref()
                    .and_then(|organism| organism.lines().next())
                    .map(str::trim)
                    .filter(|organism| !organism.is_empty())
                    .map(str::to_owned)
            })
            .or_else(|| record.source.as_ref().map(|source| source.source.clone()));
        // Explicit trim coordinates refer to the original record, before rotation.
        if options.set_origin
            && !options.ranges.contains_key(&name)
            && let Some(origin) = circular_origin_shift(&record)
        {
            if record.seq.is_empty() {
                return Err(ParseError::MissingRotationSequence { record: name });
            }
            for feature in &record.features {
                validate_rotation_location(&feature.location, length).map_err(|source| {
                    ParseError::RotationLocation {
                        record: name.clone(),
                        source,
                    }
                })?;
            }
            record = record.set_origin(origin);
        }
        let locus = locus_from_record(record, name.clone(), length, options.ranges.get(&name))?;
        loci.push((name, organism, locus));
    }

    if loci.is_empty() {
        return Err(ParseError::MissingRecords);
    }
    if options.as_separate_clusters {
        Ok(loci
            .into_iter()
            .map(|(record_name, organism, locus)| Cluster {
                name: organism.clone().unwrap_or(record_name),
                source_file: Some(file_name.to_owned()),
                organism,
                loci: vec![locus],
            })
            .collect())
    } else {
        let organism = common_organism(&loci);
        Ok(vec![Cluster {
            name: cluster_name(file_name),
            source_file: Some(file_name.to_owned()),
            organism,
            loci: loci.into_iter().map(|(_, _, locus)| locus).collect(),
        }])
    }
}

fn common_organism(loci: &[(String, Option<String>, Locus)]) -> Option<String> {
    let first = loci.first()?.1.as_ref()?;
    loci.iter()
        .all(|(_, organism, _)| organism.as_ref() == Some(first))
        .then(|| first.clone())
}

fn normalise_fuzzy_positions(location: &mut Location) {
    match location {
        Location::Complement(inner) => normalise_fuzzy_positions(inner),
        Location::Join(parts)
        | Location::Order(parts)
        | Location::Bond(parts)
        | Location::OneOf(parts) => {
            for part in parts {
                normalise_fuzzy_positions(part);
            }
        }
        // gb-io reads standalone fuzzy positions, including compounds containing
        // them, as external names. Equivalent one-base spans parse correctly.
        Location::External(text, None) if text.contains(['<', '>']) => {
            let expanded: String = text
                .split_inclusive(['(', ')', ','])
                .map(|part| {
                    let point = part.trim_end_matches(['(', ')', ',']);
                    let digits = point.strip_prefix('<').or_else(|| point.strip_prefix('>'));
                    match digits {
                        Some(digits)
                            if !digits.is_empty() && digits.bytes().all(|c| c.is_ascii_digit()) =>
                        {
                            let span = if point.starts_with('<') {
                                format!("<{digits}..{digits}")
                            } else {
                                format!("{digits}..>{digits}")
                            };
                            format!("{span}{}", &part[point.len()..])
                        }
                        _ => part.to_owned(),
                    }
                })
                .collect();
            if expanded != *text
                && let Ok(parsed) = Location::from_gb_format(&expanded)
                && !matches!(parsed, Location::External(_, None))
            {
                *location = parsed;
            }
        }
        _ => {}
    }
}

fn locus_from_record(
    record: Seq,
    name: String,
    length: u64,
    range: Option<&SequenceRange>,
) -> Result<Locus, ParseError> {
    let range = range.copied().unwrap_or(SequenceRange {
        start: 0,
        end: length,
    });
    if range.start >= range.end || range.end > length {
        return Err(ParseError::InvalidRange {
            record: name,
            start: range.start,
            end: range.end,
            length,
        });
    }

    let mut genes = Vec::new();
    for feature in record
        .features
        .iter()
        .filter(|feature| feature.kind.eq_ignore_ascii_case("CDS"))
    {
        let index = genes.len();
        let bounds = location_interval(&feature.location, length).map_err(|source| {
            ParseError::FeatureLocation {
                label: label_for(feature, index),
                source,
            }
        })?;
        if bounds.0 >= range.start && bounds.1 <= range.end {
            genes.push(gene_from_feature(&record, feature, index, bounds)?);
        }
    }
    // Draw only unambiguous, fully exonic domains attached to a unique CDS.
    let mut genes_by_tag: BTreeMap<String, Vec<usize>> = BTreeMap::new();
    for (index, gene) in genes.iter().enumerate() {
        for (_, tag) in gene.names.iter().filter(|(key, _)| key == "locus_tag") {
            genes_by_tag.entry(tag.clone()).or_default().push(index);
        }
    }
    let mut cds_by_tag: BTreeMap<&str, Vec<&Feature>> = BTreeMap::new();
    for cds in record
        .features
        .iter()
        .filter(|feature| feature.kind.eq_ignore_ascii_case("CDS"))
    {
        for tag in cds.qualifier_values("locus_tag") {
            cds_by_tag.entry(tag).or_default().push(cds);
        }
    }
    for feature in &record.features {
        if !feature.kind.eq_ignore_ascii_case("PFAM_domain")
            && !feature.kind.eq_ignore_ascii_case("aSDomain")
        {
            continue;
        }
        let parts = location_parts(&feature.location);
        if !parts.is_empty()
            && parts
                .iter()
                .all(|&(a, b)| b <= range.start as i64 || a >= range.end as i64)
        {
            continue;
        }
        let mapping = (|| {
            let tag = feature.qualifier_values("locus_tag").next()?;
            let strand = location_strand(&feature.location)?;
            if parts.is_empty() {
                return None;
            }
            let candidates: Vec<usize> = genes_by_tag
                .get(tag)?
                .iter()
                .copied()
                .filter(|&index| {
                    let gene = &genes[index];
                    gene.strand == strand
                        && parts
                            .iter()
                            .all(|&(a, b)| a >= gene.start as i64 && b <= gene.end as i64 && a < b)
                })
                .collect();
            if candidates.len() != 1 {
                return None;
            }
            let index = candidates[0];
            let gene = &genes[index];
            let matching_cds: Vec<_> = cds_by_tag
                .get(tag)?
                .iter()
                .copied()
                .filter(|cds| {
                    location_strand(&cds.location) == Some(strand)
                        && location_interval(&cds.location, length).ok()
                            == Some((gene.start, gene.end))
                })
                .collect();
            if matching_cds.len() != 1 {
                return None;
            }
            let cds_parts = location_parts(&matching_cds[0].location);
            if !parts
                .iter()
                .all(|&(a, b)| cds_parts.iter().any(|&(c, d)| a >= c && b <= d))
            {
                return None;
            }
            let name = feature
                .qualifier_values("aSDomain")
                .next()
                .or_else(|| feature.qualifier_values("description").next())
                .map(str::to_owned);
            let accession = feature
                .qualifier_values("db_xref")
                .find(|value| value.starts_with("PF"))
                .or_else(|| feature.qualifier_values("identifier").next())
                .map(str::to_owned);
            let domains = parts
                .iter()
                .map(|&(start, end)| {
                    let (start, end) = (start as u64, end as u64);
                    let (start, end) = if strand == 1 {
                        (start - gene.start, end - gene.start)
                    } else {
                        (gene.end - end, gene.end - start)
                    };
                    crate::GeneDomain {
                        start,
                        end,
                        name: name.clone(),
                        accession: accession.clone(),
                        source: Some(
                            if feature.kind.eq_ignore_ascii_case("PFAM_domain") {
                                "Pfam"
                            } else {
                                "antiSMASH"
                            }
                            .to_owned(),
                        ),
                    }
                })
                .collect::<Vec<_>>();
            Some((index, domains))
        })();
        if let Some((index, domains)) = mapping {
            genes[index].domains.extend(domains);
        }
    }
    let mut features = Vec::new();
    for (index, feature) in record.features.iter().enumerate() {
        let class = if feature.kind.eq_ignore_ascii_case("regulatory") {
            feature
                .qualifier_values("regulatory_class")
                .next()
                .unwrap_or("")
        } else {
            feature.kind.as_ref()
        };
        let role = match class.to_ascii_lowercase().as_str() {
            "promoter" => "SO:0000167",
            "transcription_start_site" => "SO:0000315",
            "terminator" => "SO:0000141",
            "ribosome_binding_site" | "ribosome_entry_site" | "rbs" => "SO:0000139",
            "operator" => "SO:0000057",
            _ => continue,
        };
        let (start, end) = location_interval(&feature.location, length).map_err(|source| {
            ParseError::FeatureLocation {
                label: format!("{} #{index}", feature.kind),
                source,
            }
        })?;
        if start < range.start || end > range.end {
            continue;
        }
        let strand = location_strand(&feature.location).unwrap_or(0);
        if strand == 0 && matches!(role, "SO:0000167" | "SO:0000315") {
            continue;
        }
        let name = ["label", "gene", "note"]
            .iter()
            .find_map(|key| feature.qualifier_values(key).next())
            .map(ToOwned::to_owned);
        features.push(crate::SequenceFeature {
            role: role.into(),
            start,
            end,
            strand,
            name,
        });
    }
    Ok(Locus {
        name,
        start: range.start,
        end: range.end,
        genes,
        features,
    })
}

fn circular_origin_shift(record: &Seq) -> Option<i64> {
    if !record.is_circular() {
        return None;
    }
    let length = record.len();
    record
        .features
        .iter()
        .filter(|feature| {
            feature.kind.eq_ignore_ascii_case("gene") || feature.kind.eq_ignore_ascii_case("CDS")
        })
        .find_map(|feature| {
            let parts = location_parts(&feature.location);
            if !parts.iter().any(|&(start, _)| start == 0) {
                return None;
            }
            parts.iter().find_map(|&(start, end)| {
                (end == length && start > 0 && start < length).then_some(start)
            })
        })
}

fn validate_rotation_location(location: &Location, length: u64) -> Result<(), LocationError> {
    match location {
        Location::Range(..) => location_interval(location, length).map(|_| ()),
        Location::Between(start, end) => {
            if [*start, *end]
                .into_iter()
                .all(|point| u64::try_from(point).is_ok_and(|point| point < length))
            {
                Ok(())
            } else {
                Err(LocationError::OutOfBounds(location.clone()))
            }
        }
        Location::Complement(inner) => validate_rotation_location(inner, length),
        Location::Join(parts)
        | Location::Order(parts)
        | Location::Bond(parts)
        | Location::OneOf(parts) => {
            if parts.is_empty() {
                return Err(LocationError::Empty);
            }
            for part in parts {
                validate_rotation_location(part, length)?;
            }
            Ok(())
        }
        Location::External(..) | Location::Gap(_) => Ok(()),
    }
}

fn location_parts(location: &Location) -> Vec<(i64, i64)> {
    match location {
        Location::Range((start, _), (end, _)) => vec![(*start, *end)],
        Location::Between(..) => location_bounds(location).into_iter().collect(),
        Location::Complement(inner) => location_parts(inner),
        Location::Join(parts)
        | Location::Order(parts)
        | Location::Bond(parts)
        | Location::OneOf(parts) => parts.iter().flat_map(location_parts).collect(),
        Location::External(_, Some(inner)) => location_parts(inner),
        Location::External(_, None) | Location::Gap(_) => Vec::new(),
    }
}

fn gene_from_feature(
    record: &Seq,
    feature: &Feature,
    index: usize,
    (start, end): (u64, u64),
) -> Result<Gene, ParseError> {
    let names = feature
        .qualifiers
        .iter()
        .filter_map(|(key, value)| {
            (key.as_ref() != "translation")
                .then(|| value.as_ref().map(|value| (key.to_string(), value.clone())))
                .flatten()
        })
        .collect::<Vec<_>>();
    let label = label_for(feature, index);
    // A CDS may cover only part of its parent gene (for example when UTRs are
    // annotated). Protein glyphs represent the translated feature, so using
    // the enclosing gene can introduce apparent overlaps with neighbouring
    // CDS features. Keep their geometry tied to the CDS itself.
    let translation = if let Some(translation) = feature.qualifier_values("translation").next() {
        normalise_translation(translation)
    } else {
        let coding_sequence = record
            .extract_location(&feature.location)
            .map_err(|source| ParseError::FeatureLocation {
                label: label.clone(),
                source,
            })?;
        let codon_start = feature
            .qualifier_values("codon_start")
            .next()
            .unwrap_or("1");
        let offset = match codon_start.trim() {
            "1" => 0,
            "2" => 1,
            "3" => 2,
            _ => {
                return Err(ParseError::Translation {
                    label: label.clone(),
                    message: format!("codon_start must be 1, 2 or 3, got {codon_start:?}"),
                });
            }
        };
        translate_cds(
            coding_sequence.get(offset..).unwrap_or_default(),
            feature.qualifier_values("transl_table").next(),
        )
        .map_err(|message| ParseError::Translation {
            label: label.clone(),
            message,
        })?
    };
    let strand = location_strand(&feature.location).unwrap_or(1);
    Ok(Gene {
        label,
        names,
        start,
        end,
        strand,
        translation,
        domains: Vec::new(),
    })
}

fn location_interval(location: &Location, length: u64) -> Result<(u64, u64), LocationError> {
    let (start, end) = location_bounds(location)?;
    if let (Ok(start), Ok(end)) = (u64::try_from(start), u64::try_from(end))
        && start < end
        && end <= length
    {
        return Ok((start, end));
    }
    Err(LocationError::OutOfBounds(location.clone()))
}

fn location_bounds(location: &Location) -> Result<(i64, i64), LocationError> {
    match location {
        Location::Range((start, _), (end, _)) => Ok((*start, *end)),
        Location::Between(start, end) => end
            .checked_add(1)
            .map(|end| (*start, end))
            .ok_or_else(|| LocationError::OutOfBounds(location.clone())),
        Location::Complement(inner) => location_bounds(inner),
        Location::Join(parts)
        | Location::Order(parts)
        | Location::Bond(parts)
        | Location::OneOf(parts) => bounds_for_parts(parts),
        Location::External(_, Some(inner)) => location_bounds(inner),
        _ => location.find_bounds(),
    }
}

fn bounds_for_parts(parts: &[Location]) -> Result<(i64, i64), LocationError> {
    let mut bounds = parts.iter().map(location_bounds);
    let (mut start, mut end) = bounds.next().ok_or(LocationError::Empty)??;
    for part in bounds {
        let (part_start, part_end) = part?;
        start = start.min(part_start);
        end = end.max(part_end);
    }
    Ok((start, end))
}

fn location_strand(location: &Location) -> Option<i8> {
    fn visit(location: &Location, orientation: i8) -> Option<i8> {
        match location {
            Location::Range(..) | Location::Between(..) => Some(orientation),
            Location::Complement(inner) => visit(inner, -orientation),
            Location::Join(parts)
            | Location::Order(parts)
            | Location::Bond(parts)
            | Location::OneOf(parts) => {
                let mut strands = parts.iter().filter_map(|part| visit(part, orientation));
                let strand = strands.next()?;
                strands.all(|other| other == strand).then_some(strand)
            }
            Location::External(_, Some(inner)) => visit(inner, orientation),
            Location::External(_, None) | Location::Gap(_) => None,
        }
    }
    visit(location, 1)
}

fn label_for(feature: &Feature, index: usize) -> String {
    const LABEL_KEYS: [&str; 7] = [
        "protein_id",
        "locus_tag",
        "id",
        "ID",
        "gene",
        "label",
        "name",
    ];

    LABEL_KEYS
        .iter()
        .find_map(|key| feature.qualifier_values(key).next())
        .map_or_else(|| format!("CDS_{index}"), ToOwned::to_owned)
}

fn cluster_name(file_name: &str) -> String {
    file_name
        .rsplit_once('.')
        .map_or_else(|| file_name.to_owned(), |(stem, _)| stem.to_owned())
}
