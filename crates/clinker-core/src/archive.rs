use std::{
    collections::HashMap,
    io::{Read, Seek, Write},
};

use serde_json::{Value, json};
use zip::{CompressionMethod, ZipArchive, ZipWriter, write::SimpleFileOptions};

use crate::{ClinkerProject, ProjectError};

impl ClinkerProject {
    pub fn write_archive<W: Write + Seek>(&self, writer: W) -> Result<(), ProjectError> {
        self.validate()?;
        let matches = &self.analysis.analysis.links;
        let (ranks, offsets, genes) = matches
            .members
            .to_columns(&self.analysis.analysis.clusters)
            .map_err(|_| ProjectError::InvalidFigure)?;
        let base = matches
            .fingerprint(&self.analysis.analysis.clusters)
            .map_err(|_| ProjectError::InvalidFigure)?;
        if self.figure["linkEdits"]["base"].as_str() != Some(&base) {
            return Err(ProjectError::InvalidFigure);
        }
        let mut clusters = serde_json::to_value(&self.analysis.analysis.clusters)?;
        let mut sequences = Vec::<String>::new();
        let mut indices = HashMap::<String, usize>::new();
        for cluster in clusters.as_array_mut().ok_or(ProjectError::InvalidFigure)? {
            for locus in cluster["loci"]
                .as_array_mut()
                .ok_or(ProjectError::InvalidFigure)?
            {
                for gene in locus["genes"]
                    .as_array_mut()
                    .ok_or(ProjectError::InvalidFigure)?
                {
                    let sequence = gene["translation"]
                        .as_str()
                        .ok_or(ProjectError::InvalidFigure)?;
                    let index = if let Some(index) = indices.get(sequence) {
                        *index
                    } else {
                        let index = sequences.len();
                        sequences.push(sequence.to_owned());
                        indices.insert(sequence.to_owned(), index);
                        index
                    };
                    gene["translation"] = json!(index);
                }
            }
        }
        let mut metadata = serde_json::Map::new();
        for (key, value) in &self.extensions {
            metadata.insert(key.clone(), value.clone());
        }
        metadata.insert("format".into(), json!("clinker-project"));
        metadata.insert("version".into(), json!(3));
        metadata.insert("figure".into(), self.figure.clone());
        metadata.insert("analysis".into(), json!({"format":self.analysis.format(), "version":self.analysis.version(), "identityCutoff":self.analysis.identity_cutoff(), "alignment":self.analysis.alignment(), "groupDefinitions":self.analysis.group_definitions, "analysis":{"clusters":clusters}}));
        metadata.insert("proteinSequences".into(), json!(sequences));
        let mut zip = ZipWriter::new(writer);
        let options = SimpleFileOptions::default().compression_method(CompressionMethod::Deflated);
        zip.start_file("manifest.json", options)?;
        serde_json::to_writer(
            &mut zip,
            &json!({"format":"clinker-archive", "version":2, "columns": {
            "geneClusterRanks": ranks.len(), "setOffsets": offsets.len(), "setGenes": genes.len(),
            "querySet": matches.query.len(), "targetSet": matches.target.len(),
            "identity": matches.identity.len(), "similarity": matches.similarity.len()
        }, "linkBase":base}),
        )?;
        zip.start_file("project.json", options)?;
        serde_json::to_writer(&mut zip, &metadata)?;
        for (name, column) in [
            ("geneClusterRanks", ranks.as_slice()),
            ("setOffsets", offsets.as_slice()),
            ("setGenes", genes.as_slice()),
            ("querySet", matches.query.as_slice()),
            ("targetSet", matches.target.as_slice()),
        ] {
            zip.start_file(format!("links/{name}.bin"), options)?;
            for chunk in column.chunks(16384) {
                let bytes: Vec<_> = chunk.iter().flat_map(|value| value.to_le_bytes()).collect();
                zip.write_all(&bytes)?;
            }
        }
        for (name, column) in [
            ("identity", matches.identity.as_slice()),
            ("similarity", matches.similarity.as_slice()),
        ] {
            zip.start_file(format!("links/{name}.bin"), options)?;
            for chunk in column.chunks(16384) {
                let bytes: Vec<_> = chunk.iter().flat_map(|value| value.to_le_bytes()).collect();
                zip.write_all(&bytes)?;
            }
        }
        zip.finish()?;
        Ok(())
    }

    pub fn from_archive<R: Read + Seek>(reader: R) -> Result<Self, ProjectError> {
        let mut zip = ZipArchive::new(reader)?;
        let expected = [
            "manifest.json",
            "project.json",
            "links/geneClusterRanks.bin",
            "links/setOffsets.bin",
            "links/setGenes.bin",
            "links/querySet.bin",
            "links/targetSet.bin",
            "links/identity.bin",
            "links/similarity.bin",
        ];
        let mut names = std::collections::HashSet::new();
        if zip.len() != expected.len() {
            return Err(ProjectError::UnsupportedProject);
        }
        for index in 0..zip.len() {
            let entry = zip.by_index(index)?;
            if !expected.contains(&entry.name()) || !names.insert(entry.name().to_owned()) {
                return Err(ProjectError::UnsupportedProject);
            }
        }
        let manifest: Value = serde_json::from_reader(zip.by_name("manifest.json")?)?;
        if manifest["format"] != "clinker-archive" || manifest["version"] != 2 {
            return Err(ProjectError::UnsupportedProject);
        }
        let mut metadata: Value = serde_json::from_reader(zip.by_name("project.json")?)?;
        let sequences = metadata["proteinSequences"]
            .as_array()
            .ok_or(ProjectError::UnsupportedProject)?
            .clone();
        for cluster in metadata["analysis"]["analysis"]["clusters"]
            .as_array_mut()
            .ok_or(ProjectError::UnsupportedProject)?
        {
            for locus in cluster["loci"]
                .as_array_mut()
                .ok_or(ProjectError::UnsupportedProject)?
            {
                for gene in locus["genes"]
                    .as_array_mut()
                    .ok_or(ProjectError::UnsupportedProject)?
                {
                    let index = gene["translation"]
                        .as_u64()
                        .and_then(|v| usize::try_from(v).ok())
                        .ok_or(ProjectError::UnsupportedProject)?;
                    gene["translation"] = sequences
                        .get(index)
                        .filter(|s| s.is_string())
                        .ok_or(ProjectError::UnsupportedProject)?
                        .clone();
                }
            }
        }
        metadata
            .as_object_mut()
            .ok_or(ProjectError::UnsupportedProject)?
            .remove("proteinSequences");
        let clusters: Vec<crate::Cluster> =
            serde_json::from_value(metadata["analysis"]["analysis"]["clusters"].clone())?;
        let mut columns = Vec::new();
        for name in [
            "geneClusterRanks",
            "setOffsets",
            "setGenes",
            "querySet",
            "targetSet",
            "identity",
            "similarity",
        ] {
            let count = manifest["columns"][name]
                .as_u64()
                .and_then(|n| usize::try_from(n).ok())
                .ok_or(ProjectError::UnsupportedProject)?;
            let mut entry = zip.by_name(&format!("links/{name}.bin"))?;
            if entry.size()
                != count
                    .checked_mul(4)
                    .ok_or(ProjectError::UnsupportedProject)? as u64
            {
                return Err(ProjectError::UnsupportedProject);
            }
            let mut values = Vec::new();
            values
                .try_reserve_exact(count)
                .map_err(|_| ProjectError::UnsupportedProject)?;
            let mut bytes = [0u8; 65536];
            while values.len() < count {
                let words = (count - values.len()).min(bytes.len() / 4);
                entry.read_exact(&mut bytes[..words * 4])?;
                values.extend(
                    bytes[..words * 4]
                        .chunks_exact(4)
                        .map(|word| u32::from_le_bytes(word.try_into().unwrap())),
                );
            }
            columns.push(values);
        }
        let mut columns = columns.into_iter();
        let ranks = columns.next().unwrap();
        let offsets = columns.next().unwrap();
        let members = columns.next().unwrap();
        let query = columns.next().unwrap();
        let target = columns.next().unwrap();
        let identity = columns
            .next()
            .unwrap()
            .into_iter()
            .map(f32::from_bits)
            .collect();
        let similarity = columns
            .next()
            .unwrap()
            .into_iter()
            .map(f32::from_bits)
            .collect();
        let memberships =
            crate::SequenceMemberships::from_index_columns(&clusters, &ranks, offsets, members)
                .map_err(|_| ProjectError::UnsupportedProject)?;
        let matches = crate::SequenceMatches {
            members: memberships,
            query,
            target,
            identity,
            similarity,
        };
        matches
            .validate()
            .map_err(|_| ProjectError::UnsupportedProject)?;
        if matches
            .fingerprint(&clusters)
            .map_err(|_| ProjectError::InvalidFigure)?
            != manifest["linkBase"]
                .as_str()
                .ok_or(ProjectError::InvalidFigure)?
            || metadata["figure"]["linkEdits"]["base"] != manifest["linkBase"]
        {
            return Err(ProjectError::InvalidFigure);
        }
        // Decode the remaining metadata with an empty match table, then attach the validated columns.
        let empty_ranks: Vec<_> = clusters
            .iter()
            .enumerate()
            .flat_map(|(i, c)| {
                c.loci
                    .iter()
                    .flat_map(move |l| std::iter::repeat_n(i as u32, l.genes.len()))
            })
            .collect();
        metadata["analysis"]["analysis"]["links"] = json!({"geneClusterRanks":empty_ranks,"setOffsets":[0],"setGenes":[],"querySet":[],"targetSet":[],"identity":[],"similarity":[]});
        let mut project: ClinkerProject = serde_json::from_value(metadata)?;
        project.analysis.analysis.links = matches;
        project.validate()?;
        Ok(project)
    }
}
