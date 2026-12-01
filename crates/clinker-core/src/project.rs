//! Compact editable figure and its source analysis.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use thiserror::Error;

use crate::{AnalysisSession, PlotData, SessionError};

pub const PROJECT_FORMAT: &str = "clinker-project";
pub const PROJECT_VERSION: u32 = 3;

#[derive(Debug, Clone, PartialEq, Deserialize, Serialize)]
pub struct ClinkerProject {
    format: String,
    version: u32,
    pub analysis: AnalysisSession,
    pub figure: Value,
    #[serde(flatten)]
    pub extensions: BTreeMap<String, Value>,
}

impl ClinkerProject {
    pub fn new(analysis: AnalysisSession, data: &PlotData) -> Result<Self, ProjectError> {
        analysis.validate()?;
        let base = analysis
            .analysis
            .links
            .fingerprint(&analysis.analysis.clusters)
            .map_err(|_| ProjectError::InvalidFigure)?;
        let project = Self {
            format: PROJECT_FORMAT.to_owned(),
            version: PROJECT_VERSION,
            analysis,
            figure: json!({"format":"clinker-project", "version":1,
                "data":{"clusters":data.clusters,"groups":data.groups}, "config":{}, "state":null,
                "linkEdits":{"version":1,"base":base,"deleted":[],"updates":[]}}),
            extensions: BTreeMap::new(),
        };
        project.validate()?;
        Ok(project)
    }

    pub fn from_json(bytes: &[u8]) -> Result<Self, ProjectError> {
        let mut project: Self = serde_json::from_slice(bytes)?;
        project.normalize_figure();
        project.validate()?;
        Ok(project)
    }

    pub fn to_json(&self) -> Result<Vec<u8>, ProjectError> {
        self.validate()?;
        Ok(serde_json::to_vec_pretty(self)?)
    }

    pub(crate) fn normalize_figure(&mut self) {
        if self.figure["format"] == "clustermap-compact-figure" {
            self.figure["format"] = json!("clinker-project");
        }
    }

    pub fn validate(&self) -> Result<(), ProjectError> {
        if self.format != PROJECT_FORMAT || self.version != PROJECT_VERSION {
            return Err(ProjectError::UnsupportedProject);
        }
        self.analysis.validate()?;
        if self.figure["format"] != "clinker-project"
            || self.figure["version"] != 1
            || !self.figure["data"]["clusters"].is_array()
            || !self.figure["data"]["groups"].is_array()
            || self.figure["data"].get("links").is_some()
            || !self.figure["config"].is_object()
            || !self.figure["linkEdits"].is_object()
        {
            return Err(ProjectError::InvalidFigure);
        }
        Ok(())
    }
}

#[derive(Debug, Error)]
pub enum ProjectError {
    #[cfg(not(target_arch = "wasm32"))]
    #[error(transparent)]
    Io(#[from] std::io::Error),
    #[cfg(not(target_arch = "wasm32"))]
    #[error(transparent)]
    Archive(#[from] zip::result::ZipError),
    #[error("not a supported compact clinker project")]
    UnsupportedProject,
    #[error("project contains invalid figure settings, data or layout state")]
    InvalidFigure,
    #[error(transparent)]
    Analysis(#[from] SessionError),
    #[error(transparent)]
    Json(#[from] serde_json::Error),
}
