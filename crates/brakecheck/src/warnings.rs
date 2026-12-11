//! Drug safety warnings sidecar: FDA Black Box Warnings and
//! market withdrawals from Open Targets `drug_warning`, filed
//! beside the edge list as `opentargets_drug_warnings.json`
//! (keyed by ChEMBL id).
//!
//! Surfacing regulatory withdrawals and black-box warnings
//! alongside graph predictions ensures that a high-ranking
//! pathway hit on a withdrawn or severely toxic drug is never
//! presented without its safety context.

use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};

use serde::{Deserialize, Serialize};

use crate::tissue::WARNINGS_FILENAME;
use crate::Result;

/// A regulatory reference attached to a drug warning.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct WarningReference {
    #[serde(default)]
    pub id: Option<String>,
    #[serde(default)]
    pub source: Option<String>,
    #[serde(default)]
    pub url: Option<String>,
}

/// One Open Targets drug warning entry (e.g. Black Box Warning or
/// Withdrawn notice).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct DrugWarning {
    #[serde(rename = "warningType", default)]
    pub warning_type: Option<String>,
    #[serde(default)]
    pub description: Option<String>,
    #[serde(rename = "toxicityClass", default)]
    pub toxicity_class: Option<String>,
    #[serde(default)]
    pub country: Option<String>,
    #[serde(rename = "efoTerm", default)]
    pub efo_term: Option<String>,
    #[serde(rename = "efoId", default)]
    pub efo_id: Option<String>,
    #[serde(default)]
    pub year: Option<i64>,
    #[serde(default)]
    pub references: Vec<WarningReference>,
}

impl DrugWarning {
    pub fn is_withdrawn(&self) -> bool {
        self.warning_type
            .as_deref()
            .is_some_and(|t| t.eq_ignore_ascii_case("Withdrawn"))
    }

    pub fn is_black_box(&self) -> bool {
        self.warning_type
            .as_deref()
            .is_some_and(|t| t.eq_ignore_ascii_case("Black Box Warning"))
    }

    /// Compact human-readable line summarizing this warning.
    pub fn format_short(&self) -> String {
        let kind = self.warning_type.as_deref().unwrap_or("Warning");
        let mut parts: Vec<String> = Vec::new();
        if let Some(y) = self.year {
            parts.push(y.to_string());
        }
        if let Some(c) = self.country.as_deref().filter(|s| !s.is_empty()) {
            parts.push(c.to_string());
        }
        if let Some(tc) = self.toxicity_class.as_deref().filter(|s| !s.is_empty()) {
            parts.push(tc.to_string());
        }
        if let Some(desc) = self
            .description
            .as_deref()
            .or(self.efo_term.as_deref())
            .filter(|s| !s.is_empty())
        {
            parts.push(desc.to_string());
        }
        if parts.is_empty() {
            kind.to_string()
        } else {
            format!("{kind} ({})", parts.join("; "))
        }
    }
}

/// ChEMBL id -> warnings map loaded from the warnings sidecar.
#[derive(Debug, Clone, Default)]
pub struct WarningsMap {
    by_chembl: BTreeMap<String, Vec<DrugWarning>>,
}

impl WarningsMap {
    /// Parse `opentargets_drug_warnings.json` bytes.
    pub fn from_json(bytes: &[u8]) -> Result<WarningsMap> {
        let by_chembl: BTreeMap<String, Vec<DrugWarning>> = serde_json::from_slice(bytes)?;
        Ok(WarningsMap { by_chembl })
    }

    /// Build directly from a map (tests and small fixtures).
    pub fn from_map(by_chembl: BTreeMap<String, Vec<DrugWarning>>) -> WarningsMap {
        WarningsMap { by_chembl }
    }

    pub fn drug_count(&self) -> usize {
        self.by_chembl.len()
    }

    pub fn warning_count(&self) -> usize {
        self.by_chembl.values().map(Vec::len).sum()
    }

    /// Warnings filed under one ChEMBL id.
    pub fn warnings_for_id(&self, chembl_id: &str) -> &[DrugWarning] {
        self.by_chembl
            .get(chembl_id)
            .map(Vec::as_slice)
            .unwrap_or(&[])
    }

    /// Deduplicated warnings across one or more ChEMBL ids for a drug.
    pub fn warnings_for_ids(&self, chembl_ids: &[String]) -> Vec<DrugWarning> {
        let mut out = Vec::new();
        for id in chembl_ids {
            for w in self.warnings_for_id(id) {
                if !out.contains(w) {
                    out.push(w.clone());
                }
            }
        }
        out
    }

    /// Map canonical drug names -> warnings using a store's
    /// `drug_name -> [chembl_id, ...]` mapping.
    pub fn by_drug_name(
        &self,
        drug_ids: &std::collections::HashMap<String, Vec<String>>,
    ) -> BTreeMap<String, Vec<DrugWarning>> {
        let mut out = BTreeMap::new();
        for (name, ids) in drug_ids {
            let ws = self.warnings_for_ids(ids);
            if !ws.is_empty() {
                out.insert(name.clone(), ws);
            }
        }
        out
    }

    /// Short uppercase severity badge for a slice of warnings, e.g.
    /// `"WITHDRAWN"`, `"BLACK BOX WARNING"`, or `"WITHDRAWN; BLACK BOX WARNING"`.
    pub fn severity_badge(warnings: &[DrugWarning]) -> Option<String> {
        if warnings.is_empty() {
            return None;
        }
        let mut flags: BTreeSet<&'static str> = BTreeSet::new();
        for w in warnings {
            if w.is_withdrawn() {
                flags.insert("WITHDRAWN");
            } else if w.is_black_box() {
                flags.insert("BLACK BOX WARNING");
            } else {
                flags.insert("WARNING");
            }
        }
        // Always put WITHDRAWN first if present.
        let mut ordered = Vec::new();
        if flags.remove("WITHDRAWN") {
            ordered.push("WITHDRAWN");
        }
        if flags.remove("BLACK BOX WARNING") {
            ordered.push("BLACK BOX WARNING");
        }
        for rest in flags {
            ordered.push(rest);
        }
        Some(ordered.join("; "))
    }
}

/// Where the warnings sidecar lives for a given edge file.
pub fn warnings_path(edges_path: &Path) -> PathBuf {
    let dir = edges_path.parent().filter(|p| !p.as_os_str().is_empty());
    match dir {
        Some(d) => d.join(WARNINGS_FILENAME),
        None => PathBuf::from(WARNINGS_FILENAME),
    }
}

/// Load the warnings sidecar next to the edge file: `(path, raw bytes, WarningsMap)`.
/// Returns `Ok(None)` when the sidecar is absent.
pub fn load_warnings_map(edges_path: &Path) -> Result<Option<(PathBuf, Vec<u8>, WarningsMap)>> {
    let path = warnings_path(edges_path);
    if !path.is_file() {
        return Ok(None);
    }
    let bytes = std::fs::read(&path)?;
    let map = WarningsMap::from_json(&bytes)?;
    Ok(Some((path, bytes, map)))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_warnings_and_badges() {
        let json = br#"{
            "CHEMBL4650319": [
                {"warningType": "Withdrawn", "country": "United States", "year": 2023, "description": "lack of efficacy"}
            ],
            "CHEMBL1005": [
                {"warningType": "Black Box Warning", "toxicityClass": "misuse", "country": "United States"}
            ]
        }"#;
        let map = WarningsMap::from_json(json).expect("parse");
        assert_eq!(map.drug_count(), 2);
        assert_eq!(map.warning_count(), 2);
        let mobo = map.warnings_for_id("CHEMBL4650319");
        assert_eq!(mobo.len(), 1);
        assert!(mobo[0].is_withdrawn());
        assert_eq!(
            WarningsMap::severity_badge(mobo).as_deref(),
            Some("WITHDRAWN")
        );
        assert!(mobo[0].format_short().contains("2023"));
        let bb = map.warnings_for_id("CHEMBL1005");
        assert!(bb[0].is_black_box());
        assert_eq!(
            WarningsMap::severity_badge(bb).as_deref(),
            Some("BLACK BOX WARNING")
        );
    }
}
