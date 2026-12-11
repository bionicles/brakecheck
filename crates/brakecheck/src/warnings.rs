//! Drug safety warnings: FDA Black Box Warnings and market
//! withdrawals from Open Targets `drug_warning`.
//!
//! Warnings are loaded into the Relate graph as
//! `(:Drug)-[:HAS_WARNING]->(:Warning)` nodes and can also be
//! loaded directly from `data/opentargets_drug_warnings.json`.
//!
//! Regulatory badges are qualified by geographic scope: bare
//! `WITHDRAWN` is reserved for worldwide withdrawals (or >= 5
//! countries), while regional withdrawals state their scope
//! explicitly (e.g. `WITHDRAWN (Bangladesh, Malaysia)` for
//! Codeine's 1985 regional notices).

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

    pub fn is_worldwide_withdrawal(&self) -> bool {
        self.is_withdrawn()
            && self
                .country
                .as_deref()
                .is_some_and(|c| c.to_ascii_lowercase().contains("worldwide"))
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

/// Deduplicate near-identical Open Targets warning entries by
/// `(warning_type, year, country)`, collecting distinct toxicity
/// classes and preferring the shortest clear non-empty description
/// (so drugs like Cerivastatin with 7 near-duplicate 2001 Worldwide
/// rows collapse cleanly).
pub fn deduplicate_warnings(raw: &[DrugWarning]) -> Vec<DrugWarning> {
    type Key = (String, Option<i64>, String);
    let mut grouped: BTreeMap<Key, Vec<&DrugWarning>> = BTreeMap::new();
    for w in raw {
        let key = (
            w.warning_type
                .clone()
                .unwrap_or_default()
                .to_ascii_lowercase(),
            w.year,
            w.country.clone().unwrap_or_default().to_ascii_lowercase(),
        );
        grouped.entry(key).or_default().push(w);
    }

    let mut out = Vec::with_capacity(grouped.len());
    for (_, group) in grouped {
        let first = group[0];
        let mut tox_classes: BTreeSet<String> = BTreeSet::new();
        let mut best_desc: Option<String> = None;
        let mut best_efo_term: Option<String> = None;
        let mut best_efo_id: Option<String> = None;
        let mut refs: Vec<WarningReference> = Vec::new();
        for w in &group {
            if let Some(tc) = w.toxicity_class.as_deref().filter(|s| !s.is_empty()) {
                tox_classes.insert(tc.to_string());
            }
            if let Some(d) = w.description.as_deref().filter(|s| !s.is_empty()) {
                if best_desc.as_ref().is_none_or(|cur| d.len() < cur.len()) {
                    best_desc = Some(d.to_string());
                }
            }
            if best_efo_term.is_none() {
                best_efo_term = w.efo_term.clone();
                best_efo_id = w.efo_id.clone();
            }
            for r in &w.references {
                if !refs.contains(r) {
                    refs.push(r.clone());
                }
            }
        }
        let toxicity_class = if tox_classes.is_empty() {
            None
        } else {
            Some(tox_classes.into_iter().collect::<Vec<_>>().join(", "))
        };
        out.push(DrugWarning {
            warning_type: first.warning_type.clone(),
            description: best_desc,
            toxicity_class,
            country: first.country.clone(),
            efo_term: best_efo_term,
            efo_id: best_efo_id,
            year: first.year,
            references: refs,
        });
    }
    // Worldwide withdrawals first, then regional withdrawals, then Black Box Warnings.
    out.sort_by_key(|w| {
        let rank = if w.is_worldwide_withdrawal() {
            0u8
        } else if w.is_withdrawn() {
            1u8
        } else if w.is_black_box() {
            2u8
        } else {
            3u8
        };
        (
            rank,
            w.year.unwrap_or(i64::MAX),
            w.country.clone().unwrap_or_default(),
        )
    });
    out
}

/// ChEMBL id -> warnings map loaded from the warnings sidecar.
#[derive(Debug, Clone, Default)]
pub struct WarningsMap {
    by_chembl: BTreeMap<String, Vec<DrugWarning>>,
}

impl WarningsMap {
    /// Parse `opentargets_drug_warnings.json` bytes, deduplicating
    /// redundant warning rows per drug.
    pub fn from_json(bytes: &[u8]) -> Result<WarningsMap> {
        let raw: BTreeMap<String, Vec<DrugWarning>> = serde_json::from_slice(bytes)?;
        let by_chembl = raw
            .into_iter()
            .map(|(k, ws)| (k, deduplicate_warnings(&ws)))
            .collect();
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

    pub fn iter(&self) -> impl Iterator<Item = (&String, &Vec<DrugWarning>)> {
        self.by_chembl.iter()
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
        let mut all = Vec::new();
        for id in chembl_ids {
            all.extend_from_slice(self.warnings_for_id(id));
        }
        deduplicate_warnings(&all)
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

    /// Qualified uppercase severity badge for a slice of warnings:
    /// - Worldwide withdrawal (or >= 5 countries): `"WITHDRAWN"`
    /// - Regional withdrawal (1–2 countries): `"WITHDRAWN (Country1, Country2)"`
    /// - Regional withdrawal (3–4 countries): `"WITHDRAWN IN N COUNTRIES"`
    /// - Black box warning: `"BLACK BOX WARNING"`
    pub fn severity_badge(warnings: &[DrugWarning]) -> Option<String> {
        if warnings.is_empty() {
            return None;
        }
        let mut worldwide = false;
        let mut countries: BTreeSet<String> = BTreeSet::new();
        let mut has_withdrawn = false;
        let mut has_black_box = false;
        let mut has_other = false;

        for w in warnings {
            if w.is_withdrawn() {
                has_withdrawn = true;
                if w.is_worldwide_withdrawal() {
                    worldwide = true;
                } else if let Some(c) = w.country.as_deref().filter(|s| !s.is_empty()) {
                    for part in c.split(&[';', ','][..]) {
                        let p = part.trim();
                        if !p.is_empty() {
                            countries.insert(p.to_string());
                        }
                    }
                }
            } else if w.is_black_box() {
                has_black_box = true;
            } else {
                has_other = true;
            }
        }

        let mut ordered: Vec<String> = Vec::new();
        if has_withdrawn {
            if worldwide || countries.len() >= 5 {
                ordered.push("WITHDRAWN".to_string());
            } else if countries.is_empty() {
                ordered.push("WITHDRAWN (unspecified region)".to_string());
            } else if countries.len() <= 2 {
                let list: Vec<String> = countries.into_iter().collect();
                ordered.push(format!("WITHDRAWN ({})", list.join(", ")));
            } else {
                ordered.push(format!("WITHDRAWN IN {} COUNTRIES", countries.len()));
            }
        }
        if has_black_box {
            ordered.push("BLACK BOX WARNING".to_string());
        }
        if has_other && ordered.is_empty() {
            ordered.push("WARNING".to_string());
        }
        if ordered.is_empty() {
            None
        } else {
            Some(ordered.join("; "))
        }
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
    fn qualifies_regional_vs_worldwide_withdrawals_and_dedups() {
        let json = br#"{
            "CHEMBL1477": [
                {"warningType": "Withdrawn", "country": "Worldwide", "year": 2001, "toxicityClass": "musculoskeletal toxicity", "description": "rhabdomyolysis"},
                {"warningType": "Withdrawn", "country": "Worldwide", "year": 2001, "toxicityClass": "nephrotoxicity", "description": "Severe muscle damage and kidney failure"}
            ],
            "CHEMBL485": [
                {"warningType": "Withdrawn", "country": "Malaysia", "year": 1985},
                {"warningType": "Withdrawn", "country": "Bangladesh", "year": 1985},
                {"warningType": "Black Box Warning", "toxicityClass": "misuse", "country": "United States"}
            ]
        }"#;
        let map = WarningsMap::from_json(json).expect("parse");
        let ceriv = map.warnings_for_id("CHEMBL1477");
        assert_eq!(
            ceriv.len(),
            1,
            "same (type, year, country) collapses into one entry"
        );
        assert_eq!(
            WarningsMap::severity_badge(ceriv).as_deref(),
            Some("WITHDRAWN")
        );
        assert!(ceriv[0]
            .toxicity_class
            .as_deref()
            .unwrap()
            .contains("musculoskeletal toxicity"));
        assert!(ceriv[0]
            .toxicity_class
            .as_deref()
            .unwrap()
            .contains("nephrotoxicity"));

        let codeine = map.warnings_for_id("CHEMBL485");
        assert_eq!(
            WarningsMap::severity_badge(codeine).as_deref(),
            Some("WITHDRAWN (Bangladesh, Malaysia); BLACK BOX WARNING")
        );
    }
}
