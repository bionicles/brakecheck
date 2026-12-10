//! Open Targets drug links (port of drug_links.py).
//!
//! Endpoint: the Open Targets Platform GraphQL API. This API version
//! renamed the classic `knownDrugs` field to
//! `drugAndClinicalCandidates` on Disease (verified by introspection
//! 2026-12-02); drug name + max clinical stage come from there, and
//! the target gene symbol + mechanism of action come from each drug's
//! `mechanismsOfAction` rows.
//!
//! The pull covers the candidate demo diseases (atopic eczema +
//! non-small cell lung carcinoma) and files the full rows; the drug
//! mechanisms are pulled for the candidate demo drugs only.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};
use serde_json::{json, Value};

use crate::Result;

pub const API: &str = "https://api.platform.opentargets.org/api/v4/graphql";

/// MONDO id -> display name, the candidate demo diseases.
pub const DISEASES: [(&str, &str); 2] = [
    ("MONDO_0004980", "atopic eczema"),
    ("MONDO_0005233", "non-small cell lung carcinoma"),
];

/// Drug names (Open Targets capitalisation) whose mechanisms are pulled.
pub const CANDIDATE_DRUGS: [&str; 7] = [
    "DUPILUMAB",
    "GEFITINIB",
    "ERLOTINIB",
    "OSIMERTINIB",
    "AFATINIB",
    "LAZERTINIB",
    "MOBOCERTINIB",
];

pub const DISEASE_Q: &str = "
query($id: String!) {
  disease(efoId: $id) {
    id name
    drugAndClinicalCandidates {
      count
      rows { maxClinicalStage drug { id name } }
    }
  }
}
";

pub const DRUG_Q: &str = "
query($id: String!) {
  drug(chemblId: $id) {
    id name
    mechanismsOfAction {
      rows { mechanismOfAction actionType targets { approvedSymbol id } }
    }
  }
}
";

/// The filed `opentargets_diseases.json` shape: MONDO id -> disease pull.
pub type DiseasesFile = BTreeMap<String, Value>;

/// One mechanism-of-action row of a drug.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MoaRow {
    #[serde(rename = "mechanismOfAction")]
    pub mechanism_of_action: String,
    #[serde(rename = "actionType")]
    pub action_type: String,
    pub targets: Vec<Target>,
}

/// One target gene of a mechanism row.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Target {
    #[serde(rename = "approvedSymbol")]
    pub approved_symbol: String,
    pub id: String,
}

/// One drug entry of the filed `opentargets_drug_mechanisms.json`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DrugMechanisms {
    pub id: String,
    pub name: String,
    #[serde(rename = "mechanismsOfAction")]
    pub mechanisms_of_action: MoaRows,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MoaRows {
    pub rows: Vec<MoaRow>,
}

/// The filed mechanisms file: ChEMBL id -> drug entry.
pub type MechanismsFile = BTreeMap<String, DrugMechanisms>;

pub fn load_mechanisms(path: &std::path::Path) -> Result<MechanismsFile> {
    let text = std::fs::read_to_string(path)?;
    Ok(serde_json::from_str(&text)?)
}

pub fn load_diseases(path: &std::path::Path) -> Result<DiseasesFile> {
    let text = std::fs::read_to_string(path)?;
    Ok(serde_json::from_str(&text)?)
}

/// One GraphQL call; errors in the response are fatal, as in the Python.
pub fn gql(query: &str, variables: Value) -> Result<Value> {
    let agent = crate::http_agent();
    let body = json!({ "query": query, "variables": variables });
    let mut resp = agent.post(API).send_json(&body)?;
    let out: Value = resp.body_mut().read_json()?;
    if let Some(errors) = out.get("errors") {
        let text = errors.to_string();
        return Err(format!("GraphQL errors: {}", &text[..text.len().min(800)]).into());
    }
    Ok(out["data"].clone())
}

/// The full pull, mirroring drug_links.py's main(): diseases first
/// (collecting the candidate drugs), then one mechanism pull per
/// candidate drug, ordered by drug name.
pub fn fetch_all() -> Result<(DiseasesFile, MechanismsFile)> {
    let mut result = DiseasesFile::new();
    let mut wanted: BTreeMap<String, String> = BTreeMap::new(); // chembl id -> name
    for (did, _dname) in DISEASES {
        let data = gql(DISEASE_Q, json!({ "id": did }))?;
        let d = &data["disease"];
        let rows = d["drugAndClinicalCandidates"]["rows"]
            .as_array()
            .cloned()
            .unwrap_or_default();
        for r in &rows {
            let nm = r["drug"]["name"].as_str().unwrap_or("");
            if CANDIDATE_DRUGS.contains(&nm) {
                wanted.insert(
                    r["drug"]["id"].as_str().unwrap_or("").to_string(),
                    nm.to_string(),
                );
            }
        }
        result.insert(
            did.to_string(),
            json!({
                "name": d["name"],
                "count": d["drugAndClinicalCandidates"]["count"],
                "rows": rows,
            }),
        );
    }

    let mut by_name: Vec<(&String, &String)> = wanted.iter().collect();
    by_name.sort_by(|a, b| a.1.cmp(b.1));
    let mut mechs = MechanismsFile::new();
    for (chembl_id, _nm) in by_name {
        let data = gql(DRUG_Q, json!({ "id": chembl_id }))?;
        let drug: DrugMechanisms = serde_json::from_value(data["drug"].clone())?;
        mechs.insert(chembl_id.clone(), drug);
    }
    Ok((result, mechs))
}
