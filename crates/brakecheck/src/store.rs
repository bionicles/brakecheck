//! Persistent Relate directory store: schema indexes, loading the
//! signed gene network, and attaching the Open Targets drug layer.
//!
//! Writes are grouped with the Relate connection's explicit
//! transaction calls (`conn.begin()` … `conn.commit()`) and batched
//! via `UNWIND` over indexed lookup keys.

use std::collections::{BTreeMap, HashMap, HashSet};
use std::path::Path;

use relate::{Connection, Database, QueryResult, Value};
use serde::{Deserialize, Serialize};

use crate::omnipath::EdgeFile;
use crate::opentargets::MechanismsFile;
use crate::Result;

const BATCH: usize = 1_000;
const TX_BATCHES: usize = 10;

/// Open (creating if needed) the directory store at `path`.
pub fn open_store(path: &Path) -> Result<Database> {
    let uri = path.to_string_lossy().into_owned();
    Ok(Database::open(&uri)?)
}

/// Open an existing store read-only; a missing store is an error.
pub fn open_store_read_only(path: &Path) -> Result<Database> {
    let uri = path.to_string_lossy().into_owned();
    Ok(Database::open_read_only(&uri)?)
}

/// Build a parameter map for `query_with_params`.
pub fn params(pairs: Vec<(&str, Value)>) -> BTreeMap<String, Value> {
    pairs.into_iter().map(|(k, v)| (k.to_string(), v)).collect()
}

pub fn str_value(v: &str) -> Value {
    Value::String(v.into())
}

fn map_value(pairs: Vec<(&str, Value)>) -> Value {
    let m: relate::ValueMap = pairs
        .into_iter()
        .map(|(k, v)| (k.to_string(), v))
        .collect();
    Value::Map(std::sync::Arc::new(m))
}

/// Create the store's RANGE indexes if they do not already exist.
/// Safe to call repeatedly; makes both loading and Cypher lookups
/// indexed rather than full label scans.
pub fn ensure_indexes(conn: &mut Connection) -> Result<()> {
    for stmt in [
        "CREATE INDEX gene_symbol_idx IF NOT EXISTS FOR (g:Gene) ON (g.symbol)",
        "CREATE INDEX drug_id_idx IF NOT EXISTS FOR (d:Drug) ON (d.id)",
        "CREATE INDEX drug_name_idx IF NOT EXISTS FOR (d:Drug) ON (d.name)",
        "CREATE INDEX disease_id_idx IF NOT EXISTS FOR (x:Disease) ON (x.id)",
        "CREATE INDEX claim_text_idx IF NOT EXISTS FOR (c:Claim) ON (c.text)",
        "CREATE INDEX paper_pmid_idx IF NOT EXISTS FOR (p:Paper) ON (p.pmid)",
    ] {
        conn.query(stmt)?;
    }
    Ok(())
}

/// Result rows as name -> value maps.
pub fn rows_as_maps(res: &QueryResult) -> Vec<HashMap<String, Value>> {
    let cols = &res.header.columns;
    res.rows
        .iter()
        .map(|row| {
            cols.iter()
                .cloned()
                .zip(row.iter().cloned())
                .collect::<HashMap<String, Value>>()
        })
        .collect()
}

pub fn value_as_str(v: &Value) -> Option<&str> {
    match v {
        Value::String(s) => Some(s),
        _ => None,
    }
}

pub fn value_as_int(v: &Value) -> Option<i64> {
    match v {
        Value::Int(i) => Some(*i),
        _ => None,
    }
}

/// A list-of-strings column (hops / rels / papers in Q1). Null
/// elements become empty strings so missing properties surface loudly.
pub fn value_as_string_list(v: &Value) -> Vec<String> {
    match v {
        Value::List(items) => items
            .iter()
            .map(|item| value_as_str(item).unwrap_or("").to_string())
            .collect(),
        _ => Vec::new(),
    }
}

/// Readable rendering of a result value for the `query` subcommand.
pub fn format_value(v: &Value) -> String {
    match v {
        Value::List(items) => {
            let parts: Vec<String> = items.iter().map(format_value).collect();
            format!("[{}]", parts.join(", "))
        }
        Value::Map(m) => {
            let parts: Vec<String> = m
                .iter()
                .map(|(k, val)| format!("{k}: {}", format_value(val)))
                .collect();
            format!("{{{}}}", parts.join(", "))
        }
        Value::Null
        | Value::Bool(_)
        | Value::Int(_)
        | Value::Float(_)
        | Value::String(_)
        | Value::Temporal(_)
        | Value::Uuid(_) => v.to_display_string(),
        other => format!("{other:?}"),
    }
}

/// Convert a Relate `Value` into a `serde_json::Value` for `--json` output.
pub fn value_to_json(v: &Value) -> serde_json::Value {
    match v {
        Value::Null => serde_json::Value::Null,
        Value::Bool(b) => serde_json::Value::Bool(*b),
        Value::Int(i) => serde_json::json!(i),
        Value::Float(f) => serde_json::json!(f),
        Value::String(s) => serde_json::Value::String(s.to_string()),
        Value::List(items) => {
            serde_json::Value::Array(items.iter().map(value_to_json).collect())
        }
        Value::Map(m) => {
            let obj = m
                .iter()
                .map(|(k, val)| (k.clone(), value_to_json(val)))
                .collect();
            serde_json::Value::Object(obj)
        }
        other => serde_json::Value::String(format_value(other)),
    }
}

/// What a store load produced, counted back from the store itself.
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct LoadCounts {
    pub genes: i64,
    pub edges: i64,
    pub drugs: i64,
    pub diseases: i64,
    pub targets: i64,
    pub used_for: i64,
    /// Gene nodes `add_drugs` created bare for target symbols that
    /// are not in the edge network (0 for a plain edge load).
    pub bare_genes: i64,
}

fn count(conn: &mut Connection, cypher: &str) -> Result<i64> {
    let res = conn.query(cypher)?;
    let rows = rows_as_maps(&res);
    Ok(rows
        .first()
        .and_then(|r| r.get("n"))
        .and_then(value_as_int)
        .unwrap_or(0))
}

fn exec_batched(
    conn: &mut Connection,
    cypher: &str,
    items: Vec<Value>,
) -> Result<()> {
    if items.is_empty() {
        return Ok(());
    }
    let chunks: Vec<&[Value]> = items.chunks(BATCH).collect();
    for (idx, chunk) in chunks.iter().enumerate() {
        if idx % TX_BATCHES == 0 {
            conn.begin()?;
        }
        let res = conn.query_with_params(
            cypher,
            params(vec![("rows", Value::List(chunk.to_vec().into()))]),
        );
        if let Err(e) = res {
            let _ = conn.rollback();
            return Err(e.into());
        }
        if (idx + 1) % TX_BATCHES == 0 || idx == chunks.len() - 1 {
            conn.commit()?;
        }
    }
    Ok(())
}

/// Rebuild the store at `store_path` from the filed edge list
/// (any existing store directory at `store_path` is replaced).
pub fn load_store(store_path: &Path, edge_file: &EdgeFile) -> Result<LoadCounts> {
    let edges = &edge_file.edges;
    let mut gene_set: Vec<&str> = Vec::new();
    {
        let mut seen: HashSet<&str> = HashSet::new();
        for e in edges {
            for g in [&e.source, &e.target] {
                if seen.insert(g.as_str()) {
                    gene_set.push(g.as_str());
                }
            }
        }
    }
    let mut genes = gene_set;
    genes.sort_unstable();

    if store_path.exists() {
        std::fs::remove_dir_all(store_path)?;
    }
    let db = open_store(store_path)?;
    let mut conn = db.connect()?;

    ensure_indexes(&mut conn)?;

    let gene_rows: Vec<Value> = genes.iter().map(|g| str_value(g)).collect();
    exec_batched(
        &mut conn,
        "UNWIND $rows AS s CREATE (:Gene {symbol: s})",
        gene_rows,
    )?;

    // Split ACTIVATES and INHIBITS so each batch executes a single static Cypher query.
    let mut activates_rows: Vec<Value> = Vec::new();
    let mut inhibits_rows: Vec<Value> = Vec::new();
    for e in edges {
        let refs = e
            .pmids
            .iter()
            .map(|p| format!("PMID:{p}"))
            .collect::<Vec<_>>()
            .join(";");
        let row = map_value(vec![
            ("s", str_value(&e.source)),
            ("t", str_value(&e.target)),
            ("p", str_value(&e.paper)),
            ("srcs", str_value(&e.sources.join(";"))),
            ("refs", str_value(&refs)),
        ]);
        if e.sign == "ACTIVATES" {
            activates_rows.push(row);
        } else if e.sign == "INHIBITS" {
            inhibits_rows.push(row);
        } else {
            return Err(format!("unexpected edge sign '{}'", e.sign).into());
        }
    }

    exec_batched(
        &mut conn,
        "UNWIND $rows AS row \
         MATCH (a:Gene {symbol: row.s}), (b:Gene {symbol: row.t}) \
         CREATE (a)-[:ACTIVATES {paper: row.p, sources: row.srcs, references: row.refs}]->(b)",
        activates_rows,
    )?;
    exec_batched(
        &mut conn,
        "UNWIND $rows AS row \
         MATCH (a:Gene {symbol: row.s}), (b:Gene {symbol: row.t}) \
         CREATE (a)-[:INHIBITS {paper: row.p, sources: row.srcs, references: row.refs}]->(b)",
        inhibits_rows,
    )?;

    let mut counts = LoadCounts {
        genes: count(&mut conn, "MATCH (g:Gene) RETURN count(g) AS n")?,
        edges: count(&mut conn, "MATCH (a)-[r]->(b) RETURN count(r) AS n")?,
        ..Default::default()
    };
    debug_assert_eq!(counts.genes as usize, genes.len());
    debug_assert_eq!(counts.edges as usize, edges.len());
    counts.drugs = count(&mut conn, "MATCH (d:Drug) RETURN count(d) AS n")?;
    counts.diseases = count(&mut conn, "MATCH (d:Disease) RETURN count(d) AS n")?;
    counts.targets = count(&mut conn, "MATCH ()-[r:TARGETS]->() RETURN count(r) AS n")?;
    counts.used_for = count(&mut conn, "MATCH ()-[r:USED_FOR]->() RETURN count(r) AS n")?;
    Ok(counts)
}

/// Add the Open Targets drug layer to a loaded store:
/// every drug in the mechanisms file becomes a Drug node with its
/// TARGETS edges (mechanism + action type preserved); Disease nodes
/// and USED_FOR edges derive from the diseases file's APPROVAL-stage
/// rows, restricted to drugs present in the mechanisms file, so an
/// early-phase row never becomes a usage claim in the graph. A
/// TARGETS edge to a symbol outside the edge network creates a bare
/// Gene node for it (the count is reported in the returned counts).
pub fn add_drugs(
    conn: &mut Connection,
    mechs: &MechanismsFile,
    diseases: &crate::opentargets::DiseasesFile,
) -> Result<LoadCounts> {
    ensure_indexes(conn)?;

    // APPROVAL (drug, disease) pairs from the diseases file, kept
    // only where the drug has a mechanisms entry; a disease becomes
    // a node only if at least one kept pair names it.
    let mut used_for: std::collections::BTreeSet<(String, String)> =
        std::collections::BTreeSet::new();
    let mut disease_names: BTreeMap<String, String> = BTreeMap::new();
    for (mondo, entry) in diseases {
        let name = entry
            .get("name")
            .and_then(|v| v.as_str())
            .unwrap_or(mondo)
            .to_string();
        let rows = entry
            .get("rows")
            .and_then(|v| v.as_array())
            .cloned()
            .unwrap_or_default();
        for row in &rows {
            let approved = row.get("maxClinicalStage").and_then(|v| v.as_str()) == Some("APPROVAL");
            let drug_id = row
                .get("drug")
                .and_then(|d| d.get("id"))
                .and_then(|v| v.as_str());
            if approved {
                if let Some(drug_id) = drug_id {
                    if mechs.contains_key(drug_id) {
                        used_for.insert((drug_id.to_string(), mondo.clone()));
                        disease_names.insert(mondo.clone(), name.clone());
                    }
                }
            }
        }
    }

    let res = conn.query("MATCH (g:Gene) RETURN g.symbol AS s")?;
    let mut existing: HashSet<String> = rows_as_maps(&res)
        .iter()
        .filter_map(|r| r.get("s"))
        .filter_map(|v| value_as_str(v).map(str::to_string))
        .collect();

    let disease_rows: Vec<Value> = disease_names
        .iter()
        .map(|(mondo, name)| map_value(vec![("n", str_value(name)), ("i", str_value(mondo))]))
        .collect();
    exec_batched(
        conn,
        "UNWIND $rows AS row CREATE (:Disease {name: row.n, id: row.i})",
        disease_rows,
    )?;

    let mut drug_rows: Vec<Value> = Vec::with_capacity(mechs.len());
    let mut bare_gene_rows: Vec<Value> = Vec::new();
    let mut target_rows: Vec<Value> = Vec::new();
    let mut bare_genes: i64 = 0;

    for (chembl_id, drug) in mechs {
        drug_rows.push(map_value(vec![
            ("n", str_value(&drug.name)),
            ("i", str_value(chembl_id)),
        ]));
        for row in &drug.mechanisms_of_action.rows {
            for t in &row.targets {
                let sym = &t.approved_symbol;
                if existing.insert(sym.clone()) {
                    bare_gene_rows.push(str_value(sym));
                    bare_genes += 1;
                }
                target_rows.push(map_value(vec![
                    ("di", str_value(chembl_id)),
                    ("s", str_value(sym)),
                    ("m", str_value(&row.mechanism_of_action)),
                    ("a", str_value(&row.action_type)),
                ]));
            }
        }
    }

    exec_batched(
        conn,
        "UNWIND $rows AS row CREATE (:Drug {name: row.n, id: row.i})",
        drug_rows,
    )?;
    exec_batched(
        conn,
        "UNWIND $rows AS s CREATE (:Gene {symbol: s})",
        bare_gene_rows,
    )?;
    exec_batched(
        conn,
        "UNWIND $rows AS row \
         MATCH (d:Drug {id: row.di}), (g:Gene {symbol: row.s}) \
         CREATE (d)-[:TARGETS {mechanism: row.m, action: row.a}]->(g)",
        target_rows,
    )?;

    let used_for_rows: Vec<Value> = used_for
        .iter()
        .map(|(chembl_id, mondo)| {
            map_value(vec![("di", str_value(chembl_id)), ("xi", str_value(mondo))])
        })
        .collect();
    exec_batched(
        conn,
        "UNWIND $rows AS row \
         MATCH (d:Drug {id: row.di}), (x:Disease {id: row.xi}) \
         CREATE (d)-[:USED_FOR]->(x)",
        used_for_rows,
    )?;

    Ok(LoadCounts {
        genes: count(conn, "MATCH (g:Gene) RETURN count(g) AS n")?,
        edges: count(conn, "MATCH (a)-[r]->(b) RETURN count(r) AS n")?,
        drugs: count(conn, "MATCH (d:Drug) RETURN count(d) AS n")?,
        diseases: count(conn, "MATCH (d:Disease) RETURN count(d) AS n")?,
        targets: count(conn, "MATCH ()-[r:TARGETS]->() RETURN count(r) AS n")?,
        used_for: count(conn, "MATCH ()-[r:USED_FOR]->() RETURN count(r) AS n")?,
        bare_genes,
    })
}
